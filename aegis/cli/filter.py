import typer
import os
from typing import List, Optional
from typing_extensions import Annotated

from ..annotation import Annotation
from .utils import split_callback, resolve_bio_name, ANNOT_EXTENSIONS, IO_PANEL, EXEC_PANEL, FILTER_PANEL, aegis_command
from ..conf import RNA_CLASSES

app = typer.Typer(add_completion=False, no_args_is_help=True)


@aegis_command(app)
def main(
    annotation_file: Annotated[str, typer.Argument(
        help="Path to the input annotation GFF/GTF file (or provide via -a/--annotation)."
    )] = "",

    # 1. Filtering Options
    coding_only: Annotated[bool, typer.Option(
        "--coding-only", "--skip-non-coding", help="Keep only protein-coding genes and transcripts (removes non-coding genes and non-coding transcripts from mixed genes).",
        rich_help_panel=FILTER_PANEL,
    )] = False,
    non_coding_only: Annotated[bool, typer.Option(
        "--non-coding-only", "--skip-coding", help="Keep only non-protein-coding genes and transcripts (removes coding genes and coding transcripts from mixed genes, keeping lncRNAs, etc.).",
        rich_help_panel=FILTER_PANEL,
    )] = False,
    rna_classes: Annotated[List[str], typer.Option(
        "-b", "-r", "--biotypes", "--rna-classes", help="Filter transcripts by biotype (e.g. 'mRNA,lncRNA'). Provide a comma-separated list. Transcripts not in the list and genes without remaining transcripts are removed.",
        callback=split_callback,
        rich_help_panel=FILTER_PANEL,
    )] = [],
    skip_pseudogenes: Annotated[bool, typer.Option(
        "--skip-pseudogenes", help="Remove pseudogenes from the annotation.",
        rich_help_panel=FILTER_PANEL,
    )] = False,
    pseudogenes_only: Annotated[bool, typer.Option(
        "--pseudogenes-only", help="Keep only pseudogenes, removing non-pseudogene genes.",
        rich_help_panel=FILTER_PANEL,
    )] = False,
    skip_te: Annotated[bool, typer.Option(
        "--skip-te", "--skip-transposables", help="Remove transposable element genes from the annotation.",
        rich_help_panel=FILTER_PANEL,
    )] = False,
    te_only: Annotated[bool, typer.Option(
        "--te-only", "--transposables-only", help="Keep only transposable element genes, removing non-TE genes.",
        rich_help_panel=FILTER_PANEL,
    )] = False,
    min_cds_size: Annotated[Optional[int], typer.Option(
        "--min-cds-size", "--min-cds-len", help="Remove genes whose main CDS length (bp) is smaller than this threshold.",
        rich_help_panel=FILTER_PANEL,
    )] = None,
    has_symbol: Annotated[bool, typer.Option(
        "--has-symbol", help="Keep only genes that have a gene symbol: a Name that is not the gene id (where 'aegis symbols' places symbols by default), or a Symbol.",
        rich_help_panel=FILTER_PANEL,
    )] = False,
    main_only: Annotated[bool, typer.Option(
        "-m", "--main", help="Include only the main transcript and main CDS per gene.",
        rich_help_panel=FILTER_PANEL,
    )] = False,
    strip_utrs: Annotated[bool, typer.Option(
        "--strip-utrs", "--no-utrs", help="Strip UTRs from output GFF (by default, UTRs are retained).",
        rich_help_panel=FILTER_PANEL,
    )] = False,
    chromosomes: Annotated[List[str], typer.Option(
        "-c", "--chromosomes", help="Filter annotation to only include features located on specified chromosomes/scaffolds (comma-separated or repeated flag).",
        callback=split_callback,
        rich_help_panel=FILTER_PANEL,
    )] = [],

    # 2. Input / Output Options
    annotation_file_opt: Annotated[str, typer.Option(
        "-a", "--annotation", "--annotations", "--annotation-file", "--annot", help="Path to input annotation GFF/GTF file. Overrides positional argument if provided.",
        rich_help_panel=IO_PANEL,
    )] = "",
    annotation_name: Annotated[str, typer.Option(
        "-an", "--annotation-name", "--annotation-names", "--annot-name", help="Annotation version, name or tag.",
        rich_help_panel=IO_PANEL,
    )] = "{annotation-file}",
    output_dir: Annotated[str, typer.Option(
        "-d", "--output-dir", help="Path to the output directory.",
        rich_help_panel=IO_PANEL,
    )] = "./aegis_output/",
    output_file: Annotated[str, typer.Option(
        "-o", "--output-file", help="Path to the output annotation filename, with or without extension.",
        rich_help_panel=IO_PANEL,
    )] = "{annotation-name}_filtered.gff3",

    # 3. Execution / Debugging
    clean_features: Annotated[bool, typer.Option(
        "--clean-features", help="Removes non-standard features for downstream compatibility: lines of feature types that are not genes, transcripts or their subfeatures (e.g. repeat_region, transposable_element, match, protein) are not read. By default they are kept, each written with the gene it belongs to (e.g. a protein row with its mRNA) or on its own.",
        rich_help_panel=IO_PANEL,
    )] = False,
    quiet: Annotated[bool, typer.Option(
        "-q", "--quiet", help="Keeps terminal reporting to a minimum.",
        rich_help_panel=EXEC_PANEL,
    )] = False,
    verbose: Annotated[bool, typer.Option(
        "-v", "--verbose", help="Enable detailed console output.",
        rich_help_panel=EXEC_PANEL,
    )] = False,
):
    """
    Filter an annotation file based on biotypes, RNA classes, transposable elements, pseudogenes, CDS size, or gene symbols.
    """
    if verbose:
        quiet = False

    annot_in = annotation_file_opt if annotation_file_opt else annotation_file
    if not annot_in:
        raise typer.BadParameter("Missing required annotation file. Provide as positional argument or via -a/--annotation.")
    annotation_file = annot_in

    include_UTRs = not strip_utrs
    if coding_only and non_coding_only:
        raise typer.BadParameter("Cannot specify both --coding-only and --non-coding-only.")

    if skip_pseudogenes and pseudogenes_only:
        raise typer.BadParameter("Cannot specify both --skip-pseudogenes and --pseudogenes-only.")

    if skip_te and te_only:
        raise typer.BadParameter("Cannot specify both --skip-te/--skip-transposables and --te-only/--transposables-only.")

    if min_cds_size is not None and min_cds_size <= 0:
        raise typer.BadParameter("--min-cds-size must be greater than 0.")

    for rna_class in rna_classes:
        if rna_class not in RNA_CLASSES:
            raise typer.BadParameter(f"Invalid RNA class: '{rna_class}'. Choose from: {RNA_CLASSES}")

    annotation_name = resolve_bio_name(annotation_file, annotation_name, extensions=ANNOT_EXTENSIONS)

    os.makedirs(output_dir, exist_ok=True)
    subfolder = False

    if "{annotation-name}" in output_file:
        output_file = output_file.replace("{annotation-name}", annotation_name)

    if not (output_file.endswith(".gff3") or output_file.endswith(".gff")):
        output_file += ".gff3"

    annotation = Annotation(name=annotation_name, annot_file_path=annotation_file, quiet=quiet, coordinate_polishing="none", collapse_exons=False, collapse_CDSs=False, skip_atypical_features=clean_features)

    # 1. Biotype filtering (coding vs non-coding)
    if coding_only:
        annotation.remove_non_coding_genes_and_transcripts(quiet=quiet)
    elif non_coding_only:
        annotation.remove_coding_genes_and_transcripts(quiet=quiet)

    # 2. Specific RNA classes / biotypes
    if rna_classes:
        annotation.filter_by_rna_class(rna_classes=rna_classes, remove_genes_accordingly=True, quiet=quiet)

    # 3. Pseudogene filtering
    if skip_pseudogenes:
        annotation.remove_pseudogene_genes(quiet=quiet)
    elif pseudogenes_only:
        annotation.remove_non_pseudogene_genes(quiet=quiet)

    # 4. Transposable elements filtering
    if skip_te:
        annotation.remove_TE_genes(quiet=quiet)
    elif te_only:
        annotation.remove_non_TE_genes(quiet=quiet)

    # 5. CDS size filtering
    if min_cds_size is not None:
        annotation.remove_genes_with_small_CDSs(CDS_threshold=min_cds_size, quiet=quiet)

    # 6. Gene symbol filtering
    if has_symbol:
        annotation.remove_genes_without_symbols(quiet=quiet)

    # 7. Chromosome filtering
    if chromosomes:
        annotation.subset(chosen_features=set(chromosomes), no_gene_cap=True, quiet=quiet)

    annotation.export.gff(
        output_dir=output_dir,
        filename=output_file,
        main_only=main_only,
        UTRs=include_UTRs,
        subfolder=subfolder,
        quiet=quiet, skip_atypical_fts=clean_features
    )


if __name__ == "__main__":
    app()
