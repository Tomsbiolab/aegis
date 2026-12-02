import typer
import os
from typing import Optional, List
from typing_extensions import Annotated

from ..annotation import Annotation
from ..conf import RNA_CLASSES
from .utils import COLUMNS_PANEL, FILTER_PANEL, IO_PANEL, EXEC_PANEL, ANNOT_EXTENSIONS, split_callback, resolve_bio_name, AegisGroup, aegis_command

app = typer.Typer(add_completion=False, no_args_is_help=True, cls=AegisGroup)

@aegis_command(app)
def genes(
    annotation_file: Annotated[Optional[str], typer.Argument(
        help="Path to the input annotation GFF/GTF file (or provide via -a/--annotation)."
    )] = None,

    # 1. Output Columns
    lengths: Annotated[bool, typer.Option(
        "-l", "--lengths", help="Include feature lengths in the output.",
        rich_help_panel=COLUMNS_PANEL,
    )] = False,
    length_type: Annotated[str, typer.Option(
        "--length-type", help="Gene length written with --lengths, to match how reads were counted for normalisation (e.g. TPM): 'exonic' (exons of all transcripts, each base once, as featureCounts counting exons by gene_id), 'coding-exonic' (exons of coding transcripts), 'main-transcript' (mature main transcript) or 'span' (genomic span, introns included).",
        rich_help_panel=COLUMNS_PANEL,
    )] = "exonic",
    span_fallback: Annotated[bool, typer.Option(
        "--span-fallback/--no-span-fallback", help="Write the genomic span for genes whose chosen length is 0 (no exons, transcripts or coding transcripts), so that normalisations such as TPM do not divide by zero (default: True).",
        rich_help_panel=COLUMNS_PANEL,
    )] = True,
    coordinates: Annotated[bool, typer.Option(
        "-c", "--coordinates", help="Include feature coordinates in the output.",
        rich_help_panel=COLUMNS_PANEL,
    )] = False,
    chromosomes: Annotated[bool, typer.Option(
        "-ch", "--chromosomes", help="Include chromosome/scaffold information in the output.",
        rich_help_panel=COLUMNS_PANEL,
    )] = False,
    coding_info: Annotated[bool, typer.Option(
        "--coding-info", help="Include whether a gene codes for a protein or not.",
        rich_help_panel=COLUMNS_PANEL,
    )] = False,
    gene_symbols: Annotated[bool, typer.Option(
        "--gene-symbols", help="Whether to include gene symbols in the output: Names that are not the gene id, else Symbol values (empty if none).",
        rich_help_panel=COLUMNS_PANEL,
    )] = False,

    # 2. Filtering Options
    coding_only: Annotated[bool, typer.Option(
        "--coding-only", "--skip-non-coding", help="Whether to include only coding genes.",
        rich_help_panel=FILTER_PANEL,
    )] = False,
    non_coding_only: Annotated[bool, typer.Option(
        "--non-coding-only", "--skip-coding", help="Whether to include only non-coding genes.",
        rich_help_panel=FILTER_PANEL,
    )] = False,
    biotypes: Annotated[List[str], typer.Option(
        "-b", "-r", "--biotypes", "--rna-classes", help="Filter by transcript biotype (e.g. 'mRNA,lncRNA'). Comma-separated list.",
        callback=split_callback,
        rich_help_panel=FILTER_PANEL,
    )] = [],
    skip_pseudogenes: Annotated[bool, typer.Option(
        "--skip-pseudogenes", help="Whether to skip pseudogenes.",
        rich_help_panel=FILTER_PANEL,
    )] = False,
    skip_te: Annotated[bool, typer.Option(
        "--skip-te", "--skip-transposables", help="Whether to skip transposable elements.",
        rich_help_panel=FILTER_PANEL,
    )] = False,

    # 3. Input / Output Options
    annotation_file_opt: Annotated[str, typer.Option(
        "-a", "--annotation", "--annotations", "--annotation-file", "--annot", help="Path to input annotation GFF/GTF file. Overrides positional argument if provided.",
        rich_help_panel=IO_PANEL,
    )] = "",
    annotation_name: Annotated[str, typer.Option(
        "-an", "--annotation-name", "--annotation-names", "--annot-name", help="Annotation version, name or tag. [default: derived from filename]",
        rich_help_panel=IO_PANEL,
    )] = "{annotation-file}",
    output_dir: Annotated[str, typer.Option(
        "-d", "--output-dir", help="Path to the output folder.",
        rich_help_panel=IO_PANEL,
    )] = "./aegis_output/",
    output_file: Annotated[str, typer.Option(
        "-o", "--output-file", help="Path to the output filename, with or without extension.",
        rich_help_panel=IO_PANEL,
    )] = "{annotation-name}_genes_list.tsv",
    sep: Annotated[str, typer.Option(
        "-s", "--sep", "--separator", help="Separator for the output file. Tab is default.",
        rich_help_panel=IO_PANEL,
    )] = "\t",

    # 4. Execution & Debugging
    quiet: Annotated[bool, typer.Option(
        "-q", "--quiet", help="Keeps terminal reporting to a minimum.",
        rich_help_panel=EXEC_PANEL,
    )] = False,
    verbose: Annotated[bool, typer.Option(
        "-v", "--verbose", help="Increase terminal reporting verbosity.",
        rich_help_panel=EXEC_PANEL,
    )] = False,
):
    """
    Lists genes from an annotation file and exports them to a TSV/CSV file.
    """
    if verbose:
        quiet = False

    annot_in = annotation_file_opt if annotation_file_opt else annotation_file
    if not annot_in:
        raise typer.BadParameter("Missing required annotation file. Provide as positional argument or via -a/--annotation.")
    annotation_file = annot_in

    if length_type not in ("exonic", "coding-exonic", "main-transcript", "span"):
        raise typer.BadParameter(f"Invalid --length-type '{length_type}'. Choose from: exonic, coding-exonic, main-transcript, span.")

    if coding_only and non_coding_only:
        raise typer.BadParameter("Cannot specify both --coding-only and --non-coding-only.")

    for biotype in biotypes:
        if biotype not in RNA_CLASSES:
            raise typer.BadParameter(f"Invalid RNA class: '{biotype}'. Choose from: {RNA_CLASSES}")

    annotation_name = resolve_bio_name(annotation_file, annotation_name, extensions=ANNOT_EXTENSIONS)

    if "{annotation-name}" in output_file:
        output_file = output_file.replace("{annotation-name}", annotation_name)

    os.makedirs(output_dir, exist_ok=True)

    annotation = Annotation(name=annotation_name, annot_file_path=annotation_file, quiet=quiet, coordinate_polishing="none", skip_atypical_features=True)

    if biotypes:
        annotation.filter_by_rna_class(rna_classes=biotypes, remove_genes_accordingly=True, quiet=quiet)

    skip_coding = non_coding_only
    skip_non_coding = coding_only
    skip_transposables = skip_te

    annotation.export.gene_list(
        output_dir=output_dir,
        filename=output_file,
        lengths=lengths,
        coordinates=coordinates,
        chromosomes=chromosomes,
        coding_info=coding_info,
        skip_coding=skip_coding,
        skip_non_coding=skip_non_coding,
        sep=sep,
        skip_pseudogenes=skip_pseudogenes,
        skip_transposables=skip_transposables,
        gene_symbols=gene_symbols,
        length_type=length_type.replace("-", "_"),
        span_fallback=span_fallback,
        quiet=quiet,
    )

@aegis_command(app)
def transcripts(
    annotation_file: Annotated[Optional[str], typer.Argument(
        help="Path to the input annotation GFF/GTF file (or provide via -a/--annotation)."
    )] = None,

    # 1. Output Columns
    gene_id: Annotated[bool, typer.Option(
        "--gene-id", "--gene", help="Include parent gene ID in the output.",
        rich_help_panel=COLUMNS_PANEL,
    )] = False,
    lengths: Annotated[bool, typer.Option(
        "-l", "--lengths", help="Include feature lengths in the output.",
        rich_help_panel=COLUMNS_PANEL,
    )] = False,
    coordinates: Annotated[bool, typer.Option(
        "-c", "--coordinates", help="Include feature coordinates in the output.",
        rich_help_panel=COLUMNS_PANEL,
    )] = False,
    chromosomes: Annotated[bool, typer.Option(
        "-ch", "--chromosomes", help="Include chromosome/scaffold information in the output.",
        rich_help_panel=COLUMNS_PANEL,
    )] = False,
    coding_info: Annotated[bool, typer.Option(
        "--coding-info", help="Include whether a gene codes for a protein or not.",
        rich_help_panel=COLUMNS_PANEL,
    )] = False,
    gene_symbols: Annotated[bool, typer.Option(
        "--gene-symbols", help="Whether to include gene symbols in the output: Names that are not the gene id, else Symbol values (empty if none).",
        rich_help_panel=COLUMNS_PANEL,
    )] = False,

    # 2. Filtering Options
    coding_only: Annotated[bool, typer.Option(
        "--coding-only", "--skip-non-coding", help="Whether to include only coding transcripts.",
        rich_help_panel=FILTER_PANEL,
    )] = False,
    non_coding_only: Annotated[bool, typer.Option(
        "--non-coding-only", "--skip-coding", help="Whether to include only non-coding transcripts.",
        rich_help_panel=FILTER_PANEL,
    )] = False,
    main_only: Annotated[bool, typer.Option(
        "-m", "--main", "--only-main", "--main-only", help="Only list the primary / main transcript for each gene.",
        rich_help_panel=FILTER_PANEL,
    )] = False,
    biotypes: Annotated[List[str], typer.Option(
        "-b", "-r", "--biotypes", "--rna-classes", help="Filter by transcript biotype (e.g. 'mRNA,lncRNA'). Comma-separated list.",
        callback=split_callback,
        rich_help_panel=FILTER_PANEL,
    )] = [],
    skip_pseudogenes: Annotated[bool, typer.Option(
        "--skip-pseudogenes", help="Whether to skip pseudogenes.",
        rich_help_panel=FILTER_PANEL,
    )] = False,
    skip_te: Annotated[bool, typer.Option(
        "--skip-te", "--skip-transposables", help="Whether to skip transposable elements.",
        rich_help_panel=FILTER_PANEL,
    )] = False,

    # 3. Input / Output Options
    annotation_file_opt: Annotated[str, typer.Option(
        "-a", "--annotation", "--annotations", "--annotation-file", "--annot", help="Path to input annotation GFF/GTF file. Overrides positional argument if provided.",
        rich_help_panel=IO_PANEL,
    )] = "",
    annotation_name: Annotated[str, typer.Option(
        "-an", "--annotation-name", "--annotation-names", "--annot-name", help="Annotation version, name or tag. [default: derived from filename]",
        rich_help_panel=IO_PANEL,
    )] = "{annotation-file}",
    output_dir: Annotated[str, typer.Option(
        "-d", "--output-dir", help="Path to the output folder.",
        rich_help_panel=IO_PANEL,
    )] = "./aegis_output/",
    output_file: Annotated[str, typer.Option(
        "-o", "--output-file", help="Path to the output filename, with or without extension.",
        rich_help_panel=IO_PANEL,
    )] = "{annotation-name}_transcripts_list.tsv",
    sep: Annotated[str, typer.Option(
        "-s", "--sep", "--separator", help="Separator for the output file. Default is tab.",
        rich_help_panel=IO_PANEL,
    )] = "\t",

    # 4. Execution & Debugging
    quiet: Annotated[bool, typer.Option(
        "-q", "--quiet", help="Keeps terminal reporting to a minimum.",
        rich_help_panel=EXEC_PANEL,
    )] = False,
    verbose: Annotated[bool, typer.Option(
        "-v", "--verbose", help="Increase terminal reporting verbosity.",
        rich_help_panel=EXEC_PANEL,
    )] = False,
):
    """
    Lists transcripts from an annotation file and exports them to a TSV/CSV file.
    """
    if verbose:
        quiet = False

    annot_in = annotation_file_opt if annotation_file_opt else annotation_file
    if not annot_in:
        raise typer.BadParameter("Missing required annotation file. Provide as positional argument or via -a/--annotation.")
    annotation_file = annot_in

    if coding_only and non_coding_only:
        raise typer.BadParameter("Cannot specify both --coding-only and --non-coding-only.")

    for biotype in biotypes:
        if biotype not in RNA_CLASSES:
            raise typer.BadParameter(f"Invalid RNA class: '{biotype}'. Choose from: {RNA_CLASSES}")

    annotation_name = resolve_bio_name(annotation_file, annotation_name, extensions=ANNOT_EXTENSIONS)
    
    if "{annotation-name}" in output_file:
        output_file = output_file.replace("{annotation-name}", annotation_name)

    os.makedirs(output_dir, exist_ok=True)

    annotation = Annotation(name=annotation_name, annot_file_path=annotation_file, quiet=quiet, coordinate_polishing="none", skip_atypical_features=True)

    if biotypes:
        annotation.filter_by_rna_class(rna_classes=biotypes, remove_genes_accordingly=True, quiet=quiet)

    skip_coding = non_coding_only
    skip_non_coding = coding_only
    skip_transposables = skip_te

    annotation.export.transcript_list(
        output_dir=output_dir,
        filename=output_file,
        lengths=lengths,
        coordinates=coordinates,
        chromosomes=chromosomes,
        coding_info=coding_info,
        skip_coding=skip_coding,
        skip_non_coding=skip_non_coding,
        sep=sep,
        skip_pseudogenes=skip_pseudogenes,
        skip_transposables=skip_transposables,
        gene_symbols=gene_symbols,
        only_main=main_only,
        gene_id=gene_id,
        quiet=quiet,
    )

if __name__ == "__main__":
    app()
