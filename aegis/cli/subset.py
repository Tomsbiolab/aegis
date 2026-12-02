import typer
import os
import random
import warnings
import re

from typing import Optional, List
from typing_extensions import Annotated

from ..annotation import Annotation
from ..genome import Genome
from .utils import (
    split_callback,
    strip_bio_extension,
    resolve_bio_name,
    ANNOT_EXTENSIONS,
    FASTA_EXTENSIONS,
    SUBSET_PANEL,
    FASTA_HEADER_PANEL,
    IO_PANEL,
    EXEC_PANEL,
    aegis_command,
)

ADVANCED_PANELS = (
    FASTA_HEADER_PANEL,
)

app = typer.Typer(add_completion=False, no_args_is_help=True)
@aegis_command(app, advanced_panels=ADVANCED_PANELS)
def main(
    annotation_file: Annotated[Optional[str], typer.Argument(
        help="Path to the input annotation GFF/GTF file (or provide via -a/--annotation)."
    )] = None,
    genome_file: Annotated[Optional[str], typer.Argument(
        help="Path to the input genome FASTA file (optional; or provide via -g/--genome)."
    )] = None,

    # 1. Subset Criteria
    chosen_chromosomes: Annotated[List[str], typer.Option(
        "-c", "--chromosomes", help="Overrides --chr-cap. Only the chosen chromosomes/scaffolds will be in the resulting subset(s). Add them separated by commas e.g. --chromosomes 'chr1,chr3'.",
        callback=split_callback,
        rich_help_panel=SUBSET_PANEL,
    )] = [],
    chr_cap: Annotated[Optional[int], typer.Option(
        "--chr-cap", help="Add a chromosome cap to generate an annotation (and assembly fasta) subset(s). Set to 0 to disable.",
        rich_help_panel=SUBSET_PANEL,
    )] = 2,
    no_chr_cap: Annotated[bool, typer.Option(
        "--no-chr-cap", help="Do not enforce a chromosome cap. Selects all common chromosomes/scaffolds.",
        rich_help_panel=SUBSET_PANEL,
    )] = False,
    gene_cap: Annotated[Optional[int], typer.Option(
        "--gene-cap", help="Add a total gene number cap to reduce size of GFF subset. Set to 0 to disable. Affects scaffolds/chromosomes as uniformly as possible.",
        rich_help_panel=SUBSET_PANEL,
    )] = 3000,
    no_gene_cap: Annotated[bool, typer.Option(
        "--no-gene-cap", help="Do not enforce a gene cap. Retains all genes present on the selected chromosomes/scaffolds.",
        rich_help_panel=SUBSET_PANEL,
    )] = False,
    min_genes: Annotated[Optional[int], typer.Option(
        "--min-genes", help="Minimum total number of genes in the subset. Overrides --chr-cap if needed. Does not override --chromosomes if used. Set to 0 to disable.",
        rich_help_panel=SUBSET_PANEL,
    )] = 1500,
    no_min_genes: Annotated[bool, typer.Option(
        "--no-min-genes", help="Do not enforce a minimum total number of genes in the subset.",
        rich_help_panel=SUBSET_PANEL,
    )] = False,
    seed: Annotated[Optional[int], typer.Option(
        "-s", "--seed", help="Random seed for reproducible subset sampling.",
        rich_help_panel=SUBSET_PANEL,
    )] = None,

    # 2. Reference FASTA Options
    header_id_tag: Annotated[str, typer.Option(
        "--header-id-tag", help="Extract chromosome/scaffold ID from FASTA header description by tag name (e.g., 'OriSeqID').",
        rich_help_panel=FASTA_HEADER_PANEL,
    )] = "",
    header_id_regex: Annotated[str, typer.Option(
        "--header-id-regex", help="Extract chromosome/scaffold ID from FASTA header description using a regex capture group (e.g., 'OriSeqID=(\\S+)').",
        rich_help_panel=FASTA_HEADER_PANEL,
    )] = "",
    gwh: Annotated[bool, typer.Option(
        "--gwh", help="Preset for Genome Warehouse (GWH) FASTA files. Automatically extracts original sequence IDs from 'OriSeqID=...' in headers.",
        rich_help_panel=FASTA_HEADER_PANEL,
    )] = False,
    keep_description: Annotated[bool, typer.Option(
        "--keep-description/--no-keep-description", help="Preserve full FASTA header descriptions in output genome file; renamed sequences keep their input id after the new one (default: True).",
        rich_help_panel=FASTA_HEADER_PANEL,
    )] = True,

    # 3. Input / Output Options
    annotation_file_opt: Annotated[str, typer.Option(
        "-a", "--annotation", "--annotations", "--annotation-file", help="Path to input annotation GFF/GTF file. Overrides positional argument if provided.",
        rich_help_panel=IO_PANEL,
    )] = "",
    genome_file_opt: Annotated[str, typer.Option(
        "-g", "--genome", "--genomes", "--genome-file", help="Path to input genome FASTA file. Overrides positional argument if provided.",
        rich_help_panel=IO_PANEL,
    )] = "",
    annotation_name: Annotated[str, typer.Option(
        "-an", "--annotation-name", "--annotation-names", help="Annotation version, name or tag.",
        rich_help_panel=IO_PANEL,
    )] = "{annotation-file}",
    genome_name: Annotated[str, typer.Option(
        "-gn", "--genome-name", "--genome-names", help="Genome assembly version, name or tag.",
        rich_help_panel=IO_PANEL,
    )] = "{genome-file}",
    output_dir: Annotated[str, typer.Option(
        "-d", "--output-dir", help="Path to the output folder.",
        rich_help_panel=IO_PANEL,
    )] = "./aegis_output/subsets/",
    output_annot_file: Annotated[str, typer.Option(
        "-oa", "--output-annot-file", "--output-annotation-file", help="Path to the output annotation filename, including extension.",
        rich_help_panel=IO_PANEL,
    )] = "",
    output_genome_file: Annotated[str, typer.Option(
        "-og", "--output-genome-file", help="Path to the output genome filename, including extension.",
        rich_help_panel=IO_PANEL,
    )] = "",
    output_file: Annotated[str, typer.Option(
        "-o", "--output-file", help="Generic output filename or prefix (applies to annotation and/or genome output).",
        rich_help_panel=IO_PANEL,
    )] = "",

    # 4. Execution & Debugging
    clean_features: Annotated[bool, typer.Option(
        "--clean-features", help="Removes non-standard features for downstream compatibility: lines of feature types that are not genes, transcripts or their subfeatures (e.g. repeat_region, transposable_element, match, protein) are not read. By default they are kept, each written with the gene it belongs to (e.g. a protein row with its mRNA) or on its own.",
        rich_help_panel=IO_PANEL,
    )] = False,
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
    Obtain subsets of an annotation file, random or directed. Random subsets prioritize chromosomal features if available.
    """
    if verbose:
        quiet = False

    annot_in = annotation_file_opt if annotation_file_opt else annotation_file
    genome_in = genome_file_opt if genome_file_opt else genome_file

    if not annot_in:
        raise typer.BadParameter("Missing required annotation file. Provide as positional argument or via -a/--annotation.")

    from .utils import detect_file_type
    if genome_in and detect_file_type(annot_in) == "fasta" and detect_file_type(genome_in) == "annotation":
        annot_in, genome_in = genome_in, annot_in

    annotation_file = annot_in
    genome_file = genome_in if genome_in else ""

    if seed is not None:
        random.seed(seed)

    if no_gene_cap or gene_cap is None or gene_cap <= 0:
        gene_cap = None

    if no_chr_cap or chr_cap is None or chr_cap <= 0:
        chr_cap = None

    if no_min_genes or min_genes is None or min_genes <= 0:
        min_genes = 0

    chosen_chromosomes_set = set(chosen_chromosomes)

    annotation_name = resolve_bio_name(annotation_file, annotation_name, extensions=ANNOT_EXTENSIONS)

    if genome_file != "":
        genome_name = resolve_bio_name(genome_file, genome_name, extensions=FASTA_EXTENSIONS)
    else:
        genome_name = "genome"

    if output_file:
        stem, known_ext = strip_bio_extension(output_file)
        clean_ext = known_ext[:-3] if known_ext.lower().endswith(".gz") else known_ext
        is_annot_ext = known_ext.lower() in ANNOT_EXTENSIONS
        is_fasta_ext = known_ext.lower() in FASTA_EXTENSIONS

        if not output_annot_file:
            if is_annot_ext:
                output_annot_file = f"{stem}{clean_ext}"
            elif not genome_file:
                output_annot_file = f"{stem}.gff3"
            else:
                output_annot_file = f"{stem}_subset.gff3"
        if not output_genome_file and genome_file:
            if is_fasta_ext:
                output_genome_file = f"{stem}{clean_ext}"
            else:
                output_genome_file = f"{stem}_subset.fasta"

    if not output_annot_file:
        output_annot_file = "{annotation-name}_subset.gff3"
    if not output_genome_file:
        output_genome_file = "{genome-name}_subset.fasta"

    os.makedirs(output_dir, exist_ok=True)

    if "{annotation-name}" in output_annot_file:
        output_annot_file = output_annot_file.replace("{annotation-name}", annotation_name)

    if "{genome-name}" in output_genome_file:
        output_genome_file = output_genome_file.replace("{genome-name}", genome_name)

    fasta_exts = (".fa", ".fasta", ".fna", ".fas", ".fa.gz", ".fasta.gz", ".fna.gz")
    annot_exts = (".gff", ".gff3", ".gtf", ".gff.gz", ".gff3.gz", ".gtf.gz")

    annot_looks_like_fasta = annotation_file.lower().endswith(fasta_exts)
    genome_looks_like_annot = genome_file and genome_file.lower().endswith(annot_exts)

    if annot_looks_like_fasta or genome_looks_like_annot:
        typer.secho("\nWARNING: It looks like the input files might be swapped based on their extensions.", fg=typer.colors.YELLOW)
        typer.echo(f"  - Provided annotation file: {annotation_file}")
        if genome_file:
            typer.echo(f"  - Provided genome file:     {genome_file}")
        
        # Prompt the user
        is_correct = typer.confirm(
            "\nAre you sure the first provided file is an annotation (GFF/GTF) file and the latter an assembly (FASTA) file? (If AEGIS just did not recognise the extension names, go ahead.)"
        )
        if not is_correct:
            typer.secho("Aborting. Please run the command again with the correct file order.", fg=typer.colors.RED)
            raise typer.Abort()

    if genome_file:
        g = Genome(
            name=genome_name,
            genome_file_path=genome_file,
            quiet=quiet,
            header_id_tag=header_id_tag if header_id_tag != "" else None,
            header_id_regex=header_id_regex if header_id_regex != "" else None,
            gwh=gwh,
        )
        a = Annotation(annotation_file, annotation_name, genome=g, quiet=quiet, coordinate_polishing="none", collapse_exons=False, collapse_CDSs=False, skip_atypical_features=clean_features)
        common_chromosomes = set(a.chrs).intersection(set(g.scaffolds))
        common_actual_chromosomes = common_chromosomes - g.scaffold_names
        common_actual_chromosomes_minus_mt_chl = common_actual_chromosomes - g.accessory_chromosome_names

        if not common_chromosomes:
            desc_oriseq_ids = set()
            for s in g.scaffolds.values():
                d = getattr(s, "description", "")
                m = re.search(r"(?:^|[\s;,])OriSeqID=([^\s;,]+)", d)
                if m:
                    desc_oriseq_ids.add(m.group(1))
            if set(a.chrs).intersection(desc_oriseq_ids):
                raise ValueError(
                    f"There are no common scaffolds/chromosomes between provided annotation and genome file. "
                    f"However, annotation chromosomes match 'OriSeqID' in FASTA header descriptions (GWH format). "
                    f"Please run with '--gwh' or '--header-id-tag OriSeqID' to re-header the genome."
                )
            raise ValueError(f"There are no common scaffolds/chromosomes between provided annotation and genome file.")
    else:
        a = Annotation(annotation_file, annotation_name, quiet=quiet, coordinate_polishing="none", collapse_exons=False, collapse_CDSs=False, skip_atypical_features=clean_features)
        common_chromosomes = set(a.chrs)

    if not chosen_chromosomes_set:
        if chr_cap is None or chr_cap >= len(common_chromosomes):
            chosen_chromosomes_set = common_chromosomes.copy()
            if chr_cap is not None and chr_cap > len(common_chromosomes):
                if genome_file:
                    warnings.warn(f"Cap value {chr_cap} exceeds the number of available scaffolds/chrosomomes ({len(chosen_chromosomes_set)}) common to both genome and annotation files. The subset, in any case, will be based on common chromosomes/scaffolds.", category=UserWarning)
                else:
                    warnings.warn(f"Cap value {chr_cap} exceeds the number of available scaffolds/chrosomomes ({len(chosen_chromosomes_set)}) in annotation file. The subset, in any case, will be based on common chromosomes/scaffolds.", category=UserWarning)
        elif genome_file:
            if chr_cap <= len(common_actual_chromosomes_minus_mt_chl):
                chosen_chromosomes_set = set(random.sample(list(common_actual_chromosomes_minus_mt_chl), chr_cap))
            elif chr_cap <= len(common_actual_chromosomes):
                chosen_chromosomes_set = set(random.sample(list(common_actual_chromosomes), chr_cap))
            else:
                chosen_chromosomes_set = set(random.sample(list(common_chromosomes), chr_cap))
        else:
            chosen_chromosomes_set = set(random.sample(list(common_chromosomes), chr_cap))

        chosen_chromosomes_set = a.subset(
            chosen_features=chosen_chromosomes_set,
            gene_cap=gene_cap,
            common_chromosomes=common_chromosomes,
            min_genes=min_genes,
            seed=seed,
            quiet=quiet,
        )
    
    else:
        # if chosen_chromosomes is selected min_genes parameter is ignored
        chosen_chromosomes_set = a.subset(
            chosen_features=chosen_chromosomes_set,
            gene_cap=gene_cap,
            common_chromosomes=common_chromosomes,
            min_genes=0,
            seed=seed,
            quiet=quiet,
        )

    a.export.gff(output_dir=output_dir, filename=output_annot_file, UTRs=True, subfolder=False, skip_atypical_fts=clean_features)

    if genome_file:
        g.subset(chosen_features=chosen_chromosomes_set, quiet=quiet)
        g.export(output_dir=output_dir, filename=output_genome_file, keep_description=keep_description, quiet=quiet)

if __name__ == "__main__":
    app()
