import typer
import os

from typing_extensions import Annotated

from ..annotation import Annotation
from ..genome import Genome
from .utils import (
    IO_PANEL,
    EXEC_PANEL,
    FASTA_HEADER_PANEL,
    COORDS_PANEL,
    GENOME_CLEANING_PANEL,
    ANNOT_EXTENSIONS,
    FASTA_EXTENSIONS,
    detect_file_type,
    strip_bio_extension,
    resolve_bio_name,
    aegis_command,
)

ADVANCED_PANELS = (
    COORDS_PANEL,
    FASTA_HEADER_PANEL,
)

app = typer.Typer(add_completion=False, no_args_is_help=True)
@aegis_command(app, advanced_panels=ADVANCED_PANELS)
def main(
    genome_file: Annotated[str, typer.Argument(
        help="Path to the input genome FASTA file (or provide via -g/--genome)."
    )] = "",
    annotation_file: Annotated[str, typer.Argument(
        help="Optional path to input annotation GFF/GTF file (or provide via -a/--annotation). If provided, it will be processed to match the cleaned genome."
    )] = "",

    # 1. Genome Cleaning & Renaming
    remove_scaffolds: Annotated[bool, typer.Option(
        "--remove-scaffolds", help="Enable the removal of scaffolds and unplaced contigs from the genome.",
        rich_help_panel=GENOME_CLEANING_PANEL,
    )] = False,
    remove_organelles: Annotated[bool, typer.Option(
        "--remove-organelles", help="Remove mitochondrial and chloroplast chromosomes from the genome.",
        rich_help_panel=GENOME_CLEANING_PANEL,
    )] = False,
    remove_chr00: Annotated[bool, typer.Option(
        "--remove-chr00", help="Remove chromosomes named 'chr00' or similar, often representing unplaced/unknown chromosomes.",
        rich_help_panel=GENOME_CLEANING_PANEL,
    )] = False,
    rename_map: Annotated[str, typer.Option(
        "--rename-map", help="Path to a TSV file for renaming chromosomes. Format: 'old_name<tab>new_name' per line, without a header.",
        rich_help_panel=GENOME_CLEANING_PANEL,
    )] = "",

    # 2. Coordinate & Phase Options (when paired annotation is provided)
    recalculate_phases: Annotated[bool, typer.Option(
        "--recalculate-phases", help="Recalculate CDS segment phases based on segment lengths and splicing leftover, preserving 5' initial phase for partial CDSs.",
        rich_help_panel=COORDS_PANEL,
    )] = False,
    reset_phases_zero: Annotated[bool, typer.Option(
        "--reset-phases-zero", help="Reset initial CDS phase to 0 and recalculate all downstream segment phases.",
        rich_help_panel=COORDS_PANEL,
    )] = False,
    coordinate_polishing: Annotated[str, typer.Option(
        "--coordinate-polishing", help="How feature coordinates are polished so that each feature fits within its parent: 'none' (keep original coordinates), 'contain' (exons are extended to cover their CDSs/UTRs, transcripts are set to span their exons and genes are extended to cover all their transcripts; genes extending beyond their transcripts are kept as they are, since the extra region may hold features not modelled as transcripts, e.g. polyA signals or TF binding sites), or 'trim' (as 'contain', but genes are also trimmed to span exactly from their earliest transcript start to their latest transcript end). Inconsistencies in the input annotation are reported as warnings whichever mode is chosen. [default: 'contain']",
        rich_help_panel=COORDS_PANEL,
    )] = "contain",

    # 3. Reference FASTA Options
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

    # 4. Input / Output Options
    genome_file_opt: Annotated[str, typer.Option(
        "-g", "--genome", "--genomes", "--genome-file", help="Path to input genome FASTA file. Overrides positional argument if provided.",
        rich_help_panel=IO_PANEL,
    )] = "",
    annotation_file_opt: Annotated[str, typer.Option(
        "-a", "--annotation", "--annotations", "--annotation-file", help="Path to input annotation GFF/GTF file. Overrides positional argument if provided.",
        rich_help_panel=IO_PANEL,
    )] = "",
    genome_name: Annotated[str, typer.Option(
        "-gn", "--genome-name", "--genome-names", help="Genome assembly version, name or tag.",
        rich_help_panel=IO_PANEL,
    )] = "{genome-file}",
    annotation_name: Annotated[str, typer.Option(
        "-an", "--annotation-name", "--annotation-names", help="Annotation version, name or tag.",
        rich_help_panel=IO_PANEL,
    )] = "{annotation-file}",
    output_dir: Annotated[str, typer.Option(
        "-d", "--output-dir", help="Path to the directory where output files will be saved.",
        rich_help_panel=IO_PANEL,
    )] = "./aegis_output/",
    output_genome_file: Annotated[str, typer.Option(
        "-og", "--output-genome-file", help="Path to the output genome filename, with or without extension. [default: '{genome-name}_tidy.fasta']",
        rich_help_panel=IO_PANEL,
    )] = "",
    output_annot_file: Annotated[str, typer.Option(
        "-oa", "--output-annot-file", help="Path to the output annotation filename, with or without extension. [default: '{annotation-name}_matching_genome_tidy.gff3']",
        rich_help_panel=IO_PANEL,
    )] = "",
    output_file: Annotated[str, typer.Option(
        "-o", "--output-file", help="Generic output filename or prefix (applies to genome and/or paired annotation output).",
        rich_help_panel=IO_PANEL,
    )] = "",

    # 5. Execution & Debugging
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
    Processes and cleans a genome FASTA file and its corresponding annotation (GFF/GTF).

    This tool can perform several cleaning operations:
    - Rename chromosomes based on a provided map file.
    - Remove scaffolds, unplaced contigs, and organellar DNA.
    """
    if verbose:
        quiet = False

    gen_in = genome_file_opt if genome_file_opt else genome_file
    annot_in = annotation_file_opt if annotation_file_opt else annotation_file

    if not gen_in:
        raise typer.BadParameter("Missing required genome file. Provide as positional argument or via -g/--genome.")

    # Swap if accidentally provided in reverse order
    if annot_in and detect_file_type(gen_in) == "annotation" and detect_file_type(annot_in) == "fasta":
        gen_in, annot_in = annot_in, gen_in

    genome_file = gen_in
    annotation_file = annot_in

    genome_name = resolve_bio_name(genome_file, genome_name, extensions=FASTA_EXTENSIONS)

    if annotation_file != "":
        annotation_name = resolve_bio_name(annotation_file, annotation_name, extensions=ANNOT_EXTENSIONS)

    if coordinate_polishing not in ("none", "contain", "trim"):
        raise typer.BadParameter(f"Invalid coordinate_polishing: '{coordinate_polishing}'. Choose from: 'none', 'contain', 'trim'.")
    subfolder = False
        
    g = Genome(
        name=genome_name,
        genome_file_path=genome_file,
        quiet=quiet,
        header_id_tag=header_id_tag if header_id_tag != "" else None,
        header_id_regex=header_id_regex if header_id_regex != "" else None,
        gwh=gwh,
    )

    if annotation_file:
        
        a = Annotation(
            annot_file_path=annotation_file,
            name=annotation_name,
            genome=g,
            quiet=quiet,
            coordinate_polishing=coordinate_polishing,
            recalculate_phases=recalculate_phases,
            reset_phases_zero=reset_phases_zero, skip_atypical_features=clean_features
        )
    
    os.makedirs(output_dir, exist_ok=True)

    if rename_map != "":
        chromosome_rename_map = {}
        with open(rename_map, encoding="utf-8") as f:
            for line_num, raw_line in enumerate(f, start=1):
                line = raw_line.strip()
                if not line or line.startswith("#"):
                    continue
                parts = line.split("\t")
                if len(parts) < 2 or not parts[0].strip() or not parts[1].strip():
                    raise typer.BadParameter(
                        f"Malformed line {line_num} in --rename-map '{rename_map}': expected 'old_name<tab>new_name'."
                    )
                chromosome_rename_map[parts[0].strip()] = parts[1].strip()

        chromosome_equivalences = g.rename_features_from_dic(rename_map=chromosome_rename_map)

    if remove_scaffolds:
        g.remove_scaffolds(remove_00=remove_chr00)
    elif remove_chr00:
        new_scaffolds = {s_id: sc.copy() for s_id, sc in g.scaffolds.items() if not sc.unknown_chromosome}
        g.scaffolds = new_scaffolds
        g.update()

    if remove_organelles:
        g.remove_organelles()


    if output_file:
        stem, known_ext = strip_bio_extension(output_file)
        clean_ext = known_ext[:-3] if known_ext.lower().endswith(".gz") else known_ext
        is_fasta_ext = known_ext.lower() in FASTA_EXTENSIONS
        is_annot_ext = known_ext.lower() in ANNOT_EXTENSIONS

        if not output_genome_file:
            if is_fasta_ext:
                output_genome_file = f"{stem}{clean_ext}"
            elif not annotation_file:
                output_genome_file = f"{stem}.fasta"
            else:
                output_genome_file = f"{stem}_tidy.fasta"
        if not output_annot_file and annotation_file:
            if is_annot_ext:
                output_annot_file = f"{stem}{clean_ext}"
            else:
                output_annot_file = f"{stem}_matching_genome_tidy.gff3"

    if not output_genome_file:
        output_genome_file = "{genome-name}_tidy.fasta"
    if not output_annot_file:
        output_annot_file = "{annotation-name}_matching_genome_tidy.gff3"

    if "{genome-name}" in output_genome_file:
        output_genome_file = output_genome_file.replace("{genome-name}", genome_name)

    if "{annotation-name}" in output_annot_file:
        output_annot_file = output_annot_file.replace("{annotation-name}", annotation_name)

    g.export(output_dir=output_dir, filename=output_genome_file, subfolder=subfolder, keep_description=keep_description, quiet=quiet)

    if annotation_file:
        if rename_map != "":
            a.rename_chromosomes(equivalences=chromosome_equivalences)
        extra_chrs = set(a.chrs.keys()) - set(g.scaffolds.keys())
        if extra_chrs:
            a.remove_chromosomes(extra_chrs, quiet=quiet)
        a.export.gff(output_dir=output_dir, subfolder=subfolder, filename=output_annot_file, UTRs=True, quiet=quiet, skip_atypical_fts=clean_features)


if __name__ == "__main__":
    app()
