import typer
import os
from typing import Optional
from typing_extensions import Annotated

from ..annotation import Annotation, detect_file_format, read_file_with_fallback
from .utils import IO_PANEL, EXEC_PANEL, FORMAT_PANEL, COORDS_PANEL, ANNOT_EXTENSIONS, resolve_bio_name, aegis_command

ADVANCED_PANELS = (
    COORDS_PANEL,
)

app = typer.Typer(add_completion=False, no_args_is_help=True)

@aegis_command(app, advanced_panels=ADVANCED_PANELS)
def main(
    annotation_file: Annotated[str, typer.Argument(
        help="Path to the input annotation GFF/GTF file (or provide via -a/--annotation)."
    )] = "",

    # 1. Format Options
    input_format: Annotated[str, typer.Option(
        "-f", "--input-format", "--format", help="Input format: 'Auto Detect', 'GFF', 'GFF3', or 'GTF'. Automatically detected by default.",
        rich_help_panel=FORMAT_PANEL,
    )] = "Auto Detect",
    to_format: Annotated[Optional[str], typer.Option(
        "-t", "--to", help="Explicit target output format: 'gff3' or 'gtf'. Optional; if omitted, format is automatically inverted based on input (GFF to GTF or GTF to GFF).",
        rich_help_panel=FORMAT_PANEL,
    )] = None,
    strict_gtf_2_2: Annotated[bool, typer.Option(
        "--strict-gtf-2-2", help="GTF 2.2 layout: no gene/transcript lines, and UTRs written as 5UTR/3UTR. CDS lines are written as stored, including the stop codon when the annotation has it, and no start_codon/stop_codon lines are written.",
        rich_help_panel=FORMAT_PANEL,
    )] = False,
    strip_utrs: Annotated[bool, typer.Option(
        "--strip-utrs", "--no-utrs", help="Strip UTRs from exported output (by default, UTRs are retained).",
        rich_help_panel=FORMAT_PANEL,
    )] = False,

    # 2. Coordinate & Phase Options
    coordinate_polishing: Annotated[str, typer.Option(
        "--coordinate-polishing", help="How feature coordinates are polished so that each feature fits within its parent: 'none' (keep original coordinates), 'contain' (exons are extended to cover their CDSs/UTRs, transcripts are set to span their exons and genes are extended to cover all their transcripts; genes extending beyond their transcripts are kept as they are, since the extra region may hold features not modelled as transcripts, e.g. polyA signals or TF binding sites), or 'trim' (as 'contain', but genes are also trimmed to span exactly from their earliest transcript start to their latest transcript end). Inconsistencies in the input annotation are reported as warnings whichever mode is chosen. [default: 'none']",
        rich_help_panel=COORDS_PANEL,
    )] = "none",
    recalculate_phases: Annotated[bool, typer.Option(
        "--recalculate-phases", help="Recalculate CDS segment phases based on segment lengths and splicing leftover, preserving 5' initial phase for partial CDSs.",
        rich_help_panel=COORDS_PANEL,
    )] = False,
    reset_phases_zero: Annotated[bool, typer.Option(
        "--reset-phases-zero", help="Reset initial CDS phase to 0 and recalculate all downstream segment phases.",
        rich_help_panel=COORDS_PANEL,
    )] = False,
    collapse_exons: Annotated[bool, typer.Option(
        "--collapse-exons/--no-collapse-exons", help="Merge overlapping or adjacent exons [default: disabled; preserves original exons].",
        rich_help_panel=COORDS_PANEL,
    )] = False,
    collapse_cds: Annotated[bool, typer.Option(
        "--collapse-cds/--no-collapse-cds", help="Merge overlapping or adjacent CDS segments [default: disabled; preserves original CDS segments].",
        rich_help_panel=COORDS_PANEL,
    )] = False,

    # 3. Input / Output Options
    annotation_file_opt: Annotated[str, typer.Option(
        "-a", "--annotation", "--annotations", "--annotation-file", "--annot", help="Path to input annotation GFF/GTF file. Overrides positional argument if provided.",
        rich_help_panel=IO_PANEL,
    )] = "",
    annotation_name: Annotated[str, typer.Option(
        "-an", "--annotation-name", "--annotation-names", "--annot-name", help="Annotation version, name or tag.",
        rich_help_panel=IO_PANEL,
    )] = "{annotation-file}",
    output_dir: Annotated[str, typer.Option(
        "-d", "--output-dir", help="Path to the output folder.",
        rich_help_panel=IO_PANEL,
    )] = "./aegis_output/",
    output_file: Annotated[str, typer.Option(
        "-o", "--output-file", help="Path to the output annotation filename, with or without extension.",
        rich_help_panel=IO_PANEL,
    )] = "{annotation-name}.{ext}",

    # 4. Execution / Debugging
    remove_names: Annotated[bool, typer.Option(
        "--remove-names", help="Removes name attributes from the output: Name in GFF; gene_name and transcript_name in GTF.",
        rich_help_panel=IO_PANEL,
    )] = False,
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
    Convert between GFF and GTF formats.
    """
    if verbose:
        quiet = False

    annot_in = annotation_file_opt if annotation_file_opt else annotation_file
    if not annot_in:
        raise typer.BadParameter("Missing required annotation file. Provide as positional argument or via -a/--annotation.")
    annotation_file = annot_in

    if coordinate_polishing not in ("none", "contain", "trim"):
        raise typer.BadParameter(f"Invalid coordinate_polishing: '{coordinate_polishing}'. Choose from: 'none', 'contain', 'trim'.")
    export_utrs = not strip_utrs
    collapse_exons_opt = collapse_exons
    collapse_CDSs_opt = collapse_cds

    annotation_name = resolve_bio_name(annotation_file, annotation_name, extensions=ANNOT_EXTENSIONS)

    os.makedirs(output_dir, exist_ok=True)
    subfolder = False

    encoding = read_file_with_fallback(annotation_file)

    annotation = Annotation(
        name=annotation_name,
        annot_file_path=annotation_file,
        quiet=quiet,
        coordinate_polishing=coordinate_polishing,
        recalculate_phases=recalculate_phases,
        reset_phases_zero=reset_phases_zero,
        collapse_exons=collapse_exons_opt,
        collapse_CDSs=collapse_CDSs_opt, skip_atypical_features=clean_features
    )

    norm_in_format = input_format.lower().strip()
    if norm_in_format == "auto detect":
        detected_in_format = detect_file_format(annotation_file, encoding=encoding)
    elif norm_in_format in ("gff", "gff3"):
        detected_in_format = "gff3"
    elif norm_in_format == "gtf":
        detected_in_format = "gtf"
    else:
        raise typer.BadParameter(f"Invalid input format: {input_format}. Choose 'Auto Detect', 'GFF', 'GFF3' or 'GTF'.")

    # Determine target format
    if to_format is not None:
        norm_to = to_format.lower().strip()
        if norm_to in ("gff", "gff3"):
            target_format = "gff3"
        elif norm_to == "gtf":
            target_format = "gtf"
        else:
            raise typer.BadParameter(f"Invalid target format: '{to_format}'. Choose 'gff3' or 'gtf'.")
    else:
        # Invert based on detected input format
        target_format = "gtf" if detected_in_format == "gff3" else "gff3"

    if "{annotation-name}" in output_file:
        output_file = output_file.replace("{annotation-name}", annotation_name)
    if "{ext}" in output_file:
        output_file = output_file.replace("{ext}", target_format)
    elif not output_file.endswith(f".{target_format}") and not output_file.endswith(".gff") and not output_file.endswith(".gtf") and not output_file.endswith(".gff3"):
        output_file += f".{target_format}"

    if target_format == "gtf":
        annotation.export.gtf(output_dir=output_dir, filename=output_file, UTRs=export_utrs, quiet=quiet, subfolder=subfolder, strict_gtf_2_2=strict_gtf_2_2, names=not remove_names)
    elif target_format == "gff3":
        annotation.export.gff(output_dir=output_dir, filename=output_file, UTRs=export_utrs, quiet=quiet, subfolder=subfolder, skip_atypical_fts=clean_features, names=not remove_names)

if __name__ == "__main__":
    app()
