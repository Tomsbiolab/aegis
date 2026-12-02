import typer
import os

from typing import List
from typing_extensions import Annotated

from ..annotation import Annotation
from ..genome import Genome
from .utils import (
    warn_organelle_genetic_codes,
    split_callback,
    detect_file_type,
    resolve_bio_name,
    ANNOT_EXTENSIONS,
    FASTA_EXTENSIONS,
    TaxonomyOption,
    GeneticCodeOption,
    AutoOrganelleDetectionOption,
    MitoCodeOption,
    PlastidCodeOption,
    MitochondriaChromsOption,
    ChloroplastChromsOption,
    IO_PANEL,
    EXEC_PANEL,
    CDS_PANEL,
    COORDS_PANEL,
    GENETIC_CODES_PANEL,
    ORGANELLE_PANEL,
    MODEL_PANEL,
    ATTR_PANEL,
    FEATURE_PANEL,
    FASTA_HEADER_PANEL,
    aegis_command,
)
from ..conf import RNA_CLASSES

ADVANCED_PANELS = (
    ATTR_PANEL,
    FEATURE_PANEL,
    CDS_PANEL,
    COORDS_PANEL,
    GENETIC_CODES_PANEL,
    ORGANELLE_PANEL,
    FASTA_HEADER_PANEL,
)

app = typer.Typer(add_completion=False, no_args_is_help=True)

@aegis_command(app, advanced_panels=ADVANCED_PANELS)
def main(
    annotation_file: Annotated[str, typer.Argument(
        help="Path to the input annotation GFF/GTF file (or provide via -a/--annotation)."
    )] = "",
    genome_file: Annotated[str, typer.Argument(
        help="Optional path to genome FASTA file (or provide via -g/--genome). Required when using --rework-all-cds or --infer-missing-cds."
    )] = "",

    # 1. Structural Model Sanitisation
    compatible: Annotated[bool, typer.Option(
        "--compatible", help="Preset for maximum compatibility with downstream tools. Turns on --clean-features, --standard-features, --standardise-attribute-keys and --remove-genes-with-no-transcripts. It keeps names, symbols, other attributes, every gene with a transcript and the annotated CDS phases (missing ones are filled in, as always), and adds no CDS. To leave one of them out, add its '--no-' form, e.g. '--compatible --no-clean-features' (--no-standard-features, --no-standardise-attribute-keys, --no-remove-genes-with-no-transcripts).",
        rich_help_panel=MODEL_PANEL,
    )] = False,
    # '--no-' forms of the options --compatible turns on, hidden to keep the help readable (listed in --compatible)
    no_clean_features: Annotated[bool, typer.Option("--no-clean-features", hidden=True)] = False,
    no_standard_features: Annotated[bool, typer.Option("--no-standard-features", hidden=True)] = False,
    no_standardise_attribute_keys: Annotated[bool, typer.Option("--no-standardise-attribute-keys", hidden=True)] = False,
    no_remove_genes_with_no_transcripts: Annotated[bool, typer.Option("--no-remove-genes-with-no-transcripts", hidden=True)] = False,
    clean_features: Annotated[bool, typer.Option(
        "--clean-features", help="Removes non-standard features for downstream compatibility: lines of feature types that are not genes, transcripts or their subfeatures (e.g. repeat_region, transposable_element, match, protein) are not read. By default they are kept, each written with the gene it belongs to (e.g. a protein row with its mRNA) or on its own. [on with --compatible]",
        rich_help_panel=MODEL_PANEL,
    )] = False,
    standard_features: Annotated[bool, typer.Option(
        "--standard-features", help="Writes the most widely recognised feature types, for tools that only look for those: genes as 'gene' (pseudogenes and transposable element genes keep that status as Pseudogene=True / Transposable=True), transcripts with a CDS as 'mRNA' and all others as 'transcript' (e.g. lnc_RNA, tRNA, pseudogenic_transcript), and exons as 'exon'. --biotypes still filters by the types in the input. [on with --compatible]",
        rich_help_panel=MODEL_PANEL,
    )] = False,
    unique_cds_entry_ids: Annotated[bool, typer.Option(
        "--unique-cds-entry-ids", help="Ensure each CDS entry line has a unique ID (required for LiftOn/Liftoff compatibility).",
        rich_help_panel=MODEL_PANEL,
    )] = False,
    repeat_exons_utrs: Annotated[bool, typer.Option(
        "--repeat-exons-utrs", help="Creates individual exon/UTR entries with individual parental references for features shared across transcripts.",
        rich_help_panel=MODEL_PANEL,
    )] = False,
    keep_missing_transcript_parent_references: Annotated[bool, typer.Option(
        "--keep-missing-transcript-parent-references", help="Keep parental references to missing transcripts (removed by default).",
        rich_help_panel=MODEL_PANEL,
    )] = False,
    link_by: Annotated[str, typer.Option(
        "--link-by", help="Comma-separated attributes that link transcripts and subfeatures without a Parent attribute to their gene, e.g. 'locus_tag' (Prokka, NCBI) or 'locus_tag,Name' (one record per Name, as in MITOS). Only lines without Parent are linked; features sharing a value with several genes are left as they are. Every linked feature is reported. Use 'none' to turn linking off.",
        rich_help_panel=MODEL_PANEL,
    )] = "locus_tag",
    link_by_file_order: Annotated[bool, typer.Option(
        "--link-by-file-order", help="Last resort for lines that are still without Parent after Parent attributes, shared IDs and --link-by: link each to the transcript (or gene) it follows in the file, if it lies within it on the same seqid and strand. A subfeature overlapping one of the same type already in that transcript ends the chain (file order cannot separate isoforms). Every linked feature is reported. Off by default; AEGIS suggests it when a file looks like it needs it.",
        rich_help_panel=MODEL_PANEL,
    )] = False,
    no_collapse_exons: Annotated[bool, typer.Option(
        "--no-collapse-exons", help="Do not merge overlapping/adjacent exons.",
        rich_help_panel=MODEL_PANEL,
    )] = False,
    no_collapse_cds: Annotated[bool, typer.Option(
        "--no-collapse-cds", help="Do not merge overlapping/adjacent CDS segments.",
        rich_help_panel=MODEL_PANEL,
    )] = False,

    # 2. Attribute & Metadata Formatting
    clean_attributes: Annotated[bool, typer.Option(
        "--clean-attributes", help="Removes non-standard attributes from a GFF.",
        rich_help_panel=ATTR_PANEL,
    )] = False,
    add_gene_id: Annotated[bool, typer.Option(
        "--add-gene-id", help="Adds a parental 'Gene_id' attribute to all features and subfeatures (useful for featureCounts).",
        rich_help_panel=ATTR_PANEL,
    )] = False,
    symbols_as_description: Annotated[bool, typer.Option(
        "--symbols-as-description", help="Also writes each feature's symbol (a Name that is not its ID, else its Symbol) as 'description=', which JBrowse shows under the label; useful when features are labelled by ID. Symbol attributes are then left out.",
        rich_help_panel=ATTR_PANEL,
    )] = False,
    remove_symbols: Annotated[bool, typer.Option(
        "--remove-symbols", help="Removes symbol attributes from GFF output.",
        rich_help_panel=ATTR_PANEL,
    )] = False,
    standardise_attribute_keys: Annotated[bool, typer.Option(
        "--standardise-attribute-keys", help="Write names, aliases and symbols as 'Name=', 'Alias=' and 'symbol=' whatever their spelling in the input (e.g. 'gene_synonym=', 'Symbol='). [on with --compatible]",
        rich_help_panel=ATTR_PANEL,
    )] = False,
    reorder_attributes: Annotated[bool, typer.Option(
        "--reorder-attributes/--keep-attribute-order", help="Write names, aliases and symbols right after ID and Parent, in that order (AEGIS's default), or keep them where they were in the input column 9 (default: reorder).",
        rich_help_panel=ATTR_PANEL,
    )] = True,
    remove_names: Annotated[bool, typer.Option(
        "--remove-names", help="Removes name attributes from GFF output.",
        rich_help_panel=ATTR_PANEL,
    )] = False,
    remove_aliases: Annotated[bool, typer.Option(
        "--remove-aliases", help="Removes alias attributes from GFF output.",
        rich_help_panel=ATTR_PANEL,
    )] = False,
    rename_subfeature_ids: Annotated[bool, typer.Option(
        "--rename-subfeature-ids", help="Rename CDS, exon and UTR IDs after their transcript or gene (<transcript>_CDS001, <gene>_e001, <gene>_u001), a quick clean-up for downstream tools. By default input IDs are kept; CDSs and UTRs that AEGIS derives or changes (e.g. with --rework-all-cds or --infer-missing-cds) are named that way either way.",
        rich_help_panel=ATTR_PANEL,
    )] = False,
    consider_read_utrs: Annotated[bool, typer.Option(
        "--consider-read-utrs", help="Keep the UTRs read from the GFF instead of deriving them from the exons and CDS, unless they overlap the CDS or an intron (those transcripts get derived UTRs and a warning). Read UTRs are dropped for CDSs reworked with --rework-all-cds or --infer-missing-cds.",
        rich_help_panel=ATTR_PANEL,
    )] = False,
    print_empty_attributes: Annotated[bool, typer.Option(
        "--print-empty-attributes", help="Print empty attributes (normally skipped).",
        rich_help_panel=ATTR_PANEL,
    )] = False,
    print_orphaned_features: Annotated[bool, typer.Option(
        "--print-orphaned-features", help="Print orphaned features not assigned to any gene (normally skipped).",
        rich_help_panel=ATTR_PANEL,
    )] = False,

    # 3. Feature & Biotype Filtering
    main_only: Annotated[bool, typer.Option(
        "-m", "--main", help="Whether to include only a main transcript and main CDS per gene.",
        rich_help_panel=FEATURE_PANEL,
    )] = False,
    strip_utrs: Annotated[bool, typer.Option(
        "--strip-utrs", "--no-utrs", help="Strip UTRs from output GFF (by default, UTRs are retained).",
        rich_help_panel=FEATURE_PANEL,
    )] = False,
    just_genes: Annotated[bool, typer.Option(
        "--just-genes", help="Whether to only include gene level features.",
        rich_help_panel=FEATURE_PANEL,
    )] = False,
    biotypes: Annotated[List[str], typer.Option(
        "-b", "-r", "--biotypes", "--rna-classes", help="Filter transcripts by biotype (e.g., 'mRNA,lncRNA'). Provide a comma-separated list. If empty, all biotypes are included.",
        callback=split_callback,
        rich_help_panel=FEATURE_PANEL,
    )] = [],
    remove_genes_with_no_transcripts: Annotated[bool, typer.Option(
        "--remove-genes-with-no-transcripts", help="Removes genes with no transcripts, pseudogenes included. [on with --compatible]",
        rich_help_panel=FEATURE_PANEL,
    )] = False,

    # 4. CDS Inference & Reworking
    infer_missing_cds: Annotated[bool, typer.Option(
        "--infer-missing-cds", help="Detects and creates CDSs where missing, without overriding existing CDS annotations. Requires genome file.",
        rich_help_panel=CDS_PANEL,
    )] = False,
    rework_all_cds: Annotated[bool, typer.Option(
        "--rework-all-cds", help="Recalculates ALL CDSs from the genome sequence, overriding existing ones. More aggressive than --infer-missing-cds. Requires genome file.",
        rich_help_panel=CDS_PANEL,
    )] = False,
    fallback_to_trim: Annotated[bool, typer.Option(
        "--fallback-to-trim", help="When recalculating CDSs, fallback to trimming unaligned ends if no high-ratio ORF is found.",
        rich_help_panel=CDS_PANEL,
    )] = False,
    coding_ratio_threshold: Annotated[float, typer.Option(
        "--coding-ratio-threshold", help="Threshold ratio of coding sequence length to transcript length for rework CDS (default: 0.7).",
        rich_help_panel=CDS_PANEL,
    )] = 0.7,
    allow_internal_stops: Annotated[bool, typer.Option(
        "--allow-internal-stops/--no-allow-internal-stops", help="Allow internal stop codons in progressive rework fallback (default: True).",
        rich_help_panel=CDS_PANEL,
    )] = True,
    allow_partial: Annotated[bool, typer.Option(
        "--allow-partial/--no-allow-partial", help="Allow partial ORFs without stop codon in progressive rework fallback (default: True).",
        rich_help_panel=CDS_PANEL,
    )] = True,
    enforce_start_codon: Annotated[bool, typer.Option(
        "--enforce-start-codon/--no-enforce-start-codon", help="Require start codon (ATG) in initial rework passes (default: True).",
        rich_help_panel=CDS_PANEL,
    )] = True,
    orf_choice_mode: Annotated[str, typer.Option(
        "--orf-choice-mode", help="ORF selection criteria: 'longest' or 'earliest' (default: 'longest').",
        rich_help_panel=CDS_PANEL,
    )] = "longest",
    min_codon_len: Annotated[int, typer.Option(
        "--min-codon-len", help="Minimum codon length required for predicted ORFs (e.g. 30 or 50 to suppress micro-ORFs, default: 2).",
        rich_help_panel=CDS_PANEL,
    )] = 2,
    adjust_internal_shifts: Annotated[str, typer.Option(
        "--adjust-internal-shifts", help="Frameshift / phase handling mode: 'intra_exon' (default), 'all', or 'none'.",
        rich_help_panel=CDS_PANEL,
    )] = "intra_exon",

    # 5. Coordinate & Phase Options
    coordinate_polishing: Annotated[str, typer.Option(
        "--coordinate-polishing", help="How feature coordinates are polished so that each feature fits within its parent: 'none' (keep original coordinates), 'contain' (exons are extended to cover their CDSs/UTRs, transcripts are set to span their exons and genes are extended to cover all their transcripts; genes extending beyond their transcripts are kept as they are, since the extra region may hold features not modelled as transcripts, e.g. polyA signals or TF binding sites), or 'trim' (as 'contain', but genes are also trimmed to span exactly from their earliest transcript start to their latest transcript end). Inconsistencies in the input annotation are reported as warnings whichever mode is chosen. [default: 'contain']",
        rich_help_panel=COORDS_PANEL,
    )] = "contain",
    recalculate_phases: Annotated[bool, typer.Option(
        "--recalculate-phases", help="Recalculate CDS segment phases based on segment lengths and splicing leftover, preserving 5' initial phase for partial CDSs.",
        rich_help_panel=COORDS_PANEL,
    )] = False,
    reset_phases_zero: Annotated[bool, typer.Option(
        "--reset-phases-zero", help="Reset initial CDS phase to 0 and recalculate all downstream segment phases.",
        rich_help_panel=COORDS_PANEL,
    )] = False,

    # 6. Genetic Codes
    taxonomy: TaxonomyOption = "plant",
    genetic_code: GeneticCodeOption = 1,
    auto_organelle_detection: AutoOrganelleDetectionOption = True,
    mito_code: MitoCodeOption = None,
    plastid_code: PlastidCodeOption = None,
    mitochondria_chroms: MitochondriaChromsOption = [],
    chloroplast_chroms: ChloroplastChromsOption = [],

    # 6. Reference FASTA Options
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

    # 7. Input / Output Options
    annotation_file_opt: Annotated[str, typer.Option(
        "-a", "--annotation", "--annotations", "--annotation-file", help="Path to input annotation GFF/GTF file. Overrides positional argument if provided.",
        rich_help_panel=IO_PANEL,
    )] = "",
    genome_file_opt: Annotated[str, typer.Option(
        "-g", "--genome", "--genomes", "--genome-file", help="Path to genome FASTA file. Overrides positional genome argument if provided.",
        rich_help_panel=IO_PANEL,
    )] = "",
    annotation_name: Annotated[str, typer.Option(
        "-an", "--annotation-name", "--annotation-names", help="Annotation version, name or tag.",
        rich_help_panel=IO_PANEL,
    )] = "{annotation-file}",
    genome_name: Annotated[str, typer.Option(
        "-gn", "--genome-name", "--genome-names", help="A name or tag for the genome assembly.",
        rich_help_panel=IO_PANEL,
    )] = "{genome-file}",
    output_dir: Annotated[str, typer.Option(
        "-d", "--output-dir", help="Path to the output folder.",
        rich_help_panel=IO_PANEL,
    )] = "./aegis_output/",
    output_file: Annotated[str, typer.Option(
        "-o", "--output-file", help="Path to the output annotation filename, with or without extension.",
        rich_help_panel=IO_PANEL,
    )] = "{annotation-name}_tidy.gff3",

    # 8. Execution & Debugging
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
    Cleans and reformats a GFF/GTF file to correct common formatting errors and improve compatibility with other bioinformatics tools.
    
    This script parses an annotation file, allows for extensive filtering and reformatting, and exports a standardized GFF3 file.
    """

    if verbose:
        quiet = False

    # --compatible turns these on, except those switched off with their '--no-' form
    preset = {
        "--clean-features": (clean_features, no_clean_features),
        "--standard-features": (standard_features, no_standard_features),
        "--standardise-attribute-keys": (standardise_attribute_keys, no_standardise_attribute_keys),
        "--remove-genes-with-no-transcripts": (remove_genes_with_no_transcripts, no_remove_genes_with_no_transcripts),
    }
    for flag, (on, off) in preset.items():
        if on and off:
            raise typer.BadParameter(f"{flag} and --no-{flag[2:]} were both given.")
    resolved = {flag: on or (compatible and not off) for flag, (on, off) in preset.items()}
    if compatible and not quiet:
        enabled = [flag for flag, (on, _) in preset.items() if resolved[flag] and not on]
        print(f"--compatible enabled: {', '.join(enabled) if enabled else 'nothing (all given explicitly or left out)'}")
    clean_features = resolved["--clean-features"]
    standard_features = resolved["--standard-features"]
    standardise_attribute_keys = resolved["--standardise-attribute-keys"]
    remove_genes_with_no_transcripts = resolved["--remove-genes-with-no-transcripts"]

    annot_in = annotation_file_opt if annotation_file_opt else annotation_file
    genome_in = genome_file_opt if genome_file_opt else genome_file

    if not annot_in:
        raise typer.BadParameter("Missing required annotation file. Provide as positional argument or via -a/--annotation.")

    if annot_in and genome_in and detect_file_type(annot_in) == "fasta" and detect_file_type(genome_in) == "annotation":
        annot_in, genome_in = genome_in, annot_in

    annotation_file = annot_in
    genome_file = genome_in

    include_UTRs = not strip_utrs
    collapse_exons = not(no_collapse_exons)
    collapse_CDSs = not(no_collapse_cds)
    remove_missing_transcript_parent_references = not(keep_missing_transcript_parent_references)

    rename_features = ("CDS", "UTR", "exon") if rename_subfeature_ids else ()

    annotation_name = resolve_bio_name(annotation_file, annotation_name, extensions=ANNOT_EXTENSIONS)

    if coordinate_polishing not in ("none", "contain", "trim"):
        raise typer.BadParameter(f"Invalid coordinate_polishing: '{coordinate_polishing}'. Choose from: 'none', 'contain', 'trim'.")
    subfolder = False

    for biotype in biotypes:
        if biotype not in RNA_CLASSES:
            raise typer.BadParameter(f"Invalid biotype: {biotype}. Choose from: {RNA_CLASSES}")

    if adjust_internal_shifts not in ("intra_exon", "all", "none"):
        raise typer.BadParameter(f"Invalid adjust_internal_shifts: '{adjust_internal_shifts}'. Choose from: 'intra_exon', 'all', 'none'.")

    if orf_choice_mode not in ("longest", "earliest"):
        raise typer.BadParameter(f"Invalid orf_choice_mode: '{orf_choice_mode}'. Choose from: 'longest', 'earliest'.")


    if (rework_all_cds or infer_missing_cds) and not genome_file:
        raise typer.BadParameter("A genome FASTA file must be provided via --genome-file when using --rework-all-cds or --infer-missing-cds.")

    if genome_file:
        genome_name = resolve_bio_name(genome_file, genome_name, extensions=FASTA_EXTENSIONS)
        genome = Genome(
            name=genome_name,
            genome_file_path=genome_file,
            quiet=quiet,
            header_id_tag=header_id_tag if header_id_tag != "" else None,
            header_id_regex=header_id_regex if header_id_regex != "" else None,
            gwh=gwh,
        )
    else:
        genome = None

    os.makedirs(output_dir, exist_ok=True)


    annotation = Annotation(
        name=annotation_name,
        annot_file_path=annotation_file,
        genome=genome,
        rework_all_CDSs=rework_all_cds,
        work_out_missing_CDSs=infer_missing_cds,
        fallback_to_trim=fallback_to_trim,
        quiet=quiet,
        collapse_exons=collapse_exons,
        collapse_CDSs=collapse_CDSs,
        consider_read_utrs=consider_read_utrs,
        rename_features=rename_features,
        remove_genes_with_no_transcripts=remove_genes_with_no_transcripts,
        remove_missing_transcript_parent_references=remove_missing_transcript_parent_references,
        remove_genes_with_no_transcripts_even_if_pseudogene=remove_genes_with_no_transcripts,
        skip_orphaned_features=not(print_orphaned_features),
        skip_atypical_features=clean_features,
        adjust_internal_shifts=adjust_internal_shifts,
        taxonomy=taxonomy,
        table=genetic_code,
        auto_organelle_detection=auto_organelle_detection,
        mito_table=mito_code,
        plastid_table=plastid_code,
        mitochondria_chroms=mitochondria_chroms,
        chloroplast_chroms=chloroplast_chroms,
        coordinate_polishing=coordinate_polishing,
        coding_ratio_threshold=coding_ratio_threshold,
        allow_internal_stops=allow_internal_stops,
        allow_partial=allow_partial,
        enforce_start_codon=enforce_start_codon,
        orf_choice_mode=orf_choice_mode,
        min_codon_len=min_codon_len,
        recalculate_phases=recalculate_phases,
        reset_phases_zero=reset_phases_zero,
        link_by=() if link_by.strip().lower() in ("", "none") else link_by,
        link_by_file_order=link_by_file_order,
    )

    if rework_all_cds or infer_missing_cds:
        warn_organelle_genetic_codes(annotation)

    if "{annotation-name}" in output_file:
        output_file = output_file.replace("{annotation-name}", annotation_name)

    if unique_cds_entry_ids:
        annotation.CDS_to_CDS_segment_ids()
    else:
        annotation.CDS_segment_to_CDS_ids()

    if symbols_as_description:
        remove_symbols = True

    if standardise_attribute_keys:
        annotation.standardise_attribute_keys()

    if reorder_attributes:
        annotation.reorder_attributes()

    if biotypes:
        annotation.filter_by_rna_class(rna_classes=biotypes, remove_genes_accordingly=True, quiet=quiet)
        clean_features = True

    # after the biotype filter, which reads the transcript types as given in the input
    if standard_features:
        annotation.update_features(standardise=True, quiet=quiet)

    annotation.export.gff(output_dir=output_dir, filename=output_file, main_only=main_only, UTRs=include_UTRs, just_genes=just_genes, repeat_exons_utrs=repeat_exons_utrs, skip_atypical_fts=clean_features, quiet=quiet, names=(not remove_names), aliases=(not remove_aliases), symbols=(not remove_symbols), symbols_as_description=symbols_as_description, clean_attributes=clean_attributes, featurecountsID=add_gene_id, print_empty_attributes=print_empty_attributes, subfolder=subfolder)

if __name__ == "__main__":
    app()
