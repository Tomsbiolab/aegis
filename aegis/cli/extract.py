import typer
import os

from typing import List, Optional
from typing_extensions import Annotated

from ..genome import Genome
from ..annotation import Annotation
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
    InitiatorMethionineOption,
    IO_PANEL,
    EXEC_PANEL,
    FASTA_HEADER_PANEL,
    CDS_PANEL,
    GENETIC_CODES_PANEL,
    ORGANELLE_PANEL,
    OUTPUT_HEADER_PANEL,
    EXTRACTION_PANEL,
    aegis_command,
)

FEATURES = ["gene", "transcript", "CDS", "protein", "promoter"]

VALID_IDS = ["gene", "transcript", "CDS", "feature"]

EXTRACTION_MODES = ["all", "main", "unique", "unique_per_gene"]

PROMOTER_TYPES = ["standard", "upstream_ATG", "standard_plus_up_to_ATG"]
from ..conf import RNA_CLASSES

ADVANCED_PANELS = (
    CDS_PANEL,
    GENETIC_CODES_PANEL,
    ORGANELLE_PANEL,
    OUTPUT_HEADER_PANEL,
    FASTA_HEADER_PANEL,
)

app = typer.Typer(add_completion=False, no_args_is_help=True)

@aegis_command(app, advanced_panels=ADVANCED_PANELS)
def main(
    annotation_file: Annotated[str, typer.Argument(
        help="Path to the input annotation GFF/GTF file (or provide via -a/--annotation)."
    )] = "",
    genome_file: Annotated[str, typer.Argument(
        help="Path to the input genome FASTA file (or provide via -g/--genome)."
    )] = "",

    # 1. Feature Extraction Options
    features: Annotated[List[str], typer.Option(
        "-f", "--features", help=f"Feature type(s) to extract, as a comma-separated list. Available options: {', '.join(FEATURES)}.",
        callback=split_callback,
        rich_help_panel=EXTRACTION_PANEL,
    )] = ["gene"],
    mode: Annotated[List[str], typer.Option(
        "-m", "--mode", help=f"""Extraction mode(s), as a comma-separated list. Controls filtering of features.\n\n
        - 'all': Extract all features (e.g., all transcripts for a gene).\n
        - 'unique_per_gene': Keep one copy of each unique transcript/protein/CDS/promoter sequence per gene.\n
        - 'main': Extract only the main variant (e.g., the longest transcript).\n
        - 'unique': Keep only one copy of each unique transcript/protein/CDS/promoter sequence across the entire output.""",
        callback=split_callback,
        rich_help_panel=EXTRACTION_PANEL,
    )] = ["all"],
    rna_classes: Annotated[List[str], typer.Option(
        "-b", "-r", "--biotypes", "--rna-classes", help=f"Filter extracted features by transcript biotype (e.g., 'mRNA,lnc_RNA'). Provide a comma-separated list. If empty, all biotypes are included.",
        callback=split_callback,
        rich_help_panel=EXTRACTION_PANEL,
    )] = [],
    promoter_size: Annotated[int, typer.Option(
        "-ps", "--promoter-size", help=f"Size of the promoter region in base pairs (bp). Used only if 'promoter' is a selected feature.",
        rich_help_panel=EXTRACTION_PANEL,
    )] = 2000,
    promoter_type: Annotated[str, typer.Option(
        "-p", "--promoter-type", help="""\
                Defines the reference point for extracting promoter regions. Used only if 'promoter' is selected.\n\n
                Options:\n
                - 'standard': Upstream of the transcript's start site (TSS).\n
                - 'upstream_ATG': Upstream of the main CDS's start codon (ATG). Falls back to 'standard' if no CDS is present.\n
                - 'standard_plus_up_to_ATG': The 'standard' promoter plus the 5' UTR (sequence between TSS and ATG). Falls back to 'standard' if no CDS.
                """,
        rich_help_panel=EXTRACTION_PANEL,
    )] = "standard",
    raw_cds: Annotated[bool, typer.Option(
        "--raw-cds", help="Export raw spliced genomic CDS sequences instead of in-frame protein-oriented coding sequences.",
        rich_help_panel=EXTRACTION_PANEL,
    )] = False,
    no_collapse_exons: Annotated[bool, typer.Option(
        "--no-collapse-exons", help="Do not merge overlapping/adjacent exons.",
        rich_help_panel=EXTRACTION_PANEL,
    )] = False,
    no_collapse_cds: Annotated[bool, typer.Option(
        "--no-collapse-cds", help="Do not merge overlapping/adjacent CDS segments.",
        rich_help_panel=EXTRACTION_PANEL,
    )] = False,
    strip_stop: Annotated[Optional[bool], typer.Option(
        "--strip-stop/--no-strip-stop", help="Global override: explicitly enable or disable stripping stop codons across both proteins and CDSs.",
        rich_help_panel=EXTRACTION_PANEL,
    )] = None,
    keep_stop: Annotated[bool, typer.Option(
        "--keep-stop", "--keep-protein-stop", help="Keep trailing stop codon (* in proteins) when exporting protein sequences (by default trailing stop codons are stripped).",
        rich_help_panel=EXTRACTION_PANEL,
    )] = False,
    internal_stops: Annotated[str, typer.Option(
        "--internal-stops", help="How to export internal (premature) stop codons in proteins: 'keep' (as *), 'x' (as X, for tools rejecting * inside sequences) or 'skip' (leave out proteins with internal stops). The terminal stop follows --keep-stop (default: 'keep').",
        rich_help_panel=EXTRACTION_PANEL,
    )] = "keep",
    strip_stop_cds: Annotated[bool, typer.Option(
        "--strip-stop-cds", "--strip-cds-stop", help="Strip trailing stop codon (terminal 3-nt stop codon) when exporting CDS sequences (by default CDS sequences retain the stop codon).",
        rich_help_panel=EXTRACTION_PANEL,
    )] = False,

    # 2. CDS Inference & Reworking
    infer_missing_cds: Annotated[bool, typer.Option(
        "--infer-missing-cds", help="Detects and creates CDSs where missing, without overriding existing CDS annotations.",
        rich_help_panel=CDS_PANEL,
    )] = False,
    rework_all_cds: Annotated[bool, typer.Option(
        "--rework-all-cds", help="Recalculates ALL CDSs from the genome sequence, overriding existing ones. More aggressive than --infer-missing-cds.",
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
        "--adjust-internal-shifts", help="Frameshift / phase handling mode for multi-segment CDS translation: 'intra_exon' (default: adjust shifts only across contiguous/overlapping exon segments, preserving continuous splicing across introns), 'all' (adjust across all junctions), or 'none' (translate continuous spliced sequence).",
        rich_help_panel=CDS_PANEL,
    )] = "intra_exon",
    coordinate_polishing: Annotated[str, typer.Option(
        "--coordinate-polishing", help="How feature coordinates are polished so that each feature fits within its parent: 'none' (keep original coordinates), 'contain' (exons are extended to cover their CDSs/UTRs, transcripts are set to span their exons and genes are extended to cover all their transcripts; genes extending beyond their transcripts are kept as they are, since the extra region may hold features not modelled as transcripts, e.g. polyA signals or TF binding sites), or 'trim' (as 'contain', but genes are also trimmed to span exactly from their earliest transcript start to their latest transcript end). Inconsistencies in the input annotation are reported as warnings whichever mode is chosen. [default: 'none']",
        rich_help_panel=CDS_PANEL,
    )] = "none",
    recalculate_phases: Annotated[bool, typer.Option(
        "--recalculate-phases", help="Recalculate CDS segment phases based on segment lengths and splicing leftover, preserving 5' initial phase for partial CDSs.",
        rich_help_panel=CDS_PANEL,
    )] = False,
    reset_phases_zero: Annotated[bool, typer.Option(
        "--reset-phases-zero", help="Reset initial CDS phase to 0 and recalculate all downstream segment phases.",
        rich_help_panel=CDS_PANEL,
    )] = False,

    # 3. Genetic Codes
    taxonomy: TaxonomyOption = "plant",
    genetic_code: GeneticCodeOption = 1,
    auto_organelle_detection: AutoOrganelleDetectionOption = True,
    mito_code: MitoCodeOption = None,
    plastid_code: PlastidCodeOption = None,
    mitochondria_chroms: MitochondriaChromsOption = [],
    chloroplast_chroms: ChloroplastChromsOption = [],
    initiator_methionine: InitiatorMethionineOption = True,

    # 4. Output Sequence Header Options
    feature_id: Annotated[str, typer.Option(
        "--feature-id", help=f"Specifies which feature ID to use in FASTA headers. E.g., use 'gene' to label all outputs (transcripts, proteins) with their parent gene ID. 'feature' uses the most specific ID available. Available: {', '.join(VALID_IDS)}.",
        rich_help_panel=OUTPUT_HEADER_PANEL,
    )] = "feature",
    detailed_headers: Annotated[bool, typer.Option(
        "-dh", "--detailed-headers", "--verbose-headers", help=f"Add extra details in fasta headers; scaffold/chromosome number, genome co-ordinates, and/or protein tags if applicable.",
        rich_help_panel=OUTPUT_HEADER_PANEL,
    )] = False,

    # 5. Reference FASTA Options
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

    # 6. Input / Output Options
    annotation_file_opt: Annotated[str, typer.Option(
        "-a", "--annotation", "--annotations", "--annotation-file", help="Path to input annotation GFF/GTF file. Overrides positional argument if provided.",
        rich_help_panel=IO_PANEL,
    )] = "",
    genome_file_opt: Annotated[str, typer.Option(
        "-g", "--genome", "--genomes", "--genome-file", help="Path to input genome FASTA file. Overrides positional argument if provided.",
        rich_help_panel=IO_PANEL,
    )] = "",
    annotation_name: Annotated[str, typer.Option(
        "-an", "--annotation-name", "--annotation-names", help="A name or tag for the annotation version (e.g., 'Araport11'). [default: a name derived from the annotation filename]",
        rich_help_panel=IO_PANEL,
    )] = "{annotation-file}",
    genome_name: Annotated[str, typer.Option(
        "-gn", "--genome-name", "--genome-names", help="A name or tag for the genome assembly (e.g., 'TAIR10'). [default: a name derived from the genome FASTA filename]",
        rich_help_panel=IO_PANEL,
    )] = "{genome-file}",
    output_dir: Annotated[str, typer.Option(
        "-d", "--output-dir", help="Path to the directory where output FASTA files will be saved.",
        rich_help_panel=IO_PANEL,
    )] = "./aegis_output/features/",
    output_file: Annotated[str, typer.Option(
        "-o", "--output-file", "--output-prefix", help="Optional output filename or prefix.",
        rich_help_panel=IO_PANEL,
    )] = "",

    # 7. Execution & Debugging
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
    Extract sequences from a genome based on an annotation file.

    This command supports multiple output formats and allows selecting
    specific features (e.g. gene, transcript, CDS, protein, promoter).
    
    Use the --mode and --feature-id flags to control sequence filtering
    and ID labeling. Promoter generation supports multiple strategies,
    including upstream of TSS or ATG.
    """
    if verbose:
        quiet = False

    annot_in = annotation_file_opt if annotation_file_opt else annotation_file
    genome_in = genome_file_opt if genome_file_opt else genome_file

    if not annot_in or not genome_in:
        if not annot_in and not genome_in:
            raise typer.BadParameter("Both an annotation GFF/GTF file and a genome FASTA file must be provided.")
        elif not annot_in:
            raise typer.BadParameter("Missing required annotation file. Provide as positional argument or via -a/--annotation.")
        else:
            raise typer.BadParameter("Missing required genome file. Provide as positional argument or via -g/--genome.")

    # Swap if accidentally provided in reverse order
    if detect_file_type(annot_in) == "fasta" and detect_file_type(genome_in) == "annotation":
        annot_in, genome_in = genome_in, annot_in

    annotation_file = annot_in
    genome_file = genome_in

    collapse_exons = not no_collapse_exons
    collapse_CDSs = not no_collapse_cds
    if coordinate_polishing not in ("none", "contain", "trim"):
        raise typer.BadParameter(f"Invalid coordinate_polishing: '{coordinate_polishing}'. Choose from: 'none', 'contain', 'trim'.")

    for f_type in features:
        if f_type not in FEATURES:
            raise typer.BadParameter(f"Invalid feature type: {f_type}. Choose from: {FEATURES}")

    for m_type in mode:
        if m_type not in EXTRACTION_MODES:
            raise typer.BadParameter(f"Invalid mode: {m_type}. Choose from: {EXTRACTION_MODES}")

    if feature_id not in VALID_IDS:
        raise typer.BadParameter(f"Invalid feature ID: {feature_id}. Choose from: {VALID_IDS}")
    
    annotation_name = resolve_bio_name(annotation_file, annotation_name, extensions=ANNOT_EXTENSIONS)
    genome_name = resolve_bio_name(genome_file, genome_name, extensions=FASTA_EXTENSIONS)

    if promoter_type not in PROMOTER_TYPES:
        raise typer.BadParameter(f"Invalid promoter type: '{promoter_type}'. Choose from: {PROMOTER_TYPES}")

    for rna_class in rna_classes:
        if rna_class not in RNA_CLASSES:
            raise typer.BadParameter(f"Invalid rna class: {rna_class}. Choose from: {RNA_CLASSES}")

    if adjust_internal_shifts not in ("intra_exon", "all", "none"):
        raise typer.BadParameter(f"Invalid adjust_internal_shifts: '{adjust_internal_shifts}'. Choose from: 'intra_exon', 'all', 'none'.")

    if orf_choice_mode not in ("longest", "earliest"):
        raise typer.BadParameter(f"Invalid orf_choice_mode: '{orf_choice_mode}'. Choose from: 'longest', 'earliest'.")

    if internal_stops not in ("keep", "x", "skip"):
        raise typer.BadParameter(f"Invalid internal_stops: '{internal_stops}'. Choose from: 'keep', 'x', 'skip'.")


    genome = Genome(
        name=genome_name,
        genome_file_path=genome_file,
        quiet=quiet,
        header_id_tag=header_id_tag if header_id_tag != "" else None,
        header_id_regex=header_id_regex if header_id_regex != "" else None,
        gwh=gwh,
    )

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
        adjust_internal_shifts=adjust_internal_shifts,
        taxonomy=taxonomy,
        table=genetic_code,
        auto_organelle_detection=auto_organelle_detection,
        mito_table=mito_code,
        plastid_table=plastid_code,
        mitochondria_chroms=mitochondria_chroms,
        chloroplast_chroms=chloroplast_chroms,
        initiator_methionine=initiator_methionine,
        coordinate_polishing=coordinate_polishing,
        coding_ratio_threshold=coding_ratio_threshold,
        allow_internal_stops=allow_internal_stops,
        allow_partial=allow_partial,
        enforce_start_codon=enforce_start_codon,
        orf_choice_mode=orf_choice_mode,
        min_codon_len=min_codon_len,
        recalculate_phases=recalculate_phases,
        reset_phases_zero=reset_phases_zero, skip_atypical_features=True
    )

    if rna_classes:
        annotation.filter_by_rna_class(rna_classes=rna_classes, remove_genes_accordingly=True, quiet=quiet)
        transcriptless = {
            g.id for genes in annotation.chrs.values() for g in genes.values() if not g.transcripts
        }
        if transcriptless:
            annotation.remove_genes(transcriptless, override_rescue=True, quiet=quiet)
        annotation.clear_proteins()
        annotation.update(quiet=quiet, update_gene_and_transcript_list=True)

    if "protein" in features or "CDS" in features or rework_all_cds or infer_missing_cds:
        warn_organelle_genetic_codes(annotation)

    has_any_cds = any(bool(t.CDSs) for genes in annotation.chrs.values() for g in genes.values() for t in g.transcripts.values())
    if not has_any_cds and not infer_missing_cds and not rework_all_cds:
        typer.secho(
            "Notice: The input annotation does not contain any annotated CDS features. No protein or CDS sequences were extracted.\n"
            "Tip: Pass '--infer-missing-cds' to automatically detect and predict CDSs across transcripts.",
            fg=typer.colors.YELLOW,
            err=True,
        )

    unique_features = list(dict.fromkeys(features))
    modes = list(dict.fromkeys(mode))
    fasta_exts = (".fasta", ".fa", ".fna", ".faa", ".fas")

    def resolve_export_filename(feat_name: str, mode_name: str) -> Optional[str]:
        if not output_file:
            return None
        has_feature = "{feature}" in output_file
        has_mode = "{mode}" in output_file
        fn = (
            output_file
            .replace("{feature}", feat_name)
            .replace("{mode}", mode_name)
            .replace("{annotation-name}", annotation_name)
            .replace("{genome-name}", genome_name)
        )
        lower_fn = fn.lower()
        ext = ""
        for cand in fasta_exts:
            if lower_fn.endswith(cand):
                ext = fn[-len(cand):]
                fn = fn[:-len(cand)]
                break
        if not ext:
            ext = ".fasta"

        suffixes = []
        if len(unique_features) > 1 and not has_feature:
            suffixes.append(feat_name)
        if len(modes) > 1 and not has_mode:
            suffixes.append(mode_name)
        if suffixes:
            if not has_feature and feat_name not in suffixes:
                suffixes.insert(0, feat_name)
            if not has_mode and mode_name not in suffixes:
                suffixes.append(mode_name)
            fn = f"{fn}_{'_'.join(suffixes)}"
        return f"{fn}{ext}"

    if "gene" in features:

        annotation.export.genes(output_dir=output_dir, verbose=detailed_headers, filename=resolve_export_filename("gene", "all"))

    if "transcript" in features:

        if "gene" in feature_id:
            used_id = "gene"
        else:
            used_id = "transcript"

        for m in modes:
            if m == "unique_per_gene":
                annotation.export.transcripts(only_main=False, verbose=detailed_headers, output_dir=output_dir, used_id=used_id, rna_classes=rna_classes, unique_transcripts_per_gene=True, filename=resolve_export_filename("transcript", "unique_per_gene")) #type: ignore
            elif m == "unique":
                annotation.export.unique_transcripts(output_dir=output_dir, quiet=quiet, rna_classes=rna_classes, filename=resolve_export_filename("transcript", "unique")) #type: ignore
            elif m == "all":
                annotation.export.transcripts(only_main=False, verbose=detailed_headers, output_dir=output_dir, used_id=used_id, rna_classes=rna_classes, filename=resolve_export_filename("transcript", "all")) #type: ignore
            elif m == "main":
                annotation.export.transcripts(only_main=True, output_dir=output_dir, verbose=detailed_headers, used_id=used_id, rna_classes=rna_classes, filename=resolve_export_filename("transcript", "main")) #type: ignore

    if strip_stop is not None:
        protein_strip = strip_stop
        cds_strip = strip_stop
    else:
        protein_strip = not keep_stop
        cds_strip = strip_stop_cds

    if "protein" in features:

        if "gene" in feature_id:
            used_id = "gene"
        elif "transcript" in feature_id:
            used_id = "transcript"
        elif "CDS" in feature_id:
            used_id = "CDS"
        else:
            used_id = "protein"

        for m in modes:
            if m == "unique_per_gene":
                annotation.export.proteins(only_main=False, output_dir=output_dir, verbose=detailed_headers, unique_proteins_per_gene=True, used_id=used_id, strip_stop=protein_strip, internal_stops=internal_stops, filename=resolve_export_filename("protein", "unique_per_gene"))
            elif m == "unique":
                annotation.export.unique_proteins(output_dir=output_dir, quiet=quiet, strip_stop=protein_strip, internal_stops=internal_stops, filename=resolve_export_filename("protein", "unique"))
            elif m == "all":
                annotation.export.proteins(only_main=False, output_dir=output_dir, verbose=detailed_headers, used_id=used_id, only_cds_main=False, strip_stop=protein_strip, internal_stops=internal_stops, filename=resolve_export_filename("protein", "all"))
            elif m == "main":
                annotation.export.proteins(only_main=True, output_dir=output_dir, verbose=detailed_headers, used_id=used_id, strip_stop=protein_strip, internal_stops=internal_stops, filename=resolve_export_filename("protein", "main"))

    if "CDS" in features:

        if "gene" in feature_id:
            used_id = "gene"
        elif "transcript" in feature_id:
            used_id = "transcript"
        else:
            used_id = "CDS"

        protein_oriented = not raw_cds

        for m in modes:
            if m == "unique_per_gene":
                annotation.export.CDSs(only_main=False, output_dir=output_dir, verbose=detailed_headers, used_id=used_id, unique_CDSs_per_gene=True, protein_oriented=protein_oriented, strip_stop=cds_strip, filename=resolve_export_filename("CDS", "unique_per_gene"))
            elif m == "unique":
                annotation.export.unique_CDSs(output_dir=output_dir, quiet=quiet, protein_oriented=protein_oriented, strip_stop=cds_strip, filename=resolve_export_filename("CDS", "unique"))
            elif m == "all":
                annotation.export.CDSs(only_main=False, output_dir=output_dir, verbose=detailed_headers, used_id=used_id, only_cds_main=False, protein_oriented=protein_oriented, strip_stop=cds_strip, filename=resolve_export_filename("CDS", "all"))
            elif m == "main":
                annotation.export.CDSs(only_main=True, output_dir=output_dir, verbose=detailed_headers, used_id=used_id, protein_oriented=protein_oriented, strip_stop=cds_strip, filename=resolve_export_filename("CDS", "main"))

    if "promoter" in features:

        if "gene" in feature_id:
            used_id = "gene"
        elif "transcript" in feature_id:
            used_id = "transcript"
        else:
            used_id = "promoter"

        for m in modes:
            if m == "unique_per_gene":
                annotation.export.promoters(only_main=False, output_dir=output_dir, verbose=detailed_headers, used_id=used_id, unique_promoters_per_gene=True, promoter_type=promoter_type, promoter_size=promoter_size, quiet=quiet, filename=resolve_export_filename("promoter", "unique_per_gene"))
            elif m == "unique":
                annotation.export.unique_promoters(output_dir=output_dir, used_id="transcript" if used_id == "transcript" else "promoter", promoter_type=promoter_type, promoter_size=promoter_size, quiet=quiet, filename=resolve_export_filename("promoter", "unique"))
            elif m == "all":
                annotation.export.promoters(only_main=False, output_dir=output_dir, verbose=detailed_headers, used_id=used_id, promoter_type=promoter_type, promoter_size=promoter_size, quiet=quiet, filename=resolve_export_filename("promoter", "all"))
            elif m == "main":
                annotation.export.promoters(only_main=True, output_dir=output_dir, verbose=detailed_headers, used_id=used_id, promoter_type=promoter_type, promoter_size=promoter_size, quiet=quiet, filename=resolve_export_filename("promoter", "main"))

if __name__ == "__main__":
    app()