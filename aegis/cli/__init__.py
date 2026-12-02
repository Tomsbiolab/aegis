import typer

from .extract import main as extract_main
from .filter import main as filter_main
from .merge import main as merge_main
from .motif_search import main as motifs_main
from .orthology import main as orthology_main
from .overlap import main as overlap_main
from .peaks import main as peaks_main
from .prune import main as prune_main
from .reformat import main as reformat_main
from .rename import main as rename_main
from .split import main as split_main
from .subset import main as subset_main
from .summary import main as summary_main
from .summary_genome import main as summary_genome_main
from .symbols import main as symbols_main
from .tidy import main as tidy_main
from .tidy_genome import main as tidy_genome_main
from . import list as list_cmd
from .utils import AegisGroup, make_aegis_command

app = typer.Typer(
    name="aegis",
    help="Annotation Extraction Genomic Integration Suite.",
    add_completion=False,
    no_args_is_help=True,
    cls=AegisGroup,
)


def _register_command(func, **kwargs):
    panels = getattr(func, "_aegis_advanced_panels", ())
    return app.command(
        cls=make_aegis_command(panels),
        no_args_is_help=True,
        **kwargs,
    )(func)


def _version_callback(value: bool):
    if value:
        from aegis import __version__
        typer.echo(f"aegis {__version__}")
        raise typer.Exit()


@app.callback()
def _main(
    version: bool = typer.Option(
        False, "--version", "-V", help="Show the AEGIS version and exit.",
        callback=_version_callback, is_eager=True,
    ),
):
    """Annotation Extraction Genomic Integration Suite."""

# Single-command modules: register their main function directly as a command
_register_command(extract_main, name="extract", help="Extract sequences from a genome based on an annotation file.")
_register_command(filter_main, name="filter", help="Filter an annotation file based on biotypes, RNA classes, transposable elements, pseudogenes, or features.")
_register_command(merge_main, name="merge", help="Merge two annotation files.")
_register_command(motifs_main, name="motifs", help="Search for DNA motifs in promoter regions.")
_register_command(orthology_main, name="orthology", help="Pairwise orthology analysis between two annotations from different genome assembly.")
_register_command(overlap_main, name="overlap", help="Detect overlaps between annotations associated to the same genome assembly.")
_register_command(peaks_main, name="peaks", help="Link ChIP-seq/DAP-seq peaks (GEM output, narrowPeak or BED) to their closest genes.")
_register_command(prune_main, name="prune", help="Remove chosen gene or transcript models from an annotation.")
_register_command(reformat_main, name="reformat", help="Reformat an annotation file between GFF and GTF formats.")
_register_command(rename_main, name="rename", help="Rename gene/transcript/subfeature IDs in an annotation.")
_register_command(split_main, name="split", short_help="Split an annotation and/or genome assembly based on genomic feature names, haplotypes, or patterns.")
_register_command(subset_main, name="subset", help="Subset an annotation, and optionally its corresponding genome assembly, in various different ways. May your testing be lite.")
_register_command(summary_main, name="summary", help="Output summary statistics for one or more annotations.")
_register_command(summary_genome_main, name="summary-genome", help="Summarise and compare chromosome sizes and assembly statistics for one or more genomes.")
_register_command(symbols_main, name="symbols", help="Add gene symbols to an annotation.")
_register_command(tidy_main, name="tidy", help="Clean and reformat an annotation file, allowing customisable format flavours.")
_register_command(tidy_genome_main, name="tidy-genome", help="Clean and reformat a genome FASTA file.")

# Multi-command module: keep as a sub-group
app.add_typer(list_cmd.app, name="list", help="List genes or transcripts from an annotation file.", cls=AegisGroup)

if __name__ == "__main__":
    app()
