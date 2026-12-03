import typer
import gzip
import os
import pandas as pd
import numpy as np
import warnings
import shutil
import sys
import re

from pathlib import Path
from typing import Optional, List
from typing_extensions import Annotated

from concurrent.futures import ThreadPoolExecutor, as_completed

from ..annotation import Annotation
from ..genome import Genome
from ..conf import default_features
from ..equivalence import Simple_annotation, pairwise_orthology, run_command
from ..utils.misc import read_headerless_tsv
from .utils import (
    split_callback,
    strip_bio_extension,
    resolve_unique_names,
    ANNOT_EXTENSIONS,
    FASTA_EXTENSIONS,
    TaxonomyOption,
    GeneticCodeOption,
    AutoOrganelleDetectionOption,
    MitochondriaChromsOption,
    ChloroplastChromsOption,
    MitoCodeOption,
    PlastidCodeOption,
    apply_organelle_chroms,
    warn_organelle_genetic_codes,
    IO_PANEL,
    EXEC_PANEL,
    GENETIC_CODES_PANEL,
    ORGANELLE_PANEL,
    ORTHOLOGY_PANEL,
    BLAST_PANEL,
    FASTA_HEADER_PANEL,
    OUTPUT_FILTER_PANEL,
    aegis_command,
)
from time import time

ADVANCED_PANELS = (
    BLAST_PANEL,
    OUTPUT_FILTER_PANEL,
    GENETIC_CODES_PANEL,
    ORGANELLE_PANEL,
    FASTA_HEADER_PANEL,
)

# Match Liftoff / LiftOn (align_features.py) minimap2 indexing conventions
LIFTOFF_MAX_SINGLE_INDEX_SIZE = 4_000_000_000
LIFTOFF_MM2_OPTIONS = ("-a", "--end-bonus", "5", "--eqx", "-N", "50", "-p", "0.5")
MMI_MAGIC = b"MMI\x02"
_TEMP_PREFIX = ".aegis_tmp_"

app = typer.Typer(add_completion=False, no_args_is_help=True)


def _is_gzip_file(path: Path) -> bool:
    with open(path, "rb") as fh:
        return fh.read(2) == b"\x1f\x8b"


def _cleanup_temp_files(directory: Path) -> None:
    """Remove stale temporary files left behind by aborted or OOM-killed runs."""
    if not directory.is_dir():
        return
    for entry in directory.iterdir():
        if entry.name.startswith(_TEMP_PREFIX):
            try:
                if entry.is_dir() and not entry.is_symlink():
                    shutil.rmtree(entry)
                else:
                    entry.unlink(missing_ok=True)
            except OSError:
                pass


def _ensure_index_not_older_than_fasta(index_path: Path, fasta_path: Path) -> None:
    """Ensure index mtime >= FASTA mtime so pyfaidx will not rebuild it inside parallel workers."""
    fasta_mtime = fasta_path.stat().st_mtime
    if index_path.stat().st_mtime < fasta_mtime:
        os.utime(index_path, (fasta_mtime, fasta_mtime))


def _source_meta_path(dest_path: Path) -> Path:
    return dest_path.with_name(f"{dest_path.name}.source")


def _format_source_meta(resolved_source: Path) -> str:
    st = resolved_source.stat()
    return f"{resolved_source}\n{st.st_size}\n{st.st_mtime_ns}\n"


def _write_text_atomic(path: Path, content: str) -> None:
    tmp_path = path.parent / f"{_TEMP_PREFIX}{os.getpid()}_{path.name}"
    try:
        tmp_path.write_text(content, encoding="utf-8")
        os.replace(tmp_path, path)
    finally:
        tmp_path.unlink(missing_ok=True)


def isolate_genome_fasta(resolved_source: Path, dest_path: Path) -> bool:
    """
    Place an isolated genome FASTA inside temp/genomes/ so Liftoff/LiftOn never
    write .fai/.mmi files into the input genome directory.

    - Uncompressed FASTAs are symlinked (falling back to an atomic copy if the
      filesystem does not support symlinks).
    - Gzipped FASTAs are atomically decompressed once so pyfaidx/Liftoff/LiftOn
      can index them without failing on non-BGZF gzip streams.

    Returns True if dest_path was newly created or replaced (meaning any existing
    .fai/.mmi beside it must be invalidated), or False if a matching dest_path
    was safely reused on resume.
    """
    resolved_source = resolved_source.resolve()
    meta_path = _source_meta_path(dest_path)
    expected_meta = _format_source_meta(resolved_source)

    if _is_gzip_file(resolved_source):
        if (
            dest_path.exists()
            and not dest_path.is_symlink()
            and dest_path.stat().st_size > 0
            and meta_path.is_file()
            and meta_path.read_text(encoding="utf-8") == expected_meta
        ):
            return False

        if dest_path.is_symlink() or dest_path.exists():
            dest_path.unlink(missing_ok=True)
        meta_path.unlink(missing_ok=True)

        tmp_dest = dest_path.parent / f"{_TEMP_PREFIX}{os.getpid()}_{dest_path.name}"
        try:
            with gzip.open(resolved_source, "rb") as src_fh, open(tmp_dest, "wb") as dst_fh:
                shutil.copyfileobj(src_fh, dst_fh)
            os.replace(tmp_dest, dest_path)
            _write_text_atomic(meta_path, expected_meta)
        finally:
            tmp_dest.unlink(missing_ok=True)
        return True

    # Uncompressed FASTA: reuse valid symlink or matching fallback copy on resume
    if dest_path.is_symlink():
        try:
            if dest_path.exists() and dest_path.resolve() == resolved_source:
                return False
        except OSError:
            pass
        dest_path.unlink(missing_ok=True)
    elif dest_path.exists():
        if (
            dest_path.is_file()
            and meta_path.is_file()
            and meta_path.read_text(encoding="utf-8") == expected_meta
            and dest_path.stat().st_size == resolved_source.stat().st_size
        ):
            return False
        dest_path.unlink(missing_ok=True)

    meta_path.unlink(missing_ok=True)

    try:
        dest_path.symlink_to(resolved_source)
        return True
    except OSError:
        # Fallback for filesystems that do not allow symlinks (e.g. FAT32/CIFS/Windows)
        tmp_dest = dest_path.parent / f"{_TEMP_PREFIX}{os.getpid()}_{dest_path.name}"
        try:
            shutil.copy2(resolved_source, tmp_dest)
            os.replace(tmp_dest, dest_path)
            _write_text_atomic(meta_path, expected_meta)
        finally:
            tmp_dest.unlink(missing_ok=True)
        return True


def _validate_fai(fai_path: Path, fasta_path: Path, genome: Genome | None = None) -> bool:
    """Validate that an existing .fai is non-empty, up-to-date, well-formed, and matches genome."""
    try:
        if not fai_path.is_file():
            return False
        fai_stat = fai_path.stat()
        fasta_stat = fasta_path.stat()
        if fai_stat.st_size == 0 or fai_stat.st_mtime < fasta_stat.st_mtime:
            return False

        record_count = 0
        total_bases = 0
        with open(fai_path, "r", encoding="utf-8") as fh:
            for line in fh:
                line = line.rstrip("\r\n")
                if not line:
                    continue
                parts = line.split("\t")
                if len(parts) != 5 or not parts[0]:
                    return False
                length = int(parts[1])
                offset = int(parts[2])
                linebases = int(parts[3])
                linewidth = int(parts[4])
                if length < 0 or offset < 0 or linebases < 0 or linewidth < 0 or linewidth < linebases:
                    return False
                if length > 0 and (linebases == 0 or linewidth == 0):
                    return False
                record_count += 1
                total_bases += length

        if record_count == 0:
            return False
        if genome is not None:
            if record_count != len(genome.scaffolds) or total_bases != genome.size:
                return False
        return True
    except (OSError, ValueError, UnicodeDecodeError):
        return False


def _validate_mmi(mmi_path: Path, fasta_path: Path) -> bool:
    """Validate that an existing .mmi is non-empty, up-to-date, and has the minimap2 index magic."""
    try:
        if not mmi_path.is_file():
            return False
        mmi_stat = mmi_path.stat()
        fasta_stat = fasta_path.stat()
        if mmi_stat.st_size < len(MMI_MAGIC) or mmi_stat.st_mtime < fasta_stat.st_mtime:
            return False
        with open(mmi_path, "rb") as fh:
            return fh.read(len(MMI_MAGIC)) == MMI_MAGIC
    except OSError:
        return False


def _write_fai_pure_python(fasta_path: Path, out_path: Path) -> None:
    """Write a standard 5-column FASTA .fai index without requiring pyfaidx."""
    records: list[tuple[str, int, int, int, int]] = []
    name: str | None = None
    length = 0
    offset = 0
    linebases = 0
    linewidth = 0
    saw_short_line = False

    with open(fasta_path, "rb") as fh:
        while True:
            raw = fh.readline()
            if not raw:
                break
            if raw.startswith(b">"):
                if name is not None:
                    records.append((name, length, offset, linebases, linewidth))
                header = raw[1:].strip()
                if not header:
                    raise ValueError(f"Empty FASTA header in {fasta_path}")
                name = header.split(None, 1)[0].decode("ascii", errors="replace")
                length = 0
                offset = fh.tell()
                linebases = 0
                linewidth = 0
                saw_short_line = False
            else:
                if name is None:
                    continue
                stripped = raw.rstrip(b"\r\n")
                blen = len(stripped)
                wlen = len(raw)
                if blen == 0:
                    if length > 0:
                        saw_short_line = True
                    else:
                        offset = fh.tell()
                    continue
                if saw_short_line:
                    raise ValueError(f"Inconsistent FASTA line lengths in {fasta_path} for sequence '{name}'")
                if linebases == 0:
                    linebases = blen
                    linewidth = wlen
                elif blen != linebases or wlen != linewidth:
                    if blen <= linebases and wlen <= linewidth:
                        saw_short_line = True
                    else:
                        raise ValueError(f"Inconsistent FASTA line lengths in {fasta_path} for sequence '{name}'")
                length += blen

    if name is not None:
        records.append((name, length, offset, linebases, linewidth))
    if not records:
        raise ValueError(f"No FASTA records found in {fasta_path}")

    with open(out_path, "w", encoding="utf-8", newline="\n") as out:
        for rec in records:
            out.write(f"{rec[0]}\t{rec[1]}\t{rec[2]}\t{rec[3]}\t{rec[4]}\n")


def _build_fai_atomic(fasta_path: Path, fai_path: Path) -> None:
    """Build a .fai index atomically using pyfaidx (via temp symlink) with pure-Python fallback."""
    used_pyfaidx = False
    try:
        from pyfaidx import Faidx  # type: ignore
    except ImportError:
        Faidx = None

    if Faidx is not None:
        tmp_link = fasta_path.parent / f"{_TEMP_PREFIX}{os.getpid()}_{fasta_path.name}"
        tmp_fai = Path(f"{tmp_link}.fai")
        try:
            tmp_link.unlink(missing_ok=True)
            tmp_fai.unlink(missing_ok=True)
            tmp_link.symlink_to(fasta_path.resolve())
            faidx = Faidx(str(tmp_link))
            try:
                faidx.close()
            except AttributeError:
                pass
            os.replace(tmp_fai, fai_path)
            used_pyfaidx = True
        except OSError:
            # Filesystem does not support symlinks; fall back to pure-Python atomic writer
            used_pyfaidx = False
        finally:
            tmp_link.unlink(missing_ok=True)
            tmp_fai.unlink(missing_ok=True)

    if not used_pyfaidx:
        tmp_fai = fasta_path.parent / f"{_TEMP_PREFIX}{os.getpid()}_{fai_path.name}"
        try:
            _write_fai_pure_python(fasta_path, tmp_fai)
            os.replace(tmp_fai, fai_path)
        finally:
            tmp_fai.unlink(missing_ok=True)

    _ensure_index_not_older_than_fasta(fai_path, fasta_path)


def _build_mmi_atomic(fasta_path: Path, mmi_path: Path, threads: int, working_dir: Path) -> None:
    """Build a minimap2 .mmi index atomically, matching Liftoff/LiftOn flags."""
    tmp_mmi = fasta_path.parent / f"{_TEMP_PREFIX}{os.getpid()}_{mmi_path.name}"
    try:
        tmp_mmi.unlink(missing_ok=True)
        cmd = [
            "minimap2", "-d", str(tmp_mmi), str(fasta_path),
            *LIFTOFF_MM2_OPTIONS, "-t", str(threads),
        ]
        run_command(working_dir, cmd)
        if not tmp_mmi.is_file() or tmp_mmi.stat().st_size < len(MMI_MAGIC):
            raise RuntimeError(f"minimap2 produced an empty or truncated index for {fasta_path}")
        with open(tmp_mmi, "rb") as fh:
            if fh.read(len(MMI_MAGIC)) != MMI_MAGIC:
                raise RuntimeError(f"minimap2 produced an invalid index header for {fasta_path}")
        os.replace(tmp_mmi, mmi_path)
    finally:
        tmp_mmi.unlink(missing_ok=True)

    _ensure_index_not_older_than_fasta(mmi_path, fasta_path)


def prepare_isolated_genomes(
    genomes: dict[str, Genome],
    tasks: list[tuple],
    results_directory: Path,
    threads: int,
    skip_liftoff: bool,
    skip_lifton: bool,
    quiet: bool = False,
) -> dict[str, Path]:
    """
    Isolate genome FASTAs inside <results_directory>/genomes/ and sequentially
    pre-build .fai and .mmi indexes atomically before launching pairwise workers.

    Returns a mapping from resolved input genome path -> isolated FASTA path.
    """
    if skip_liftoff and skip_lifton:
        return {}

    liftoff_dir = results_directory / "liftoff"
    lifton_dir = results_directory / "lifton"

    all_cross_genomes: set[str] = set()
    needed_fai_genomes: set[str] = set()
    needed_mmi_genomes: set[str] = set()

    for tn1, tn2, _ta1, _ta2, tg1, tg2 in tasks:
        if tg1.file == tg2.file:
            continue
        all_cross_genomes.add(tg1.file)
        all_cross_genomes.add(tg2.file)

        needs_liftoff = (
            not skip_liftoff
            and not (liftoff_dir / f"liftoff__{tn1}__to__{tn2}_overlaps.tsv").exists()
            and not (liftoff_dir / f"{tn1}__to__{tn2}" / f"liftoff__{tn1}__to__{tn2}.gff").exists()
        )
        needs_lifton = (
            not skip_lifton
            and not (lifton_dir / f"lifton__{tn1}__to__{tn2}_overlaps.tsv").exists()
            and not (lifton_dir / f"{tn1}__to__{tn2}" / f"lifton__{tn1}__to__{tn2}.gff3").exists()
        )
        if needs_liftoff or needs_lifton:
            needed_fai_genomes.add(tg1.file)
            needed_fai_genomes.add(tg2.file)
            needed_mmi_genomes.add(tg2.file)

    if not all_cross_genomes:
        return {}

    genomes_dir = results_directory / "genomes"
    genomes_dir.mkdir(parents=True, exist_ok=True)
    _cleanup_temp_files(genomes_dir)

    has_minimap2 = shutil.which("minimap2") is not None
    if needed_mmi_genomes and not has_minimap2 and not quiet:
        warnings.warn(
            "minimap2 was not found on PATH; skipping sequential .mmi pre-indexing.",
            UserWarning,
        )

    isolated_paths: dict[str, Path] = {}
    for genome_file in sorted(all_cross_genomes):
        genome = genomes[genome_file]
        isolated_path = genomes_dir / f"{genome.name}.fasta"
        replaced = isolate_genome_fasta(Path(genome_file), isolated_path)
        isolated_paths[genome_file] = isolated_path

        fai_path = Path(f"{isolated_path}.fai")
        mmi_path = Path(f"{isolated_path}.mmi")

        if replaced:
            fai_path.unlink(missing_ok=True)
            mmi_path.unlink(missing_ok=True)

        if genome_file in needed_fai_genomes:
            if _validate_fai(fai_path, isolated_path, genome=genome):
                if not quiet:
                    print(f"\n\tExisting valid FASTA index (.fai) for {genome.name}. Reusing.")
            else:
                if fai_path.exists():
                    fai_path.unlink(missing_ok=True)
                if not quiet:
                    print(f"\n\tIndexing FASTA (.fai) for {genome.name}...")
                _build_fai_atomic(isolated_path, fai_path)

        if (
            genome_file in needed_mmi_genomes
            and has_minimap2
            and genome.size <= LIFTOFF_MAX_SINGLE_INDEX_SIZE
        ):
            if _validate_mmi(mmi_path, isolated_path):
                if not quiet:
                    print(f"\n\tExisting valid minimap2 index (.mmi) for {genome.name}. Reusing.")
            else:
                if mmi_path.exists():
                    mmi_path.unlink(missing_ok=True)
                if not quiet:
                    print(f"\n\tBuilding minimap2 index (.mmi) for {genome.name} using {threads} thread(s)...")
                _build_mmi_atomic(isolated_path, mmi_path, threads=threads, working_dir=genomes_dir)

    return isolated_paths

def parse_score_column(score_str):
    if pd.isna(score_str) or score_str == "NA":
        return {
            "Liftoff": "NA", "LiftOn": "NA", "AEGIS_Overlap": "NA", 
            "MCscan": "NA", "BLASTp": "NA", "OrthoFinder": "NA"
        }
    
    res = {"Liftoff": [], "LiftOn": [], "AEGIS_Overlap": [], "MCscan": [], "BLASTp": [], "OrthoFinder": []}
    
    pattern = re.compile(r'([a-zA-Z0-9_]+)\s+\[(.*?)\]')
    matches = pattern.findall(str(score_str))
    
    for tool, val in matches:
        entry = f"{tool} [{val}]"
        if "liftoff" in tool:
            res["Liftoff"].append(entry)
        elif "lifton" in tool:
            res["LiftOn"].append(entry)
        elif tool == "aegis_overlap":
            res["AEGIS_Overlap"].append(entry)
        elif "mcscan" in tool:
            res["MCscan"].append(entry)
        elif "blast" in tool or "rbh" in tool or "rbbh" in tool:
            res["BLASTp"].append(entry)
        elif "orthofinder" in tool:
            res["OrthoFinder"].append(entry)

    return {k: (", ".join(v) if v else "NA") for k, v in res.items()}

def get_tiered_cardinality(df, allowed_scores):
    if df.empty:
        return pd.Series(dtype=str)
    
    is_ordered = df['annotation_A'] <= df['annotation_B']
    
    base_df = pd.DataFrame({
        'a1': np.where(is_ordered.to_numpy(), df['annotation_A'].to_numpy(), df['annotation_B'].to_numpy()),
        'a2': np.where(is_ordered.to_numpy(), df['annotation_B'].to_numpy(), df['annotation_A'].to_numpy()),
        'g1': np.where(is_ordered.to_numpy(), df['gene_id_A'].to_numpy(), df['gene_id_B'].to_numpy()),
        'g2': np.where(is_ordered.to_numpy(), df['gene_id_B'].to_numpy(), df['gene_id_A'].to_numpy()),
        'score': df['summary_score']
    })
    
    sub_df = base_df[base_df['score'].isin(allowed_scores)].copy()
    sub_df = sub_df.drop_duplicates(subset=['a1', 'a2', 'g1', 'g2'])
    
    if sub_df.empty:
        return pd.Series(['NA'] * len(df), index=df.index)

    sub_df['d1'] = sub_df.groupby(['a1', 'a2', 'g1'])['g2'].transform('count')
    sub_df['d2'] = sub_df.groupby(['a1', 'a2', 'g2'])['g1'].transform('count')
    # A bipartite connected component has >1 node on side 2 iff some neighbor of g2 has d1 > 1,
    # and >1 node on side 1 iff some neighbor of g1 has d2 > 1.
    sub_df['max_d1'] = sub_df.groupby(['a1', 'a2', 'g2'])['d1'].transform('max')
    sub_df['max_d2'] = sub_df.groupby(['a1', 'a2', 'g1'])['d2'].transform('max')

    deg_A = sub_df['max_d1'].to_numpy()
    deg_B = sub_df['max_d2'].to_numpy()
    
    condlist = [
        (deg_A == 1) & (deg_B == 1),
        (deg_A > 1) & (deg_B == 1),
        (deg_A == 1) & (deg_B > 1),
        (deg_A > 1) & (deg_B > 1)
    ]
    
    sub_df['label_ordered'] = np.select(condlist, ['1:1', '1:N', 'N:1', 'N:N'], default='NA')
    sub_df['label_reversed'] = np.select(condlist, ['1:1', 'N:1', '1:N', 'N:N'], default='NA')
    
    sub_df = sub_df.set_index(['a1', 'a2', 'g1', 'g2'])
    base_df = base_df.join(sub_df[['label_ordered', 'label_reversed']], on=['a1', 'a2', 'g1', 'g2'])
    
    final_labels = np.where(
        is_ordered.to_numpy(),
        base_df['label_ordered'].fillna('NA'),
        base_df['label_reversed'].fillna('NA')
    )
    
    return pd.Series(final_labels, index=df.index)

SCORE_PATTERN = re.compile(r'([a-zA-Z0-9_]+)\s+\[(.*?)\]')

def flip_score_string(score_str):
    if pd.isna(score_str) or score_str == "NA":
        return score_str
    
    def replace_tool(match):
        tool = match.group(1)
        vals = match.group(2)
        
        if tool.startswith("fwd_"):
            tool = tool.replace("fwd_", "rev_", 1)
        elif tool.startswith("rev_"):
            tool = tool.replace("rev_", "fwd_", 1)
            
        if "rbh" in tool or "rbbh" in tool:
            new_vals_list = []
            for metric in vals.split(", "):

                if "=" in metric:
                    k, v = metric.split("=", 1)
                    if "/" in v:
                        parts = v.split("/")
                        if len(parts) == 2:
                            v = f"{parts[1]}/{parts[0]}"
                    new_vals_list.append(f"{k}={v}")
                else:
                    new_vals_list.append(metric)
            vals = ", ".join(new_vals_list)
        
        elif tool.startswith("rec_"):
            if "/" in vals:
                parts = vals.split("/")
                if len(parts) == 2:
                    vals = f"{parts[1]}/{parts[0]}"

        return f"{tool} [{vals}]"
        
    return SCORE_PATTERN.sub(replace_tool, str(score_str))

def flip_masked_rows(df, mask):
    if not mask.any():
        return df
        
    df.loc[mask, ['gene_id_A', 'gene_id_B']] = df.loc[mask, ['gene_id_B', 'gene_id_A']].values
    df.loc[mask, ['annotation_A', 'annotation_B']] = df.loc[mask, ['annotation_B', 'annotation_A']].values
    
    if "species_A" in df.columns and "species_B" in df.columns:
        df.loc[mask, ['species_A', 'species_B']] = df.loc[mask, ['species_B', 'species_A']].values
        
    flip_map = {'1:N': 'N:1', 'N:1': '1:N'}
    for col in ['cardinality', 'cardinality_strict', 'cardinality_moderate', 'cardinality_relaxed']:
        if col in df.columns:
            df.loc[mask, col] = df.loc[mask, col].map(lambda x: flip_map.get(x, x))
            
    if 'score' in df.columns:
        df.loc[mask, 'score'] = df.loc[mask, 'score'].apply(flip_score_string)
        
    return df

def merge_overlap_scores(vals):
    """
    Merges the overlap scores of one tool direction by direction (the two sides of a 'rec_' score
    such as '9 (synteny)/8 (copies) (multiple 2)' are merged separately), keeping for each the
    highest score, the synteny/copies modifiers found and the largest 'multiple' count, written in
    the same format as add_reciprocal_overlap_equivalences.
    """
    directions = {}
    for val in vals:
        for n, part in enumerate(val.split("/")):
            score_match = re.match(r'\s*(\d+)', part)
            if not score_match:
                continue
            direction = directions.setdefault(n, {"score": -1, "synteny": False, "copies": False, "multiple": 0})
            direction["score"] = max(direction["score"], int(score_match.group(1)))
            direction["synteny"] = direction["synteny"] or "synteny" in part
            direction["copies"] = direction["copies"] or "copies" in part
            mult_match = re.search(r'multiple\s+(\d+)', part)
            if mult_match:
                direction["multiple"] = max(direction["multiple"], int(mult_match.group(1)))

    if not directions:
        return vals[0]

    parts = []
    for n in sorted(directions):
        direction = directions[n]
        part = str(direction["score"])
        modifiers = [m for m in ("synteny", "copies") if direction[m]]
        if modifiers:
            part += f" ({' and '.join(modifiers)})"
        if direction["multiple"]:
            part += f" (multiple {direction['multiple']})"
        parts.append(part)
    return "/".join(parts)

def merge_score_strings(series):
    """Combines the score strings of identical edges so no tool evidence is lost,
    and cleanly merges multiple scores from the same tool."""
    tool_to_vals = {}
    for s in series:
        if pd.isna(s) or s == "NA":
            continue
        # Extract every "tool_name [values]" block and group by tool name
        for match in re.finditer(r'([a-zA-Z0-9_]+)\s+\[(.*?)\]', str(s)):
            tool = match.group(1)
            val = match.group(2)
            tool_to_vals.setdefault(tool, []).append(val)
            
    if not tool_to_vals:
        return "NA"
        
    merged_entries = []
    for tool, vals in tool_to_vals.items():
        # Deduplicate exact duplicate values
        unique_vals = list(dict.fromkeys(vals))
        
        if len(unique_vals) == 1:
            merged_entries.append(f"{tool} [{unique_vals[0]}]")
            continue
            
        if "aegis" in tool or "liftoff" in tool or "lifton" in tool:
            merged_entries.append(f"{tool} [{merge_overlap_scores(unique_vals)}]")
            
        elif "rbh" in tool or "rbbh" in tool or "blast" in tool:
            best_val = unique_vals[0]
            best_bitscore = -1.0
            
            for val in unique_vals:
                bitscore_match = re.search(r'norm_bitscore=([0-9.]+)(?:/([0-9.]+))?', val)
                if bitscore_match:
                    val1 = float(bitscore_match.group(1))
                    val2 = float(bitscore_match.group(2)) if bitscore_match.group(2) else val1
                    avg_bitscore = (val1 + val2) / 2.0
                    if avg_bitscore > best_bitscore:
                        best_bitscore = avg_bitscore
                        best_val = val
                        
            merged_entries.append(f"{tool} [{best_val}]")
        else:
            best_val = unique_vals[0]
            best_num = -1.0
            for val in unique_vals:
                try:
                    num = float(val)
                    if num > best_num:
                        best_num = num
                        best_val = val
                except ValueError:
                    pass
            merged_entries.append(f"{tool} [{best_val}]")
            
    return ", ".join(sorted(merged_entries))

def best_summary_score(series):
    """When merging twins, keeps the highest confidence tier found."""
    vals = set(series.dropna().values)
    if "high_confidence" in vals: return "high_confidence"
    if "medium_confidence" in vals: return "medium_confidence"
    if "lower_confidence" in vals: return "lower_confidence"
    return "NA"

@aegis_command(app, advanced_panels=ADVANCED_PANELS)
def main(
    files: Annotated[list[str], typer.Argument(
        help="Path to input annotation GFF/GTF file(s) and corresponding genome FASTA file(s). Both can be provided directly as positional arguments (e.g. 'a1.gff a2.gff g1.fa g2.fa') or via options."
    )] = [],

    # 1. Orthology Tool Options
    skip_liftoff: Annotated[bool, typer.Option(
        "--skip-liftoff", 
        help="Skip Liftoff.",
        rich_help_panel=ORTHOLOGY_PANEL,
    )] = False,
    skip_lifton: Annotated[bool, typer.Option(
        "--skip-lifton", 
        help="Skip LiftOn.",
        rich_help_panel=ORTHOLOGY_PANEL,
    )] = False,
    skip_copies: Annotated[bool, typer.Option(
        "--skip-copies", 
        help="Liftoff and LiftOn are run in copies mode by default, flag to deactivate.",
        rich_help_panel=ORTHOLOGY_PANEL,
    )] = False,
    skip_mcscan: Annotated[bool, typer.Option(
        "--skip-mcscan", 
        help="Skip the JCVI toolkit synteny and collinearity analysis (MCscan). Useful when JCVI is causing compatibility issues.",
        rich_help_panel=ORTHOLOGY_PANEL,
    )] = False,
    skip_synteny: Annotated[bool, typer.Option(
        "--skip-synteny", 
        help="Skip conservation of synteny metrics whenever an annotation is lifted over to another genome.",
        rich_help_panel=ORTHOLOGY_PANEL,
    )] = False,
    skip_orthofinder: Annotated[bool, typer.Option(
        "--skip-orthofinder", 
        help="Skip the OrthoFinder analysis.",
        rich_help_panel=ORTHOLOGY_PANEL,
    )] = False,
    pairwise_orthofinder: Annotated[bool, typer.Option(
        "--pairwise-orthofinder", 
        help="Execute OrthoFinder on independent annotation pairs. Overrides the default multi-annotation bulk analysis. Recommended for highly divergent taxa or targeted 1:1 orthologue mapping.",
        rich_help_panel=ORTHOLOGY_PANEL,
    )] = False,
    lift_feature_types: Annotated[list[str], typer.Option(
        "--lift-feature-types", 
        help="Feature types lifted over by Liftoff/LiftOn, separated by commas. By default all gene types read by AEGIS (gene, pseudogene, transposable_element_gene) are lifted together with mRNA, exon, CDS, pseudogenic_exon and pseudogenic_transcript features.",
        callback=split_callback,
        rich_help_panel=ORTHOLOGY_PANEL,
    )] = ["ALL"],

    # 2. BLASTp Options
    skip_all_blasts: Annotated[bool, typer.Option(
        "--skip-all-blasts", 
        help="Skip all protein BLASTs.",
        rich_help_panel=BLAST_PANEL,
    )] = False,
    skip_rbhs: Annotated[bool, typer.Option(
        "--skip-rbhs", 
        help="Decide whether to skip RBHs which are not RBBHs, these are reported by default in the orthologue summary.",
        rich_help_panel=BLAST_PANEL,
    )] = False,
    include_single_blasts: Annotated[bool, typer.Option(
        "-b", "--include-single-blasts", 
        help="Decide whether to report unidirectional (i.e. just fw or rv) blasts in the orthologue summary.",
        rich_help_panel=BLAST_PANEL,
    )] = False,
    identity: Annotated[float, typer.Option(
        "-i", "--identity", 
        help="Minimum identity threshold for protein BLAST hits.",
        rich_help_panel=BLAST_PANEL,
    )] = 30.0,
    coverage: Annotated[float, typer.Option(
        "-c", "--coverage", 
        help="Minimum coverage threshold for protein BLAST hits.",
        rich_help_panel=BLAST_PANEL,
    )] = 30.0,
    evalue: Annotated[float, typer.Option(
        "-e", "--evalue", 
        help="Maximum e-value threshold for protein BLAST hits.",
        rich_help_panel=BLAST_PANEL,
    )] = 0.00001,

    # 3. Output & Filtering Options
    confidence: Annotated[list[str], typer.Option(
        "--confidence", 
        help="Filter the final output by confidence levels. Options: high, medium, lower. Separate by commas.",
        callback=split_callback,
        rich_help_panel=OUTPUT_FILTER_PANEL,
    )] = ["high", "medium", "lower"],
    include_nas: Annotated[bool, typer.Option(
        "-na", "--include-nas", 
        help="Append all genes that have no equivalences (or were filtered out) at the end of the output.",
        rich_help_panel=OUTPUT_FILTER_PANEL,
    )] = False,
    skip_cardinality: Annotated[bool, typer.Option(
        "-sc", "--skip-cardinality", 
        help="Skip the cardinality analysis (which marks gene pairs as 1:N, N:1, N:N, or 1:1) in the final output table (after the confidence level filter).",
        rich_help_panel=OUTPUT_FILTER_PANEL,
    )] = False,
    tiered_cardinality: Annotated[bool, typer.Option(
        "--tiered-cardinality", 
        help="Report three separate cardinality columns (strict: just looking at high-confidence orthologues, moderate: high- and medium-confidence orthologues, relaxed: high-, medium- and lower-confidence orthologues).",
        rich_help_panel=OUTPUT_FILTER_PANEL,
    )] = False,
    include_duplicates: Annotated[bool, typer.Option(
        "--include-duplicates", 
        help="Report equivalences from both from gene_id_A to gene_id_B as well as from gene_id_B to gene_id_A. These 'duplicate gene pairs' are not included by default.",
        rich_help_panel=OUTPUT_FILTER_PANEL,
    )] = False,
    split_scores: Annotated[bool, typer.Option(
        "--split-scores", 
        help="Split the aggregated 'score' column into individual columns for Liftoff, LiftOn, Overlap, MCscan, BLASTp, and OrthoFinder.",
        rich_help_panel=OUTPUT_FILTER_PANEL,
    )] = False,
    strip_gene_tags: Annotated[bool, typer.Option(
        "--strip-gene-tags", 
        help="Strip gene tags, i.e. remove 'gene-' prefix from gene IDs. e.g., 'gene-LOC100263960' to 'LOC100263960'.",
        rich_help_panel=OUTPUT_FILTER_PANEL,
    )] = False,

    # 4. Genetic Codes
    taxonomy: TaxonomyOption = "plant",
    genetic_code: GeneticCodeOption = 1,
    auto_organelle_detection: AutoOrganelleDetectionOption = True,
    mitochondria_chroms: MitochondriaChromsOption = [],
    chloroplast_chroms: ChloroplastChromsOption = [],
    mito_code: MitoCodeOption = None,
    plastid_code: PlastidCodeOption = None,

    # 5. Reference FASTA Options
    header_id_tag: Annotated[str, typer.Option(
        "--header-id-tag", 
        help="Extract chromosome/scaffold ID from FASTA header description by tag name (e.g., 'OriSeqID').",
        rich_help_panel=FASTA_HEADER_PANEL,
    )] = "",
    header_id_regex: Annotated[str, typer.Option(
        "--header-id-regex", 
        help="Extract chromosome/scaffold ID from FASTA header description using a regex capture group (e.g., 'OriSeqID=(\\S+)').",
        rich_help_panel=FASTA_HEADER_PANEL,
    )] = "",
    gwh: Annotated[bool, typer.Option(
        "--gwh", 
        help="Preset for Genome Warehouse (GWH) FASTA files. Automatically extracts original sequence IDs from 'OriSeqID=...' in headers.",
        rich_help_panel=FASTA_HEADER_PANEL,
    )] = False,

    # 6. Core Input / Output Configuration
    genome_files_opt: Annotated[list[str], typer.Option(
        "-g", "--genome", "--genomes", "--genome-files", "--genome-file",
        help="Genome assemblies corresponding to annotation files (optional if passed as positional arguments). Provide in the same order as annotations.",
        callback=split_callback,
        rich_help_panel=IO_PANEL,
    )] = [],
    annotation_files_opt: Annotated[list[str], typer.Option(
        "-a", "--annotation", "--annotations", "--annotation-files", "--annotation-file",
        help="Annotation files (optional if passed as positional arguments). Provide in the same order as genome files.",
        callback=split_callback,
        rich_help_panel=IO_PANEL,
    )] = [],
    annotation_names: Annotated[list[str], typer.Option(
        "-an", "--annotation-names", "--annotation-name",
        help="Annotation versions, names or tags otherwise they will just be the annotation file basename without the extension. Provide in the same order as annotation files, separated by commas.",
        callback=split_callback,
        rich_help_panel=IO_PANEL,
    )] = ["{annotation-filename(s)}"],
    genome_names: Annotated[list[str], typer.Option(
        "-gn", "--genome-names", "--genome-name",
        help="Genome versions, names or tags otherwise they will just be the genome file basename without the extension. Provide in the same order as genome files, separated by commas.",
        callback=split_callback,
        rich_help_panel=IO_PANEL,
    )] = ["{genome-filename(s)}"],
    group_names: Annotated[list[str], typer.Option(
        "--group-names", 
        help="Optional grouping of input annotations, into species for example. Use NA as a placemarker for annotation files without a group label. e.g. --group-names group1,NA,group1,group2",
        callback=split_callback,
        rich_help_panel=IO_PANEL,
    )] = [],
    reference_annotation: Annotated[Optional[str], typer.Option(
        "-r", "--reference-annotation", 
        help="Select a single annotation, by providing its name/tag or filename, to use as a reference. Only matches to and from this annotation will be reported. Otherwise matches are reported between all annotations.",
        rich_help_panel=IO_PANEL,
    )] = None,
    output_dir: Annotated[str, typer.Option(
        "-d", "--output-dir", 
        help="Path to the output folder.",
        rich_help_panel=IO_PANEL,
    )] = "./aegis_output/orthologues/",
    output_filename: Annotated[str, typer.Option(
        "-o", "--output-file", "--output-filename",
        help="Output filename to be saved to output folder with or without extension (default '.tsv' extension added automatically if omitted).",
        rich_help_panel=IO_PANEL,
    )] = "equivalences{other_tags}.tsv",

    # 7. Execution / Debugging
    threads: Annotated[int, typer.Option(
        "-t", "--threads", 
        help="Number of threads.",
        rich_help_panel=EXEC_PANEL,
    )] = 1,
    parallel_pairs: Annotated[bool, typer.Option(
        "--parallel-pairs", 
        help="Run independent pairwise comparisons concurrently. Strongly recommended for multiple genomes to optimize CPU scaling. The threads parameter will be distributed across the pairwise comparisons.",
        rich_help_panel=EXEC_PANEL,
    )] = False,
    keep_intermediate: Annotated[bool, typer.Option(
        "-k", "--keep-intermediate", 
        help="Keep intermediate files, useful for identifying errors.",
        rich_help_panel=EXEC_PANEL,
    )] = False,
    quiet: Annotated[bool, typer.Option(
        "-q", "--quiet", 
        help="Keeps terminal reporting to a minimum.",
        rich_help_panel=EXEC_PANEL,
    )] = False,
    verbose: Annotated[bool, typer.Option(
        "-v", "--verbose", 
        help="Verbose logging, useful if encountering a problem or error.",
        rich_help_panel=EXEC_PANEL,
    )] = False,
):
    """
    Provides a set of orthologues relationships leveraging external and internal tools such as Litfoff + AEGIS overlaps, LiftOn + AEGIS overlaps, MCscan, orthofinder and BLAST. Wherever relevant, tools are run reciprocally for an extra confidence mark in orthologous relationships.

    Gene correspondence analysis between any number of annotations. For each pair of
    annotations it performs:

    1.  Lift-over: maps the genes of one annotation onto the other genome (Liftoff
        and LiftOn) and scores their overlap with the annotated genes (AEGIS overlap).
        Annotations on the same assembly are overlapped directly instead.
    2.  Reciprocal BLASTp hits: DIAMOND searches in both directions give RBBHs and RBHs.
    3.  Synteny: MCscan (JCVI) finds collinear blocks of genes.

    OrthoFinder is run on all proteomes together (or per pair with --pairwise-orthofinder).
    All evidence for each gene pair is summarised into a confidence tier (high, medium,
    lower), see the README for the criteria.

    External tools must be installed; the AEGIS Docker/Singularity images include them.
    """

    start = time()

    if verbose:
        quiet = False

    annotation_files = list(annotation_files_opt) if annotation_files_opt else []
    genome_files = list(genome_files_opt) if genome_files_opt else []

    if not annotation_files and not genome_files:
        from .utils import detect_file_type
        pos_annots = []
        pos_genomes = []
        for f in files:
            ftype = detect_file_type(f)
            if ftype == "annotation":
                pos_annots.append(f)
            elif ftype == "fasta":
                pos_genomes.append(f)
            else:
                lower = f.lower()
                if any(ext in lower for ext in (".gff", ".gtf")):
                    pos_annots.append(f)
                else:
                    pos_genomes.append(f)
        if pos_annots and pos_genomes:
            annotation_files = pos_annots
            genome_files = pos_genomes
        elif pos_annots and not pos_genomes:
            annotation_files = pos_annots
        else:
            annotation_files = list(files)
    elif not annotation_files and genome_files:
        annotation_files = list(files)
    elif annotation_files and not genome_files:
        genome_files = list(files)

    print(f"Running command: {' '.join(sys.argv)}")

    valid_confidence_levels = {"high", "medium", "lower", "high_confidence", "medium_confidence", "lower_confidence"}
    for conf in confidence:
        if conf.strip().lower() not in valid_confidence_levels:
            raise typer.BadParameter(
                f"Invalid confidence level: '{conf}'. Allowed options are 'high', 'medium', 'lower', 'high_confidence', 'medium_confidence', or 'lower_confidence' (separated by commas)."
            )

    invalid_extensions = []
    if annotation_files and annotation_names == ["{annotation-filename(s)}"]:
        for f in annotation_files:
            if not strip_bio_extension(os.path.basename(f), ANNOT_EXTENSIONS)[1]:
                invalid_extensions.append(f)
    if genome_files and genome_names == ["{genome-filename(s)}"]:
        for f in genome_files:
            if not strip_bio_extension(os.path.basename(f), FASTA_EXTENSIONS)[1]:
                invalid_extensions.append(f)
            
    if invalid_extensions:
        print("\nWarning: Proper file extensions were not found for the following file(s):")
        for f in invalid_extensions:
            print(f"  - {os.path.basename(f)}")
        print("Expected extensions: .gff, .gtf, .gff3, .fasta, .fa (optionally .gz)\n"
              "Some naming or downstream processing functionality may be compromised if extensions are missing.\n")

    synteny = not skip_synteny
    
    if len(annotation_files) < 2:
        raise typer.BadParameter(f"At least 2 annotation-files must be provided.")
    
    if len(annotation_files) > 1 and annotation_files[-1].lower() in ("true", "false"):
        typer.echo(
            "⚠️  Detected extra value 'true' or 'false' at the end of positional arguments.\n"
            "👉 Did you mean to use a flag such as '--include-nas'? Use it like this: '-na' (no 'true' needed).",
            err=True,
        )
        raise typer.Exit(code=1)

    genome_files = [str(Path(g).resolve()) for g in genome_files] # type: ignore
    annotation_files = [str(Path(g).resolve()) for g in annotation_files] # type: ignore

    if len(annotation_files) != len(set(annotation_files)):
        raise typer.BadParameter("Avoid repeated annotation filename(s).")

    if len(genome_files) != len(annotation_files):
        raise typer.BadParameter(f"A single genome file must be provided for each annotation file. Genome files: {genome_files}. Annotation files: {annotation_files}")

    annotation_names = resolve_unique_names(
        annotation_files,
        provided_names=annotation_names,
        extensions=ANNOT_EXTENSIONS,
        kind="annotation",
        strict_count=True,
        quiet=quiet,
    )

    genome_names = resolve_unique_names(
        genome_files,
        provided_names=genome_names,
        extensions=FASTA_EXTENSIONS,
        kind="genome",
        share_by_file=True,
        strict_count=True,
        quiet=quiet,
    )

    for annotation_name in annotation_names:
        if "__to__" in annotation_name:
            raise typer.BadParameter(f"The provided annotation name/tag '{annotation_name}' has an incompatible term: '__to__' as it is used internally for temporary file naming.")

    for genome_name in genome_names:
        if "__to__" in genome_name:
            raise typer.BadParameter(f"The provided genome name/tag '{genome_name}' has an incompatible term: '__to__' as it is used internally for temporary file naming.")

    if skip_mcscan and skip_liftoff and skip_all_blasts and skip_orthofinder and skip_lifton:
        raise typer.BadParameter("No analysis methods selected. Please select at least one analysis method. Run 'aegis orthology --help' for more information.")

    if len(genome_names) != len(set(genome_names)):
        repeated_genomes = {}
        for idx, genome in enumerate(genome_names):
            repeated_genomes.setdefault(genome, []).append(annotation_names[idx])
            
        repeated_msg = []
        for genome, a_names in repeated_genomes.items():
            if len(a_names) > 1:
                repeated_msg.append(f"  - Genome '{genome}' used by annotations: {', '.join(a_names)}")
                
        print("\nWarning: Repeated genome assemblies.\n"
              "\nBear in mind that annotations associated to the same genome will only be compared at the level of 'aegis overlap' and BLAST results. Also, for this reason, OrthoFinder will only be run in pairwise mode, regardless of the flags used.\n"
              "\nRepeated assignments found:\n" + "\n".join(repeated_msg) + "\n")
        
        pairwise_orthofinder = True
    
    if group_names != []:
        if len(annotation_files) != len(group_names):
            raise typer.BadParameter(f"The provided number of groups do not match the number of annotation file(s).")
        
    else:
        group_names = ["NA"] * len(annotation_files) # type: ignore

    if reference_annotation == "None":
        reference_annotation = None

    if reference_annotation:
        # Output tables refer to annotations by name, so a reference given as a file is converted to its name
        reference_path = str(Path(reference_annotation).resolve())
        if reference_annotation not in annotation_names:
            if reference_path not in annotation_files:
                raise typer.BadParameter(f"The provided reference-annotation = {reference_annotation} is not present neither in annotation-files ({annotation_files}) nor annotation-names ({annotation_names}).")
            reference_annotation = annotation_names[annotation_files.index(reference_path)]

    skip_unidirectional_blasts = not (include_single_blasts)

    if skip_rbhs and not skip_unidirectional_blasts:
        raise typer.BadParameter(f"Do not include single blasts if rbhs are to be skipped as these provide higher support for orthology.")

    if parallel_pairs and threads == 1:
        print("\n⚠️  Warning: '--parallel-pairs' is enabled but '--threads' is set to 1.")
        print("   Under this configuration, tasks will still execute sequentially (one at a time)")
        print("   because only 1 worker can run. To run multiple pairwise comparisons concurrently,")
        print("   please set '--threads' (or '-t') to a value greater than 1 (e.g., -t 4).\n")

    genome_name_map = {path: name for path, name in zip(genome_files, genome_names)}    

    genomes:dict[str, Genome] = {
        g: Genome(
            name=genome_name_map[g],
            genome_file_path=g,
            quiet=quiet,
            header_id_tag=header_id_tag if header_id_tag else None,
            header_id_regex=header_id_regex if header_id_regex else None,
            gwh=gwh,
        )
        for g in set(genome_files)
    }

    annotations:list[Annotation] = []

    for n, annotation_file in enumerate(annotation_files):

        annotations.append(Annotation(name=annotation_names[n], genome=genomes[genome_files[n]], annot_file_path=annotation_file, quiet=quiet, define_synteny=False, coordinate_polishing="none", taxonomy=taxonomy, table=genetic_code, mito_table=mito_code, plastid_table=plastid_code, auto_organelle_detection=auto_organelle_detection, skip_atypical_features=True))

        if strip_gene_tags:
            annotations[-1].rename_ids(strip_gene_tag=True, quiet=quiet)

        if synteny:
            annotations[-1].define_synteny(quiet=quiet)

        if annotation_names[n] == reference_annotation or annotation_file == reference_annotation:
            annotations[n].target = True

    apply_organelle_chroms(annotations, mitochondria_chroms, chloroplast_chroms)
    for annotation in annotations:
        warn_organelle_genetic_codes(annotation, show_name=len(annotations) > 1)

    output_dir_path = Path(output_dir).resolve()

    if output_dir_path.exists():
        if any(output_dir_path.iterdir()):
            warnings.warn(f"The folder '{output_dir_path}' already exists and is not empty. Conflict may arise with existing output and/or temp folder files.")

    output_dir_path.mkdir(parents=True, exist_ok=True)

    results_directory = output_dir_path / "temp"
    
    if results_directory.exists() and any(results_directory.iterdir()):
        print("\n" + "!" * 80)
        print("⚠️  NOTICE: Existing intermediate files detected in the temporary directory:")
        print(f"   {results_directory}")
        print("\n   The pipeline is configured to resume analysis by reusing matching files.")
        print("   At the user's discretion: if the previous run was aborted, cancelled,")
        print("   or crashed, some intermediate files may be incomplete or corrupted.")
        print("   This tool does not validate the internal completeness of pre-existing")
        print("   intermediates.")
        print("\n   👉 To guarantee a completely clean run, manually delete the 'temp/' folder")
        print("      before executing.")
        print("!" * 80 + "\n")

    protein_path = results_directory / "proteins"
    protein_path.mkdir(parents=True, exist_ok=True)

    CDS_path = results_directory / "CDSs"
    CDS_path.mkdir(parents=True, exist_ok=True)

    diamond_path = results_directory / "diamond"
    diamond_path.mkdir(parents=True, exist_ok=True)

    gff_path = results_directory / "gffs"
    gff_path.mkdir(parents=True, exist_ok=True)

    if not skip_lifton:
        lifton_path = results_directory / "lifton"
        lifton_path.mkdir(parents=True, exist_ok=True)

    liftoff_path = results_directory / "liftoff"
    liftoff_path.mkdir(parents=True, exist_ok=True)

    if not skip_mcscan:
        mcscan_path = results_directory / "mcscan"
        mcscan_path.mkdir(parents=True, exist_ok=True)

    liftless_overlaps_dir = results_directory / "liftless_overlaps"

    if len(genome_files) != len(set(genome_files)):
        liftless_overlaps_dir.mkdir(parents=True, exist_ok=True)

    if lift_feature_types == ["ALL"]:
        # Every gene type AEGIS reads (e.g. Araport11 transposable_element_gene) plus the transcript level types used previously
        lift_feature_types = sorted(default_features["gene"]) + ["mRNA", "exon", "CDS", "pseudogenic_exon", "pseudogenic_transcript"] # type: ignore
    
    lift_feature_types_file = results_directory / "chosen_liftover_features.txt"
    lift_feature_types_file = str(lift_feature_types_file)

    f_in = open(lift_feature_types_file, "w", encoding="utf-8")

    for ft in lift_feature_types:
        ft = ft.strip()
        f_in.write(f"{ft}\n")
    f_in.close()


    # Create gff, protein, CDS files, mcscan, and diamond databases in a non-redundant manner
    for n, a in enumerate(annotations):

        mcscan_name = a.name.replace(".", "_")

        gff_file1 = gff_path / f"{a.name}.gff3"

        if not gff_file1.exists():
            a.export.gff(output_dir=str(gff_path), filename=f"{a.name}.gff3", subfolder=False, quiet=quiet, clean_attributes=True)
        else:
            print(f"\n\tExisting GFF file for {a.name}. Skipping.")
            
        if not skip_lifton:
            lifton_prep_file = gff_path / f"{a.name}__for__lifton.gff3"
            if not lifton_prep_file.exists():
                a_lifton = a.copy()
                a_lifton.CDS_to_CDS_segment_ids(override=True)
                a_lifton.export.gff(output_dir=str(gff_path), filename=f"{a_lifton.name}__for__lifton.gff3", subfolder=False, quiet=quiet, clean_attributes=True)
                del a_lifton
            else:
                print(f"\n\tExisting lifton prep file for {a.name}. Skipping.")

        protein_fasta = protein_path / f"{a.name}_proteins_g_id_main.fasta"
        if not protein_fasta.exists():
            a.export.proteins(only_main=True, output_dir=str(protein_path), used_id="gene", verbose=False, filename=f"{a.name}_proteins_g_id_main.fasta")
        else:
            print(f"\n\tExisting protein fasta for {a.name}. Skipping.")
        a.clear_proteins()
        
        cds_fasta = CDS_path / f"{mcscan_name}_CDSs_g_id_main.fasta"
        if not cds_fasta.exists():
            a.export.CDSs(only_main=True, output_dir=str(CDS_path), used_id="gene", verbose=False, filename=f"{mcscan_name}_CDSs_g_id_main.fasta")
        else:
            print(f"\n\tExisting CDS fasta for {a.name}. Skipping.")


        if not skip_all_blasts:
            diamond_db_file = diamond_path / f"{a.name}_diamond_db.dmnd"
            if not diamond_db_file.exists():
                makedb_cmd = [
                    "diamond", "makedb", "-p", str(threads), "--in", str(protein_fasta), "--db", str(diamond_path / f"{a.name}_diamond_db")
                ]
                run_command(diamond_path, makedb_cmd)
            else:
                print(f"\n\tExisting DIAMOND database for {a.name}. Skipping.")

        if not skip_mcscan:
            cleaned_cds = mcscan_path / Path(f"{mcscan_name}.cds")
            bed_file = mcscan_path / Path(f"{mcscan_name}.bed")

            if not cleaned_cds.exists():
                jcvi_format_cmd_1 = ["python", "-m", "jcvi.formats.fasta", "format", str(cds_fasta), str(cleaned_cds)]
                run_command(mcscan_path, jcvi_format_cmd_1)
            else:
                print(f"\n\tExisting cleaned CDS for {a.name}. Skipping.")

            if not bed_file.exists():
                # JCVI extracts BED rows with --type=mRNA; standardise coding transcripts to mRNA
                # (e.g. GTF inputs use 'transcript') on a temporary copy so other tools keep original types.
                needs_mcscan_standardise = any(
                    (t.feature != "mRNA") if t.CDSs else (t.feature == "mRNA")
                    for genes in a.chrs.values()
                    for g in genes.values()
                    for t in g.transcripts.values()
                )
                if needs_mcscan_standardise:
                    mcscan_gff = gff_path / f"{mcscan_name}__for__mcscan.gff3"
                    if not mcscan_gff.exists():
                        a_mcscan = a.copy()
                        a_mcscan.update_features(standardise=True, quiet=quiet)
                        a_mcscan.export.gff(output_dir=str(gff_path), filename=mcscan_gff.name, subfolder=False, quiet=quiet, clean_attributes=True)
                        del a_mcscan
                else:
                    mcscan_gff = gff_file1

                gff_to_bed_cmd_1 = [
                    "python", "-m", "jcvi.formats.gff", "bed", "--type=mRNA",
                    "--key=Parent", "--primary_only", str(mcscan_gff), "-o", str(bed_file)
                ]
                run_command(mcscan_path, gff_to_bed_cmd_1)
            else:
                print(f"\n\tExisting BED file for {a.name}. Skipping.")


    simple_annotations = []

    for n, a in enumerate(annotations):
        simple_annotations.append(Simple_annotation(a.name, a, group_names[n]))

    tasks = []

    for n1, a1 in enumerate(annotations):

        for n2, a2 in enumerate(annotations):

            if n1 == n2:
                continue

            if reference_annotation and not a1.target and not a2.target:
                continue

            tasks.append((a1.name, a2.name, a1.file, a2.file, genomes[genome_files[n1]], genomes[genome_files[n2]]))

    del annotations

    isolated_genome_paths = prepare_isolated_genomes(
        genomes=genomes,
        tasks=tasks,
        results_directory=results_directory,
        threads=threads,
        skip_liftoff=skip_liftoff,
        skip_lifton=skip_lifton,
        quiet=quiet,
    )

    if parallel_pairs and len(tasks) > 1:
        from concurrent.futures import ThreadPoolExecutor

        # Dynamically split total threads among concurrent workers
        num_workers = min(threads, len(tasks))
        threads_per_task = max(1, threads // num_workers)

        print(f"\nRunning {len(tasks)} pairwise comparisons in parallel using {num_workers} workers "
            f"({threads_per_task} thread(s) per worker)...")

        with ThreadPoolExecutor(max_workers=num_workers) as executor:
            futures = []
            for tn1, tn2, ta1, ta2, tg1, tg2 in tasks:
                f = executor.submit(
                    pairwise_orthology,
                    annot1_name=tn1,
                    annot2_name=tn2,
                    annot1_file=ta1,
                    annot2_file=ta2,
                    genome1=tg1,
                    genome2=tg2,
                    working_directory=results_directory,
                    num_threads=threads_per_task,
                    copies=not(skip_copies),
                    synteny=synteny,
                    skip_liftoff=skip_liftoff,
                    skip_lifton=skip_lifton,
                    skip_mcscan=skip_mcscan,
                    types=lift_feature_types_file,
                    coverage=coverage,
                    evalue=evalue,
                    skip_blasts=skip_all_blasts,
                    pairwise_orthofinder=pairwise_orthofinder,
                    skip_orthofinder=skip_orthofinder,
                    strip_gene_tags=strip_gene_tags,
                    quiet=True,
                    genome1_fasta=isolated_genome_paths.get(tg1.file),
                    genome2_fasta=isolated_genome_paths.get(tg2.file),
                )
                futures.append(f)

            # Gather results as they finish to immediately catch and raise exceptions
            for f in as_completed(futures):
                try:
                    f.result()
                except Exception as e:
                    print(f"\nFATAL ERROR in parallel execution: {e}")
                    # This forces the whole executor to shut down immediately
                    executor.shutdown(wait=False, cancel_futures=True) 
                    raise e
    else:
        # Standard sequential execution
        print(f"\nRunning pairwise comparisons sequentially ({threads} thread(s) per run)...")
        for tn1, tn2, ta1, ta2, tg1, tg2 in tasks:
            pairwise_orthology(
                annot1_name=tn1,
                annot2_name=tn2,
                annot1_file=ta1,
                annot2_file=ta2,
                genome1=tg1,
                genome2=tg2,
                working_directory=results_directory,
                num_threads=threads,
                copies=not(skip_copies),
                synteny=synteny,
                skip_liftoff=skip_liftoff,
                skip_lifton=skip_lifton,
                skip_mcscan=skip_mcscan,
                types=lift_feature_types_file,
                coverage=coverage,
                evalue=evalue,
                skip_blasts=skip_all_blasts,
                pairwise_orthofinder=pairwise_orthofinder,
                skip_orthofinder=skip_orthofinder,
                strip_gene_tags=strip_gene_tags,
                quiet=quiet,
                genome1_fasta=isolated_genome_paths.get(tg1.file),
                genome2_fasta=isolated_genome_paths.get(tg2.file),
            )


    if not skip_all_blasts:
        # Obtaining RBHs and RBBHs from single blast results
        checked_pairs = []
        for n1, a1 in enumerate(simple_annotations):
            for n2, a2 in enumerate(simple_annotations):
                if n1 == n2:
                    continue
                # Only pairs involving the reference were blasted
                if reference_annotation and not a1.target and not a2.target:
                    continue
                pair = [n1, n2]
                pair.sort()
                if pair in checked_pairs:
                    continue
                checked_pairs.append(pair)

                rbh_out = diamond_path / f"rbh_{a1.name}__to__{a2.name}.txt"
                rbbh_out = diamond_path / f"rbbh_{a1.name}__to__{a2.name}.txt"


                if rbh_out.exists() and rbbh_out.exists():
                    if not quiet:
                        print(f"\n\tExisting RBH/RBBH tables found for {a1.name} and {a2.name}. Skipping generation.")
                    continue

                print(f"\nProcessing RBH and RBBHs for {a1.name} and {a2.name}")

                fwd_in = diamond_path / f"single_{a1.name}__to__{a2.name}.txt"
                rev_in = diamond_path / f"single_{a2.name}__to__{a1.name}.txt"
                fwd_best_in = diamond_path / f"single_best_{a1.name}__to__{a2.name}.txt"
                rev_best_in = diamond_path / f"single_best_{a2.name}__to__{a1.name}.txt"
                
                headers = ["query", "subject", "identity", "coverage", "qlength", "slength", "alength", "bitscore", "E-value"]
                fwd_results = read_headerless_tsv(fwd_in, headers)
                rev_results = read_headerless_tsv(rev_in, headers)

                fwd_results = fwd_results[(fwd_results["identity"] >= identity)]
                rev_results = rev_results[(rev_results["identity"] >= identity)]

                # Create a new column in both dataframes: normalised bitscore
                fwd_results['norm_bitscore'] = fwd_results.bitscore/fwd_results.qlength
                rev_results['norm_bitscore'] = rev_results.bitscore/rev_results.qlength

                # Create query and subject coverage columns in both dataframes
                fwd_results['qcov'] = fwd_results.alength/fwd_results.qlength
                rev_results['qcov'] = rev_results.alength/rev_results.qlength
                fwd_results['scov'] = fwd_results.alength/fwd_results.slength
                rev_results['scov'] = rev_results.alength/rev_results.slength

                # Clip maximum coverage values at 1.0
                fwd_results['qcov'] = fwd_results['qcov'].clip(upper=1)
                rev_results['qcov'] = rev_results['qcov'].clip(upper=1)
                fwd_results['scov'] = fwd_results['scov'].clip(upper=1)
                rev_results['scov'] = rev_results['scov'].clip(upper=1)

                # Merge forward and reverse results
                rbh = pd.merge(fwd_results, rev_results, left_on=['subject', 'query'], right_on=['query', 'subject'], how='inner')

                rbh.to_csv(rbh_out, sep = '\t')

                del rbh

                fwd_results = read_headerless_tsv(fwd_best_in, headers)
                rev_results = read_headerless_tsv(rev_best_in, headers)

                # Create a new column in both dataframes: normalised bitscore
                fwd_results['norm_bitscore'] = fwd_results.bitscore/fwd_results.qlength
                rev_results['norm_bitscore'] = rev_results.bitscore/rev_results.qlength

                # Create query and subject coverage columns in both dataframes
                fwd_results['qcov'] = fwd_results.alength/fwd_results.qlength
                rev_results['qcov'] = rev_results.alength/rev_results.qlength
                fwd_results['scov'] = fwd_results.alength/fwd_results.slength
                rev_results['scov'] = rev_results.alength/rev_results.slength

                # Clip maximum coverage values at 1.0
                fwd_results['qcov'] = fwd_results['qcov'].clip(upper=1)
                rev_results['qcov'] = rev_results['qcov'].clip(upper=1)
                fwd_results['scov'] = fwd_results['scov'].clip(upper=1)
                rev_results['scov'] = rev_results['scov'].clip(upper=1)

                # Merge forward and reverse results
                rbbh = pd.merge(fwd_results, rev_results, left_on=['subject', 'query'], right_on=['query', 'subject'], how='inner')

                rbbh.to_csv(rbbh_out, sep = '\t')

                duplicates = rbbh[rbbh.duplicated(subset=['query_x', 'subject_x'], keep=False)]
                if not duplicates.empty:
                    print(f"\nWarning: Duplicate rows found based on ['query_x', 'subject_x']: for {a1.name} and {a2.name} RBBHs")
                    print(duplicates)

                del rbbh

    if not skip_orthofinder and not pairwise_orthofinder:
        orthofinder_results_parent = protein_path / "orthofinder"
        existing_results = list(orthofinder_results_parent.glob("Results*")) if orthofinder_results_parent.exists() else []

        if existing_results:
            print(f"\n\tExisting global OrthoFinder results folder found in '{orthofinder_results_parent}'. Skipping OrthoFinder execution.")
        else:
            print(f"\nRunning OrthoFinder (this can take a very long time) between all annotations {annotation_names}")
            orthofinder_cmd = [
                "orthofinder",
                "-f", str(protein_path),
                "-t", str(threads),
                "-a", str(threads),
                "-o", f"{str(protein_path)}/orthofinder/"
            ]
            run_command(results_directory, orthofinder_cmd)

    output_dir_str = str(output_dir)
    if not output_dir_str.endswith("/"):
        output_dir_str += "/"

    extra_tag = ""

    for n1, a1 in enumerate(simple_annotations):

        for n2, a2 in enumerate(simple_annotations):

            if n1 == n2:
                continue
            
            if reference_annotation:
                if not a1.target and not a2.target:
                    continue

            if genome_files[n1] == genome_files[n2]:
                a1.add_same_assembly_target(a2)
                a1.add_liftless_overlap_equivalences(str(liftless_overlaps_dir), a1.name, a2.name, group_names[n2], quiet=quiet)
            else:
                if not skip_mcscan:
                    a1_mcscan_name = a1.name.replace(".", "_")
                    a2_mcscan_name = a2.name.replace(".", "_")

                    a1.add_mcscan_equivalences(f"{mcscan_path}/{a1_mcscan_name}.{a2_mcscan_name}.anchors", "0", a2.name, group_names[n2])
                    a1.add_mcscan_equivalences(f"{mcscan_path}/{a1_mcscan_name}.{a2_mcscan_name}.last.filtered", "0", a2.name, group_names[n2])

                if not skip_orthofinder:
                    if pairwise_orthofinder:
                        orthofile_pattern = f"orthofinder_{a1.name}__to__{a2.name}/orthofinder/Results*/Orthologues/Orthologues_{a1.name}_proteins_g_id_main/{a1.name}_proteins_g_id_main__v__{a2.name}_proteins_g_id_main.tsv"
                    else:
                        orthofile_pattern = f"orthofinder/Results*/Orthologues/Orthologues_{a1.name}_proteins_g_id_main/{a1.name}_proteins_g_id_main__v__{a2.name}_proteins_g_id_main.tsv"
                    matching_files = list(protein_path.glob(orthofile_pattern))

                    if not matching_files:
                        warnings.warn(f"No orthofinder file for {a1.name} vs {a2.name} found! Orthofinder results not added.", category=UserWarning)
                    elif len(matching_files) > 1:
                        warnings.warn(f"More than one orthofinder file for {a1.name} vs {a2.name} found! Orthofinder results not added.", category=UserWarning)
                    else:
                        ortho_file_path = matching_files[0]
                        a1.add_orthofinder_equivalences(str(ortho_file_path), a2.name, group_names[n2])

                if not skip_liftoff:
                    a1.add_reciprocal_overlap_equivalences(liftoff_path, a1.name, a2.name, group_names[n2], quiet=quiet, synteny_present=synteny)
                if not skip_lifton:
                    a1.add_reciprocal_overlap_equivalences(lifton_path, a1.name, a2.name, group_names[n2], liftoff=False, quiet=quiet, synteny_present=synteny)

            if not skip_all_blasts:
                a1.add_blast_equivalences(str(diamond_path), a1.name, a2.name, group_names[n2], skip_rbhs=skip_rbhs, skip_unidirectional_blasts=skip_unidirectional_blasts, quiet=quiet)

        output_file = f"{output_dir_str}{a1.name}_equivalences{extra_tag}.tsv"
        output_file_filtered_just_rbbhs_and_rbhs = f"{output_dir_str}{a1.name}_equivalences_just_rbbhs_and_rbhs{extra_tag}.tsv"
        output_file_filtered_just_rbbhs = f"{output_dir_str}{a1.name}_equivalences_just_rbbhs{extra_tag}.tsv"

        if skip_rbhs and skip_unidirectional_blasts and not skip_all_blasts:
            df = a1.export_summary_equivalences(output_file_filtered_just_rbbhs, filtered=True, simple_rbh_blasts=False, unidirectional_blasts=False, coverage_threshold=coverage, verbose=False, quiet=quiet, return_df=True, export_csv=False)

        elif skip_unidirectional_blasts and not skip_all_blasts:
            df = a1.export_summary_equivalences(output_file_filtered_just_rbbhs_and_rbhs, filtered=True, unidirectional_blasts=False, coverage_threshold=coverage, identity_threshold=identity, verbose=False, quiet=quiet, return_df=True, export_csv=False)

        else:
            df = a1.export_summary_equivalences(output_file, filtered=True, coverage_threshold=coverage, identity_threshold=identity, verbose=False, quiet=quiet, return_df=True, export_csv=False)

        if n1 == 0:
            final_df = df.copy()
        else:
            final_df = pd.concat([final_df, df], ignore_index=True)

    post_processing_start = time()

    if not final_df.empty:
        mask_standardize = (final_df['annotation_A'] > final_df['annotation_B']) & (final_df['annotation_B'] != "NA")
        final_df = flip_masked_rows(final_df, mask_standardize)

        groupby_cols = ['annotation_A', 'annotation_B', 'gene_id_A', 'gene_id_B']
        agg_dict = {col: 'first' for col in final_df.columns if col not in groupby_cols}
        
        if 'score' in agg_dict:
            agg_dict['score'] = merge_score_strings #type: ignore
        if 'summary_score' in agg_dict:
            agg_dict['summary_score'] = best_summary_score #type: ignore
        
        final_df = final_df.groupby(groupby_cols, as_index=False, dropna=False).agg(agg_dict)

        if include_duplicates:
            df_cloned = final_df.copy()
            mask_all = pd.Series([True] * len(df_cloned), index=df_cloned.index)
            df_cloned = flip_masked_rows(df_cloned, mask_all)
            
            final_df = pd.concat([final_df, df_cloned], ignore_index=True)
        else:
            if reference_annotation:
                mask_ref = (final_df['annotation_B'] == reference_annotation) & (final_df['annotation_A'] != "NA")
                final_df = flip_masked_rows(final_df, mask_ref)

    clean_confidences = [c.strip().lower().replace('_confidence', '') for c in confidence]
    conf_set = set(clean_confidences)
    conf_order = {"high": 1, "medium": 2, "lower": 3}
    sorted_confs = sorted(list(conf_set), key=lambda x: conf_order.get(x, 4))

    standard_sets = [
        {"high"},
        {"high", "medium"},
        {"high", "medium", "lower"}
    ]

    valid_confidences = [f"{c}_confidence" for c in sorted_confs]

    if not skip_cardinality:
        if tiered_cardinality:
            if conf_set not in standard_sets:
                final_df['cardinality'] = get_tiered_cardinality(final_df, valid_confidences)

            final_df['cardinality_strict'] = get_tiered_cardinality(final_df, ['high_confidence'])
            final_df['cardinality_moderate'] = get_tiered_cardinality(final_df, ['high_confidence', 'medium_confidence'])
            final_df['cardinality_relaxed'] = get_tiered_cardinality(final_df, ['high_confidence', 'medium_confidence', 'lower_confidence'])
            
        else:
            final_df['cardinality'] = get_tiered_cardinality(final_df, valid_confidences)
        
    if conf_set != {"high", "medium", "lower"}:
        final_df = final_df[final_df["summary_score"].isin(valid_confidences)].copy()
        extra_tag += f"_confidence{'_'.join(sorted_confs)}"

    if include_nas:
        extra_tag += "_with_NAs"
        matched_set = set()
        if not final_df.empty:
            matched_set.update(zip(final_df['annotation_A'], final_df['gene_id_A']))
            matched_set.update(zip(final_df['annotation_B'], final_df['gene_id_B']))
        
        na_rows = []

        for a in simple_annotations:
            for gene in a.genes.keys():
                if (a.name, gene) not in matched_set:
                    row_dict = {
                        "gene_id_A": gene,
                        "gene_id_B": "NA",
                        "score": "NA",
                        "summary_score": "NA",
                        "annotation_A": a.name,
                        "annotation_B": "NA",
                        "species_A": a.species,
                        "species_B": "NA"
                    }
                    if "cardinality" in final_df.columns:
                        row_dict["cardinality"] = "NA"
                    if "cardinality_strict" in final_df.columns:
                        row_dict["cardinality_strict"] = "NA"
                        row_dict["cardinality_moderate"] = "NA"
                        row_dict["cardinality_relaxed"] = "NA"
                    if "reliability" in final_df.columns:
                        row_dict["reliability"] = "NA"
                    na_rows.append(row_dict)
        
        if na_rows:
            na_df = pd.DataFrame(na_rows)
            final_df = pd.concat([final_df, na_df], ignore_index=True)

    if output_filename != "equivalences{other_tags}.tsv":
        final_output_file = f"{output_dir_str}{output_filename}"
        if not final_output_file.endswith(".tsv"):
            final_output_file += ".tsv"
    elif skip_rbhs and skip_unidirectional_blasts and not skip_all_blasts:
        final_output_file = f"{output_dir_str}equivalences_just_rbbhs{extra_tag}.tsv"
    elif skip_unidirectional_blasts and not skip_all_blasts:
        final_output_file = f"{output_dir_str}equivalences_just_rbbhs_and_rbhs{extra_tag}.tsv"
    else:
        final_output_file = f"{output_dir_str}equivalences{extra_tag}.tsv"

    if not final_df.empty:

        confidence_order = ["high_confidence", "medium_confidence", "lower_confidence", "NA"]
        final_df['summary_score'] = pd.Categorical(final_df['summary_score'], categories=confidence_order, ordered=True)
        
        species_order = sorted([s for s in final_df['annotation_B'].unique() if s != "NA"]) + ["NA"]
        final_df['annotation_B'] = pd.Categorical(final_df['annotation_B'], categories=species_order, ordered=True)

        sort_cols = ['annotation_A', 'annotation_B', 'gene_id_A', 'summary_score', 'gene_id_B']
        final_df = final_df.sort_values(by=sort_cols)
        
        final_df['summary_score'] = final_df['summary_score'].astype(str)
        final_df['annotation_B'] = final_df['annotation_B'].astype(str)

    if "species_A" in final_df.columns and "species_B" in final_df.columns:
        if (final_df.empty and all(g == "NA" for g in group_names)) or (
            not final_df.empty and (final_df["species_A"] == "NA").all() and (final_df["species_B"] == "NA").all()
        ):
            final_df = final_df.drop(columns=["species_A", "species_B"])

    if split_scores:
        if final_df.empty:
            final_df = final_df.drop(columns=["score"], errors="ignore")
        else:
            if not quiet:
                print("\nSplitting aggregate scores into individual tool columns.")

            score_data = [parse_score_column(s) for s in final_df["score"]]
            split_df = pd.DataFrame(score_data, index=final_df.index)

            split_df = split_df.loc[:, (split_df != "NA").any(axis=0)]

            final_df = final_df.drop(columns=["score"], errors="ignore")
            final_df = pd.concat([final_df, split_df], axis=1)

    desired_column_order = [
        "gene_id_A",
        "gene_id_B",
        "summary_score",
        "cardinality",
        "annotation_A",
        "annotation_B",
        "species_A",
        "species_B",
        "cardinality_strict",
        "cardinality_moderate",
        "cardinality_relaxed",
        "score",
        "Liftoff",
        "LiftOn",
        "AEGIS_Overlap",
        "MCscan",
        "BLASTp",
        "OrthoFinder",
        "reliability"
    ]

    final_cols = [col for col in desired_column_order if col in final_df.columns]
    
    extra_cols = [col for col in final_df.columns if col not in final_cols]
    final_cols.extend(extra_cols)

    final_df = final_df[final_cols]

    print(f"\nPost processing took: {round((time() - post_processing_start) / 60, 2)} minutes.")

    final_df.to_csv(final_output_file, sep="\t", encoding="utf-8", index=False)

    if not keep_intermediate:
        if os.path.exists(str(results_directory)):
            shutil.rmtree(str(results_directory))

    end = time()

    print(f"\naegis orthology command ('{' '.join(sys.argv)}') complete. Total time: {round((end - start) / 60, 2)} minutes.")

if __name__ == "__main__":
    try:
        app()
    except Exception as e:
        import traceback
        typer.echo("aegis orthology crashed with an unexpected error:", err=True)
        typer.echo(str(e), err=True)
        typer.echo(traceback.format_exc(), err=True)
        raise
