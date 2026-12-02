"""Tests for aegis overlap CLI and export_group_equivalences."""

import pandas as pd
import pytest
from typer.testing import CliRunner

from aegis.annotation import Annotation
from aegis.cli import app
from aegis.genome import Genome
from aegis.utils.genefunctions import export_group_equivalences

pytestmark = pytest.mark.filterwarnings(
    "ignore:Please verify that all annotations are associated to the same genome version/assembly:UserWarning"
)

runner = CliRunner(env={"_TYPER_FORCE_DISABLE_TERMINAL": "1"})


def _write_simple_gff(path, genes):
    lines = ["##gff-version 3"]
    for gid, start, end in genes:
        lines.append(f"chr1\taegis\tgene\t{start}\t{end}\t.\t+\t.\tID={gid}")
        lines.append(f"chr1\taegis\tmRNA\t{start}\t{end}\t.\t+\t.\tID={gid}.1;Parent={gid}")
        lines.append(f"chr1\taegis\texon\t{start}\t{end}\t.\t+\t.\tID={gid}.1.e1;Parent={gid}.1")
    path.write_text("\n".join(lines) + "\n")


class TestExportGroupEquivalences:
    def test_three_annotations_with_non_first_reference(self, tmp_path):
        for name in ("a1", "a2", "a3"):
            _write_simple_gff(tmp_path / f"{name}.gff3", [(f"{name}_g1", 100, 500)])

        annots = [Annotation(str(tmp_path / f"{name}.gff3"), name=name, quiet=True) for name in ("a1", "a2", "a3")]
        annots[1].target = True  # reference is a2 (index 1 != 0)

        out_dir = tmp_path / "out"
        export_group_equivalences(annots, out_dir, quiet=True)

        csv_files = list((out_dir / "overlaps").glob("*.csv"))
        assert len(csv_files) == 1
        df = pd.read_csv(csv_files[0], sep="\t")
        assert set(df["gene_id_A_origin"]) == {"a2"}
        assert set(df["gene_id_B_origin"]) == {"a1", "a3"}

    def test_genome_name_used_in_filename_and_equality(self, tmp_path):
        import pytest

        fa = tmp_path / "g.fa"
        fa.write_text(">chr1\n" + "A" * 1000 + "\n")
        _write_simple_gff(tmp_path / "a1.gff3", [("a1_g1", 100, 500)])
        _write_simple_gff(tmp_path / "a2.gff3", [("a2_g1", 100, 500)])

        g_shared = Genome("MyAssembly", str(fa), quiet=True)
        a1 = Annotation(str(tmp_path / "a1.gff3"), name="a1", genome=g_shared, quiet=True)
        a2 = Annotation(str(tmp_path / "a2.gff3"), name="a2", genome=g_shared, quiet=True)
        export_group_equivalences([a1, a2], tmp_path / "out_shared", quiet=True)

        out_files = [f.name for f in (tmp_path / "out_shared" / "overlaps").iterdir()]
        assert out_files == ["a1_a2_on_MyAssembly_overlaps_t6.csv"]

        # Two separate Genome instances with the same name must not raise ValueError
        g1 = Genome("MyAssembly", str(fa), quiet=True)
        g2 = Genome("MyAssembly", str(fa), quiet=True)
        a1b = Annotation(str(tmp_path / "a1.gff3"), name="a1", genome=g1, quiet=True)
        a2b = Annotation(str(tmp_path / "a2.gff3"), name="a2", genome=g2, quiet=True)
        export_group_equivalences([a1b, a2b], tmp_path / "out_same_name", quiet=True)
        assert [f.name for f in (tmp_path / "out_same_name" / "overlaps").iterdir()] == [
            "a1_a2_on_MyAssembly_overlaps_t6.csv"
        ]

        # Distinct genome names must still raise ValueError
        g_other = Genome("OtherAssembly", str(fa), quiet=True)
        a2c = Annotation(str(tmp_path / "a2.gff3"), name="a2", genome=g_other, quiet=True)
        with pytest.raises(ValueError, match="same genome version"):
            export_group_equivalences([a1b, a2c], tmp_path / "out_diff", quiet=True)

    def test_three_annotations_no_reference_deduplicates_pairs(self, tmp_path):
        _write_simple_gff(tmp_path / "a1.gff3", [("a1_g1", 100, 500)])
        _write_simple_gff(tmp_path / "a2.gff3", [("a2_g1", 100, 500)])
        _write_simple_gff(tmp_path / "a3.gff3", [("a3_g1", 100, 500), ("a3_only", 2000, 2500)])

        annots = [Annotation(str(tmp_path / f"{name}.gff3"), name=name, quiet=True) for name in ("a1", "a2", "a3")]

        out_dir = tmp_path / "out"
        export_group_equivalences(annots, out_dir, include_NAs=True, output_also_single_files=True, quiet=True)

        group_file = out_dir / "overlaps" / "a1...a3_overlaps_t6.csv"
        df = pd.read_csv(group_file, sep="\t")

        overlap_df = df[df["overlap_score"] > 0]
        pairs = set(zip(overlap_df["gene_id_A_origin"], overlap_df["gene_id_B_origin"]))
        assert len(overlap_df) == 3
        assert pairs == {("a1", "a2"), ("a1", "a3"), ("a2", "a3")}

        # Non-overlapping gene a3_only is reported as NA, while a3_g1 is not spuriously marked NA
        na_df = df[df["overlap_score"] == 0]
        assert list(na_df["gene_id_A"]) == ["a3_only"]
        assert list(na_df["gene_id_A_origin"]) == ["a3"]

        # Per-annotation single files remain complete when output_also_single_files=True
        a3_single = pd.read_csv(out_dir / "overlaps" / "a3_overlaps_t6.csv", sep="\t")
        a3_overlaps = a3_single[a3_single["overlap_score"] > 0]
        assert set(zip(a3_overlaps["gene_id_A_origin"], a3_overlaps["gene_id_B_origin"])) == {
            ("a3", "a1"),
            ("a3", "a2"),
        }

    def test_three_annotations_no_reference_include_duplicates(self, tmp_path):
        _write_simple_gff(tmp_path / "a1.gff3", [("a1_g1", 100, 500)])
        _write_simple_gff(tmp_path / "a2.gff3", [("a2_g1", 100, 500)])
        _write_simple_gff(tmp_path / "a3.gff3", [("a3_g1", 100, 500), ("a3_only", 2000, 2500)])

        annots = [Annotation(str(tmp_path / f"{name}.gff3"), name=name, quiet=True) for name in ("a1", "a2", "a3")]

        out_dir = tmp_path / "out_dup"
        export_group_equivalences(annots, out_dir, include_NAs=True, include_duplicates=True, quiet=True)

        df = pd.read_csv(out_dir / "overlaps" / "a1...a3_overlaps_t6.csv", sep="\t")
        overlap_df = df[df["overlap_score"] > 0]
        pairs = set(zip(overlap_df["gene_id_A_origin"], overlap_df["gene_id_B_origin"]))
        assert len(overlap_df) == 6
        assert pairs == {
            ("a1", "a2"), ("a2", "a1"),
            ("a1", "a3"), ("a3", "a1"),
            ("a2", "a3"), ("a3", "a2"),
        }

        # NA rows are not duplicated
        na_df = df[df["overlap_score"] == 0]
        assert list(na_df["gene_id_A"]) == ["a3_only"]

    def test_two_annotations_and_reference_include_duplicates(self, tmp_path):
        for name in ("a1", "a2", "a3"):
            _write_simple_gff(tmp_path / f"{name}.gff3", [(f"{name}_g1", 100, 500)])

        # 2 annotations with include_duplicates=True
        annots2 = [Annotation(str(tmp_path / f"{name}.gff3"), name=name, quiet=True) for name in ("a1", "a2")]
        out2 = tmp_path / "out2"
        export_group_equivalences(annots2, out2, include_duplicates=True, quiet=True)
        df2 = pd.read_csv(out2 / "overlaps" / "a1_a2_overlaps_t6.csv", sep="\t")
        assert len(df2) == 2
        assert set(zip(df2["gene_id_A_origin"], df2["gene_id_B_origin"])) == {("a1", "a2"), ("a2", "a1")}

        # 3 annotations with reference=a2 and include_duplicates=True
        annots3 = [Annotation(str(tmp_path / f"{name}.gff3"), name=name, quiet=True) for name in ("a1", "a2", "a3")]
        annots3[1].target = True
        out3 = tmp_path / "out3_ref"
        export_group_equivalences(annots3, out3, include_duplicates=True, quiet=True)
        df3 = pd.read_csv(out3 / "overlaps" / "a1...a3_overlaps_t6.csv", sep="\t")
        assert len(df3) == 4
        assert set(zip(df3["gene_id_A_origin"], df3["gene_id_B_origin"])) == {
            ("a2", "a1"), ("a1", "a2"),
            ("a2", "a3"), ("a3", "a2"),
        }


class TestOverlapCLI:
    def test_original_annotation_files_reports_synteny_conserved(self, tmp_path):
        _write_simple_gff(tmp_path / "orig1.gff3", [("g1", 100, 500), ("g2", 1000, 1500)])
        _write_simple_gff(tmp_path / "lifted1.gff3", [("g1", 100, 500), ("g2", 1000, 1500)])
        _write_simple_gff(tmp_path / "target2.gff3", [("h1", 100, 500), ("h2", 1000, 1500)])

        out_dir = tmp_path / "out"
        res = runner.invoke(app, [
            "overlap",
            str(tmp_path / "lifted1.gff3"),
            str(tmp_path / "target2.gff3"),
            "--original-annotation-files",
            f"{tmp_path / 'orig1.gff3'},NA",
            "-d", str(out_dir),
            "-q",
        ])
        assert res.exit_code == 0, res.output
        csv_files = list((out_dir / "overlaps").glob("*.csv"))
        assert len(csv_files) == 1
        df = pd.read_csv(csv_files[0], sep="\t")
        assert list(df["gene_id_A_synteny_conserved"]) == [True, True]
        assert df["gene_id_B_synteny_conserved"].isna().all()

    def test_reference_annotation_accepts_basename(self, tmp_path):
        sub = tmp_path / "inputs"
        sub.mkdir()
        _write_simple_gff(sub / "a1.gff3", [("g1", 100, 500)])
        _write_simple_gff(sub / "a2.gff3", [("h1", 100, 500)])
        _write_simple_gff(sub / "a3.gff3", [("k1", 100, 500)])

        out_dir = tmp_path / "out"
        res = runner.invoke(app, [
            "overlap",
            str(sub / "a1.gff3"),
            str(sub / "a2.gff3"),
            str(sub / "a3.gff3"),
            "-r", "a2.gff3",
            "-d", str(out_dir),
            "-q",
        ])
        assert res.exit_code == 0, res.output
        csv_files = list((out_dir / "overlaps").glob("*.csv"))
        assert len(csv_files) == 1
        df = pd.read_csv(csv_files[0], sep="\t")
        assert set(df["gene_id_A_origin"]) == {"a2"}
        assert set(df["gene_id_B_origin"]) == {"a1", "a3"}

    def test_reference_annotation_rejects_ambiguous_basename(self, tmp_path):
        d1 = tmp_path / "v1"
        d2 = tmp_path / "v2"
        d1.mkdir()
        d2.mkdir()
        _write_simple_gff(d1 / "same.gff3", [("g1", 100, 500)])
        _write_simple_gff(d2 / "same.gff3", [("h1", 100, 500)])

        res = runner.invoke(app, [
            "overlap",
            str(d1 / "same.gff3"),
            str(d2 / "same.gff3"),
            "-an", "v1,v2",
            "-r", "same.gff3",
            "-d", str(tmp_path / "out"),
            "-q",
        ])
        assert res.exit_code != 0
        assert "multiple input filenames" in res.output

    def test_duplicate_annotation_basenames_disambiguated(self, tmp_path):
        d1 = tmp_path / "v1"
        d2 = tmp_path / "v2"
        d1.mkdir()
        d2.mkdir()
        _write_simple_gff(d1 / "same.gff3", [("g1", 100, 500)])
        _write_simple_gff(d2 / "same.gff3", [("h1", 100, 500)])

        out_dir = tmp_path / "out"
        res = runner.invoke(app, [
            "overlap",
            str(d1 / "same.gff3"),
            str(d2 / "same.gff3"),
            "-d", str(out_dir),
            "-q",
        ])
        assert res.exit_code == 0, res.output
        csv_files = list((out_dir / "overlaps").glob("*.csv"))
        assert [f.name for f in csv_files] == ["same_same_2_overlaps_t6.csv"]
        df = pd.read_csv(csv_files[0], sep="\t")
        assert set(df["gene_id_A_origin"]) | set(df["gene_id_B_origin"]) == {"same", "same_2"}

    def test_duplicate_explicit_annotation_names_disambiguated(self, tmp_path):
        _write_simple_gff(tmp_path / "a1.gff3", [("g1", 100, 500)])
        _write_simple_gff(tmp_path / "a2.gff3", [("h1", 100, 500)])

        out_dir = tmp_path / "out_dup_an"
        res = runner.invoke(app, [
            "overlap",
            str(tmp_path / "a1.gff3"),
            str(tmp_path / "a2.gff3"),
            "-an", "dup,dup",
            "-d", str(out_dir),
            "-q",
        ])
        assert res.exit_code == 0, res.output
        csv_files = list((out_dir / "overlaps").glob("*.csv"))
        assert [f.name for f in csv_files] == ["dup_dup_2_overlaps_t6.csv"]

    def test_cli_three_annotations_default_vs_include_duplicates(self, tmp_path):
        for name in ("a1", "a2", "a3"):
            _write_simple_gff(tmp_path / f"{name}.gff3", [(f"{name}_g1", 100, 500)])

        out_default = tmp_path / "out_default"
        res_default = runner.invoke(app, [
            "overlap",
            str(tmp_path / "a1.gff3"),
            str(tmp_path / "a2.gff3"),
            str(tmp_path / "a3.gff3"),
            "-d", str(out_default),
            "-q",
        ])
        assert res_default.exit_code == 0, res_default.output
        df_default = pd.read_csv(out_default / "overlaps" / "a1...a3_overlaps_t6.csv", sep="\t")
        assert len(df_default) == 3

        out_dup = tmp_path / "out_dup"
        res_dup = runner.invoke(app, [
            "overlap",
            str(tmp_path / "a1.gff3"),
            str(tmp_path / "a2.gff3"),
            str(tmp_path / "a3.gff3"),
            "--include-duplicates",
            "-d", str(out_dup),
            "-q",
        ])
        assert res_dup.exit_code == 0, res_dup.output
        df_dup = pd.read_csv(out_dup / "overlaps" / "a1...a3_overlaps_t6.csv", sep="\t")
        assert len(df_dup) == 6

    def test_cli_self_overlap_default_vs_include_duplicates(self, tmp_path):
        _write_simple_gff(tmp_path / "single.gff3", [("g1", 100, 500), ("g2", 100, 500)])

        out_default = tmp_path / "self_default"
        res_default = runner.invoke(app, [
            "overlap",
            str(tmp_path / "single.gff3"),
            "-d", str(out_default),
            "-q",
        ])
        assert res_default.exit_code == 0, res_default.output
        df_default = pd.read_csv(out_default / "single_self_overlaps_t6.csv", sep="\t")
        assert len(df_default) == 1

        out_dup = tmp_path / "self_dup"
        res_dup = runner.invoke(app, [
            "overlap",
            str(tmp_path / "single.gff3"),
            "--include-duplicates",
            "-d", str(out_dup),
            "-q",
        ])
        assert res_dup.exit_code == 0, res_dup.output
        df_dup = pd.read_csv(out_dup / "single_self_overlaps_t6.csv", sep="\t")
        assert len(df_dup) == 2
        assert set(zip(df_dup["gene_id_A"], df_dup["gene_id_B"])) == {("g1", "g2"), ("g2", "g1")}

    def test_cli_quiet_suppresses_overlap_output(self, tmp_path):
        _write_simple_gff(tmp_path / "a1.gff3", [("g1", 100, 500)])
        _write_simple_gff(tmp_path / "a2.gff3", [("h1", 2000, 2500)])

        out_dir = tmp_path / "out_quiet"
        res = runner.invoke(app, [
            "overlap",
            str(tmp_path / "a1.gff3"),
            str(tmp_path / "a2.gff3"),
            "-d", str(out_dir),
            "-q",
        ])
        assert res.exit_code == 0, res.output
        assert res.output.strip() == ""
