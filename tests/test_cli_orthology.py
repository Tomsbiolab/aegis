"""Tests for aegis orthology CLI helpers and edge cases."""

from pathlib import Path
import pandas as pd

from aegis.cli.orthology import get_tiered_cardinality


class TestGetTieredCardinality:
    def test_basic_cardinalities_and_name_order_symmetry(self):
        # 1:1 (x1-y1), 1:N (x2-y2, x2-y3), N:1 (x3-y4, x4-y4), N:N path (x5-y5, x5-y6, x6-y6)
        rows = [
            ("x1", "y1"),
            ("x2", "y2"), ("x2", "y3"),
            ("x3", "y4"), ("x4", "y4"),
            ("x5", "y5"), ("x5", "y6"), ("x6", "y6"),
        ]
        expected = ["1:1", "1:N", "1:N", "N:1", "N:1", "N:N", "N:N", "N:N"]

        for name_a, name_b in (("Alpha", "Beta"), ("Zeta", "Beta")):
            df = pd.DataFrame({
                "annotation_A": [name_a] * len(rows),
                "annotation_B": [name_b] * len(rows),
                "gene_id_A": [a for a, _ in rows],
                "gene_id_B": [b for _, b in rows],
                "summary_score": ["high_confidence"] * len(rows),
            })
            assert list(get_tiered_cardinality(df, ["high_confidence"])) == expected

    def test_reversed_direction_flips_1N_and_N1_symmetrically(self):
        rows = [
            ("x1", "y1"),
            ("x2", "y2"), ("x2", "y3"),
            ("x3", "y4"), ("x4", "y4"),
            ("x5", "y5"), ("x5", "y6"), ("x6", "y6"),
        ]
        df_fwd = pd.DataFrame({
            "annotation_A": ["Alpha"] * len(rows),
            "annotation_B": ["Beta"] * len(rows),
            "gene_id_A": [a for a, _ in rows],
            "gene_id_B": [b for _, b in rows],
            "summary_score": ["high_confidence"] * len(rows),
        })
        df_rev = pd.DataFrame({
            "annotation_A": ["Beta"] * len(rows),
            "annotation_B": ["Alpha"] * len(rows),
            "gene_id_A": [b for _, b in rows],
            "gene_id_B": [a for a, _ in rows],
            "summary_score": ["high_confidence"] * len(rows),
        })
        both = pd.concat([df_fwd, df_rev], ignore_index=True)
        labels = list(get_tiered_cardinality(both, ["high_confidence"]))
        fwd_labels = labels[:len(rows)]
        rev_labels = labels[len(rows):]
        flip = {"1:1": "1:1", "1:N": "N:1", "N:1": "1:N", "N:N": "N:N"}
        assert [flip[x] for x in fwd_labels] == rev_labels


class TestZeroHitOrthologySchema:
    def _setup_non_overlapping_same_genome(self, tmp_path):
        fa = tmp_path / "g.fa"
        fa.write_text(">chr1\n" + ("ATGGCTAGCGATCGATCGAT" * 50) + "TAA" + ("A" * 500) + "\n")
        a1 = tmp_path / "a1.gff3"
        a1.write_text(
            "##gff-version 3\n"
            "chr1\taegis\tgene\t1\t303\t.\t+\t.\tID=g1\n"
            "chr1\taegis\tmRNA\t1\t303\t.\t+\t.\tID=t1;Parent=g1\n"
            "chr1\taegis\texon\t1\t303\t.\t+\t.\tID=e1;Parent=t1\n"
            "chr1\taegis\tCDS\t1\t303\t.\t+\t0\tID=c1;Parent=t1\n"
        )
        a2 = tmp_path / "a2.gff3"
        a2.write_text(
            "##gff-version 3\n"
            "chr1\taegis\tgene\t601\t903\t.\t+\t.\tID=h1\n"
            "chr1\taegis\tmRNA\t601\t903\t.\t+\t.\tID=u1;Parent=h1\n"
            "chr1\taegis\texon\t601\t903\t.\t+\t.\tID=f1;Parent=u1\n"
            "chr1\taegis\tCDS\t601\t903\t.\t+\t0\tID=d1;Parent=u1\n"
        )
        return a1, a2, fa

    def test_zero_hit_schema_consistency(self, tmp_path):
        from typer.testing import CliRunner
        from aegis.cli import app

        runner = CliRunner(env={"_TYPER_FORCE_DISABLE_TERMINAL": "1"})
        a1, a2, fa = self._setup_non_overlapping_same_genome(tmp_path)
        common = [
            "orthology",
            "-a", f"{a1},{a2}",
            "-g", f"{fa},{fa}",
            "-an", "A1,A2",
            "-gn", "G1,G1",
            "--skip-lifton", "--skip-mcscan", "--skip-all-blasts", "--skip-orthofinder",
            "-q",
        ]

        # 1. 0-hit without -na: must include cardinality and drop species_A/species_B
        d1 = tmp_path / "d1"
        res = runner.invoke(app, [*common, "-d", str(d1), "-o", "out.tsv"])
        assert res.exit_code == 0, res.output
        df1 = pd.read_csv(d1 / "out.tsv", sep="\t")
        assert list(df1.columns) == ["gene_id_A", "gene_id_B", "summary_score", "cardinality", "annotation_A", "annotation_B", "score"]
        assert df1.empty

        # 2. 0-hit with -na: must include cardinality="NA" and drop species_A/species_B
        d2 = tmp_path / "d2"
        res = runner.invoke(app, [*common, "-na", "-d", str(d2), "-o", "out.tsv"])
        assert res.exit_code == 0, res.output
        df2 = pd.read_csv(d2 / "out.tsv", sep="\t", keep_default_na=False)
        assert list(df2.columns) == ["gene_id_A", "gene_id_B", "summary_score", "cardinality", "annotation_A", "annotation_B", "score"]
        assert list(df2["cardinality"]) == ["NA", "NA"]

        # 3. 0-hit with -na --tiered-cardinality: must include tiered columns
        d3 = tmp_path / "d3"
        res = runner.invoke(app, [*common, "-na", "--tiered-cardinality", "-d", str(d3), "-o", "out.tsv"])
        assert res.exit_code == 0, res.output
        df3 = pd.read_csv(d3 / "out.tsv", sep="\t", keep_default_na=False)
        assert list(df3.columns) == [
            "gene_id_A", "gene_id_B", "summary_score", "annotation_A", "annotation_B",
            "cardinality_strict", "cardinality_moderate", "cardinality_relaxed", "score",
        ]
        assert list(df3["cardinality_strict"]) == ["NA", "NA"]
        assert list(df3["cardinality_moderate"]) == ["NA", "NA"]
        assert list(df3["cardinality_relaxed"]) == ["NA", "NA"]

        # 4. 0-hit with --group-names: must keep species_A/species_B
        d4 = tmp_path / "d4"
        res = runner.invoke(app, [*common, "--group-names", "sp1,sp2", "-d", str(d4), "-o", "out.tsv"])
        assert res.exit_code == 0, res.output
        df4 = pd.read_csv(d4 / "out.tsv", sep="\t")
        assert "species_A" in df4.columns and "species_B" in df4.columns


class TestMcscanGtfBedPreparation:
    def test_gtf_coding_transcripts_standardised_to_mRNA_for_mcscan(self, tmp_path, monkeypatch):
        from pathlib import Path
        from typer.testing import CliRunner
        from aegis.cli import app
        import aegis.cli.orthology as orthology_mod

        fa1 = tmp_path / "g1.fa"
        fa2 = tmp_path / "g2.fa"
        seq = ">chr1\n" + ("ATG" + "GCT" * 50 + "TAA") + ("A" * 200) + "\n"
        fa1.write_text(seq)
        fa2.write_text(seq)

        gtf_template = (
            'chr1\ttest\tgene\t1\t156\t.\t+\t.\tgene_id "{g}";\n'
            'chr1\ttest\ttranscript\t1\t156\t.\t+\t.\tgene_id "{g}"; transcript_id "{g}.1";\n'
            'chr1\ttest\texon\t1\t156\t.\t+\t.\tgene_id "{g}"; transcript_id "{g}.1";\n'
            'chr1\ttest\tCDS\t1\t156\t.\t+\t0\tgene_id "{g}"; transcript_id "{g}.1";\n'
        )
        a1 = tmp_path / "a1.gtf"
        a2 = tmp_path / "a2.gtf"
        a1.write_text(gtf_template.format(g="G1"))
        a2.write_text(gtf_template.format(g="H1"))

        mcscan_gffs_seen = []

        def fake_run_command(cwd, cmd):
            if "jcvi.formats.gff" in cmd and "bed" in cmd:
                gff_arg = Path(cmd[cmd.index("--primary_only") + 1])
                mcscan_gffs_seen.append(gff_arg.read_text())
                out_bed = Path(cmd[cmd.index("-o") + 1])
                out_bed.write_text("")
            elif "jcvi.formats.fasta" in cmd:
                Path(cmd[-1]).write_text("")

        monkeypatch.setattr(orthology_mod, "run_command", fake_run_command)
        monkeypatch.setattr(orthology_mod, "pairwise_orthology", lambda **kwargs: None)

        runner = CliRunner(env={"_TYPER_FORCE_DISABLE_TERMINAL": "1"})
        out_dir = tmp_path / "out"
        res = runner.invoke(app, [
            "orthology",
            "-a", f"{a1},{a2}",
            "-g", f"{fa1},{fa2}",
            "-an", "A1,A2",
            "-gn", "G1,G2",
            "-d", str(out_dir),
            "--skip-liftoff", "--skip-lifton", "--skip-all-blasts", "--skip-orthofinder",
            "-q",
        ])
        assert res.exit_code == 0, res.output
        assert len(mcscan_gffs_seen) == 2
        for gff_text in mcscan_gffs_seen:
            assert "\tmRNA\t" in gff_text
            assert "\ttranscript\t" not in gff_text


class TestOrthologyNameDisambiguation:
    def _write_annot(self, path, gid, start=1, end=156):
        path.write_text(
            "##gff-version 3\n"
            f"chr1\ttest\tgene\t{start}\t{end}\t.\t+\t.\tID={gid}\n"
            f"chr1\ttest\tmRNA\t{start}\t{end}\t.\t+\t.\tID={gid}.1;Parent={gid}\n"
            f"chr1\ttest\texon\t{start}\t{end}\t.\t+\t.\tID={gid}.1.e1;Parent={gid}.1\n"
            f"chr1\ttest\tCDS\t{start}\t{end}\t.\t+\t0\tID={gid}.1.c1;Parent={gid}.1\n"
        )

    def test_duplicate_annotation_and_distinct_genome_basenames_disambiguated(self, tmp_path, monkeypatch):
        from typer.testing import CliRunner
        from aegis.cli import app
        import aegis.cli.orthology as orthology_mod

        (tmp_path / "sp1").mkdir()
        (tmp_path / "sp2").mkdir()
        seq = ">chr1\n" + ("ATG" + "GCT" * 50 + "TAA") + ("A" * 200) + "\n"
        fa1 = tmp_path / "sp1" / "genome.fa"
        fa2 = tmp_path / "sp2" / "genome.fa"
        fa1.write_text(seq)
        fa2.write_text(seq)

        a1 = tmp_path / "sp1" / "annot.gff3"
        a2 = tmp_path / "sp2" / "annot.gff3"
        self._write_annot(a1, "G1")
        self._write_annot(a2, "H1")

        seen_calls = []

        def fake_pairwise(**kwargs):
            seen_calls.append((
                kwargs["annot1_name"],
                kwargs["annot2_name"],
                kwargs["genome1"].name,
                kwargs["genome2"].name,
                kwargs["pairwise_orthofinder"],
            ))

        monkeypatch.setattr(orthology_mod, "pairwise_orthology", fake_pairwise)

        runner = CliRunner(env={"_TYPER_FORCE_DISABLE_TERMINAL": "1"})
        out_dir = tmp_path / "out"
        res = runner.invoke(app, [
            "orthology",
            "-a", f"{a1},{a2}",
            "-g", f"{fa1},{fa2}",
            "-d", str(out_dir),
            "--skip-lifton", "--skip-mcscan", "--skip-all-blasts", "--skip-orthofinder",
            "-na",
            "-q",
        ])
        assert res.exit_code == 0, res.output
        assert seen_calls == [
            ("annot", "annot_2", "genome", "genome_2", False),
            ("annot_2", "annot", "genome_2", "genome", False),
        ]
        df = pd.read_csv(out_dir / "equivalences_with_NAs.tsv", sep="\t", keep_default_na=False)
        assert set(df["annotation_A"]) == {"annot", "annot_2"}

    def test_shared_and_distinct_genomes_with_same_basename(self, tmp_path, monkeypatch):
        """Two annotations sharing sp1/genome.fa keep 'genome', while sp2/genome.fa is disambiguated to 'genome_2'."""
        from typer.testing import CliRunner
        from aegis.cli import app
        import aegis.cli.orthology as orthology_mod

        (tmp_path / "sp1").mkdir()
        (tmp_path / "sp2").mkdir()
        seq = ">chr1\n" + ("ATG" + "GCT" * 50 + "TAA") + ("A" * 200) + "\n"
        fa1 = tmp_path / "sp1" / "genome.fa"
        fa2 = tmp_path / "sp2" / "genome.fa"
        fa1.write_text(seq)
        fa2.write_text(seq)

        a1 = tmp_path / "sp1" / "annot.gff3"
        a2 = tmp_path / "sp1" / "annot_alt.gff3"
        a3 = tmp_path / "sp2" / "annot.gff3"
        self._write_annot(a1, "G1")
        self._write_annot(a2, "G2")
        self._write_annot(a3, "H1")

        seen_genome_names = {}

        def fake_pairwise(**kwargs):
            seen_genome_names[kwargs["annot1_name"]] = kwargs["genome1"].name
            seen_genome_names[kwargs["annot2_name"]] = kwargs["genome2"].name
            assert kwargs["pairwise_orthofinder"] is True

        monkeypatch.setattr(orthology_mod, "pairwise_orthology", fake_pairwise)

        runner = CliRunner(env={"_TYPER_FORCE_DISABLE_TERMINAL": "1"})
        out_dir = tmp_path / "out_mix"
        res = runner.invoke(app, [
            "orthology",
            "-a", f"{a1},{a2},{a3}",
            "-g", f"{fa1},{fa1},{fa2}",
            "-d", str(out_dir),
            "--skip-liftoff", "--skip-lifton", "--skip-mcscan", "--skip-all-blasts", "--skip-orthofinder",
        ])
        # All methods skipped -> should fail with No analysis methods selected, after name resolution.
        assert res.exit_code != 0

        res = runner.invoke(app, [
            "orthology",
            "-a", f"{a1},{a2},{a3}",
            "-g", f"{fa1},{fa1},{fa2}",
            "-d", str(out_dir),
            "--skip-lifton", "--skip-mcscan", "--skip-all-blasts", "--skip-orthofinder",
            "-q",
        ])
        assert res.exit_code == 0, res.output
        assert seen_genome_names == {
            "annot": "genome",
            "annot_alt": "genome",
            "annot_2": "genome_2",
        }

    def test_conflicting_explicit_tags_for_same_genome_file_rejected(self, tmp_path):
        from typer.testing import CliRunner
        from aegis.cli import app

        fa = tmp_path / "genome.fa"
        fa.write_text(">chr1\nATG" + "GCT" * 50 + "TAA\n")
        a1 = tmp_path / "a1.gff3"
        a2 = tmp_path / "a2.gff3"
        self._write_annot(a1, "G1")
        self._write_annot(a2, "G2")

        runner = CliRunner(env={"_TYPER_FORCE_DISABLE_TERMINAL": "1"})
        res = runner.invoke(app, [
            "orthology",
            "-a", f"{a1},{a2}",
            "-g", f"{fa},{fa}",
            "-gn", "G1,G2",
            "-d", str(tmp_path / "out"),
            "--skip-lifton", "--skip-mcscan", "--skip-all-blasts", "--skip-orthofinder",
            "-q",
        ])
        assert res.exit_code != 0
        normalized = " ".join(res.output.replace("│", " ").split())
        assert "multiple different tags" in normalized
        assert "single consistent tag" in normalized


class TestGenomeIsolationAndPreIndexing:
    def _write_annot(self, path, gid, start=1, end=156):
        path.write_text(
            "##gff-version 3\n"
            f"chr1\ttest\tgene\t{start}\t{end}\t.\t+\t.\tID={gid}\n"
            f"chr1\ttest\tmRNA\t{start}\t{end}\t.\t+\t.\tID={gid}.1;Parent={gid}\n"
            f"chr1\ttest\texon\t{start}\t{end}\t.\t+\t.\tID={gid}.1.e1;Parent={gid}.1\n"
            f"chr1\ttest\tCDS\t{start}\t{end}\t.\t+\t0\tID={gid}.1.c1;Parent={gid}.1\n"
        )

    def test_pure_python_fai_matches_pyfaidx(self, tmp_path):
        import pytest
        import aegis.cli.orthology as orthology_mod

        pyfaidx = pytest.importorskip("pyfaidx")
        fa = tmp_path / "multi.fasta"
        fa.write_text(
            ">chr1 some description\n"
            "ACGTACGTAC\n"
            "ACGTACGTAC\n"
            "ATG\n"
            ">chr2\n"
            "TTTTGGGG\n"
            "CCCC"
        )
        pure_fai = tmp_path / "pure.fai"
        orthology_mod._write_fai_pure_python(fa, pure_fai)

        idx = pyfaidx.Faidx(str(fa))
        idx.close()
        pyfaidx_fai = tmp_path / "multi.fasta.fai"
        assert pure_fai.read_text() == pyfaidx_fai.read_text()

    def test_readonly_input_dir_clean_export_isolation_and_cleanup(self, tmp_path, monkeypatch):
        import os
        import stat
        from typer.testing import CliRunner
        from aegis.cli import app
        import aegis.cli.orthology as orthology_mod

        in1 = tmp_path / "in1"
        in2 = tmp_path / "in2"
        in1.mkdir()
        in2.mkdir()
        seq = ">chr1 extra description\twith_tab\n" + ("ATG" + "GCT" * 50 + "TAA") + ("A" * 200) + "\n"
        fa1 = in1 / "g1.fa"
        fa2 = in2 / "g2.fa"
        fa1.write_text(seq)
        fa2.write_text(seq)
        a1 = in1 / "a1.gff3"
        a2 = in2 / "a2.gff3"
        self._write_annot(a1, "G1")
        self._write_annot(a2, "H1")

        # Make input genome directories read-only to prove nothing writes beside input FASTAs
        os.chmod(in1, stat.S_IRUSR | stat.S_IXUSR)
        os.chmod(in2, stat.S_IRUSR | stat.S_IXUSR)
        try:
            observed = []
            mmi_calls = []

            def fake_run_command(cwd, cmd):
                if cmd and cmd[0] == "minimap2":
                    mmi_calls.append(cmd)
                    out_mmi = Path(cmd[cmd.index("-d") + 1])
                    out_mmi.write_bytes(orthology_mod.MMI_MAGIC + b"\x00" * 16)

            def fake_pairwise(**kwargs):
                g1_iso = Path(kwargs["genome1_fasta"])
                g2_iso = Path(kwargs["genome2_fasta"])
                assert g1_iso.is_file() and not g1_iso.is_symlink()
                assert g2_iso.is_file() and not g2_iso.is_symlink()
                # Cleaned headers have bare scaffold IDs and uniform 80-bp wrapping
                lines1 = g1_iso.read_text().splitlines()
                assert lines1[0] == ">chr1"
                assert max(len(l) for l in lines1[1:]) <= 80
                assert Path(f"{g1_iso}.fai").is_file()
                assert Path(f"{g2_iso}.fai").is_file()
                assert Path(f"{g1_iso}.mmi").is_file()
                assert Path(f"{g2_iso}.mmi").is_file()
                observed.append((kwargs["annot1_name"], kwargs["annot2_name"], g1_iso, g2_iso))

            monkeypatch.setattr(orthology_mod.shutil, "which", lambda name: "/usr/bin/minimap2" if name == "minimap2" else None)
            monkeypatch.setattr(orthology_mod, "run_command", fake_run_command)
            monkeypatch.setattr(orthology_mod, "pairwise_orthology", fake_pairwise)

            runner = CliRunner(env={"_TYPER_FORCE_DISABLE_TERMINAL": "1"})
            out_dir = tmp_path / "out"
            res = runner.invoke(app, [
                "orthology",
                "-a", f"{a1},{a2}",
                "-g", f"{fa1},{fa2}",
                "-an", "A1,A2",
                "-gn", "G1,G2",
                "-d", str(out_dir),
                "--parallel-pairs", "-t", "2",
                "--skip-lifton", "--skip-mcscan", "--skip-all-blasts", "--skip-orthofinder",
                "-q",
            ])
            assert res.exit_code == 0, res.output
            assert len(observed) == 2
            # Each unique genome indexed exactly once sequentially before parallel workers
            assert len(mmi_calls) == 2
            # Input directories remained 100% untouched
            assert sorted(p.name for p in in1.iterdir()) == ["a1.gff3", "g1.fa"]
            assert sorted(p.name for p in in2.iterdir()) == ["a2.gff3", "g2.fa"]
            # Default cleanup removed temp/ without touching original FASTAs
            assert not (out_dir / "temp").exists()
            assert fa1.exists() and fa2.exists()
        finally:
            os.chmod(in1, stat.S_IRWXU)
            os.chmod(in2, stat.S_IRWXU)

    def test_clean_export_fixes_irregular_wrapping_gzip_and_gwh_headers(self, tmp_path):
        import gzip
        import pytest
        from aegis.genome import Genome
        import aegis.cli.orthology as orthology_mod

        # Irregular line lengths + CRLF + gzip + GWH OriSeqID header
        raw_fasta = (
            ">GWH12345\tOriSeqID=chr1\tLen=170\r\n"
            "ACGTACGT\r\n"
            "ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT\r\n"
            "TTTGGGCCCAAA" * 10 + "AT\r\n"
        )
        src_gz = tmp_path / "gwh_dirty.fasta.gz"
        with gzip.open(src_gz, "wb") as fh:
            fh.write(raw_fasta.encode("utf-8"))

        genome = Genome("G1", str(src_gz), gwh=True, quiet=True)
        assert "chr1" in genome.scaffolds

        genomes_dir = tmp_path / "genomes"
        genomes_dir.mkdir()
        dest = genomes_dir / "G1.fasta"

        assert orthology_mod.export_clean_genome_fasta(genome, dest) is True
        assert dest.is_file() and not dest.is_symlink()
        # Resume with unchanged genome reuses cleaned FASTA
        assert orthology_mod.export_clean_genome_fasta(genome, dest) is False

        fai = Path(f"{dest}.fai")
        orthology_mod._build_fai_atomic(dest, fai)
        assert orthology_mod._validate_fai(fai, dest, genome=genome) is True

        # Re-loading without --gwh changes scaffold IDs -> must detect drift and re-export
        genome_raw = Genome("G1", str(src_gz), gwh=False, quiet=True)
        assert orthology_mod.export_clean_genome_fasta(genome_raw, dest) is True
        assert dest.read_text().splitlines()[0] == ">GWH12345"

        # Verify pyfaidx opens cleaned FASTA + .fai cleanly and slices accurately
        pyfaidx = pytest.importorskip("pyfaidx")
        orthology_mod.export_clean_genome_fasta(genome, dest)
        orthology_mod._build_fai_atomic(dest, fai)
        fa = pyfaidx.Fasta(str(dest))
        try:
            assert list(fa.keys()) == ["chr1"]
            assert str(fa["chr1"]) == genome.scaffolds["chr1"].seq
        finally:
            fa.close()

    def test_resume_validation_rebuilds_corrupt_stale_and_drifted_indexes(self, tmp_path, monkeypatch):
        import os
        from aegis.genome import Genome
        import aegis.cli.orthology as orthology_mod

        seq1 = ">chr1\n" + ("ACGT" * 40) + "\n"
        seq2 = ">chr1\n" + ("TGCA" * 40) + "\n"
        fa1 = tmp_path / "g1.fa"
        fa2 = tmp_path / "g2.fa"
        fa1_v2 = tmp_path / "g1_v2.fa"
        fa1.write_text(seq1)
        fa2.write_text(seq2)
        fa1_v2.write_text(">chr1\n" + ("ACGT" * 50) + "\n")

        g1 = Genome("G1", str(fa1), quiet=True)
        g2 = Genome("G2", str(fa2), quiet=True)
        results_dir = tmp_path / "temp"
        genomes_dir = results_dir / "genomes"
        genomes_dir.mkdir(parents=True)

        # Plant leftover temp file, 0-byte .fai, and corrupt .mmi beside a pre-existing clean FASTA
        stale_tmp = genomes_dir / f"{orthology_mod._TEMP_PREFIX}99999_G1.fasta.mmi"
        stale_tmp.write_bytes(b"partial")
        iso1 = genomes_dir / "G1.fasta"
        orthology_mod.export_clean_genome_fasta(g1, iso1)
        Path(f"{iso1}.fai").write_text("")
        Path(f"{iso1}.mmi").write_bytes(b"BAD!")

        mmi_builds = []

        def fake_run_command(cwd, cmd):
            mmi_builds.append(Path(cmd[cmd.index("-d") + 1]).name)
            Path(cmd[cmd.index("-d") + 1]).write_bytes(orthology_mod.MMI_MAGIC + b"\x00" * 32)

        monkeypatch.setattr(orthology_mod.shutil, "which", lambda name: "/usr/bin/minimap2" if name == "minimap2" else None)
        monkeypatch.setattr(orthology_mod, "run_command", fake_run_command)

        tasks = [("A1", "A2", "a1.gff3", "a2.gff3", g1, g2)]
        genomes = {g1.file: g1, g2.file: g2}

        paths = orthology_mod.prepare_isolated_genomes(
            genomes=genomes, tasks=tasks, results_directory=results_dir,
            threads=2, skip_liftoff=False, skip_lifton=True, quiet=True,
        )
        assert not stale_tmp.exists()
        assert orthology_mod._validate_fai(Path(f"{paths[g1.file]}.fai"), paths[g1.file], genome=g1)
        assert orthology_mod._validate_fai(Path(f"{paths[g2.file]}.fai"), paths[g2.file], genome=g2)
        # Only target genome g2 needs .mmi for A1 -> A2
        assert len(mmi_builds) == 1
        assert orthology_mod._validate_mmi(Path(f"{paths[g2.file]}.mmi"), paths[g2.file])

        # Second call on resume reuses valid cleaned FASTAs & indexes without invoking minimap2 again
        mmi_builds.clear()
        orthology_mod.prepare_isolated_genomes(
            genomes=genomes, tasks=tasks, results_directory=results_dir,
            threads=2, skip_liftoff=False, skip_lifton=True, quiet=True,
        )
        assert mmi_builds == []

        # Backdate .mmi mtime below cleaned FASTA mtime -> must detect staleness and rebuild
        mmi2 = Path(f"{paths[g2.file]}.mmi")
        old_time = paths[g2.file].stat().st_mtime - 60
        os.utime(mmi2, (old_time, old_time))
        orthology_mod.prepare_isolated_genomes(
            genomes=genomes, tasks=tasks, results_directory=results_dir,
            threads=2, skip_liftoff=False, skip_lifton=True, quiet=True,
        )
        assert len(mmi_builds) == 1

        # Re-run with same genome name G1 pointing to a different FASTA file -> re-exports and rebuilds .fai
        g1_v2 = Genome("G1", str(fa1_v2), quiet=True)
        tasks_v2 = [("A1", "A2", "a1.gff3", "a2.gff3", g1_v2, g2)]
        paths_v2 = orthology_mod.prepare_isolated_genomes(
            genomes={g1_v2.file: g1_v2, g2.file: g2}, tasks=tasks_v2, results_directory=results_dir,
            threads=2, skip_liftoff=False, skip_lifton=True, quiet=True,
        )
        assert orthology_mod._validate_fai(Path(f"{paths_v2[g1_v2.file]}.fai"), paths_v2[g1_v2.file], genome=g1_v2)

    def test_large_genome_skips_mmi_and_completed_pairs_skip_indexing(self, tmp_path, monkeypatch):
        from aegis.genome import Genome
        import aegis.cli.orthology as orthology_mod

        fa1 = tmp_path / "g1.fa"
        fa2 = tmp_path / "g2.fa"
        fa1.write_text(">chr1\nACGTACGT\n")
        fa2.write_text(">chr1\nTGCATGCA\n")
        g1 = Genome("G1", str(fa1), quiet=True)
        g2 = Genome("G2", str(fa2), quiet=True)
        g2.size = orthology_mod.LIFTOFF_MAX_SINGLE_INDEX_SIZE + 1

        mmi_calls = []
        monkeypatch.setattr(orthology_mod.shutil, "which", lambda name: "/usr/bin/minimap2" if name == "minimap2" else None)
        monkeypatch.setattr(orthology_mod, "run_command", lambda cwd, cmd: mmi_calls.append(cmd))

        results_dir = tmp_path / "temp"
        tasks = [("A1", "A2", "a1.gff3", "a2.gff3", g1, g2)]
        paths = orthology_mod.prepare_isolated_genomes(
            genomes={g1.file: g1, g2.file: g2}, tasks=tasks, results_directory=results_dir,
            threads=1, skip_liftoff=False, skip_lifton=True, quiet=True,
        )
        assert Path(f"{paths[g1.file]}.fai").is_file()
        assert Path(f"{paths[g2.file]}.fai").is_file()
        assert mmi_calls == []
        assert not Path(f"{paths[g2.file]}.mmi").exists()

        # When overlaps TSV already exists on resume, indexing is skipped entirely
        results_dir2 = tmp_path / "temp_done"
        (results_dir2 / "liftoff").mkdir(parents=True)
        (results_dir2 / "liftoff" / "liftoff__A1__to__A2_overlaps.tsv").write_text("header\n")
        g2.size = 8
        paths2 = orthology_mod.prepare_isolated_genomes(
            genomes={g1.file: g1, g2.file: g2}, tasks=tasks, results_directory=results_dir2,
            threads=1, skip_liftoff=False, skip_lifton=True, quiet=True,
        )
        assert paths2[g1.file].is_file()
        assert not Path(f"{paths2[g1.file]}.fai").exists()
        assert mmi_calls == []

    def test_pairwise_orthology_uses_isolated_fastas_and_raises_on_lifton_oom(self, tmp_path, monkeypatch):
        import subprocess
        import pytest
        from aegis.genome import Genome
        import aegis.equivalence as eq_mod

        seq = ">chr1\n" + ("ATG" + "GCT" * 50 + "TAA") + ("A" * 200) + "\n"
        fa1 = tmp_path / "orig1.fa"
        fa2 = tmp_path / "orig2.fa"
        fa1.write_text(seq)
        fa2.write_text(seq)
        a1 = tmp_path / "a1.gff3"
        a2 = tmp_path / "a2.gff3"
        self._write_annot(a1, "G1")
        self._write_annot(a2, "H1")

        work = tmp_path / "temp"
        (work / "gffs").mkdir(parents=True)
        (work / "liftoff").mkdir()
        (work / "lifton").mkdir()
        (work / "genomes").mkdir()
        (work / "gffs" / "A1.gff3").write_text(a1.read_text())
        (work / "gffs" / "A1__for__lifton.gff3").write_text(a1.read_text())
        iso1 = work / "genomes" / "G1.fasta"
        iso2 = work / "genomes" / "G2.fasta"
        iso1.write_text(seq)
        iso2.write_text(seq)
        types_file = work / "types.txt"
        types_file.write_text("gene\nmRNA\nexon\nCDS\n")

        g1 = Genome("G1", str(fa1), quiet=True)
        g2 = Genome("G2", str(fa2), quiet=True)

        seen_cmds = []

        def fake_run_command(cwd, cmd):
            seen_cmds.append(cmd)
            if cmd[0] == "liftoff":
                out = Path(cmd[cmd.index("-o") + 1])
                out.write_text("##gff-version 3\n")
            elif cmd[0] == "lifton":
                raise subprocess.CalledProcessError(returncode=137, cmd=cmd)

        monkeypatch.setattr(eq_mod, "run_command", fake_run_command)

        with pytest.raises(RuntimeError, match="Out Of Memory.*LiftOn"):
            eq_mod.pairwise_orthology(
                annot1_name="A1", annot2_name="A2",
                annot1_file=str(a1), annot2_file=str(a2),
                genome1=g1, genome2=g2,
                working_directory=work, num_threads=1,
                types=str(types_file),
                skip_liftoff=False, skip_lifton=False,
                skip_mcscan=True, skip_blasts=True, skip_orthofinder=True,
                quiet=True,
                genome1_fasta=iso1, genome2_fasta=iso2,
            )

        assert seen_cmds[0][0] == "liftoff"
        assert seen_cmds[0][1] == str(iso2)
        assert seen_cmds[0][2] == str(iso1)
        assert seen_cmds[1][0] == "lifton"
        assert seen_cmds[1][-2] == str(iso2)
        assert seen_cmds[1][-1] == str(iso1)
        # Ensure LiftOn OOM did not write a fake empty GFF or overlaps TSV that would poison resume
        assert not (work / "lifton" / "A1__to__A2" / "lifton__A1__to__A2.gff3").exists()
        assert not (work / "lifton" / "lifton__A1__to__A2_overlaps.tsv").exists()

    def test_real_minimap2_preindex_atomic_and_valid(self, tmp_path):
        import shutil
        import pytest
        from aegis.genome import Genome
        import aegis.cli.orthology as orthology_mod

        if shutil.which("minimap2") is None:
            pytest.skip("minimap2 not installed")

        fa1 = tmp_path / "g1.fa"
        fa2 = tmp_path / "g2.fa"
        fa1.write_text(">chr1\n" + ("ACGTACGTACGT" * 20) + "\n")
        fa2.write_text(">chr1\n" + ("TGCATGCATGCA" * 20) + "\n")
        g1 = Genome("G1", str(fa1), quiet=True)
        g2 = Genome("G2", str(fa2), quiet=True)

        results_dir = tmp_path / "temp"
        tasks = [("A1", "A2", "a1.gff3", "a2.gff3", g1, g2)]
        paths = orthology_mod.prepare_isolated_genomes(
            genomes={g1.file: g1, g2.file: g2}, tasks=tasks,
            results_directory=results_dir, threads=1,
            skip_liftoff=False, skip_lifton=True, quiet=True,
        )
        mmi2 = Path(f"{paths[g2.file]}.mmi")
        assert orthology_mod._validate_mmi(mmi2, paths[g2.file])
        assert not (tmp_path / "g1.fa.fai").exists()
        assert not (tmp_path / "g2.fa.fai").exists()
        assert not (tmp_path / "g2.fa.mmi").exists()
