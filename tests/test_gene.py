"""
Tests for aegis.gene — the Gene class.
"""

import pytest
from aegis.feature import Feature
from aegis.subfeatures import UTR

# ============================================================
# __init__
# ============================================================

class TestGeneInit:
    def test_inherits_feature_properties(self, make_gene):
        g = make_gene()
        assert g.id == "gene001"
        assert g.ch == "chr1"
        assert g.size == 1901  # (2000 - 100) + 1

    def test_pseudogene_flag(self, make_gene):
        g = make_gene(pseudogene=True)
        assert g.pseudogene is True

    def test_transposable_flag(self, make_gene):
        g = make_gene(transposable=True)
        assert g.transposable is True

    def test_transcripts_dict_initially_empty(self, make_gene):
        g = make_gene()
        assert isinstance(g.transcripts, dict)
        assert len(g.transcripts) == 0

    def test_coding_defaults(self, make_gene):
        g = make_gene()
        assert g.coding == 0
        assert g.noncoding == 0


# ============================================================
# rename
# ============================================================

class TestGeneRename:
    def test_rename_with_prefix(self, make_gene):
        """Gene.rename with a prefix generates: {prefix}{ch}g{count:0{digits}d}"""
        g = make_gene()
        g.rename(count=5, prefix="VIT")
        # Format: VIT + chr1 + g + 00005
        assert g.id == "VITchr1g00005"
        assert g.renamed is True

    def test_rename_with_prefix_and_chrom_label(self, make_gene):
        """The chromosome label replaces the chromosome name (e.g. chrMT for mitochondrial genes)."""
        g = make_gene()
        g.rename(count=5, prefix="VIT", chrom_label="chrMT")
        assert g.id == "VITchrMTg00005"

    def test_rename_with_prefix_and_suffix(self, make_gene):
        """Gene.rename with prefix+suffix generates: {prefix}{ch}g{count:0{digits}d}{sep}{suffix}"""
        g = make_gene()
        g.rename(count=3, prefix="VIT", suffix="v1")
        assert g.id == "VITchr1g00003_v1"
        assert g.renamed is True

    def test_rename_custom_digits(self, make_gene):
        g = make_gene()
        g.rename(count=1, digits=3, prefix="AT")
        assert g.id == "ATchr1g001"

    def test_rename_no_prefix_does_not_change_id(self, make_gene):
        """Without a prefix, rename doesn't change the id formatting."""
        g = make_gene()
        original_id = g.id
        g.rename(count=1)
        # Without prefix, the if-prefix branch is not entered
        assert g.id == original_id

    def test_rename_remove_point_suffix(self, make_gene):
        g = make_gene(feature_id="gene001.v2")
        g.rename(count=1, remove_point_suffix=True)
        assert "." not in g.id.split("g")[0]  # point suffix removed

    def test_rename_exons_and_utrs_unstranded_starts_at_one(self, make_gene, make_transcript, make_exon, make_CDS):
        g = make_gene(feature_id="g1", strand=".")
        t = make_transcript("t1", strand=".")
        t.exons = [
            make_exon("ex_a", 1, 100, strand="."),
            make_exon("ex_b", 200, 300, strand="."),
        ]
        c = make_CDS(feature_id="c1", strand=".")
        c.UTRs = [
            UTR("u_a", "chr1", "aegis", "UTR", ".", 1, 50, ".", ["t1"]),
            UTR("u_b", "chr1", "aegis", "UTR", ".", 250, 300, ".", ["t1"]),
        ]
        t.CDSs["c1"] = c
        g.transcripts["t1"] = t

        g.rename_exons()
        g.rename_utrs()

        assert [e.id for e in t.exons] == ["g1_e001", "g1_e002"]
        assert [u.id for u in c.UTRs] == ["g1_u001", "g1_u002"]

    def test_update_generated_exons_keeps_sibling_ids_and_survives_rename(self, make_gene, make_transcript, make_exon, make_CDS_segment):
        g = make_gene(feature_id="g1", start=1, end=500, strand="+")
        t1 = make_transcript("t1", start=1, end=300, strand="+")
        t1.exons = [
            make_exon("explicit_e1", 1, 100, strand="+"),
            make_exon("explicit_e2", 200, 300, strand="+"),
        ]
        t2 = make_transcript("t2", start=1, end=500, strand="+")
        t2.temp_CDSs = [
            make_CDS_segment("c2", start=1, end=100, strand="+"),
            make_CDS_segment("c2", start=400, end=500, strand="+"),
        ]
        t1.update(quiet=True)
        t2.update(quiet=True)
        assert t2.generated_exons is True

        g.transcripts = {"t1": t1, "t2": t2}
        g.update(quiet=True)

        assert t2.generated_exons is False
        assert [e.id for e in t1.exons] == ["explicit_e1", "explicit_e2"]
        assert [e.id for e in t2.exons] == ["explicit_e1", "g1_e001"]

        g.rename_exons(sep=".", digits=2)
        expected_t1 = [e.id for e in t1.exons]
        expected_t2 = [e.id for e in t2.exons]
        assert expected_t1 == ["g1.e01", "g1.e02"]
        assert expected_t2 == ["g1.e01", "g1.e03"]

        g.update(quiet=True)
        assert [e.id for e in t1.exons] == expected_t1
        assert [e.id for e in t2.exons] == expected_t2


# ============================================================
# obtain_base_id
# ============================================================

class TestGeneObtainBaseId:
    @pytest.mark.parametrize("gene_id, expected", [
        ("gene-LOC100263960", "LOC100263960"),
        ("gene_001", "001"),
        ("gene:AT1G00100", "AT1G00100"),
        ("gene.001", "001"),
        ("Vitvi01g00123_gene", "Vitvi01g00123"),
        ("AT1G00100-gene", "AT1G00100"),
        ("AT1G00100:gene", "AT1G00100"),
        ("AT1G00100.gene", "AT1G00100"),
        # Bare 'gene' with no separator is part of the ID and must stay intact
        ("gene001", "gene001"),
        ("gene10021-v1.0-hybrid", "gene10021-v1.0-hybrid"),
        ("mygene", "mygene"),
        ("AT1G00100", "AT1G00100"),
        # Never strip down to an empty string
        ("gene-", "gene-"),
        ("_gene", "_gene"),
    ])
    def test_base_id_only_strips_separated_gene_tag(self, make_gene, gene_id, expected):
        g = make_gene(feature_id=gene_id)
        assert g.base_id == expected

    def test_base_id_original_flag(self, make_gene):
        g = make_gene(feature_id="gene-001")
        assert g.base_id == "001"
        assert g.original_base_id == "001"

    def test_rename_strip_gene_tag_modes(self, make_gene):
        # Default (False): leaves ID intact
        g = make_gene(feature_id="gene-LOC1")
        g.rename(count=1, base_id_as_id=False)
        assert g.id == "gene-LOC1"
        assert g.renamed is False

        # True: strips only separated gene tags
        g1 = make_gene(feature_id="gene-LOC1")
        g1.rename(count=1, base_id_as_id=True)
        assert g1.id == "LOC1" and g1.renamed is True

        g2 = make_gene(feature_id="gene10021-v1.0-hybrid")
        g2.rename(count=1, base_id_as_id=True)
        assert g2.id == "gene10021-v1.0-hybrid" and g2.renamed is False

        # Explicit tags: strip only the requested tags
        g3 = make_gene(feature_id="gene:LOC2")
        g3.rename(count=1, base_id_as_id=("gene-", "gene:"))
        assert g3.id == "LOC2" and g3.renamed is True

        g4 = make_gene(feature_id="LOC3_gene")
        g4.rename(count=1, base_id_as_id=("gene-", "gene:"))
        assert g4.id == "LOC3_gene" and g4.renamed is False

        # Explicit bare tag escape hatch (e.g. legacy strawberry IDs)
        g5 = make_gene(feature_id="gene10021-v1.0-hybrid")
        g5.rename(count=1, base_id_as_id=("gene",))
        assert g5.id == "10021-v1.0-hybrid" and g5.renamed is True


# ============================================================
# sort_transcripts
# ============================================================

class TestGeneSortTranscripts:
    def test_sort_by_start(self, make_gene, make_transcript):
        g = make_gene(start=100, end=5000)
        g.transcripts["t2"] = make_transcript("t2", start=500, end=2000)
        g.transcripts["t1"] = make_transcript("t1", start=100, end=1500)
        g.sort_transcripts()
        ids = list(g.transcripts.keys())
        starts = [g.transcripts[k].start for k in ids]
        assert starts == sorted(starts)


# ============================================================
# clear_UTRs
# ============================================================

class TestGeneClearUTRs:
    def test_clear_utrs_delegates_to_transcripts(self, make_gene, make_transcript):
        g = make_gene()
        t = make_transcript()
        g.transcripts["t1"] = t
        g.clear_UTRs()
        assert t.temp_UTRs is None


# ============================================================
# __str__
# ============================================================

class TestGeneStr:
    def test_str_with_names(self, make_gene):
        """Gene.__str__ includes names/symbols if present."""
        g = make_gene()
        result = str(g)
        # Gene has Name=TestGene → names=['TestGene'], no symbols
        assert "gene001" in result
        assert "TestGene" in result

    def test_str_no_names_or_symbols(self, make_gene):
        g = make_gene(feature_id="gene001", attributes={"Name":[], "Symbol":[]})
        result = str(g)
        assert result == "gene001"


# ============================================================
# longer_CDS
# ============================================================

class TestGeneLongerCDS:
    def test_longer_cds_returns_none_without_main_transcripts(self, make_gene, make_transcript):
        """longer_CDS returns None when no main transcripts exist."""
        g1 = make_gene(feature_id="g1")
        g2 = make_gene(feature_id="g2")
        t1 = make_transcript("t1", start=100, end=1000)
        t2 = make_transcript("t2", start=100, end=2000)
        g1.transcripts["t1"] = t1
        g2.transcripts["t2"] = t2
        # No transcript has main=True, so it returns None
        result = g1.longer_CDS(g2)
        assert result is None


# ============================================================
# name_new_UTRs
# ============================================================

class TestGeneNameNewUTRs:
    @staticmethod
    def _gene(make_gene, make_transcript, make_CDS, utrs_per_transcript, strand="+"):
        # utrs_per_transcript: {transcript id: [(UTR id, start, end)]}
        g = make_gene(feature_id="g1", strand=strand)
        for t_id, utrs in utrs_per_transcript.items():
            t = make_transcript(t_id, strand=strand)
            c = make_CDS(feature_id=f"{t_id}_cds", strand=strand)
            c.UTRs = [UTR(u_id, "chr1", "aegis", "UTR", strand, start, end, ".", [t_id]) for u_id, start, end in utrs]
            t.CDSs[c.id] = c
            g.transcripts[t_id] = t
        return g

    @staticmethod
    def _new(g, t_ids):
        return [u for t_id in t_ids for c in g.transcripts[t_id].CDSs.values() for u in c.UTRs]

    @staticmethod
    def _ids(g):
        return {t.id: [u.id for c in t.CDSs.values() for u in c.UTRs] for t in g.transcripts.values()}

    def test_existing_ids_are_kept_and_shared_coordinates_reuse_them(self, make_gene, make_transcript, make_CDS):
        g = self._gene(make_gene, make_transcript, make_CDS, {
            "t1": [("my_utr", 100, 150)],
            "t2": [("t2_cds_u1", 100, 150), ("t2_cds_u2", 2000, 2100)],
            "t3": [("t3_cds_u1", 2000, 2100)],
        })
        g.name_new_UTRs(self._new(g, ["t2", "t3"]))
        assert self._ids(g) == {"t1": ["my_utr"], "t2": ["my_utr", "g1_u001"], "t3": ["g1_u001"]}

    def test_numbers_used_by_existing_ids_are_skipped(self, make_gene, make_transcript, make_CDS):
        g = self._gene(make_gene, make_transcript, make_CDS, {
            "t1": [("g1_u001", 100, 150)],
            "t2": [("t2_cds_u1", 120, 150), ("t2_cds_u2", 2000, 2100)],
        })
        g.name_new_UTRs(self._new(g, ["t2"]))
        assert self._ids(g)["t2"] == ["g1_u002", "g1_u003"]
        assert [u.id_number for u in self._new(g, ["t2"])] == [2, 3]

    def test_minus_strand_is_numbered_in_transcript_order(self, make_gene, make_transcript, make_CDS):
        g = self._gene(make_gene, make_transcript, make_CDS, {"t1": [("t1_cds_u1", 100, 150), ("t1_cds_u2", 2000, 2100)]}, strand="-")
        g.name_new_UTRs(self._new(g, ["t1"]))
        assert self._ids(g)["t1"] == ["g1_u002", "g1_u001"]


# ============================================================
# compare_protein_blast_hits
# ============================================================

class TestGeneCompareProteinBlastHits:
    def test_compare_protein_blast_hits_quiet(self, make_gene, make_transcript, capsys):
        g1 = make_gene(feature_id="g1")
        g2 = make_gene(feature_id="g2")
        t1 = make_transcript("t1", start=100, end=1000)
        t2 = make_transcript("t2", start=100, end=2000)
        g1.transcripts["t1"] = t1
        g2.transcripts["t2"] = t2

        res = g1.compare_protein_blast_hits(g2, source_priority=["sp"], quiet=True)
        assert res is None
        captured = capsys.readouterr()
        assert "Warning" not in captured.out

    def test_compare_protein_blast_hits_not_quiet(self, make_gene, make_transcript, capsys):
        g1 = make_gene(feature_id="g1")
        g2 = make_gene(feature_id="g2")
        t1 = make_transcript("t1", start=100, end=1000)
        t2 = make_transcript("t2", start=100, end=2000)
        g1.transcripts["t1"] = t1
        g2.transcripts["t2"] = t2

        res = g1.compare_protein_blast_hits(g2, source_priority=["sp"], quiet=False)
        assert res is None
        captured = capsys.readouterr()
        assert "Warning: g1 and g2 genes have no associated proteins." in captured.out


# ============================================================
# combine_transcripts
# ============================================================

class MockScaffold:
    def __init__(self, seq: str):
        self.seq = seq


class MockGenome:
    def __init__(self, seq_dict: dict[str, str]):
        self.name = "mock_genome"
        self.scaffolds = {k: MockScaffold(v) for k, v in seq_dict.items()}


class TestGeneCombineTranscripts:
    @pytest.fixture
    def setup_mock_genome(self):
        saved = Feature._ACTIVE_GENOME
        def _activate(seq: str, chrom: str = "chr1"):
            Feature._ACTIVE_GENOME = MockGenome({chrom: seq})
        yield _activate
        Feature._ACTIVE_GENOME = saved

    def test_combine_transcripts_orf_or_end_fallback(self, setup_mock_genome, make_gene, make_transcript, make_exon):
        # 30bp sequence without start/stop codons
        seq = "GGGGGGGGGGGGGGGGGGGGGGGGGGGGGG"
        setup_mock_genome(seq)

        g = make_gene(feature_id="g1", start=1, end=30, strand="+")
        t1 = make_transcript(feature_id="t1", start=1, end=20, strand="+")
        e1 = make_exon(feature_id="e1", start=1, end=20, strand="+")
        t1.exons = [e1]
        t1.main = True
        t1.coding = True

        t2 = make_transcript(feature_id="t2", start=10, end=30, strand="+")
        e2 = make_exon(feature_id="e2", start=10, end=30, strand="+")
        t2.exons = [e2]

        g.transcripts = {"t1": t1, "t2": t2}
        g.coding = True

        g.combine_transcripts(redetect_CDS=True, respect_non_coding=True, quiet=True)

        assert len(g.transcripts) == 1
        combined_t = list(g.transcripts.values())[0]
        assert combined_t.id == "g1_t001"
        assert combined_t.coding is True
        assert "g1_t001_CDS1" in combined_t.CDSs
        assert combined_t.CDSs["g1_t001_CDS1"].protein is not None
        assert combined_t.CDS_size == 30

    def test_combine_transcripts_spans_combined_exons(self, make_gene, make_transcript, make_exon):
        g = make_gene(feature_id="g1", start=1, end=100, strand="+")
        t1 = make_transcript(feature_id="t1", start=20, end=60, strand="+")
        t1.exons = [make_exon(feature_id="e1", start=20, end=60, strand="+")]
        t1.main = True
        t2 = make_transcript(feature_id="t2", start=1, end=100, strand="+")
        t2.exons = [make_exon(feature_id="e2", start=1, end=10, strand="+"), make_exon(feature_id="e3", start=80, end=100, strand="+")]
        g.transcripts = {"t1": t1, "t2": t2}

        g.combine_transcripts(quiet=True)

        combined_t = g.transcripts["g1_t001"]
        assert (combined_t.start, combined_t.end) == (1, 100)
