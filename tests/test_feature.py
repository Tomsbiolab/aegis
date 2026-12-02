"""
Tests for aegis.feature — the Feature base class.
"""

import pytest

# ============================================================
# __init__ and attribute parsing
# ============================================================

class TestFeatureInit:
    def test_basic_properties(self, make_feature):
        f = make_feature()
        assert f.id == "feat001"
        assert f.original_id == "feat001"
        assert f.ch == "chr1"
        assert f.source == "aegis"
        assert f.feature == "gene"
        assert f.strand == "+"
        assert f.start == 100
        assert f.end == 500

    def test_size_calculation(self, make_feature):
        f = make_feature(start=100, end=500)
        assert f.size == 401

    def test_names_parsed(self, make_feature):
        f = make_feature()
        assert "TestFeature" in f.names

    def test_aliases_parsed(self, make_feature):
        f = make_feature()
        assert "TF1" in f.aliases
        assert "TF2" in f.aliases

    def test_symbols_parsed(self, make_feature):
        f = make_feature()
        assert "TFS" in f.symbols

    def test_id_number_extraction(self, make_feature):
        f = make_feature(feature_id="gene123")
        assert f.id_number == 123
        assert f.original_id_number == 123

    def test_id_number_no_digits(self, make_feature):
        f = make_feature(feature_id="gene_abc")
        assert f.id_number is None

    def test_dict_and_list_attributes(self, make_feature):
        f = make_feature(feature_id="feat01", attributes={"Name": ["Test"]}, parents=["mRNA1"])
        # feature_id arg is used for self.id, dict is converted to attributes list
        assert f.id == "feat01"
        assert "mRNA1" in f.parents # type: ignore
        assert "Test" in f.names # type: ignore

    def test_string_identity_attributes_normalized_to_list(self, make_feature):
        f = make_feature(feature_id="feat01", attributes={"Name": "COX1", "Alias": "A1", "Symbol": "S1"})
        assert f.names == ["COX1"]
        assert f.aliases == ["A1"]
        assert f.symbols == ["S1"]
        gff_line = f.print_gff(names=True, aliases=True, symbols=True)
        assert "Name=COX1" in gff_line
        assert "Alias=A1" in gff_line
        assert "symbol=S1" in gff_line

    def test_misc_attributes_collected(self, make_feature):
        f = make_feature(feature_id="feat1", attributes={"Dbxref": "GeneID:12345", "custom": "value"})
        assert any("Dbxref" in a for a in f.misc_attributes)
        assert any("custom" in a for a in f.misc_attributes)

    def test_derived_state_attributes_not_read(self, make_feature):
        # Partial/start/stop status from NCBI or Liftoff is derived by AEGIS itself; liftover metrics are kept
        attributes = {
            "partial": "true", "start_range": ".,1000", "end_range": "2000,.",
            "missing_start_codon": "True", "missing_stop_codon": "True", "inframe_stop_codon": "False", "valid_ORF": "True",
            "coverage": "0.98", "matches_ref_protein": "True", "transl_except": "(pos:1105403..1105405%2Caa:Sec)",
        }
        f = make_feature(feature_id="feat1", attributes=attributes)
        keys = {a.split("=")[0] for a in f.misc_attributes}
        assert keys == {"coverage", "matches_ref_protein", "transl_except"}


# ============================================================
# Methods
# ============================================================

class TestFeatureMethods:
    def test_update_size(self, make_feature):
        f = make_feature(start=100, end=500)
        f.end = 600
        assert f.size == 501

    def test_print_gff_format(self, make_feature):
        f = make_feature(feature_id="feat001")
        gff_line = f.print_gff()
        assert gff_line.startswith("chr1\taegis\tgene\t100\t500")
        assert "ID=feat001" in gff_line
        assert gff_line.endswith("\n")

    def test_copy_is_independent(self, make_feature):
        f = make_feature()
        f2 = f.copy()
        f2.id = "changed"
        assert f.id == "feat001"

    def test_str(self, make_feature):
        f = make_feature()
        assert str(f) == "feat001"


# ============================================================
# Comparison operators
# ============================================================

class TestFeatureComparisons:
    def test_equal_features(self, make_feature):
        f1 = make_feature()
        f2 = make_feature()
        assert f1.identical(f2)

    def test_not_equal_different_id(self, make_feature):
        f1 = make_feature(feature_id="a")
        f2 = make_feature(feature_id="b")
        assert not (f1.identical(f2))

    def test_lt_by_start(self, make_feature):
        f1 = make_feature(start=100, end=500)
        f2 = make_feature(start=200, end=500)
        assert f1 < f2

    def test_lt_same_start_different_end(self, make_feature):
        f1 = make_feature(start=100, end=400)
        f2 = make_feature(start=100, end=500)
        assert f1 < f2

    def test_le(self, make_feature):
        f1 = make_feature(start=100, end=500)
        f2 = make_feature(start=100, end=500)
        assert f1 <= f2

    def test_equal_coordinates(self, make_feature):
        f1 = make_feature(start=100, end=500, ch="chr1")
        f2 = make_feature(start=100, end=500, ch="chr1")
        assert f1.equal_coordinates(f2)

    def test_not_equal_coordinates_different_chr(self, make_feature):
        f1 = make_feature(ch="chr1")
        f2 = make_feature(ch="chr2")
        assert not f1.equal_coordinates(f2)

    def test_equal_sequence_location(self, make_feature):
        f1 = make_feature(start=100, end=500, ch="chr1", strand="+")
        f2 = make_feature(start=100, end=500, ch="chr1", strand="+")
        assert f1.equal_sequence(f2)

    def test_not_equal_sequence_different_strand(self, make_feature):
        f1 = make_feature(strand="+")
        f2 = make_feature(strand="-")
        assert not f1.equal_sequence(f2)

    def test_colocated_ordering_is_consistent_and_hashable(self, make_exon):
        # BUG-31: explicit __gt__/__ge__ avoid @total_ordering contradicting <= without breaking hashing
        ea = make_exon(feature_id="e1", start=100, end=200)
        eb = make_exon(feature_id="e2", start=100, end=200)
        assert ea <= eb
        assert ea >= eb
        assert not (ea < eb)
        assert not (ea > eb)
        assert not (eb > ea)
        assert ea != eb
        assert len({ea, eb}) == 2

    def test_identical_checks_mro_slots_and_nested_containers(self, make_feature, make_exon, make_gene, make_transcript, make_CDS, make_CDS_segment):
        # BUG-31: Exon inherits all slots from Feature; Gene/Transcript/CDS compare nested containers & helper objects
        e1 = make_exon(feature_id="e1", ch="chr1", start=100, end=200, strand="+")
        e2 = make_exon(feature_id="e2", ch="chr2", start=500, end=900, strand="-")
        assert not e1.identical(e2)
        assert e1.identical(e1.copy())

        # Exact-type symmetry: Feature vs Exon
        f = make_feature(feature_id="e1", ch="chr1", feature="exon", start=100, end=200, strand="+")
        assert not f.identical(e1)
        assert not e1.identical(f)

        # Cloned Gene with nested Transcript, Exon, CDS, Protein, and FeatureQuality
        from aegis.misc_features import Protein
        g = make_gene(feature_id="g1", start=100, end=300)
        t = make_transcript(feature_id="t1", start=100, end=300)
        t.exons = [make_exon(feature_id="e1", start=100, end=300)]
        seg = make_CDS_segment("c1", start=100, end=108, phase=0)
        cds = make_CDS(segments=[seg], feature_id="c1")
        cds.protein = Protein(prot_id="c1.prot", sequence="MK*", chrom="chr1", start=100, end=108, readthrough="end", nuc_seq="ATGAAATAA", segments=((100, 108),))
        t.CDSs = {"c1": cds}
        g.transcripts = {"t1": t}
        _ = g.quality  # instantiate FeatureQuality with _feature back-reference

        g_copy = g.copy()
        assert g.identical(g_copy)

        g_copy.transcripts["t1"].CDSs["c1"].protein.seq = "MR*"
        assert not g.identical(g_copy)


# ============================================================
# GFF output
# ============================================================

class TestFeaturePrintGff:
    ATTRIBUTES = {"transl_except": "(pos:100..102%2Caa:Sec)", "transl_table": "2", "exception": "ribosomal slippage", "Dbxref": "GeneID:1", "Note": "x"}

    def test_clean_keeps_translation_attributes_on_CDS_rows(self, make_feature):
        line = make_feature(feature_id="c1", feature="CDS", attributes=self.ATTRIBUTES).print_gff(clean=True)
        attributes = line.strip().split("\t")[8].split(";")
        assert attributes == ["ID=c1", "transl_except=(pos:100..102%2Caa:Sec)", "transl_table=2", "exception=ribosomal slippage"]

    def test_clean_drops_everything_on_other_rows(self, make_feature):
        line = make_feature(feature_id="e1", feature="exon", attributes=self.ATTRIBUTES).print_gff(clean=True)
        assert line.strip().split("\t")[8] == "ID=e1"

    def test_not_clean_keeps_all(self, make_feature):
        line = make_feature(feature_id="c1", feature="CDS", attributes=self.ATTRIBUTES).print_gff(clean=False)
        assert "Dbxref=GeneID:1" in line and "Note=x" in line and "transl_table=2" in line


# ============================================================
# Quality attributes (extra GFF attributes)
# ============================================================

class TestFeatureQualityAttributes:
    def test_gene_attributes(self, make_gene):
        keys = [a.split("=")[0] for a in make_gene().quality.get_attributes()]
        assert "gene_masked_fraction" in keys
        assert "transcript_GC_content" in keys
        assert "CDS_GC_content" in keys

    def test_transcript_attributes(self, make_transcript):
        keys = [a.split("=")[0] for a in make_transcript().quality.get_attributes()]
        assert "transcript_masked_fraction" in keys
        assert "gene_masked_fraction" not in keys

    def test_CDS_attributes(self, make_CDS):
        keys = [a.split("=")[0] for a in make_CDS().quality.get_attributes()]
        assert "CDS_GC_content" in keys
        assert "transcript_masked_fraction" not in keys

    def test_gene_gff_with_extra_attributes(self, make_gene):
        line = make_gene(feature_id="gene001").print_gff(extra_attributes=True)
        assert "ID=gene001" in line
        assert "reliable_score=0" in line

    def test_calculate_masking_case_insensitive_and_zero_size(self, make_feature, monkeypatch):
        from aegis.feature import Feature

        class DummyScaffold:
            seq = "ACGTnnnnXXXX"

        class DummyGenome:
            name = "dummy"
            scaffolds = {"chr1": DummyScaffold()}

        monkeypatch.setattr(Feature, "_ACTIVE_HARD_GENOME", DummyGenome())

        f = make_feature(feature_id="f1", start=1, end=12)
        f.quality.calculate_masking()
        assert f.quality.masked_fraction == round(8 / 12, 2)

        f_empty = make_feature(feature_id="p0", feature="promoter", start=1, end=0)
        assert f_empty.size == 0
        f_empty.quality.calculate_masking()
        assert f_empty.quality.masked_fraction == 0
