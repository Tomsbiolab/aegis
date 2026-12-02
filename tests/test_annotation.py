"""
Tests for aegis.annotation — parsing helpers and Annotation class.
"""

import os
import gzip
import warnings
import pytest
from pathlib import Path
import pytest
from aegis.gene import Gene

from aegis.transcript import Transcript

from aegis.annotation import Annotation
from aegis.genome import Genome, Scaffold
from aegis.utils.gtf_gff import parse_gtf_attributes, format_gff3_attributes, convert_gtf_to_gff3, detect_file_format
from aegis.utils.misc import read_file_with_fallback
from aegis.utils.genefunctions import sort_and_update_genes

TEST_DATA_DIR = Path(__file__).resolve().parent / "test_data"

# ============================================================
# read_file_with_fallback
# ============================================================

class TestReadFileWithFallback:
    GFF_LINE = "chr1\taegis\tgene\t1\t100\t.\t+\t.\tID=g1\n"

    def test_utf8_file(self, tmp_path):
        f = tmp_path / "test.gff3"
        f.write_text("##gff-version 3\n" + self.GFF_LINE.replace("g1", "gé1"), encoding="utf-8")
        assert read_file_with_fallback(str(f)) == "utf-8"

    def test_ascii_file_is_utf8(self, tmp_path):
        f = tmp_path / "ascii.gff3"
        f.write_text(self.GFF_LINE, encoding="ascii")
        assert read_file_with_fallback(str(f)) == "utf-8"

    def test_cp1252_file(self, tmp_path):
        f = tmp_path / "test_cp1252.gff3"
        f.write_bytes(("##gff-version 3\n" + self.GFF_LINE.replace("ID=g1", "ID=g1;Note=5\u20133")).encode("cp1252"))
        assert read_file_with_fallback(str(f)) == "cp1252"

    def test_latin1_is_the_last_resort(self, tmp_path):
        # 0x81 is undefined in cp1252
        f = tmp_path / "test_latin.gff3"
        f.write_bytes(self.GFF_LINE.encode("latin-1") + b"#\x81\n")
        assert read_file_with_fallback(str(f)) == "latin-1"

    @pytest.mark.parametrize("gz", [False, True])
    def test_byte_deep_into_the_file_is_found(self, tmp_path, gz):
        # As in Araport11: utf-8 for megabytes, then a cp1252 en dash
        content = ("##gff-version 3\n" + self.GFF_LINE * 40000).encode("utf-8") + "#Note=5\u20133\n".encode("cp1252")
        f = tmp_path / ("deep.gff3.gz" if gz else "deep.gff3")
        f.write_bytes(gzip.compress(content) if gz else content)
        assert len(content) > 1 << 20
        assert read_file_with_fallback(str(f)) == "cp1252"

    def test_nonexistent_file_raises(self, tmp_path):
        with pytest.raises(FileNotFoundError):
            read_file_with_fallback(str(tmp_path / "nonexistent.gff3"))

    def test_empty_file(self, tmp_path):
        f = tmp_path / "empty.gff3"
        f.write_text("")
        assert read_file_with_fallback(str(f)) == "utf-8"

    def test_annotation_loads_a_file_with_a_late_non_utf8_byte(self, tmp_path):
        rows = "".join(f"chr1\taegis\tgene\t{i * 10 + 1}\t{i * 10 + 5}\t.\t+\t.\tID=g{i}\n" for i in range(5000))
        f = tmp_path / "late.gff3"
        f.write_bytes(("##gff-version 3\n" + rows).encode("utf-8") + "chr1\taegis\tgene\t60001\t60005\t.\t+\t.\tID=last;Note=5\u20133\n".encode("cp1252"))
        annot = Annotation(str(f), quiet=True)
        assert len(annot.all_gene_ids) == 5001


# ============================================================
# detect_file_format
# ============================================================

class TestDetectFileFormat:
    def test_gff3_with_header(self):
        f = str(TEST_DATA_DIR / "input/annotation/detect_gff3_with_header.gff3")
        fmt = detect_file_format(f, "utf-8")
        assert fmt == "gff3"

    def test_gff3_without_header(self):
        f = str(TEST_DATA_DIR / "input/annotation/detect_gff3_without_header.gff3")
        fmt = detect_file_format(f, "utf-8")
        assert fmt == "gff3"

    def test_gtf_format(self):
        f = str(TEST_DATA_DIR / "input/annotation/detect_gtf.gtf")
        fmt = detect_file_format(f, "utf-8")
        assert fmt == "gtf"

    def test_gff3_with_comment_and_blank_lines(self):
        f = str(TEST_DATA_DIR / "input/annotation/detect_gff3_commented.gff3")
        fmt = detect_file_format(f, "utf-8")
        assert fmt == "gff3"

    def test_gtf_without_header(self):
        f = str(TEST_DATA_DIR / "input/annotation/detect_gtf_no_header.gtf")
        fmt = detect_file_format(f, "utf-8")
        assert fmt == "gtf"

    def test_gtf_keyless_attributes(self, keyless_attributes_gtf_file):
        fmt = detect_file_format(keyless_attributes_gtf_file, "utf-8")
        assert fmt == "gtf"


# ============================================================
# parse_gtf_attributes
# ============================================================

class TestParseGtfAttributes:
    def test_standard_gtf(self):
        attrs = parse_gtf_attributes('gene_id "GENE1"; transcript_id "T1";')
        assert attrs["gene_id"] == "GENE1"
        assert attrs["transcript_id"] == "T1"

    def test_empty_string(self):
        attrs = parse_gtf_attributes("")
        assert attrs == {}

    def test_single_attribute(self):
        attrs = parse_gtf_attributes('gene_id "ABC123";')
        assert attrs["gene_id"] == "ABC123"

    def test_multiple_attributes_with_spaces(self):
        attrs = parse_gtf_attributes(
            'gene_id "GENE1"; transcript_id "T1"; gene_name "My Gene"; exon_number "2";'
        )
        assert attrs["gene_id"] == "GENE1"
        assert attrs["gene_name"] == "My Gene"
        assert attrs["exon_number"] == "2"

    def test_trailing_whitespace(self):
        attrs = parse_gtf_attributes('gene_id "GENE1";  ')
        assert attrs["gene_id"] == "GENE1"

    def test_keyless_attribute_unquoted(self):
        attrs = parse_gtf_attributes("PITA_19277")
        assert attrs["id"] == "PITA_19277"

    def test_keyless_attribute_quoted(self):
        attrs = parse_gtf_attributes('"PITA_19277"')
        assert attrs["id"] == "PITA_19277"

    def test_keyless_attribute_custom_default_key(self):
        attrs = parse_gtf_attributes("PITA_19277", default_key="gene_id")
        assert attrs["gene_id"] == "PITA_19277"


# ============================================================
# format_gff3_attributes
# ============================================================

class TestFormatGff3Attributes:
    def test_gene_format(self):
        attrs = {"gene_id": "g1", "gene_name": "MyGene"}
        result = format_gff3_attributes(attrs, "gene")
        assert "ID=g1" in result
        assert "Name=MyGene" in result

    def test_transcript_format(self):
        attrs = {"transcript_id": "t1", "gene_id": "g1"}
        result = format_gff3_attributes(attrs, "mRNA")
        assert "ID=t1" in result
        assert "Parent=g1" in result

    def test_cds_format(self):
        attrs = {"transcript_id": "t1"}
        result = format_gff3_attributes(attrs, "CDS")
        assert "Parent=t1" in result

    def test_exon_with_number(self):
        attrs = {"transcript_id": "t1", "exon_number": "3"}
        result = format_gff3_attributes(attrs, "exon")
        assert "Parent=t1" in result
        assert "ID=t1_e3" in result

    def test_five_prime_utr_format(self):
        attrs = {"transcript_id": "t1"}
        result = format_gff3_attributes(attrs, "five_prime_utr")
        assert "Parent=t1" in result

    def test_three_prime_utr_format(self):
        attrs = {"transcript_id": "t1"}
        result = format_gff3_attributes(attrs, "three_prime_utr")
        assert "Parent=t1" in result


# ============================================================
# sort_and_update_genes
# ============================================================

class TestSortAndUpdateGenes:
    def test_sort_genes(self):
        g1 = Gene(False, False, "gB", "chr1", "aegis", "gene", "+", 500, 1000, ".")
        g2 = Gene(False, False, "gA", "chr1", "aegis", "gene", "+", 100, 400, ".")
        genes_dict = {"gB": g1, "gA": g2}
        ch, sorted_dict = sort_and_update_genes("chr1", genes_dict)
        assert ch == "chr1"
        ids = list(sorted_dict.keys())
        starts = [sorted_dict[k].start for k in ids]
        assert starts == sorted(starts)

    def test_sort_single_gene(self):
        g = Gene(False, False, "gX", "chr1", "aegis", "gene", "+", 100, 500, ".")
        ch, sorted_dict = sort_and_update_genes("chr1", {"gX": g})
        assert ch == "chr1"
        assert list(sorted_dict.keys()) == ["gX"]

    def test_sort_already_sorted(self):
        g1 = Gene(False, False, "g1", "chr1", "aegis", "gene", "+", 100, 300, ".")
        g2 = Gene(False, False, "g2", "chr1", "aegis", "gene", "+", 400, 600, ".")
        ch, sorted_dict = sort_and_update_genes("chr1", {"g1": g1, "g2": g2})
        assert list(sorted_dict.keys()) == ["g1", "g2"]


# ============================================================
# Annotation — integration with small GFF3
# ============================================================

class TestAnnotationSmallGFF3:
    def test_load_minimal_gff3(self, sample_gff3_file):
        annot = Annotation(sample_gff3_file, quiet=True)
        assert annot.name == "minimal"
        assert len(annot.all_gene_ids) == 1
        assert "gene1" in annot.all_gene_ids
        assert len(annot.all_transcript_ids) >= 1

    def test_chromosomes_loaded(self, sample_gff3_file):
        annot = Annotation(sample_gff3_file, quiet=True)
        assert "chr1" in annot.chrs

    def test_features_counted(self, sample_gff3_file):
        annot = Annotation(sample_gff3_file, quiet=True)
        assert "gene" in annot.features
        assert "mRNA" in annot.features

    def test_transcript_has_parent(self, sample_gff3_file):
        annot = Annotation(sample_gff3_file, quiet=True)
        gene = annot.chrs["chr1"]["gene1"]
        assert len(gene.transcripts) >= 1
        t = list(gene.transcripts.values())[0]
        assert "gene1" in t.parents # type: ignore

    def test_multi_gene_gff3(self, multi_gene_gff3_file):
        annot = Annotation(multi_gene_gff3_file, quiet=True)
        assert len(annot.all_gene_ids) == 2
        assert "geneA" in annot.all_gene_ids
        assert "geneB" in annot.all_gene_ids
        assert "chr1" in annot.chrs
        assert "chr2" in annot.chrs

    def test_create_gene_id(self, multi_gene_gff3_file):
        annot = Annotation(multi_gene_gff3_file, quiet=True)
        assert len(annot.all_gene_ids) == 2
        assert "geneA" in annot.all_gene_ids
        assert "geneB" in annot.all_gene_ids
        assert "chr1" in annot.chrs
        assert "chr2" in annot.chrs
        assert annot.chrs["chr2"]["geneB"].gene_id == None

        annot.create_featurecounts_ids()

        assert annot.chrs["chr2"]["geneB"].gene_id == "geneB"
        assert annot.chrs["chr2"]["geneB"].transcripts["mRNA_B"].gene_id == "geneB"
        assert annot.chrs["chr2"]["geneB"].transcripts["mRNA_B"].exons[0].gene_id == "geneB"

    def test_print_gff(self, multi_gene_gff3_file):
        annot = Annotation(multi_gene_gff3_file, quiet=True)
        output = annot.chrs["chr1"]["geneA"].print_gff()
        assert "geneA" in output
        assert "TF1" not in output
        output = annot.chrs["chr1"]["geneA"].print_gff(aliases=True, names=True, print_empty_attributes=True)
        assert "TF1" in output
        assert "TF2" in output

    def test_copy(self, sample_gff3_file):
        annot = Annotation(sample_gff3_file, quiet=True)
        annot2 = annot.copy()
        annot2.name = "changed"
        assert annot.name == "minimal"

    def test_feature_counts_include_subfeatures(self, sample_gff3_file):
        """Verify features dict counts exons, CDS, UTR types."""
        annot = Annotation(sample_gff3_file, quiet=True)
        assert "exon" in annot.features
        assert "CDS" in annot.features

        assert annot.features["exon"] >= 1
        assert annot.features["CDS"] >= 1

    def test_transcript_has_exons(self, sample_gff3_file):
        """Verify transcript objects have exon sub-features."""
        annot = Annotation(sample_gff3_file, quiet=True)
        gene = annot.chrs["chr1"]["gene1"]
        t = list(gene.transcripts.values())[0]
        assert len(t.exons) >= 2

    def test_transcript_has_cds(self, sample_gff3_file):
        """Verify transcript objects have CDS sub-features."""
        annot = Annotation(sample_gff3_file, quiet=True)
        gene = annot.chrs["chr1"]["gene1"]
        t = list(gene.transcripts.values())[0]
        assert len(t.CDSs) >= 1


# ============================================================
# Annotation — rich GFF3 (3 genes, alt transcripts, TE, NC)
# ============================================================

class TestAnnotationRichGFF3:
    def test_load_three_genes(self, rich_gff3_file):
        annot = Annotation(rich_gff3_file, quiet=True)
        assert len(annot.all_gene_ids) == 3
        assert "geneR1" in annot.all_gene_ids
        assert "geneR2" in annot.all_gene_ids
        assert "geneR3" in annot.all_gene_ids

    def test_two_chromosomes(self, rich_gff3_file):
        annot = Annotation(rich_gff3_file, quiet=True)
        assert "chr1" in annot.chrs
        assert "chr2" in annot.chrs

    def test_alternative_transcripts(self, rich_gff3_file):
        annot = Annotation(rich_gff3_file, quiet=True)
        gene = annot.chrs["chr1"]["geneR1"]
        assert len(gene.transcripts) == 2

    def test_noncoding_transcript_type(self, rich_gff3_file):
        annot = Annotation(rich_gff3_file, quiet=True)
        gene = annot.chrs["chr2"]["geneR3"]
        t = list(gene.transcripts.values())[0]
        assert t.feature == "lnc_RNA"


# ============================================================
# Annotation — slow integration test with real test_data
# ============================================================

class TestAnnotationRealData:
    def test_load_grapevine(self, test_data_dir):
        gff_path = str(test_data_dir / "input/annotation/grapevine_v5.1.gff3")
        if not os.path.exists(gff_path):
            pytest.skip("test_data not available")
        annot = Annotation(gff_path, quiet=True)
        assert len(annot.all_gene_ids) == 1820
        assert len(annot.chrs) == 1


# ============================================================
# convert_gtf_to_gff3
# ============================================================

class TestConvertGtfToGff3:
    def test_convert_gtf_basic(self, tmp_path):
        gtf_file = str(TEST_DATA_DIR / "input/annotation/convert_basic.gtf")
        gff_file = tmp_path / "test.gff3"

        convert_gtf_to_gff3(gtf_file, str(gff_file), "utf-8", quiet=True)

        gff_content = gff_file.read_text()
        # Verify headers and format
        assert "##gff-version 3" in gff_content
        assert "ID=GENE1" in gff_content
        assert "Parent=GENE1" in gff_content
        assert "ID=T1" in gff_content

    def test_convert_gtf_with_cds_and_exon(self, tmp_path):
        """convert_gtf_to_gff3 emits gene, transcript, AND subfeature lines"""
        gtf_file = str(TEST_DATA_DIR / "input/annotation/convert_cds.gtf")
        gff_file = tmp_path / "cds.gff3"
        convert_gtf_to_gff3(gtf_file, str(gff_file), "utf-8", quiet=True)
        gff_content = gff_file.read_text()
        assert "ID=G1" in gff_content
        assert "ID=T1" in gff_content
        # Subfeature lines should now be present
        lines = [l for l in gff_content.strip().split("\n") if not l.startswith("#")]
        features = [l.split("\t")[2] for l in lines]
        assert "exon" in features
        assert "CDS" in features

    def test_convert_gtf_exon_cds_only(self, tmp_path):
        """GTF with only exon/CDS rows should infer gene and transcript lines"""
        gtf_file = str(TEST_DATA_DIR / "input/annotation/convert_exon_cds_only.gtf")
        gff_file = tmp_path / "inferred.gff3"
        convert_gtf_to_gff3(gtf_file, str(gff_file), "utf-8", quiet=True)
        gff_content = gff_file.read_text()

        assert "##gff-version 3" in gff_content
        lines = [l for l in gff_content.strip().split("\n") if not l.startswith("#")]
        features = [l.split("\t")[2] for l in lines]

        assert "gene" in features
        assert "ID=g1" in gff_content

        assert "mRNA" in features
        assert "ID=t1" in gff_content
        assert "ID=t2" in gff_content

        assert "exon" in features
        assert "CDS" in features

    def test_convert_gtf_exon_cds_only_gene_boundaries(self, tmp_path):
        """Inferred gene boundaries should span all subfeatures"""
        gtf_file = str(TEST_DATA_DIR / "input/annotation/convert_exon_cds_only.gtf")
        gff_file = tmp_path / "bounds.gff3"
        convert_gtf_to_gff3(gtf_file, str(gff_file), "utf-8", quiet=True)
        lines = [l for l in gff_file.read_text().strip().split("\n") if not l.startswith("#")]
        gene_lines = [l for l in lines if l.split("\t")[2] == "gene"]
        assert len(gene_lines) == 1
        parts = gene_lines[0].split("\t")
        # Gene should span from earliest exon start to latest exon end
        assert int(parts[3]) == 100
        assert int(parts[4]) == 7400

    def test_annotation_from_exon_only_gtf(self, tmp_path):
        """Full integration: Annotation should load exon/CDS-only GTF correctly"""
        gtf_file = str(TEST_DATA_DIR / "input/annotation/convert_exon_cds_only.gtf")
        annot = Annotation(gtf_file, quiet=True)

        assert "g1" in annot.all_gene_ids

        assert "t1" in annot.all_transcript_ids
        assert "t2" in annot.all_transcript_ids
        
        gene = annot.chrs["chr1"]["g1"]
        assert len(gene.transcripts) == 2
        t_re = gene.transcripts["t1"]
        assert len(t_re.exons) == 5
        t_rf = gene.transcripts["t2"]
        assert len(t_rf.exons) == 3

    def test_convert_gtf_keyless_attributes(self, keyless_attributes_gtf_file, tmp_path):
        """GTF with bare/keyless attributes should convert to valid GFF3"""
        gff_file = tmp_path / "keyless.gff3"
        convert_gtf_to_gff3(keyless_attributes_gtf_file, str(gff_file), "utf-8", quiet=True)
        gff_content = gff_file.read_text()

        assert "##gff-version 3" in gff_content
        assert "ID=PITA_19277" in gff_content
        assert "Parent=PITA_19277" in gff_content
        assert "ID=PITA_36893" in gff_content
        assert "ID=PITA_43071" in gff_content


# ============================================================
# Testing Keyless Attributes GTF (e.g. GFACS output)
# ============================================================

class TestKeylessAttributesGtf:
    def test_load_keyless_attributes_gtf(self, keyless_attributes_gtf_file):
        """Full integration: Annotation should load GTF with keyless attributes directly"""
        annot = Annotation(keyless_attributes_gtf_file, quiet=True)

        expected_genes = {
            "PITA_19277", "PITA_36893", "PITA_43071",
            "PITA_31484", "PITA_22913", "PITA_43120", "PITA_19387"
        }
        assert set(annot.all_gene_ids.keys()) == expected_genes
        assert len(annot.chrs) == 7

        # Verify gene features and structure on super32
        gene_19277 = annot.chrs["super32"]["PITA_19277"]
        assert gene_19277.start == 267921
        assert gene_19277.end == 811217
        assert gene_19277.strand == "+"
        assert len(gene_19277.transcripts) == 1

        transcript = list(gene_19277.transcripts.values())[0]
        assert len(transcript.exons) == 9
        assert len(transcript.CDSs) == 1

    def test_keyless_attributes_roundtrip_export(self, keyless_attributes_gtf_file, tmp_path):
        """Verify exporting to GFF3 and reloading preserves all genes and structure"""
        annot = Annotation(keyless_attributes_gtf_file, quiet=True)
        annot.export.gff(output_dir=tmp_path, filename="keyless_exported.gff3", subfolder=False, quiet=True)

        reloaded = Annotation(str(tmp_path / "keyless_exported.gff3"), quiet=True)
        assert set(reloaded.all_gene_ids.keys()) == set(annot.all_gene_ids.keys())
        assert set(reloaded.chrs.keys()) == set(annot.chrs.keys())

    def test_keyless_attributes_subset(self, keyless_attributes_gtf_file):
        """Verify subsetting works as expected on keyless attributes annotations"""
        annot = Annotation(keyless_attributes_gtf_file, quiet=True)
        annot.subset(chosen_features=["super32"], no_gene_cap=True, quiet=True)
        assert len(annot.chrs) == 1
        assert "super32" in annot.chrs
        assert "PITA_19277" in annot.all_gene_ids


# ============================================================
# Annotation unique IDs
# ============================================================

class TestAnnotationUniqueIDs:
    def test_get_unique_gene_id(self, sample_gff3_file):
        annot = Annotation(sample_gff3_file, quiet=True)
        # Assuming sample has "gene1"
        annot.all_gene_ids = {"gene1": "chr1", "gene1_1": "chr2"}
        new_id = annot._get_unique_gene_id("gene1")
        assert new_id == "gene1_2"

        new_id2 = annot._get_unique_gene_id("gene2")
        assert new_id2 == "gene2"

    def test_get_unique_transcript_id(self, sample_gff3_file):
        annot = Annotation(sample_gff3_file, quiet=True)
        annot.all_transcript_ids = {"t1": ("chr1", "gene1"), "t1_1": ("chr2", "gene1_1")}
        new_id = annot._get_unique_transcript_id("t1")
        assert new_id == "t1_2"

    def test_get_unique_gene_id_no_collision(self, sample_gff3_file):
        annot = Annotation(sample_gff3_file, quiet=True)
        annot.all_gene_ids = {"geneX": "chr1"}
        # No collision for "geneY"
        assert annot._get_unique_gene_id("geneY") == "geneY"

    def test_get_unique_transcript_id_no_collision(self, sample_gff3_file):
        annot = Annotation(sample_gff3_file, quiet=True)
        annot.all_transcript_ids = {"tX": ("chr1", "gene1")}
        assert annot._get_unique_transcript_id("tY") == "tY"


# ============================================================
# Annotation marking functions
# ============================================================

class TestAnnotationMarkingFunctions:
    def test_mark_transposable_element_genes(self, multi_gene_gff3_file, tmp_path):
        annot = Annotation(multi_gene_gff3_file, quiet=True)
        te_file = tmp_path / "te_genes.txt"
        te_file.write_text("geneA\n")

        annot.mark_transposable_element_genes(str(te_file))
        assert annot.chrs["chr1"]["geneA"].transposable is True
        assert annot.chrs["chr2"]["geneB"].transposable is False

    def test_mark_rRNA_transcripts(self, multi_gene_gff3_file, tmp_path):
        annot = Annotation(multi_gene_gff3_file, quiet=True)
        tx_A = list(annot.chrs["chr1"]["geneA"].transcripts.values())[0]
        tx_A_id = tx_A.id

        rrna_file = tmp_path / "rrna.txt"
        rrna_file.write_text(f"{tx_A_id}\n")

        annot.mark_rRNA_transcripts(str(rrna_file), clean=False)
        assert tx_A.feature == "rRNA"
        tx_B = list(annot.chrs["chr2"]["geneB"].transcripts.values())[0]
        assert not tx_B.feature == "rRNA"

    def test_remove_other_mRNA_transcripts_from_rRNA_genes(self, sample_gff3_file):
        annot = Annotation(sample_gff3_file, quiet=True)
        gene1 = annot.chrs["chr1"]["gene1"]
        gene1.feature = "rRNA_gene"
        rrna_t = Transcript("rRNA1", "chr1", "aegis", "rRNA", "+", 10, 50, ".", ["gene1"])
        gene1.transcripts["rRNA1"] = rrna_t

        assert len(gene1.transcripts) == 2
        annot.remove_other_mRNA_transcripts_from_rRNA_genes()
        assert "mRNA1" not in gene1.transcripts
        assert "rRNA1" in gene1.transcripts

    def test_mark_te_file_with_missing_genes(self, multi_gene_gff3_file, tmp_path):
        """TE file with genes not in annotation should not crash."""
        annot = Annotation(multi_gene_gff3_file, quiet=True)
        te_file = tmp_path / "te_genes.txt"
        te_file.write_text("geneA\nnonexistent_gene\n")
        annot.mark_transposable_element_genes(str(te_file))
        assert annot.chrs["chr1"]["geneA"].transposable is True


# ============================================================
# Annotation — update, update_features
# ============================================================

class TestAnnotationUpdate:
    def test_update_refreshes_features(self, sample_gff3_file):
        annot = Annotation(sample_gff3_file, quiet=True)
        old_features = dict(annot.features)
        annot.update(quiet=True)
        # features dict should be non-empty and consistent after update
        assert "gene" in annot.features
        assert "mRNA" in annot.features
        assert annot.features["gene"] == old_features["gene"]

    def test_update_features_counts(self, rich_gff3_file):
        annot = Annotation(rich_gff3_file, quiet=True)
        annot.update_features(standardise=False, quiet=True)
        # Should count multiple feature types
        assert annot.features["gene"] == 3
        assert "exon" in annot.features


# ============================================================
# Annotation — sort_genes
# ============================================================

class TestAnnotationSortGenes:
    @staticmethod
    def _write_gff(tmp_path, name, lines):
        gff = tmp_path / name
        gff.write_text("##gff-version 3\n" + "".join("\t".join(l) + "\n" for l in lines))
        return str(gff)

    @staticmethod
    def _gene(g_id, start, end, transcripts):
        """transcripts: list of (t_id, t_start, t_end, [(e_start, e_end), ...])"""
        lines = [("chr1", "aegis", "gene", str(start), str(end), ".", "+", ".", f"ID={g_id}")]
        for t_id, t_start, t_end, exons in transcripts:
            lines.append(("chr1", "aegis", "mRNA", str(t_start), str(t_end), ".", "+", ".", f"ID={t_id};Parent={g_id}"))
            for n, (e_start, e_end) in enumerate(exons):
                lines.append(("chr1", "aegis", "exon", str(e_start), str(e_end), ".", "+", ".", f"ID={t_id}.e{n+1};Parent={t_id}"))
        return lines

    def _unsorted_with_alt_gff(self, tmp_path):
        lines = (
            self._gene("late", 8000, 9000, [("late.t1", 8000, 9000, [(8000, 9000)])])
            + self._gene("early", 1000, 2000, [("early.t1", 1000, 2000, [(1000, 2000)])])
            + self._gene("alt", 4000, 6500, [
                ("alt.t1", 4000, 5000, [(4000, 5000)]),
                ("alt.t2", 4000, 6500, [(4000, 4500), (6000, 6500)]),
            ])
        )
        return self._write_gff(tmp_path, "unsorted.gff3", lines)

    def test_genes_sorted_after_load(self, tmp_path):
        annot = Annotation(self._unsorted_with_alt_gff(tmp_path), quiet=True)
        assert list(annot.chrs["chr1"].keys()) == ["early", "alt", "late"]

    def test_update_sorts_genes_added_after_sorting(self, tmp_path):
        annot = Annotation(self._unsorted_with_alt_gff(tmp_path), quiet=True)
        annot.make_alternative_transcripts_into_genes(quiet=True)
        starts = [g.start for g in annot.chrs["chr1"].values()]
        assert len(starts) == 4
        assert starts == sorted(starts)

    @pytest.mark.parametrize("mode", ["none", "contain"])
    def test_alternative_transcripts_into_genes_trims_genes(self, tmp_path, mode):
        # The main transcript (longest exonic size) spans less than the alternative one
        lines = self._gene("g1", 4000, 7100, [
            ("g1.t1", 4000, 5000, [(4000, 5000)]),
            ("g1.t2", 4000, 7100, [(4000, 4100), (7000, 7100)]),
        ])
        annot = Annotation(self._write_gff(tmp_path, "alt.gff3", lines), quiet=True, coordinate_polishing=mode)
        assert annot.chrs["chr1"]["g1"].transcripts["g1.t1"].main

        annot.make_alternative_transcripts_into_genes(quiet=True)

        spans = sorted((g.start, g.end) for g in annot.chrs["chr1"].values())
        assert spans == [(4000, 5000), (4000, 7100)]
        for g in annot.chrs["chr1"].values():
            t = list(g.transcripts.values())[0]
            assert len(g.transcripts) == 1
            assert (g.start, g.end) == (t.start, t.end)
            assert g.id not in annot.warnings["gene_exceeds_transcripts"]

    def test_rename_ids_numbers_genes_by_position(self, tmp_path):
        annot = Annotation(self._unsorted_with_alt_gff(tmp_path), quiet=True)
        # Scramble gene order without going through update()
        annot.chrs["chr1"] = dict(reversed(list(annot.chrs["chr1"].items())))
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", UserWarning)
            annot.rename_ids(prefix="TST", quiet=True)
        genes = list(annot.chrs["chr1"].values())
        assert [g.original_id for g in genes] == ["early", "alt", "late"]
        assert [g.id for g in genes] == ["TSTchr1g00100", "TSTchr1g00200", "TSTchr1g00300"]

    def test_overlap_detection_sorts_genes(self, tmp_path):
        lines = (
            self._gene("gA", 1000, 2000, [("gA.t1", 1000, 2000, [(1000, 2000)])])
            + self._gene("gB", 1500, 3000, [("gB.t1", 1500, 3000, [(1500, 3000)])])
            + self._gene("gC", 9000, 9500, [("gC.t1", 9000, 9500, [(9000, 9500)])])
            + self._gene("gD", 1800, 2500, [("gD.t1", 1800, 2500, [(1800, 2500)])])
        )
        annot = Annotation(self._write_gff(tmp_path, "overlap.gff3", lines), quiet=True)
        # Unsorted order where the sweep would stop at gC before reaching gD
        genes = annot.chrs["chr1"]
        annot.chrs["chr1"] = {g_id: genes[g_id] for g_id in ["gA", "gB", "gC", "gD"]}
        annot.overlaps.detect(quiet=True)
        assert sorted(o.id for o in annot.chrs["chr1"]["gA"].overlaps["self"]) == ["gB", "gD"]
        assert annot.chrs["chr1"]["gC"].overlaps["self"] == []

    def test_transcripts_sorted_by_polished_coordinates(self, tmp_path):
        # tB's mRNA line starts before tA's, but its exons start after them
        lines = self._gene("g1", 1000, 6000, [
            ("tB", 1000, 6000, [(3000, 3500), (5000, 6000)]),
            ("tA", 2000, 4000, [(2000, 4000)]),
        ])
        gff = self._write_gff(tmp_path, "transcripts.gff3", lines)

        annot = Annotation(gff, quiet=True, coordinate_polishing="contain")
        g = annot.chrs["chr1"]["g1"]
        assert list(g.transcripts.keys()) == ["tA", "tB"]
        assert (g.transcripts["tB"].start, g.transcripts["tB"].end) == (3000, 6000)

        annot = Annotation(gff, quiet=True, coordinate_polishing="none")
        g = annot.chrs["chr1"]["g1"]
        assert list(g.transcripts.keys()) == ["tB", "tA"]

    def test_sort_genes_order(self, rich_gff3_file):
        annot = Annotation(rich_gff3_file, quiet=True)
        annot.sort_genes(processes=1, quiet=True)
        # chr1 has geneR1 (start=1000) and geneR2 (start=6000)
        gene_ids = list(annot.chrs["chr1"].keys())
        starts = [annot.chrs["chr1"][g].start for g in gene_ids]
        assert starts == sorted(starts)


# ============================================================
# Annotation — gene_count
# ============================================================

class TestAnnotationGeneCount:
    def test_gene_count_prints(self, multi_gene_gff3_file, capsys):
        annot = Annotation(multi_gene_gff3_file, quiet=True)
        annot.stats.gene_count()
        captured = capsys.readouterr()
        assert "2 gene objects" in captured.out
        assert "2 genes in all gene ids" in captured.out


# ============================================================
# Annotation — return_random_gene_ids
# ============================================================

class TestAnnotationReturnRandomGeneIds:
    def test_returns_correct_number(self, multi_gene_gff3_file):
        annot = Annotation(multi_gene_gff3_file, quiet=True)
        ids = annot.return_random_gene_ids(number=1, coding=False)
        assert len(ids) == 1
        assert ids[0] in annot.all_gene_ids

    def test_avoids_specified_ids(self, multi_gene_gff3_file):
        annot = Annotation(multi_gene_gff3_file, quiet=True)
        # Both genes should be in all_gene_ids; avoid one
        ids = annot.return_random_gene_ids(number=1, to_avoid=["geneA"], coding=False)
        assert "geneA" not in ids

    def test_returns_unique_ids(self, multi_gene_gff3_file):
        annot = Annotation(multi_gene_gff3_file, quiet=True)
        ids = annot.return_random_gene_ids(number=2, coding=False)
        assert len(ids) == 2
        assert len(set(ids)) == 2


# ============================================================
# Annotation — remove_genes
# ============================================================

class TestAnnotationRemoveGenes:
    def test_remove_single_gene(self, multi_gene_gff3_file):
        annot = Annotation(multi_gene_gff3_file, quiet=True)
        assert "geneA" in annot.all_gene_ids
        annot.remove_genes(to_remove={"geneA"}, quiet=True)
        assert "geneA" not in annot.all_gene_ids
        assert "geneA" not in annot.chrs.get("chr1", {})

    def test_remove_nonexistent_gene_warns(self, multi_gene_gff3_file):
        annot = Annotation(multi_gene_gff3_file, quiet=True)
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            annot.remove_genes(to_remove={"fake_gene"}, quiet=True)
            assert any("fake_gene" in str(warning.message) for warning in w)

    def test_remove_all_genes(self, multi_gene_gff3_file):
        annot = Annotation(multi_gene_gff3_file, quiet=True)
        annot.remove_genes(to_remove={"geneA", "geneB"}, quiet=True)
        assert len(annot.all_gene_ids) == 0

    def test_update_gene_and_transcript_list(self, multi_gene_gff3_file):
        annot = Annotation(multi_gene_gff3_file, quiet=True)
        # Manual manipulation then update
        annot.all_gene_ids = {}
        annot.all_transcript_ids = {}
        annot.update_gene_and_transcript_list(quiet=True)
        assert len(annot.all_gene_ids) == 2
        assert len(annot.all_transcript_ids) == 2


# ============================================================
# Annotation — remove_transcripts
# ============================================================

class TestAnnotationRemoveTranscripts:
    def test_remove_transcript_by_id(self, multi_gene_gff3_file):
        annot = Annotation(multi_gene_gff3_file, quiet=True)
        assert "mRNA_A" in annot.all_transcript_ids
        annot.remove_transcripts(to_remove={"mRNA_A"}, remove_genes_accordingly=True, quiet=True)
        # Removing the only transcript should also remove the parent gene
        assert "geneA" not in annot.all_gene_ids

    def test_remove_nonexistent_transcript_warns(self, multi_gene_gff3_file):
        annot = Annotation(multi_gene_gff3_file, quiet=True)
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            annot.remove_transcripts(to_remove={"fake_transcript"}, remove_genes_accordingly=True, quiet=False)
            assert any("fake_transcript" in str(warning.message) for warning in w)

    def test_remove_main_transcript_updates_gene_and_cleans_utr_parents(self, tmp_path):
        gff = tmp_path / "isoforms.gff3"
        gff.write_text(
            "##gff-version 3\n"
            "chr1\tt\tgene\t100\t1000\t.\t+\t.\tID=g1\n"
            "chr1\tt\tmRNA\t100\t1000\t.\t+\t.\tID=t1;Parent=g1\n"
            "chr1\tt\texon\t100\t300\t.\t+\t.\tID=e1;Parent=t1,t2\n"
            "chr1\tt\texon\t400\t1000\t.\t+\t.\tID=e2;Parent=t1\n"
            "chr1\tt\tCDS\t200\t300\t.\t+\t0\tID=c1;Parent=t1\n"
            "chr1\tt\tCDS\t400\t900\t.\t+\t1\tID=c1;Parent=t1\n"
            "chr1\tt\tmRNA\t100\t800\t.\t+\t.\tID=t2;Parent=g1\n"
            "chr1\tt\texon\t400\t800\t.\t+\t.\tID=e3;Parent=t2\n"
            "chr1\tt\tCDS\t200\t300\t.\t+\t0\tID=c2;Parent=t2\n"
            "chr1\tt\tCDS\t400\t700\t.\t+\t1\tID=c2;Parent=t2\n"
            "chr1\tt\tlnc_RNA\t100\t500\t.\t+\t.\tID=t3;Parent=g1\n"
            "chr1\tt\texon\t100\t500\t.\t+\t.\tID=e4;Parent=t3\n"
        )
        annot = Annotation(str(gff), quiet=True)
        g = annot.chrs["chr1"]["g1"]
        assert g.transcripts["t1"].main is True

        annot.remove_transcripts({"t1"}, quiet=True)
        assert g.transcripts["t2"].main is True
        assert g.coding is True and g.noncoding is True
        for c in g.transcripts["t2"].CDSs.values():
            for u in c.UTRs:
                assert "t1" not in u.parents

        annot.remove_transcripts({"t2"}, quiet=True)
        assert g.transcripts["t3"].main is True
        assert g.coding is False and g.noncoding is True


# ============================================================
# Annotation — remove_transcripts_with_no_exons
# ============================================================

class TestAnnotationRemoveTranscriptsWithNoExons:
    def test_removes_exon_less_transcript(self, sample_gff3_file):
        annot = Annotation(sample_gff3_file, quiet=True)
        gene = annot.chrs["chr1"]["gene1"]
        # Add a bogus transcript with no exons
        empty_t = Transcript("emptyT", "chr1", "aegis", "mRNA", "+", 100, 200, ".", ["gene1"])
        empty_t.exons = []
        gene.transcripts["emptyT"] = empty_t
        original_t_count = len(gene.transcripts)
        assert original_t_count >= 2

        found = annot._new_warnings_dict()
        annot.detect_transcripts_with_no_exons(remove_transcripts=True, remove_genes_accordingly=True, quiet=True, record_to=found)
        gene = annot.chrs["chr1"]["gene1"]
        assert "emptyT" not in gene.transcripts
        assert "emptyT" in found["transcript_with_no_exons"]
        assert "emptyT" not in annot.warnings["transcript_with_no_exons"]


# ============================================================
# Annotation — remove_exons_with_unmatched_strand
# ============================================================

class TestAnnotationRemoveExonsWithUnmatchedStrand:
    def test_removes_mismatched_strand_exon(self, sample_gff3_file):
        from aegis.subfeatures import Exon
        annot = Annotation(sample_gff3_file, quiet=True)
        gene = annot.chrs["chr1"]["gene1"]
        t = list(gene.transcripts.values())[0]
        assert t.strand == "+"

        # Add an exon on the wrong strand
        wrong_exon = Exon("wrongE", "chr1", "aegis", "exon", "-", 100, 200, ".", ["mRNA1"])
        t.exons.append(wrong_exon)
        original_count = len(t.exons)

        annot.remove_exons_with_unmatched_strand(quiet=True)
        t_after = list(annot.chrs["chr1"]["gene1"].transcripts.values())[0]
        assert len(t_after.exons) < original_count
        for e in t_after.exons:
            assert e.strand == t_after.strand


# ============================================================
# Annotation — remove_chromosomes
# ============================================================

class TestAnnotationRemoveChromosomes:
    def test_remove_chromosome(self, multi_gene_gff3_file):
        annot = Annotation(multi_gene_gff3_file, quiet=True)
        assert "chr2" in annot.chrs
        annot.remove_chromosomes(features_to_remove={"chr2"}, update=True, quiet=True)
        assert "chr2" not in annot.chrs
        assert "geneB" not in annot.all_gene_ids

    def test_remove_empty_set(self, multi_gene_gff3_file):
        annot = Annotation(multi_gene_gff3_file, quiet=True)
        orig_chrs = set(annot.chrs.keys())
        annot.remove_chromosomes(features_to_remove=set(), update=False, quiet=True)
        assert set(annot.chrs.keys()) == orig_chrs


# ============================================================
# Annotation — filter_by_rna_class
# ============================================================

class TestAnnotationFilterByRnaClass:
    def test_keep_only_mrna(self, rich_gff3_file):
        annot = Annotation(rich_gff3_file, quiet=True)
        # geneR1 has mRNA + lnc_RNA; geneR3 has lnc_RNA only
        annot.filter_by_rna_class(rna_classes=["mRNA"], remove_genes_accordingly=True, quiet=True)
        # geneR3 (lnc_RNA only) should have been removed
        assert "geneR3" not in annot.all_gene_ids
        # geneR1 should keep only the mRNA transcript
        gene = annot.chrs["chr1"]["geneR1"]
        for t in gene.transcripts.values():
            assert t.feature == "mRNA"

    def test_keep_lnc_rna(self, rich_gff3_file):
        annot = Annotation(rich_gff3_file, quiet=True)
        annot.filter_by_rna_class(rna_classes=["lnc_RNA"], remove_genes_accordingly=True, quiet=True)
        # geneR2 (mRNA only) should have been removed
        assert "geneR2" not in annot.all_gene_ids
        # geneR3 should still exist
        assert "geneR3" in annot.all_gene_ids


# ============================================================
# Annotation — correct_gene_transcript_and_subfeature_coordinates
# ============================================================

class TestInputWarnings:
    """Warnings describe the input annotation; recheck_warnings() describes the current object."""

    FLAWED = (
        "##gff-version 3\n"
        "chr1\taegis\tgene\t1000\t5000\t.\t+\t.\tID=g1\n"
        "chr1\taegis\tmRNA\t900\t5000\t.\t+\t.\tID=t1;Parent=g1\n"
        "chr1\taegis\texon\t1000\t2000\t.\t+\t.\tID=e1;Parent=t1\n"
        "chr1\taegis\texon\t3000\t5000\t.\t+\t.\tID=e2;Parent=t1\n"
        "chr1\taegis\tCDS\t1100\t2000\t.\t+\t0\tID=c1;Parent=t1\n"
        "chr1\taegis\tCDS\t3000\t5200\t.\t+\t0\tID=c1;Parent=t1\n"
    )
    EXPECTED = {
        "phase_mismatch_across_intron": {"c1"},
        "cds_exceeds_exon": {"c1"},
        "exon_transcript_boundary_mismatch": {"t1"},
        "transcript_exceeds_gene": {"t1"},
    }

    @staticmethod
    def _non_empty(w):
        return {k: v for k, v in w.items() if v}

    def _flawed(self, tmp_path):
        gff = tmp_path / "flawed.gff3"
        gff.write_text(self.FLAWED)
        return str(gff)

    @pytest.mark.parametrize("mode", ["none", "contain", "trim"])
    def test_warnings_independent_of_polishing_mode(self, tmp_path, mode):
        annot = Annotation(self._flawed(tmp_path), quiet=True, coordinate_polishing=mode)
        assert self._non_empty(annot.warnings) == self.EXPECTED

    def test_later_operations_do_not_change_warnings(self, tmp_path):
        annot = Annotation(self._flawed(tmp_path), quiet=True, coordinate_polishing="none")
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", UserWarning)
            annot.rename_ids(prefix="NEW", quiet=True)
        annot.update(quiet=True, coordinate_polishing="trim", recalculate_phases=True)
        annot.update(quiet=True)
        # No duplicates under new ids, no entries for states produced after loading
        assert self._non_empty(annot.warnings) == self.EXPECTED

    def test_recheck_reflects_object_state(self, tmp_path):
        annot = Annotation(self._flawed(tmp_path), quiet=True, coordinate_polishing="none")
        rechecked = annot.recheck_warnings()
        assert set(rechecked) == set(Annotation.RECHECKABLE_WARNING_KEYS)
        assert self._non_empty(rechecked) == self.EXPECTED

        annot.update(quiet=True, coordinate_polishing="contain", recalculate_phases=True)
        assert self._non_empty(annot.recheck_warnings()) == {}
        assert self._non_empty(annot.warnings) == self.EXPECTED

    def test_recheck_does_not_modify_object(self, tmp_path):
        annot = Annotation(self._flawed(tmp_path), quiet=True, coordinate_polishing="none")
        t = annot.chrs["chr1"]["g1"].transcripts["t1"]
        before = (annot.chrs["chr1"]["g1"].start, t.start, t.end, [(e.start, e.end) for e in t.exons])
        warnings_before = {k: set(v) for k, v in annot.warnings.items()}
        annot.recheck_warnings()
        assert (annot.chrs["chr1"]["g1"].start, t.start, t.end, [(e.start, e.end) for e in t.exons]) == before
        assert annot.warnings == warnings_before

    @staticmethod
    def _genome(tmp_path, scaffolds:dict[str, int]):
        fasta = tmp_path / "genome.fa"
        fasta.write_text("".join(f">{name}\n{'ACGT' * (size // 4)}\n" for name, size in scaffolds.items()))
        return Genome("gen", str(fasta), quiet=True)

    def test_genome_validation_recorded_at_load(self, tmp_path):
        gff = tmp_path / "beyond.gff3"
        gff.write_text(
            "##gff-version 3\n"
            "chr1\taegis\tgene\t1000\t3500\t.\t+\t.\tID=g1\n"
            "chr1\taegis\tmRNA\t1000\t3500\t.\t+\t.\tID=t1;Parent=g1\n"
            "chr1\taegis\texon\t1000\t3500\t.\t+\t.\tID=e1;Parent=t1\n"
            "chr9\taegis\tgene\t100\t200\t.\t+\t.\tID=g9\n"
            "chr9\taegis\tmRNA\t100\t200\t.\t+\t.\tID=t9;Parent=g9\n"
            "chr9\taegis\texon\t100\t200\t.\t+\t.\tID=e9;Parent=t9\n"
        )
        annot = Annotation(str(gff), genome=self._genome(tmp_path, {"chr1": 3000}), quiet=True)
        # Recorded without accessing genome_validation
        assert annot.warnings["feature_exceeds_scaffold_length"] == {"g1", "t1", "e1"}
        assert annot.warnings["chromosome_not_in_genome"] == {"chr9"}
        assert annot.genome_validation["out_of_bounds_features"] == ["g1"]

        validation = annot.genome_validation
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", UserWarning)
            annot.rename_ids(prefix="NEW", quiet=True)
        annot.update(quiet=True)
        # Input ids are kept and the validation is not recomputed
        assert annot.warnings["feature_exceeds_scaffold_length"] == {"g1", "t1", "e1"}
        assert annot.genome_validation is validation

    @pytest.mark.parametrize("mode", ["none", "contain", "trim"])
    def test_genome_validation_checks_subfeatures_on_input(self, tmp_path, mode):
        # Gene and mRNA lie within the scaffold, but an exon and the CDS run beyond it
        gff = tmp_path / "sub_beyond.gff3"
        gff.write_text(
            "##gff-version 3\n"
            "chr1\taegis\tgene\t1000\t2900\t.\t+\t.\tID=g1\n"
            "chr1\taegis\tmRNA\t1000\t2900\t.\t+\t.\tID=t1;Parent=g1\n"
            "chr1\taegis\texon\t1000\t1500\t.\t+\t.\tID=e1;Parent=t1\n"
            "chr1\taegis\texon\t2500\t3200\t.\t+\t.\tID=e2;Parent=t1\n"
            "chr1\taegis\tCDS\t1200\t1500\t.\t+\t0\tID=c1;Parent=t1\n"
            "chr1\taegis\tCDS\t2500\t3100\t.\t+\t0\tID=c1;Parent=t1\n"
        )
        annot = Annotation(str(gff), genome=self._genome(tmp_path, {"chr1": 3000}), quiet=True, coordinate_polishing=mode)
        # Same findings whatever the polishing does to the gene afterwards
        assert annot.warnings["feature_exceeds_scaffold_length"] == {"e2", "c1"}
        assert annot.genome_validation["out_of_bounds_features"] == ["g1"]

    def test_genome_validation_without_genome(self, sample_gff3_file):
        annot = Annotation(sample_gff3_file, quiet=True)
        assert annot.genome_validation["has_warning"] is False
        assert annot.warnings["feature_exceeds_scaffold_length"] == set()

    def test_remove_transcripts_does_not_record(self, sample_gff3_file):
        annot = Annotation(sample_gff3_file, quiet=True)
        annot.remove_transcripts({"mRNA1"}, remove_genes_accordingly=True, quiet=True)
        assert "gene1" not in annot.chrs["chr1"]
        assert "gene1" not in annot.warnings["gene_with_no_transcripts"]


class TestAnnotationCorrectCoordinates:
    def test_fix_transcript_extending_beyond_gene(self, sample_gff3_file):
        annot = Annotation(sample_gff3_file, quiet=True)
        gene = annot.chrs["chr1"]["gene1"]
        t = list(gene.transcripts.values())[0]

        # Make gene coordinates narrower than the transcript
        gene.start = 1500
        gene.end = 4000
        annot.correct_gene_transcript_and_subfeature_coordinates(quiet=True)
        # Gene should now match transcript boundaries
        assert gene.start <= t.start
        assert gene.end >= t.end

    def test_trim_gene_too_long(self, sample_gff3_file):
        annot = Annotation(sample_gff3_file, quiet=True)
        gene = annot.chrs["chr1"]["gene1"]
        # Make gene coordinates wider than all transcripts
        gene.start = 1
        gene.end = 50000
        annot.correct_gene_transcript_and_subfeature_coordinates(mode="trim", quiet=True)
        # Gene should have been trimmed to match transcript extent
        t = list(gene.transcripts.values())[0]
        assert gene.start == t.start
        assert gene.end == t.end
        assert "gene1" not in annot.recheck_warnings()["gene_exceeds_transcripts"]

    def test_contain_keeps_gene_too_long(self, sample_gff3_file):
        annot = Annotation(sample_gff3_file, quiet=True)
        gene = annot.chrs["chr1"]["gene1"]
        gene.start = 1
        gene.end = 50000
        annot.correct_gene_transcript_and_subfeature_coordinates(mode="contain", quiet=True)
        # Excess gene region is kept, and shows up when rechecking the object
        assert gene.start == 1
        assert gene.end == 50000
        assert "gene1" in annot.recheck_warnings()["gene_exceeds_transcripts"]
        # The input annotation had no such issue
        assert "gene1" not in annot.warnings["gene_exceeds_transcripts"]

    def test_contain_extends_gene_on_one_side_keeps_other(self, sample_gff3_file):
        annot = Annotation(sample_gff3_file, quiet=True)
        gene = annot.chrs["chr1"]["gene1"]
        t = list(gene.transcripts.values())[0]
        # Gene too short on the 5' side, too long on the 3' side
        gene.start = 1500
        gene.end = 8000
        annot.correct_gene_transcript_and_subfeature_coordinates(mode="contain", quiet=True)
        assert gene.start == t.start
        assert gene.end == 8000

    def test_none_leaves_coordinates_and_warns(self, sample_gff3_file):
        annot = Annotation(sample_gff3_file, quiet=True)
        gene = annot.chrs["chr1"]["gene1"]
        t = list(gene.transcripts.values())[0]
        gene.start = 1500
        gene.end = 8000
        found = annot._new_warnings_dict()
        annot.correct_gene_transcript_and_subfeature_coordinates(mode="none", quiet=True, record_to=found)
        assert gene.start == 1500
        assert gene.end == 8000
        assert t.id in found["transcript_exceeds_gene"]
        assert "gene1" in found["gene_exceeds_transcripts"]
        # Post-load checks never touch the input warnings
        assert t.id not in annot.warnings["transcript_exceeds_gene"]

    def test_correcting_modes_do_not_record(self, sample_gff3_file):
        annot = Annotation(sample_gff3_file, quiet=True)
        gene = annot.chrs["chr1"]["gene1"]
        gene.start = 1500
        gene.end = 8000
        found = annot._new_warnings_dict()
        annot.correct_gene_transcript_and_subfeature_coordinates(mode="trim", quiet=True, record_to=found)
        assert all(not v for v in found.values())

    def test_contain_extends_exons_to_cover_utrs(self, sample_gff3_file):
        annot = Annotation(sample_gff3_file, quiet=True)
        gene = annot.chrs["chr1"]["gene1"]
        t = list(gene.transcripts.values())[0]
        c = list(t.CDSs.values())[0]
        # Simulate read-in UTRs extending past the exons
        c.UTRs[0].start = 900
        c.UTRs[-1].end = 5200
        annot.correct_gene_transcript_and_subfeature_coordinates(mode="contain", quiet=True)
        assert t.exons[0].start == 900
        assert t.exons[-1].end == 5200
        assert (t.start, t.end) == (900, 5200)
        assert (gene.start, gene.end) == (900, 5200)

    def test_none_reports_utrs_exceeding_exons(self, sample_gff3_file):
        annot = Annotation(sample_gff3_file, quiet=True)
        t = list(annot.chrs["chr1"]["gene1"].transcripts.values())[0]
        u = list(t.CDSs.values())[0].UTRs[0]
        u.start = 900
        assert u.id in annot.recheck_warnings()["utr_exceeds_exon"]
        assert t.exons[0].start == 1000

    def test_inconsistencies_are_printed_as_counts(self, sample_gff3_file, capsys):
        annot = Annotation(sample_gff3_file, quiet=True)
        gene = annot.chrs["chr1"]["gene1"]
        gene.start = 1
        gene.end = 50000
        capsys.readouterr()
        annot.correct_gene_transcript_and_subfeature_coordinates(mode="none", quiet=False)
        annot.correct_gene_transcript_and_subfeature_coordinates(mode="trim", quiet=False)
        out = capsys.readouterr().out
        assert "Warning: 1 genes extend beyond their transcripts" in out
        assert "exports them in the 'gene_exceeds_transcripts' column" in out
        assert "1 genes extended beyond their transcripts and were trimmed to them" in out
        assert "gene1 extends beyond its transcripts" not in out

    def test_inconsistencies_are_listed_with_list_load_warnings(self, sample_gff3_file, capsys):
        annot = Annotation(sample_gff3_file, quiet=True, list_load_warnings=True)
        gene = annot.chrs["chr1"]["gene1"]
        gene.start = 1
        gene.end = 50000
        capsys.readouterr()
        annot.correct_gene_transcript_and_subfeature_coordinates(mode="none", quiet=False)
        out = capsys.readouterr().out
        assert "Warning: gene1 extends beyond its transcripts" in out
        assert "Warning: 1 genes extend beyond their transcripts" in out
        assert "aegis summary" not in out

    def test_invalid_mode(self, sample_gff3_file):
        annot = Annotation(sample_gff3_file, quiet=True)
        with pytest.raises(ValueError):
            annot.correct_gene_transcript_and_subfeature_coordinates(mode="bogus", quiet=True)
        with pytest.raises(ValueError):
            Annotation(sample_gff3_file, quiet=True, coordinate_polishing="bogus")

    def test_loading_respects_polishing_mode(self, tmp_path):
        gff = tmp_path / "long_gene.gff3"
        gff.write_text(
            "##gff-version 3\n"
            "chr1\taegis\tgene\t500\t6000\t.\t+\t.\tID=gene1\n"
            "chr1\taegis\tmRNA\t1000\t5000\t.\t+\t.\tID=mRNA1;Parent=gene1\n"
            "chr1\taegis\texon\t1000\t2000\t.\t+\t.\tID=exon1;Parent=mRNA1\n"
            "chr1\taegis\texon\t3000\t5000\t.\t+\t.\tID=exon2;Parent=mRNA1\n"
        )
        for mode, expected in [("none", (500, 6000)), ("contain", (500, 6000)), ("trim", (1000, 5000))]:
            annot = Annotation(str(gff), quiet=True, coordinate_polishing=mode)
            g = annot.chrs["chr1"]["gene1"]
            assert (g.start, g.end) == expected, mode

    def test_transcript_coordinates_follow_polishing_mode(self, tmp_path):
        gff = tmp_path / "long_transcript.gff3"
        gff.write_text(
            "##gff-version 3\n"
            "chr1\taegis\tgene\t900\t5000\t.\t+\t.\tID=gene1\n"
            "chr1\taegis\tmRNA\t900\t5000\t.\t+\t.\tID=mRNA1;Parent=gene1\n"
            "chr1\taegis\texon\t1000\t2000\t.\t+\t.\tID=exon1;Parent=mRNA1\n"
            "chr1\taegis\texon\t3000\t5000\t.\t+\t.\tID=exon2;Parent=mRNA1\n"
        )
        annot = Annotation(str(gff), quiet=True, coordinate_polishing="none")
        t = annot.chrs["chr1"]["gene1"].transcripts["mRNA1"]
        assert (t.start, t.end) == (900, 5000)
        assert "mRNA1" in annot.warnings["exon_transcript_boundary_mismatch"]

        annot = Annotation(str(gff), quiet=True, coordinate_polishing="contain")
        t = annot.chrs["chr1"]["gene1"].transcripts["mRNA1"]
        assert (t.start, t.end) == (1000, 5000)

    @pytest.mark.parametrize("mode", ["none", "contain", "trim"])
    def test_nested_CDS_segments_consistent_span(self, tmp_path, mode):
        gff = tmp_path / "nested_cds.gff3"
        gff.write_text(
            "##gff-version 3\n"
            "chr1\taegis\tgene\t1000\t5000\t.\t+\t.\tID=gene1\n"
            "chr1\taegis\tmRNA\t1000\t5000\t.\t+\t.\tID=mRNA1;Parent=gene1\n"
            "chr1\taegis\texon\t1000\t5000\t.\t+\t.\tID=exon1;Parent=mRNA1\n"
            "chr1\taegis\tCDS\t1200\t4000\t.\t+\t0\tID=CDS1;Parent=mRNA1\n"
            "chr1\taegis\tCDS\t1500\t1800\t.\t+\t0\tID=CDS1;Parent=mRNA1\n"
        )
        annot = Annotation(str(gff), quiet=True, collapse_CDSs=False, coordinate_polishing=mode)
        t = annot.chrs["chr1"]["gene1"].transcripts["mRNA1"]
        c = list(t.CDSs.values())[0]
        assert len(c.CDS_segments) == 2
        assert (c.start, c.end) == (1200, 4000)
        assert c.id not in annot.warnings["cds_segment_coordinate_mismatch"]
        assert [(u.start, u.end) for u in c.UTRs] == [(1000, 1199), (4001, 5000)]
        # Polisher and CDS.update agree, so the span is stable
        c.update()
        assert (c.start, c.end) == (1200, 4000)

    def test_nested_exons_use_latest_end(self, tmp_path):
        gff = tmp_path / "nested_exons.gff3"
        gff.write_text(
            "##gff-version 3\n"
            "chr1\taegis\tgene\t1000\t5000\t.\t+\t.\tID=gene1\n"
            "chr1\taegis\tmRNA\t1000\t5000\t.\t+\t.\tID=mRNA1;Parent=gene1\n"
            "chr1\taegis\texon\t1000\t5000\t.\t+\t.\tID=exon1;Parent=mRNA1\n"
            "chr1\taegis\texon\t2000\t3000\t.\t+\t.\tID=exon2;Parent=mRNA1\n"
        )
        annot = Annotation(str(gff), quiet=True, collapse_exons=False, coordinate_polishing="trim")
        g = annot.chrs["chr1"]["gene1"]
        t = g.transcripts["mRNA1"]
        # Sorted by start, the nested exon comes last but does not hold the latest end
        assert t.exons[-1].end == 3000
        assert (t.start, t.end) == (1000, 5000)
        assert (g.start, g.end) == (1000, 5000)
        assert "mRNA1" not in annot.warnings["exon_transcript_boundary_mismatch"]


# ============================================================
# Annotation — gene_list
# ============================================================

GENE_LENGTHS_GFF = (
    "##gff-version 3\n"
    "chr1\ttest\tgene\t1\t500\t.\t+\t.\tID=g1\n"
    "chr1\ttest\tmRNA\t1\t300\t.\t+\t.\tID=t1;Parent=g1\n"
    "chr1\ttest\texon\t1\t100\t.\t+\t.\tID=e1;Parent=t1\n"
    "chr1\ttest\texon\t201\t300\t.\t+\t.\tID=e2;Parent=t1\n"
    "chr1\ttest\tCDS\t50\t100\t.\t+\t0\tID=c1;Parent=t1\n"
    "chr1\ttest\tCDS\t201\t251\t.\t+\t0\tID=c1;Parent=t1\n"
    "chr1\ttest\tmRNA\t1\t500\t.\t+\t.\tID=t2;Parent=g1\n"
    "chr1\ttest\texon\t1\t150\t.\t+\t.\tID=e3;Parent=t2\n"
    "chr1\ttest\texon\t401\t500\t.\t+\t.\tID=e4;Parent=t2\n"
)


class TestGeneLengths:
    # Coding t1 (exons 1-100, 201-300) and non-coding t2 (exons 1-150, 401-500): the first exons overlap
    @staticmethod
    def _annotation(tmp_path):
        gff_file = tmp_path / "lengths.gff3"
        gff_file.write_text(GENE_LENGTHS_GFF)
        return Annotation(str(gff_file), quiet=True)

    def test_gene_lengths(self, tmp_path):
        g = self._annotation(tmp_path).chrs["chr1"]["g1"]
        assert g.genomic_span == g.size == 500
        assert g.exonic_size == 150 + 100 + 100
        assert g.coding_exonic_size == 200
        assert g.main_transcript_size == 200

    @pytest.mark.parametrize("length_type, column, value", [
        ("exonic", "exonic_length", "350"),
        ("coding_exonic", "coding_exonic_length", "200"),
        ("main_transcript", "main_transcript_length", "200"),
        ("span", "genomic_span", "500"),
    ])
    def test_gene_list_length_types(self, tmp_path, length_type, column, value):
        annot = self._annotation(tmp_path)
        annot.export.gene_list(output_dir=str(tmp_path), filename="genes.tsv", lengths=True, length_type=length_type, quiet=True)
        header, row = (tmp_path / "genes.tsv").read_text().splitlines()
        assert header.split("\t") == ["gene_id", column]
        assert row.split("\t") == ["g1", value]

    @pytest.mark.parametrize("length_type, span_fallback, values", [
        ("exonic", True, {"g1": "350", "g2": "100"}),
        ("exonic", False, {"g1": "350", "g2": "0"}),
        ("main_transcript", True, {"g1": "200", "g2": "100"}),
        ("coding_exonic", True, {"g1": "200", "g2": "100", "g3": "201"}),
        ("coding_exonic", False, {"g1": "200", "g2": "0", "g3": "0"}),
    ])
    def test_gene_list_span_fallback(self, tmp_path, capsys, length_type, span_fallback, values):
        # g2 has no transcripts and g3 is non-coding, so their lengths can be 0
        gff_file = tmp_path / "lengths.gff3"
        gff_file.write_text(
            GENE_LENGTHS_GFF
            + "chr1\ttest\tgene\t1001\t1100\t.\t+\t.\tID=g2\n"
            + "chr1\ttest\tgene\t2000\t2200\t.\t+\t.\tID=g3\n"
            + "chr1\ttest\tlnc_RNA\t2000\t2200\t.\t+\t.\tID=t3;Parent=g3\n"
            + "chr1\ttest\texon\t2000\t2200\t.\t+\t.\tID=e5;Parent=t3\n"
        )
        annot = Annotation(str(gff_file), quiet=True)
        capsys.readouterr()
        annot.export.gene_list(output_dir=str(tmp_path), filename="genes.tsv", lengths=True, length_type=length_type, span_fallback=span_fallback, quiet=True)
        rows = dict(line.split("\t") for line in (tmp_path / "genes.tsv").read_text().splitlines()[1:])
        assert {g: rows[g] for g in values} == values
        out = capsys.readouterr().out
        assert "span_fallback=False" in out if span_fallback else "span_fallback=True" in out

    def test_gene_list_rejects_unknown_length_type(self, tmp_path):
        with pytest.raises(ValueError, match="length_type"):
            self._annotation(tmp_path).export.gene_list(output_dir=str(tmp_path), lengths=True, length_type="cds", quiet=True)


class TestAnnotationGeneList:
    def test_gene_list_basic(self, multi_gene_gff3_file, tmp_path):
        annot = Annotation(multi_gene_gff3_file, quiet=True)
        annot.export.gene_list(output_dir=str(tmp_path))
        output_file = tmp_path / "multi_gene_genes.txt"
        assert output_file.exists()
        content = output_file.read_text()
        assert "gene_id" in content  # header
        assert "geneA" in content
        assert "geneB" in content

    def test_gene_list_with_coordinates(self, multi_gene_gff3_file, tmp_path):
        annot = Annotation(multi_gene_gff3_file, quiet=True)
        annot.export.gene_list(output_dir=str(tmp_path), coordinates=True)
        output_file = tmp_path / "multi_gene_genes.txt"
        content = output_file.read_text()
        assert "chromosome" in content
        assert "gene_start" in content
        assert "gene_end" in content

    def test_gene_list_with_lengths(self, multi_gene_gff3_file, tmp_path):
        annot = Annotation(multi_gene_gff3_file, quiet=True)
        annot.export.gene_list(output_dir=str(tmp_path), lengths=True)
        output_file = tmp_path / "multi_gene_genes.txt"
        content = output_file.read_text()
        assert "exonic_length" in content

    def test_gene_list_custom_output_file(self, multi_gene_gff3_file, tmp_path):
        annot = Annotation(multi_gene_gff3_file, quiet=True)
        annot.export.gene_list(output_dir=str(tmp_path), filename="custom_list.txt")
        output_file = tmp_path / "custom_list.txt"
        assert output_file.exists()

    def test_gene_list_skip_both_coding_and_noncoding(self, multi_gene_gff3_file, tmp_path, capsys):
        annot = Annotation(multi_gene_gff3_file, quiet=True)
        annot.export.gene_list(output_dir=str(tmp_path), skip_coding=True, skip_non_coding=True)
        captured = capsys.readouterr()
        assert "Warning" in captured.out


# ============================================================
# Annotation — transcript_list
# ============================================================

class TestAnnotationTranscriptList:
    def test_transcript_list_basic(self, multi_gene_gff3_file, tmp_path):
        annot = Annotation(multi_gene_gff3_file, quiet=True)
        annot.export.transcript_list(output_dir=str(tmp_path))
        output_file = tmp_path / "multi_gene_transcripts.txt"
        assert output_file.exists()
        content = output_file.read_text()
        assert "transcript_id" in content
        assert "mRNA_A" in content
        assert "mRNA_B" in content

    def test_transcript_list_with_coordinates(self, multi_gene_gff3_file, tmp_path):
        annot = Annotation(multi_gene_gff3_file, quiet=True)
        annot.export.transcript_list(output_dir=str(tmp_path), coordinates=True)
        output_file = tmp_path / "multi_gene_transcripts.txt"
        content = output_file.read_text()
        assert "transcript_start" in content
        assert "transcript_end" in content

    def test_transcript_list_skip_both(self, multi_gene_gff3_file, tmp_path, capsys):
        annot = Annotation(multi_gene_gff3_file, quiet=True)
        annot.export.transcript_list(output_dir=str(tmp_path), skip_coding=True, skip_non_coding=True)
        captured = capsys.readouterr()
        assert "Warning" in captured.out


# ============================================================
# Annotation — export_gff
# ============================================================

class TestAnnotationExportGff:
    def test_export_gff3(self, sample_gff3_file, tmp_path):
        annot = Annotation(sample_gff3_file, quiet=True)
        annot.export.gff(output_dir=str(tmp_path), subfolder=True, quiet=True)
        out_dir = tmp_path / "out_gffs"
        assert out_dir.exists()
        gff_files = list(out_dir.glob("*.gff3"))
        assert len(gff_files) >= 1
        content = gff_files[0].read_text()
        assert "##gff-version 3" in content
        assert "gene1" in content

    def test_export_gff3_just_genes(self, sample_gff3_file, tmp_path):
        annot = Annotation(sample_gff3_file, quiet=True)
        annot.export.gff(output_dir=str(tmp_path), just_genes=True, subfolder=True, quiet=True)
        out_dir = tmp_path / "out_gffs"
        gff_files = list(out_dir.glob("*.gff3"))
        content = gff_files[0].read_text()
        assert "gene1" in content
        # Should not have transcript-level features when just_genes=True
        lines = [l for l in content.strip().split("\n") if not l.startswith("#")]
        for line in lines:
            parts = line.split("\t")
            if len(parts) >= 3:
                assert parts[2] == "gene"

    def test_export_gff3_no_subfolder(self, sample_gff3_file, tmp_path):
        annot = Annotation(sample_gff3_file, quiet=True)
        annot.export.gff(output_dir=str(tmp_path), subfolder=False, quiet=True)
        gff_files = list(tmp_path.glob("*.gff3"))
        assert len(gff_files) >= 1


# ============================================================
# Annotation — export_gtf
# ============================================================

class TestAnnotationExportGtf:
    def test_export_gtf(self, sample_gff3_file, tmp_path):
        annot = Annotation(sample_gff3_file, quiet=True)
        annot.export.gtf(output_dir=str(tmp_path), subfolder=True, quiet=True)
        out_dir = tmp_path / "out_gtfs"
        assert out_dir.exists()
        gtf_files = list(out_dir.glob("*.gtf"))
        assert len(gtf_files) >= 1
        content = gtf_files[0].read_text()
        assert "#gtf-version 2.2" in content
        assert "gene1" in content
        assert "###" not in content

    def test_export_gtf_just_genes(self, sample_gff3_file, tmp_path):
        annot = Annotation(sample_gff3_file, quiet=True)
        annot.export.gtf(output_dir=str(tmp_path), just_genes=True, subfolder=True, quiet=True)
        out_dir = tmp_path / "out_gtfs"
        gtf_files = list(out_dir.glob("*.gtf"))
        content = gtf_files[0].read_text()
        lines = [l for l in content.strip().split("\n") if not l.startswith("#")]
        for line in lines:
            parts = line.split("\t")
            if len(parts) >= 3:
                assert parts[2] == "gene"

    def test_export_gtf_strict_2_2(self, sample_gff3_file, tmp_path):
        annot = Annotation(sample_gff3_file, quiet=True)
        annot.export.gtf(output_dir=str(tmp_path), subfolder=True, strict_gtf_2_2=True, UTRs=True, quiet=True)
        out_dir = tmp_path / "out_gtfs"
        gtf_files = list(out_dir.glob("*.gtf"))
        content = gtf_files[0].read_text()
        assert "###" not in content
        lines = [l for l in content.strip().split("\n") if not l.startswith("#")]
        features = [l.split("\t")[2] for l in lines if len(l.split("\t")) >= 3]
        # Strict GTF 2.2 should not have gene or transcript lines
        assert "gene" not in features
        assert "transcript" not in features
        # Features should only be exon, CDS, 5UTR, 3UTR, etc.
        assert "exon" in features or "CDS" in features
        for f in features:
            assert f in ("exon", "CDS", "5UTR", "3UTR", "start_codon", "stop_codon")


class TestPhaseWarnings:

    def test_phase_mismatch_across_intron_warning(self, tmp_path):
        # seg1: 1000..1099 (len 100), phase 0 -> leftover = 1. Expected seg2 phase = 2.
        # seg2: 2000..2099 (len 100), phase 0 (mismatch: (1 + 0) % 3 != 0 across intron)
        gff_content = (
            "##gff-version 3\n"
            "chr1\ttest\tgene\t1000\t2099\t.\t+\t.\tID=g1\n"
            "chr1\ttest\tmRNA\t1000\t2099\t.\t+\t.\tID=t1;Parent=g1\n"
            "chr1\ttest\texon\t1000\t1099\t.\t+\t.\tID=e1;Parent=t1\n"
            "chr1\ttest\texon\t2000\t2099\t.\t+\t.\tID=e2;Parent=t1\n"
            "chr1\ttest\tCDS\t1000\t1099\t.\t+\t0\tID=c1;Parent=t1\n"
            "chr1\ttest\tCDS\t2000\t2099\t.\t+\t0\tID=c1;Parent=t1\n"
        )
        gff_file = tmp_path / "mismatch.gff3"
        gff_file.write_text(gff_content)

        annot = Annotation(str(gff_file), quiet=True)
        assert len(annot.warnings["phase_mismatch_across_intron"]) == 1

    def test_recalculate_phases_resolves_mismatch(self, tmp_path):
        gff_content = (
            "##gff-version 3\n"
            "chr1\ttest\tgene\t1000\t2099\t.\t+\t.\tID=g1\n"
            "chr1\ttest\tmRNA\t1000\t2099\t.\t+\t.\tID=t1;Parent=g1\n"
            "chr1\ttest\texon\t1000\t1099\t.\t+\t.\tID=e1;Parent=t1\n"
            "chr1\ttest\texon\t2000\t2099\t.\t+\t.\tID=e2;Parent=t1\n"
            "chr1\ttest\tCDS\t1000\t1099\t.\t+\t0\tID=c1;Parent=t1\n"
            "chr1\ttest\tCDS\t2000\t2099\t.\t+\t0\tID=c1;Parent=t1\n"
        )
        gff_file = tmp_path / "mismatch.gff3"
        gff_file.write_text(gff_content)

        annot = Annotation(str(gff_file), quiet=True, recalculate_phases=True)
        cds = annot.chrs["chr1"]["g1"].transcripts["t1"].CDSs["c1"]
        assert cds.CDS_segments[1].phase == 2
        # The input mismatch is still recorded, while the resulting object is consistent
        assert annot.warnings["phase_mismatch_across_intron"] == {"c1"}
        assert annot.recheck_warnings()["phase_mismatch_across_intron"] == set()

    def test_phase_mismatch_not_cleared_by_later_updates(self, tmp_path):
        gff_content = (
            "##gff-version 3\n"
            "chr1\ttest\tgene\t1000\t2099\t.\t+\t.\tID=g1\n"
            "chr1\ttest\tmRNA\t1000\t2099\t.\t+\t.\tID=t1;Parent=g1\n"
            "chr1\ttest\texon\t1000\t1099\t.\t+\t.\tID=e1;Parent=t1\n"
            "chr1\ttest\texon\t2000\t2099\t.\t+\t.\tID=e2;Parent=t1\n"
            "chr1\ttest\tCDS\t1000\t1099\t.\t+\t0\tID=c1;Parent=t1\n"
            "chr1\ttest\tCDS\t2000\t2099\t.\t+\t0\tID=c1;Parent=t1\n"
        )
        gff_file = tmp_path / "mismatch.gff3"
        gff_file.write_text(gff_content)

        annot = Annotation(str(gff_file), quiet=True)
        annot.update(quiet=True, recalculate_phases=True)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", UserWarning)
            annot.rename_ids(prefix="NEW", quiet=True)
        annot.update(quiet=True)
        assert annot.warnings["phase_mismatch_across_intron"] == {"c1"}
        assert annot.recheck_warnings()["phase_mismatch_across_intron"] == set()

    def test_get_protein_qc_summary(self, tmp_path):
        gff_content = (
            "##gff-version 3\n"
            "chr1\ttest\tgene\t1000\t2099\t.\t+\t.\tID=g1\n"
            "chr1\ttest\tmRNA\t1000\t2099\t.\t+\t.\tID=t1;Parent=g1\n"
            "chr1\ttest\texon\t1000\t1099\t.\t+\t.\tID=e1;Parent=t1\n"
            "chr1\ttest\texon\t2000\t2099\t.\t+\t.\tID=e2;Parent=t1\n"
            "chr1\ttest\tCDS\t1000\t1099\t.\t+\t0\tID=c1;Parent=t1\n"
            "chr1\ttest\tCDS\t2000\t2099\t.\t+\t0\tID=c1;Parent=t1\n"
        )
        gff_file = tmp_path / "mismatch.gff3"
        gff_file.write_text(gff_content)

        annot = Annotation(str(gff_file), quiet=True)
        qc = annot.get_protein_qc_summary()
        assert qc["total_cds"] == 1
        assert qc["phase_mismatches"] == 1
        assert qc["frameshifted_cds"] == 1

    def test_protein_qc_summary_counts_tags(self, tmp_path):
        # t1: complete with a corrected +1 frameshift; t2: 3' partial with an internal stop
        seq = "ATGAAACTTTGACTAA" + "ATGTAAAAA"
        lines = [
            "##gff-version 3",
            f"chr1\ttest\tgene\t1\t{len(seq)}\t.\t+\t.\tID=g1",
            "chr1\ttest\tmRNA\t1\t16\t.\t+\t.\tID=t1;Parent=g1",
            "chr1\ttest\texon\t1\t16\t.\t+\t.\tID=e1;Parent=t1",
            "chr1\ttest\tCDS\t1\t10\t.\t+\t0\tID=c1;Parent=t1",
            "chr1\ttest\tCDS\t11\t16\t.\t+\t0\tID=c1;Parent=t1",
            f"chr1\ttest\tmRNA\t17\t{len(seq)}\t.\t+\t.\tID=t2;Parent=g1",
            f"chr1\ttest\texon\t17\t{len(seq)}\t.\t+\t.\tID=e2;Parent=t2",
            f"chr1\ttest\tCDS\t17\t{len(seq)}\t.\t+\t0\tID=c2;Parent=t2",
        ]
        gff_file = tmp_path / "qc.gff3"
        gff_file.write_text("\n".join(lines) + "\n")
        annot = Annotation(str(gff_file), genome=MockGenome({"chr1": seq}), quiet=True)
        qc = annot.get_protein_qc_summary()
        assert qc["total_proteins"] == 2
        assert (qc["complete_proteins"], qc["frameshifted_proteins"]) == (1, 1)
        assert (qc["partial_proteins"], qc["partial_5prime"], qc["partial_3prime"]) == (1, 0, 1)
        assert qc["truncated_proteins"] == 1


# ============================================================
# Annotation — rename_chromosomes
# ============================================================

class TestAnnotationRenameChromosomes:
    def test_rename_chromosome(self, multi_gene_gff3_file):
        annot = Annotation(multi_gene_gff3_file, quiet=True)
        equivalences = {"chr1": "scaffold_1", "chr2": "scaffold_2"}
        annot.rename_chromosomes(equivalences)
        assert "scaffold_1" in annot.chrs
        assert "scaffold_2" in annot.chrs
        assert "chr1" not in annot.chrs
        assert "chr2" not in annot.chrs
        # Verify nested gene chromosome updated
        gene = annot.chrs["scaffold_1"]["geneA"]
        assert gene.ch == "scaffold_1"

    def test_rename_updates_transcript_chromosome(self, multi_gene_gff3_file):
        annot = Annotation(multi_gene_gff3_file, quiet=True)
        equivalences = {"chr1": "sc1"}
        annot.rename_chromosomes(equivalences)
        gene = annot.chrs["sc1"]["geneA"]
        t = list(gene.transcripts.values())[0]
        assert t.ch == "sc1"

    def test_rename_nonexistent_chrom_is_noop(self, multi_gene_gff3_file):
        annot = Annotation(multi_gene_gff3_file, quiet=True)
        equivalences = {"chrX": "scaffoldX"}
        annot.rename_chromosomes(equivalences)
        # Original chromosomes should be untouched
        assert "chr1" in annot.chrs
        assert "chr2" in annot.chrs

    def test_rename_sets_confrenamed(self, multi_gene_gff3_file):
        annot = Annotation(multi_gene_gff3_file, quiet=True)
        equivalences = {"chr1": "scaffold_1"}
        annot.rename_chromosomes(equivalences)
        assert "confrenamed" in annot.tags

    def test_rename_updates_caches_mirnas_circular_and_header(self, tmp_path):
        gff = tmp_path / "mirna_circ.gff3"
        gff.write_text(
            "##gff-version 3\n"
            "##sequence-region chr1 1 5000\n"
            "##sequence-region chr2 1 3000\n"
            "chr1\tt\tregion\t1\t5000\t.\t+\t.\tID=reg1;Is_circular=true\n"
            "chr1\tt\tgene\t100\t500\t.\t+\t.\tID=g1\n"
            "chr1\tt\tmiRNA_primary_transcript\t100\t500\t.\t+\t.\tID=t1;Parent=g1\n"
            "chr1\tt\texon\t100\t500\t.\t+\t.\tID=e1;Parent=t1\n"
            "chr1\tt\tmiRNA\t200\t222\t.\t+\t.\tID=m1;Parent=t1\n"
            "chr2\tt\tgene\t100\t400\t.\t+\t.\tID=g2\n"
            "chr2\tt\tmRNA\t100\t400\t.\t+\t.\tID=t2;Parent=g2\n"
            "chr2\tt\texon\t100\t400\t.\t+\t.\tID=e2;Parent=t2\n"
        )
        annot = Annotation(str(gff), quiet=True, mitochondria_chroms=("chr1",), chloroplast_chroms=("chr2",))
        annot.all_protein_ids["p1"] = ("chr1", "g1", "t1", "c1")
        annot.rename_chromosomes({"chr1": "scaf_1", "chr2": "scaf_2"})

        assert annot.all_gene_ids == {"g1": "scaf_1", "g2": "scaf_2"}
        assert annot.all_transcript_ids == {"t1": ("scaf_1", "g1"), "t2": ("scaf_2", "g2")}
        assert annot.all_protein_ids == {"p1": ("scaf_1", "g1", "t1", "c1")}
        assert annot.chrs["scaf_1"]["g1"].transcripts["t1"].miRNAs[0].ch == "scaf_1"
        assert annot.circular_chromosomes == {"scaf_1"}
        assert annot.mitochondria_chroms == ("scaf_1",)
        assert annot.chloroplast_chroms == ("scaf_2",)
        assert "##sequence-region scaf_1 1 5000" in annot.gff_header
        assert "##sequence-region scaf_2 1 3000" in annot.gff_header
        assert not any("chr1" in h or "chr2" in h for h in annot.gff_header)


# ============================================================
# Annotation — feature tags round trip
# ============================================================

class TestFeatureTagsRoundTrip:
    # Feature tags name every export of an annotation, and are detected again from the gff file name when it is reloaded
    @staticmethod
    def _reload(annot, tmp_path):
        annot.export.gff(output_dir=str(tmp_path), quiet=True)
        gff_file, = tmp_path.glob("*.gff3")
        return Annotation(str(gff_file), quiet=True)

    def test_combined_is_a_feature_tag(self, multi_gene_gff3_file, tmp_path):
        annot = Annotation(multi_gene_gff3_file, quiet=True)
        annot.combine_transcripts(redetect_CDS=False, quiet=True)
        assert "combined" in annot.feature_tags
        assert "_combined" in annot.feature_suffix
        assert "combined" in self._reload(annot, tmp_path).feature_tags

    def test_minus_small_CDS_is_detected(self, multi_gene_gff3_file, tmp_path):
        annot = Annotation(multi_gene_gff3_file, quiet=True)
        annot.remove_genes_with_small_CDSs(CDS_threshold=10**9, quiet=True)
        assert "minus_small_CDS" in annot.feature_tags
        assert "minus_small_CDS" in self._reload(annot, tmp_path).feature_tags

    @pytest.mark.parametrize("pseudogene", [True, False])
    def test_minus_pseudogene_tags_are_detected(self, multi_gene_gff3_file, tmp_path, pseudogene):
        annot = Annotation(multi_gene_gff3_file, quiet=True)
        annot.chrs["chr1"]["geneA"].pseudogene = pseudogene
        if pseudogene:
            annot.remove_pseudogene_genes(quiet=True)
        else:
            annot.remove_non_pseudogene_genes(quiet=True)
        tag = "minus_pseudogene" if pseudogene else "minus_non_pseudogene"
        assert self._reload(annot, tmp_path).feature_tags == {tag}

    def test_tags_are_detected_from_the_file_name_only(self, multi_gene_gff3_file, tmp_path):
        for file_name in ("my_combined_runs/plain.gff3", "plain_combinedV2.gff3", "plain_dapfit.gff3"):
            path = tmp_path / file_name
            path.parent.mkdir(exist_ok=True)
            path.write_text(Path(multi_gene_gff3_file).read_text())
            annot = Annotation(str(path), quiet=True)
            assert annot.feature_tags == set()
            assert annot.tags & {"combined", "dapfit"} == ({"dapfit"} if "dapfit" in file_name else set())

    def test_reexport_does_not_repeat_tags(self, multi_gene_gff3_file, tmp_path):
        annot = Annotation(multi_gene_gff3_file, quiet=True)
        annot.combine_transcripts(redetect_CDS=False, quiet=True)
        reloaded = self._reload(annot, tmp_path / "first")
        first_name = next((tmp_path / "first").glob("*.gff3")).name
        reloaded.export.gff(output_dir=str(tmp_path / "second"), quiet=True)
        assert next((tmp_path / "second").glob("*.gff3")).name == first_name
        assert reloaded.feature_suffix == ""

    def test_fcounts_tag_follows_gene_id_attributes(self, multi_gene_gff3_file, tmp_path):
        annot = Annotation(multi_gene_gff3_file, quiet=True)
        annot.export.gff(output_dir=str(tmp_path / "first"), featurecountsID=True, quiet=True)
        fcounts_name = next((tmp_path / "first").glob("*.gff3")).name
        reloaded = Annotation(str(tmp_path / "first" / fcounts_name), quiet=True)
        reloaded.export.gff(output_dir=str(tmp_path / "second"), quiet=True)
        reloaded.export.gff(output_dir=str(tmp_path / "second"), just_genes=True, quiet=True)
        reloaded.export.gff(output_dir=str(tmp_path / "third"), featurecountsID=True, quiet=True)
        assert fcounts_name == "multi_gene_clean_fcounts.gff3"
        assert sorted(p.name for p in (tmp_path / "second").iterdir()) == ["multi_gene_clean.gff3", "multi_gene_clean_just_genes.gff3"]
        assert next((tmp_path / "third").glob("*.gff3")).name == fcounts_name

    def test_lists_are_named_by_the_tags_that_change_them(self, multi_gene_gff3_file, tmp_path):
        # Files with the same content get the same name, as across the passes of a pipeline renaming chromosomes
        annot = Annotation(multi_gene_gff3_file, quiet=True)
        annot.combine_transcripts(redetect_CDS=False, quiet=True)
        annot.rename_chromosomes({"chr1": "scaffold_1"})
        annot.rename_ids(quiet=True)
        export = annot.export
        export.gene_list(output_dir=str(tmp_path), lengths=True, quiet=True)
        export.gene_list(output_dir=str(tmp_path), lengths=True, length_type="main_transcript", quiet=True)
        export.gene_list(output_dir=str(tmp_path), coordinates=True, quiet=True)
        export.transcript_list(output_dir=str(tmp_path), quiet=True)
        assert sorted(p.name for p in tmp_path.iterdir()) == sorted([
            "multi_gene_full_renamed_ids_genes.txt",
            "multi_gene_combined_full_renamed_ids_genes.txt",
            "multi_gene_full_renamed_ids_confrenamed_genes.txt",
            "multi_gene_combined_full_renamed_ids_transcripts.txt",
        ])

    def test_contig_stats_are_named_by_renamed_chromosomes(self, multi_gene_gff3_file, tmp_path):
        annot = Annotation(multi_gene_gff3_file, quiet=True)
        annot.rename_chromosomes({"chr1": "scaffold_1"})
        annot.stats.update(output_dir=str(tmp_path), export=True, quiet=True)
        stats_files = {p.name for p in tmp_path.iterdir()}
        assert "multi_gene_confrenamed_contig_stats.tsv" in stats_files
        assert "multi_gene_basic_stats.csv" in stats_files

# ============================================================
# Annotation — clear_gene_names_and_symbols
# ============================================================

class TestAnnotationClearGeneNamesAndSymbols:
    def test_clear_names_and_symbols(self, multi_gene_gff3_file):
        annot = Annotation(multi_gene_gff3_file, quiet=True)
        # Pre-populate
        gene = annot.chrs["chr1"]["geneA"]
        gene.names = ["MyName"]
        gene.symbols = ["SYM"]

        annot.clear_gene_names_and_symbols()
        assert gene.names is None
        assert gene.symbols is None

        assert gene.aliases == ["TF1", "TF2"]

        annot.clear_aliases()

        assert gene.aliases is None        


# ============================================================
# Annotation — remove_TE_genes
# ============================================================

class TestAnnotationRemoveTEGenes:
    def test_remove_te_genes(self, multi_gene_gff3_file, tmp_path):
        annot = Annotation(multi_gene_gff3_file, quiet=True)
        # Mark one gene as TE
        annot.chrs["chr1"]["geneA"].transposable = True
        annot.remove_TE_genes(quiet=True)
        assert "geneA" not in annot.all_gene_ids
        assert "geneB" in annot.all_gene_ids
        assert "minus_TE" in annot.feature_tags

    def test_remove_te_genes_none_marked(self, multi_gene_gff3_file):
        annot = Annotation(multi_gene_gff3_file, quiet=True)
        annot.remove_TE_genes(quiet=True)
        # Nothing marked, so nothing removed
        assert len(annot.all_gene_ids) == 2
        assert "minus_TE" not in annot.feature_tags


# ============================================================
# Annotation — remove_non_coding_genes_and_transcripts
# ============================================================

class TestAnnotationRemoveNonCodingGenes:
    def test_remove_noncoding_gene(self, rich_gff3_file):
        annot = Annotation(rich_gff3_file, quiet=True)
        # geneR3 is noncoding (lnc_RNA only, no CDS)
        annot.remove_non_coding_genes_and_transcripts(quiet=True)
        assert "geneR3" not in annot.all_gene_ids
        # geneR1 and geneR2 should remain (they have coding transcripts)
        assert "geneR1" in annot.all_gene_ids
        assert "geneR2" in annot.all_gene_ids


# ============================================================
# Annotation — remove_coding_genes_and_transcripts
# ============================================================

class TestAnnotationRemoveCodingGenes:
    def test_remove_coding_gene(self, rich_gff3_file):
        annot = Annotation(rich_gff3_file, quiet=True)
        annot.remove_coding_genes_and_transcripts(quiet=True)
        # Pure coding genes should be removed
        assert "geneR2" not in annot.all_gene_ids
        # geneR3 (noncoding) should remain
        assert "geneR3" in annot.all_gene_ids

    def test_mixed_gene_filters_clean_parents_atypicals_and_preserve_pure_genes(self, tmp_path):
        gff = tmp_path / "mixed_coding.gff3"
        gff.write_text(
            "##gff-version 3\n"
            "chr1\tt\tgene\t100\t500\t.\t+\t.\tID=g_mix\n"
            "chr1\tt\tmRNA\t100\t500\t.\t+\t.\tID=t_cod;Parent=g_mix\n"
            "chr1\tt\texon\t100\t500\t.\t+\t.\tID=e_shared;Parent=t_cod,t_nc\n"
            "chr1\tt\tCDS\t150\t450\t.\t+\t0\tID=c_cod;Parent=t_cod\n"
            "chr1\tt\tprotein\t150\t450\t.\t+\t.\tID=p_cod;Derives_from=t_cod\n"
            "chr1\tt\tlnc_RNA\t100\t500\t.\t+\t.\tID=t_nc;Parent=g_mix\n"
            "chr1\tt\tgene\t700\t900\t.\t+\t.\tID=g_pure_cod\n"
            "chr1\tt\tmRNA\t700\t900\t.\t+\t.\tID=t_pc;Parent=g_pure_cod\n"
            "chr1\tt\texon\t700\t900\t.\t+\t.\tID=e_pc;Parent=t_pc\n"
            "chr1\tt\tCDS\t700\t900\t.\t+\t0\tID=c_pc;Parent=t_pc\n"
            "chr1\tt\tgene\t1100\t1300\t.\t+\t.\tID=g_pure_nc\n"
            "chr1\tt\tlnc_RNA\t1100\t1300\t.\t+\t.\tID=t_pnc;Parent=g_pure_nc\n"
            "chr1\tt\texon\t1100\t1300\t.\t+\t.\tID=e_pnc;Parent=t_pnc\n"
        )

        # Removing coding genes & transcripts cleans shared exon parents, all_transcript_ids, and atypical proteins
        a1 = Annotation(str(gff), quiet=True)
        a1.remove_coding_genes_and_transcripts(quiet=True)
        assert "t_cod" not in a1.all_transcript_ids
        assert "g_pure_cod" not in a1.all_gene_ids
        assert [e.parents for e in a1.chrs["chr1"]["g_mix"].transcripts["t_nc"].exons] == [["t_nc"]]
        assert a1.atypical_features == []

        # Removing non-coding genes & transcripts cleans shared exon parents and all_transcript_ids
        a2 = Annotation(str(gff), quiet=True)
        a2.remove_non_coding_genes_and_transcripts(quiet=True)
        assert "t_nc" not in a2.all_transcript_ids
        assert "g_pure_nc" not in a2.all_gene_ids
        assert [e.parents for e in a2.chrs["chr1"]["g_mix"].transcripts["t_cod"].exons] == [["t_cod"]]
        assert len(a2.atypical_features) == 1

        # Direct calls only affect mixed genes, never emptying pure genes
        a3 = Annotation(str(gff), quiet=True)
        a3.remove_coding_transcripts_from_non_coding_genes(update=False, quiet=True)
        assert list(a3.chrs["chr1"]["g_pure_cod"].transcripts) == ["t_pc"]
        assert list(a3.chrs["chr1"]["g_mix"].transcripts) == ["t_nc"]

        a4 = Annotation(str(gff), quiet=True)
        a4.remove_non_coding_transcripts_from_coding_genes(update=False, quiet=True)
        assert list(a4.chrs["chr1"]["g_pure_nc"].transcripts) == ["t_pnc"]
        assert list(a4.chrs["chr1"]["g_mix"].transcripts) == ["t_cod"]


# ============================================================
# Annotation — remove_pseudogene_genes & remove_non_pseudogene_genes
# ============================================================

class TestAnnotationRemovePseudogenes:
    def test_remove_pseudogenes(self, pseudogene_gff3_file, rich_gff3_file, tmp_path):
        combined = tmp_path / "combined.gff3"
        with open(combined, "w") as out:
            with open(rich_gff3_file) as f1:
                out.write(f1.read())
            with open(pseudogene_gff3_file) as f2:
                for line in f2:
                    if not line.startswith("#"):
                        out.write(line)
        
        annot = Annotation(str(combined), quiet=True)
        assert "gene_ps1" in annot.all_gene_ids
        assert "geneR1" in annot.all_gene_ids

        annot.remove_pseudogene_genes(quiet=True)
        assert "gene_ps1" not in annot.all_gene_ids
        assert "geneR1" in annot.all_gene_ids

    def test_remove_non_pseudogenes(self, pseudogene_gff3_file, rich_gff3_file, tmp_path):
        combined = tmp_path / "combined.gff3"
        with open(combined, "w") as out:
            with open(rich_gff3_file) as f1:
                out.write(f1.read())
            with open(pseudogene_gff3_file) as f2:
                for line in f2:
                    if not line.startswith("#"):
                        out.write(line)
        
        annot = Annotation(str(combined), quiet=True)
        annot.remove_non_pseudogene_genes(quiet=True)
        assert "gene_ps1" in annot.all_gene_ids
        assert "geneR1" not in annot.all_gene_ids
        assert "geneR2" not in annot.all_gene_ids


# ============================================================
# Annotation — clear_sequences
# ============================================================

class TestAnnotationClearSequences:
    def test_contains_no_proteins_initially(self, sample_gff3_file):
        annot = Annotation(sample_gff3_file, quiet=True)

        assert annot.contains_protein_sequences is False

    def test_clear_protein_flag(self, sample_gff3_file):
        annot = Annotation(sample_gff3_file, quiet=True)
        annot.contains_protein_sequences = True
        annot.clear_proteins()

        assert annot.contains_protein_sequences is False

# ============================================================
# Annotation — copy (deeper tests)
# ============================================================

class TestAnnotationCopyDeep:
    def test_copy_independence(self, sample_gff3_file):
        annot = Annotation(sample_gff3_file, quiet=True)
        annot2 = annot.copy()
        # Mutation in copy must not affect original
        annot2.chrs["chr1"]["gene1"].start = 9999
        assert annot.chrs["chr1"]["gene1"].start != 9999

    def test_copy_preserves_gene_ids(self, multi_gene_gff3_file):
        annot = Annotation(multi_gene_gff3_file, quiet=True)
        annot2 = annot.copy()
        assert set(annot2.all_gene_ids.keys()) == set(annot.all_gene_ids.keys())

    def test_copy_preserves_chromosomes(self, multi_gene_gff3_file):
        annot = Annotation(multi_gene_gff3_file, quiet=True)
        annot2 = annot.copy()
        assert set(annot2.chrs.keys()) == set(annot.chrs.keys())


# ============================================================
# Annotation — remove_genes_with_no_transcripts
# ============================================================

class TestAnnotationRemoveGenesWithNoTranscripts:
    def test_removes_empty_gene(self, sample_gff3_file):
        from aegis.gene import Gene
        annot = Annotation(sample_gff3_file, quiet=True)
        # Add a gene with no transcripts
        empty_gene = Gene(False, False, "emptyG", "chr1", "aegis", "gene", "+", 100, 200, ".")
        annot.chrs["chr1"]["emptyG"] = empty_gene
        annot.all_gene_ids["emptyG"] = "chr1"

        assert "emptyG" in annot.recheck_warnings()["gene_with_no_transcripts"]
        annot.detect_genes_with_no_transcripts(remove=True, quiet=True)
        assert "emptyG" not in annot.chrs["chr1"]
        assert "emptyG" not in annot.warnings["gene_with_no_transcripts"]
        assert annot.recheck_warnings()["gene_with_no_transcripts"] == set()

    def test_keeps_gene_with_transcripts(self, sample_gff3_file):
        annot = Annotation(sample_gff3_file, quiet=True)
        annot.detect_genes_with_no_transcripts(remove=True, quiet=True)
        # gene1 has transcripts, so it should remain
        assert "gene1" in annot.chrs["chr1"]


# ============================================================
# Annotation — remove_genes_without_symbols
# ============================================================

class TestAnnotationRemoveGenesWithoutSymbols:
    def test_removes_genes_with_empty_symbols(self, multi_gene_gff3_file):
        annot = Annotation(multi_gene_gff3_file, quiet=True)
        # All genes start without symbols, so all should be removed
        annot.remove_genes_without_symbols(quiet=True)
        assert len(annot.all_gene_ids) == 0

    def test_keeps_genes_with_symbols(self, multi_gene_gff3_file):
        annot = Annotation(multi_gene_gff3_file, quiet=True)
        annot.chrs["chr1"]["geneA"].symbols = ["SYM1"]
        annot.remove_genes_without_symbols(quiet=True)
        assert "geneA" in annot.all_gene_ids
        assert "geneB" not in annot.all_gene_ids


# ============================================================
# Annotation — rework_CDSs (generate CDS from exon-only GFF3)
# ============================================================

class TestAnnotationReworkCDSs:
    """Load genome and exon-only Arabidopsis mRNA GFF3, run rework_CDSs,
    and verify the generated CDS segments match expected values."""

    @pytest.fixture
    def reworked_annotation(self):
        from aegis.genome import Genome
        genome = Genome(
            "ara_genome",
            str(TEST_DATA_DIR / "input/fasta/arabidopsis_tair10.fasta"),
            quiet=True,
        )
        annot = Annotation(
            str(TEST_DATA_DIR / "input/annotation/arabidopsis_generate_cds_mRNA.gff3"),
            "ara_annotation",
            quiet=True,
            genome=genome,
        )
        annot.rework_CDSs(quiet=True, coding_ratio_threshold=0.65)
        return annot

    def test_all_transcripts_have_cds(self, reworked_annotation):
        """After rework_CDSs every mRNA transcript should be coding."""
        annot = reworked_annotation
        gene = annot.chrs["Chr4"]["AT4G00050"]
        for t in gene.transcripts.values():
            assert len(t.CDSs) == 1

    def test_generated_cds_segments(self, reworked_annotation):
        """Verify every CDS segment matches the expected coordinates,
        phase, ID and parent — grouped by transcript."""
        annot = reworked_annotation
        gene = annot.chrs["Chr4"]["AT4G00050"]

        # Expected CDS segments keyed by transcript ID
        expected = {
            "AT4G00050.1": [
                ("Chr4", "Araport11", 17863, 17954, "+", 0, "AT4G00050.1_CDS001", "AT4G00050.1"),
                ("Chr4", "Araport11", 18030, 18513, "+", 1, "AT4G00050.1_CDS001", "AT4G00050.1"),
                ("Chr4", "Araport11", 18600, 18692, "+", 0, "AT4G00050.1_CDS001", "AT4G00050.1"),
                ("Chr4", "Araport11", 18805, 18870, "+", 0, "AT4G00050.1_CDS001", "AT4G00050.1"),
                ("Chr4", "Araport11", 19296, 19673, "+", 0, "AT4G00050.1_CDS001", "AT4G00050.1"),
                ("Chr4", "Araport11", 19762, 19848, "+", 0, "AT4G00050.1_CDS001", "AT4G00050.1"),
            ],
            "AT4G00050.3": [
                ("Chr4", "Araport11", 17863, 17954, "+", 0, "AT4G00050.3_CDS001", "AT4G00050.3"),
                ("Chr4", "Araport11", 18030, 18513, "+", 1, "AT4G00050.3_CDS001", "AT4G00050.3"),
                ("Chr4", "Araport11", 18600, 18692, "+", 0, "AT4G00050.3_CDS001", "AT4G00050.3"),
                ("Chr4", "Araport11", 18805, 18870, "+", 0, "AT4G00050.3_CDS001", "AT4G00050.3"),
                ("Chr4", "Araport11", 19296, 19715, "+", 0, "AT4G00050.3_CDS001", "AT4G00050.3"),
            ],
            "AT4G00050.2": [
                ("Chr4", "Araport11", 18244, 18513, "+", 0, "AT4G00050.2_CDS001", "AT4G00050.2"),
                ("Chr4", "Araport11", 18600, 18692, "+", 0, "AT4G00050.2_CDS001", "AT4G00050.2"),
                ("Chr4", "Araport11", 18805, 18870, "+", 0, "AT4G00050.2_CDS001", "AT4G00050.2"),
                ("Chr4", "Araport11", 19296, 19673, "+", 0, "AT4G00050.2_CDS001", "AT4G00050.2"),
                ("Chr4", "Araport11", 19762, 19848, "+", 0, "AT4G00050.2_CDS001", "AT4G00050.2"),
            ],
        }

        for t_id, expected_segments in expected.items():

            t = gene.transcripts[t_id]

            # Collect all CDS segments across all CDS objects in the transcript
            actual_segments = []
            for cds in t.CDSs.values():
                for seg in cds.CDS_segments:
                    actual_segments.append((
                        seg.ch,
                        seg.source,
                        seg.start,
                        seg.end,
                        seg.strand,
                        seg.phase,
                        seg.id,
                        seg.parents[0],
                    ))

            print(actual_segments)

            print(expected_segments)

            assert len(actual_segments) == len(expected_segments)

            for i, (act, exp) in enumerate(zip(actual_segments, expected_segments)):
                assert act == exp


# ============================================================
# Edge-case GFF3 tests
# ============================================================

# ---- 1. Exon-only (no CDS/UTR) ----

class TestExonOnlyGFF3:
    """exons with no gene or mRNA"""

    def test_gene_and_transcript_loaded(self, exon_only_gff3_file):
        annot = Annotation(exon_only_gff3_file, quiet=True)
        assert "mRNA_eo1_gene" in annot.all_gene_ids
        assert "mRNA_eo1" in annot.all_transcript_ids

    def test_gene_coordinates(self, exon_only_gff3_file):
        annot = Annotation(exon_only_gff3_file, quiet=True)
        g = annot.chrs["chr1"]["mRNA_eo1_gene"]
        coords = (g.start, g.end)
        assert coords == (1000, 5000)


# ---- 2. CDS-only ----

class TestCDSOnlyGFF3:
    """Gene→mRNA→CDS with no explicit exons"""

    def test_transcript_is_coding(self, cds_only_gff3_file):
        annot = Annotation(cds_only_gff3_file, quiet=True)
        t = annot.chrs["chr1"]["gene_co1"].transcripts["mRNA_co1"]
        assert t.coding is True

    def test_one_cds_with_three_segments(self, cds_only_gff3_file):
        annot = Annotation(cds_only_gff3_file, quiet=True)
        t = annot.chrs["chr1"]["gene_co1"].transcripts["mRNA_co1"]
        assert len(t.CDSs) == 1
        cds = list(t.CDSs.values())[0]
        assert len(cds.CDS_segments) == 3

    def test_exons_auto_generated_from_cds(self, cds_only_gff3_file):
        """When no exons are provided, aegis reconstructs them from CDS segments"""
        annot = Annotation(cds_only_gff3_file, quiet=True)
        t = annot.chrs["chr1"]["gene_co1"].transcripts["mRNA_co1"]
        assert len(t.exons) == 3

    def test_auto_exon_coordinates_match_cds(self, cds_only_gff3_file):
        annot = Annotation(cds_only_gff3_file, quiet=True)
        t = annot.chrs["chr1"]["gene_co1"].transcripts["mRNA_co1"]
        coords = [(e.start, e.end) for e in t.exons]
        assert coords == [(1200, 2000), (3000, 3800), (4200, 4800)]

    def test_two_introns_generated(self, cds_only_gff3_file):
        annot = Annotation(cds_only_gff3_file, quiet=True)
        t = annot.chrs["chr1"]["gene_co1"].transcripts["mRNA_co1"]
        annot.generate_introns()
        assert len(t.introns) == 2 # type: ignore

    def test_gene_coordinates_trimmed(self, cds_only_gff3_file):
        """In trim mode, gene coordinates are trimmed to match the actual subfeature span"""
        annot = Annotation(cds_only_gff3_file, quiet=True, coordinate_polishing="trim")
        g = annot.chrs["chr1"]["gene_co1"]
        assert g.start == 1200
        assert g.end == 4800

    def test_gene_coordinates_contained(self, cds_only_gff3_file):
        """In contain mode, the gene keeps its excess region beyond the transcript"""
        annot = Annotation(cds_only_gff3_file, quiet=True, coordinate_polishing="contain")
        g = annot.chrs["chr1"]["gene_co1"]
        t = annot.chrs["chr1"]["gene_co1"].transcripts["mRNA_co1"]
        assert (t.start, t.end) == (1200, 4800)
        assert (g.start, g.end) == (1000, 5000)
        # In the input, the mRNA spans beyond its (CDS-derived) exons; the gene matches the mRNA
        assert "mRNA_co1" in annot.warnings["exon_transcript_boundary_mismatch"]
        assert "gene_co1" not in annot.warnings["gene_exceeds_transcripts"]
        # Once the transcript is polished, the kept gene excess shows up in the object's state
        rechecked = annot.recheck_warnings()
        assert "gene_co1" in rechecked["gene_exceeds_transcripts"]
        assert rechecked["exon_transcript_boundary_mismatch"] == set()


# ---- 3. No subfeatures (single-exon fallback) ----

class TestNoSubfeaturesGFF3:
    """Gene with mRNA but zero subfeatures — single exon generated"""

    def test_two_genes_loaded(self, no_subfeatures_gff3_file):
        annot = Annotation(no_subfeatures_gff3_file, quiet=True)
        assert len(annot.all_gene_ids) == 2

    def test_single_exon_spanning_transcript(self, no_subfeatures_gff3_file):
        """When no subfeatures exist, a single exon spanning the full transcript is created"""
        annot = Annotation(no_subfeatures_gff3_file, quiet=True)
        t1 = annot.chrs["chr1"]["gene_ns1"].transcripts["mRNA_ns1"]
        assert len(t1.exons) == 1
        assert t1.exons[0].start == 500
        assert t1.exons[0].end == 3000

    def test_not_coding(self, no_subfeatures_gff3_file):
        annot = Annotation(no_subfeatures_gff3_file, quiet=True)
        t1 = annot.chrs["chr1"]["gene_ns1"].transcripts["mRNA_ns1"]
        t2 = annot.chrs["chr2"]["gene_ns2"].transcripts["mRNA_ns2"]
        assert t1.coding is False
        assert t2.coding is False

    def test_no_introns(self, no_subfeatures_gff3_file):
        annot = Annotation(no_subfeatures_gff3_file, quiet=True)
        t1 = annot.chrs["chr1"]["gene_ns1"].transcripts["mRNA_ns1"]
        annot.generate_introns()
        assert len(t1.introns) == 0 # type: ignore

    def test_minus_strand_transcript(self, no_subfeatures_gff3_file):
        annot = Annotation(no_subfeatures_gff3_file, quiet=True)
        t2 = annot.chrs["chr2"]["gene_ns2"].transcripts["mRNA_ns2"]
        assert t2.strand == "-"
        assert len(t2.exons) == 1
        assert t2.exons[0].start == 100
        assert t2.exons[0].end == 2500


# ---- 4. Non-coding transcript types ----

class TestNoncodingTranscriptsGFF3:
    """lnc_RNA, tRNA, rRNA, snoRNA transcript types from conf.py"""

    def test_four_genes_loaded(self, noncoding_transcripts_gff3_file):
        annot = Annotation(noncoding_transcripts_gff3_file, quiet=True)
        assert len(annot.all_gene_ids) == 4

    def test_all_transcripts_noncoding(self, noncoding_transcripts_gff3_file):
        annot = Annotation(noncoding_transcripts_gff3_file, quiet=True)
        for genes in annot.chrs.values():
            for g in genes.values():
                for t in g.transcripts.values():
                    assert t.coding is False

    def test_transcript_feature_types_preserved(self, noncoding_transcripts_gff3_file):
        annot = Annotation(noncoding_transcripts_gff3_file, quiet=True)
        features = set()
        for genes in annot.chrs.values():
            for g in genes.values():
                for t in g.transcripts.values():
                    features.add(t.feature)
        assert features == {"lnc_RNA", "tRNA", "rRNA", "snoRNA"}

    def test_lnc_rna_has_two_exons(self, noncoding_transcripts_gff3_file):
        annot = Annotation(noncoding_transcripts_gff3_file, quiet=True)
        t = annot.chrs["chr1"]["gene_nc1"].transcripts["lncRNA_nc1"]
        assert len(t.exons) == 2

    def test_trna_has_one_exon(self, noncoding_transcripts_gff3_file):
        annot = Annotation(noncoding_transcripts_gff3_file, quiet=True)
        t = annot.chrs["chr1"]["gene_nc2"].transcripts["tRNA_nc2"]
        assert len(t.exons) == 1

    def test_rrna_minus_strand(self, noncoding_transcripts_gff3_file):
        annot = Annotation(noncoding_transcripts_gff3_file, quiet=True)
        t = annot.chrs["chr2"]["gene_nc3"].transcripts["rRNA_nc3"]
        assert t.strand == "-"
        assert len(t.exons) == 2

    def test_no_cds_on_any_transcript(self, noncoding_transcripts_gff3_file):
        annot = Annotation(noncoding_transcripts_gff3_file, quiet=True)
        for genes in annot.chrs.values():
            for g in genes.values():
                for t in g.transcripts.values():
                    assert len(t.CDSs) == 0


# ---- 5. Pseudogene ----

class TestPseudogeneGFF3:
    """Pseudogene with exons parented directly to the gene (no transcript).
    Aegis auto-creates a pseudotranscript"""

    def test_gene_is_pseudogene(self, pseudogene_gff3_file):
        annot = Annotation(pseudogene_gff3_file, quiet=True)
        g = annot.chrs["chr1"]["gene_ps1"]
        assert g.pseudogene is True

    def test_pseudotranscript_auto_created(self, pseudogene_gff3_file):
        annot = Annotation(pseudogene_gff3_file, quiet=True)
        g = annot.chrs["chr1"]["gene_ps1"]
        assert len(g.transcripts) == 1
        assert "pseudo_t_ps1" in g.transcripts

    def test_pseudotranscript_has_three_exons(self, pseudogene_gff3_file):
        annot = Annotation(pseudogene_gff3_file, quiet=True)
        t = annot.chrs["chr1"]["gene_ps1"].transcripts["pseudo_t_ps1"]
        assert len(t.exons) == 3

    def test_pseudotranscript_not_coding(self, pseudogene_gff3_file):
        annot = Annotation(pseudogene_gff3_file, quiet=True)
        t = annot.chrs["chr1"]["gene_ps1"].transcripts["pseudo_t_ps1"]
        assert t.coding is False

    def test_pseudotranscript_exon_coordinates(self, pseudogene_gff3_file):
        annot = Annotation(pseudogene_gff3_file, quiet=True)
        t = annot.chrs["chr1"]["gene_ps1"].transcripts["pseudo_t_ps1"]
        coords = [(e.start, e.end) for e in t.exons]
        assert coords == [(1000, 2000), (3000, 4000), (4500, 5000)]

    def test_pseudotranscript_ids_do_not_collide(self, tmp_path):
        gff = tmp_path / "pseudo_ids.gff3"
        gff.write_text(
            "##gff-version 3\n"
            "chr1\tt\tpseudogene\t100\t300\t.\t+\t.\tID=gene1\n"
            "chr1\tt\texon\t100\t300\t.\t+\t.\tID=e1;Parent=gene1\n"
            "chr1\tt\tpseudogene\t500\t700\t.\t+\t.\tID=gene2\n"
            "chr1\tt\texon\t500\t700\t.\t+\t.\tID=e2;Parent=gene2\n"
            "chr1\tt\tpseudogene\t900\t1200\t.\t+\t.\tID=gene_1\n"
            "chr1\tt\texon\t900\t1000\t.\t+\t.\tID=e3;Parent=gene_1\n"
            "chr1\tt\texon\t1100\t1200\t.\t+\t.\tID=e4;Parent=gene_1\n"
            "chr1\tt\tpseudogene\t1400\t1700\t.\t+\t.\tID=gene-1\n"
            "chr1\tt\texon\t1400\t1500\t.\t+\t.\tID=e5;Parent=gene-1\n"
            "chr1\tt\texon\t1600\t1700\t.\t+\t.\tID=e6;Parent=gene-1\n"
        )
        annot = Annotation(str(gff), quiet=True)
        assert list(annot.chrs["chr1"]["gene1"].transcripts) == ["pseudo_t_gene1"]
        assert list(annot.chrs["chr1"]["gene2"].transcripts) == ["pseudo_t_gene2"]
        assert list(annot.chrs["chr1"]["gene_1"].transcripts) == ["pseudo_t_1"]
        assert list(annot.chrs["chr1"]["gene-1"].transcripts) == ["pseudo_t_gene-1"]
        assert len(next(iter(annot.chrs["chr1"]["gene-1"].transcripts.values())).exons) == 2
        assert len(annot.all_transcript_ids) == 4


# ---- 6. Overlapping, and adjacent exons (collapse) ----

class TestCollapseSettingsPersist:
    # A later update (as run by many methods) follows the collapse settings the annotation was loaded with
    @staticmethod
    def _exons(annot):
        return [(e.start, e.end) for e in annot.chrs["chr1"]["gene_ov1"].transcripts["mRNA_ov1"].exons]

    def test_update_keeps_models_uncollapsed(self, exons_to_collapse_gff3_file):
        annot = Annotation(exons_to_collapse_gff3_file, quiet=True, collapse_exons=False, collapse_CDSs=False)
        annot.update(quiet=True)
        assert self._exons(annot) == [(1000, 2500), (2000, 3500), (3500, 4000), (5000, 6000)]
        cds = annot.chrs["chr1"]["gene_ov1"].transcripts["mRNA_ov1"].CDSs["CDS_ov1"]
        assert len(cds.CDS_segments) == 3

    def test_update_can_still_collapse_when_asked(self, exons_to_collapse_gff3_file):
        annot = Annotation(exons_to_collapse_gff3_file, quiet=True, collapse_exons=False)
        annot.update(collapse_exons=True, quiet=True)
        assert self._exons(annot) == [(1000, 4000), (5000, 6000)]


class TestExonsToCollapseGFF3:
    """Gene with overlapping and adjacent exons is collapsed into fewer exons"""

    def test_exons_collapsed(self, exons_to_collapse_gff3_file):
        """4 overlapping/adjacent input exons -> 2 collapsed exons"""
        annot = Annotation(exons_to_collapse_gff3_file, quiet=True)
        t = annot.chrs["chr1"]["gene_ov1"].transcripts["mRNA_ov1"]
        assert len(t.exons) == 2

    def test_collapsed_exon_coordinates(self, exons_to_collapse_gff3_file):
        annot = Annotation(exons_to_collapse_gff3_file, quiet=True)
        t = annot.chrs["chr1"]["gene_ov1"].transcripts["mRNA_ov1"]
        coords = [(e.start, e.end) for e in t.exons]
        # exons 1000-2500 + 2000-3500 + 3500-4000 overlap → merged into 1000-4000
        # exon 5000-6000 remains separate
        assert coords == [(1000, 4000), (5000, 6000)]

    def test_transcript_is_coding(self, exons_to_collapse_gff3_file):
        annot = Annotation(exons_to_collapse_gff3_file, quiet=True)
        t = annot.chrs["chr1"]["gene_ov1"].transcripts["mRNA_ov1"]
        assert t.coding is True

    def test_one_intron_after_collapse(self, exons_to_collapse_gff3_file):
        annot = Annotation(exons_to_collapse_gff3_file, quiet=True)
        t = annot.chrs["chr1"]["gene_ov1"].transcripts["mRNA_ov1"]
        annot.generate_introns()
        assert len(t.introns) == 1 # type: ignore

    def test_cds_segments_collapsed(self, exons_to_collapse_gff3_file):
        """3 CDS input segments (2 overlapping) -> 2 collapsed CDS segments"""
        annot = Annotation(exons_to_collapse_gff3_file, quiet=True)
        t = annot.chrs["chr1"]["gene_ov1"].transcripts["mRNA_ov1"]
        cds = list(t.CDSs.values())[0]
        assert len(cds.CDS_segments) == 2

    def test_collapsed_cds_coordinates(self, exons_to_collapse_gff3_file):
        """CDS 1200-2500 + 2000-3500 -> merged 1200-3500; CDS 5000-5800 stays"""
        annot = Annotation(exons_to_collapse_gff3_file, quiet=True)
        t = annot.chrs["chr1"]["gene_ov1"].transcripts["mRNA_ov1"]
        cds = list(t.CDSs.values())[0]
        coords = [(s.start, s.end) for s in cds.CDS_segments]
        assert coords == [(1200, 3500), (5000, 5800)]

    def test_no_collapse_cds_flag(self, exons_to_collapse_gff3_file):
        """With collapse_CDSs=False the 3 original CDS segments are kept"""
        annot = Annotation(exons_to_collapse_gff3_file, quiet=True, collapse_CDSs=False)
        t = annot.chrs["chr1"]["gene_ov1"].transcripts["mRNA_ov1"]
        cds = list(t.CDSs.values())[0]
        assert len(cds.CDS_segments) == 3

# ---- 7. Multi CDS IDs ----

class TestMultiCDSIdsGFF3:
    """CDS segments with different IDs"""

    def test_cds_segments_combined(self, multi_cds_ids_gff3_file):
        """CDS segments with different IDs but sorted into CDS objects"""
        annot = Annotation(multi_cds_ids_gff3_file, quiet=True)
        t = annot.chrs["chr1"]["gene_mc1"].transcripts["mRNA_mc1"]
        assert len(t.CDSs) == 1
        assert len(t.CDSs["CDS_mc1a"].CDS_segments) == 2

    def test_two_exons(self, multi_cds_ids_gff3_file):
        annot = Annotation(multi_cds_ids_gff3_file, quiet=True)
        t = annot.chrs["chr1"]["gene_mc1"].transcripts["mRNA_mc1"]
        assert len(t.exons) == 2

    def test_polycistronic_warning_registered(self, multi_cds_ids_gff3_file):
        annot = Annotation(multi_cds_ids_gff3_file, quiet=True)
        assert "mRNA_mc1" in annot.warnings["independent_CDS_segment_ids"]
        t = annot.chrs["chr1"]["gene_mc1"].transcripts["mRNA_mc1"]
        assert not hasattr(t, "polycistronic")
        # Ensure repeated updates on already initialized annotation do not wipe warnings
        annot.update(quiet=True)
        assert "mRNA_mc1" in annot.warnings["independent_CDS_segment_ids"]

    def test_overlapping_cds_warning_registered(self, tmp_path):
        gff_content = (
            "##gff-version 3\n"
            "chr1\taegis\tgene\t1000\t3000\t.\t+\t.\tID=g1\n"
            "chr1\taegis\tmRNA\t1000\t3000\t.\t+\t.\tID=t1;Parent=g1\n"
            "chr1\taegis\texon\t1000\t3000\t.\t+\t.\tID=e1;Parent=t1\n"
            "chr1\taegis\tCDS\t1000\t2000\t.\t+\t0\tID=cds1;Parent=t1\n"
            "chr1\taegis\tCDS\t1999\t3000\t.\t+\t0\tID=cds1;Parent=t1\n"
        )
        p = tmp_path / "overlap.gff3"
        p.write_text(gff_content)
        annot = Annotation(str(p), quiet=True)
        assert "t1" in annot.warnings["overlapping_CDS_segments"]
        assert "t1" not in annot.warnings["possible_polycistronic_transcript"]
        assert "t1" not in annot.warnings["independent_CDS_segment_ids"]

    def test_polycistronic_grouped_ids_warning_registered(self, tmp_path):
        gff_content = (
            "##gff-version 3\n"
            "chr1\taegis\tgene\t1000\t4000\t.\t+\t.\tID=g1\n"
            "chr1\taegis\tmRNA\t1000\t4000\t.\t+\t.\tID=t1;Parent=g1\n"
            "chr1\taegis\texon\t1000\t4000\t.\t+\t.\tID=e1;Parent=t1\n"
            "chr1\taegis\tCDS\t1000\t1500\t.\t+\t0\tID=cds_a;Parent=t1\n"
            "chr1\taegis\tCDS\t1600\t2000\t.\t+\t0\tID=cds_a;Parent=t1\n"
            "chr1\taegis\tCDS\t2200\t2600\t.\t+\t0\tID=cds_b;Parent=t1\n"
            "chr1\taegis\tCDS\t2700\t3200\t.\t+\t0\tID=cds_b;Parent=t1\n"
        )
        p = tmp_path / "polycistronic.gff3"
        p.write_text(gff_content)
        annot = Annotation(str(p), quiet=True)
        assert "t1" in annot.warnings["possible_polycistronic_transcript"]
        assert "t1" not in annot.warnings["independent_CDS_segment_ids"]
        assert "t1" not in annot.warnings["overlapping_CDS_segments"]

    def test_canonical_gene_example_polycistronic_warning(self, canonical_gene_example_gff3_file):
        """
        Canonical GFF3 specification example (canonical_gene_example.gff3, EDEN gene).
        Exemplifies how multiple logical CDSs (cds00003 for edenprotein.3 and cds00004
        for edenprotein.4) can theoretically be annotated under the same transcript (mRNA00003).
        AEGIS warns about both possible_polycistronic_transcript and overlapping_CDS_segments,
        while strictly preserving its 1 logical CDS per transcript invariant.
        """
        annot = Annotation(canonical_gene_example_gff3_file, quiet=True)
        # mRNA00003 encodes 2 distinct logical CDSs with overlapping coordinates
        assert "mRNA00003" in annot.warnings["possible_polycistronic_transcript"]
        assert "mRNA00003" in annot.warnings["overlapping_CDS_segments"]
        assert "mRNA00003" not in annot.warnings["independent_CDS_segment_ids"]

        # mRNA00001 and mRNA00002 are monocistronic controls
        assert "mRNA00001" not in annot.warnings["possible_polycistronic_transcript"]
        assert "mRNA00001" not in annot.warnings["overlapping_CDS_segments"]
        assert "mRNA00002" not in annot.warnings["possible_polycistronic_transcript"]
        assert "mRNA00002" not in annot.warnings["overlapping_CDS_segments"]

        # Confirm single-CDS invariant holds (1 logical CDS per transcript)
        t3 = annot.chrs["ctg123"]["gene00001"].transcripts["mRNA00003"]
        assert len(t3.CDSs) == 1
        cds = next(iter(t3.CDSs.values()))
        assert cds.main is True
        assert t3.coding is True

        # Warnings persist across updates
        annot.update(quiet=True)
        assert "mRNA00003" in annot.warnings["possible_polycistronic_transcript"]
        assert "mRNA00003" in annot.warnings["overlapping_CDS_segments"]


# ---- 8. Transcript without Parent (gene inferred) ----

class TestTranscriptNoParentGFF3:
    """mRNA with no Parent → gene auto-inferred"""

    def test_gene_auto_created(self, transcript_no_parent_gff3_file):
        annot = Annotation(transcript_no_parent_gff3_file, quiet=True)
        assert "mRNA_np1_gene" in annot.all_gene_ids

    def test_warning_raised(self, transcript_no_parent_gff3_file):
        annot = Annotation(transcript_no_parent_gff3_file, quiet=True)
        assert len(annot.warnings["transcript_with_no_parent"]) == 1


# ---- 9. Just CDS without Parent (gene + transcript inferred) ----

class TestCDSNoParentGFF3:
    """CDS subfeatures with no Parent → gene + transcript auto-inferred"""

    def test_gene_auto_created(self, cds_no_parent_gff3_file):
        annot = Annotation(cds_no_parent_gff3_file, quiet=True)
        assert "CDS_cnp1_gene" in annot.all_gene_ids

    def test_transcript_auto_created(self, cds_no_parent_gff3_file):
        annot = Annotation(cds_no_parent_gff3_file, quiet=True)
        assert "CDS_cnp1_transcript" in annot.all_transcript_ids

    def test_transcript_is_coding(self, cds_no_parent_gff3_file):
        annot = Annotation(cds_no_parent_gff3_file, quiet=True)
        t = annot.chrs["chr1"]["CDS_cnp1_gene"].transcripts["CDS_cnp1_transcript"]
        assert t.coding is True

    def test_cds_has_two_segments(self, cds_no_parent_gff3_file):
        annot = Annotation(cds_no_parent_gff3_file, quiet=True)
        t = annot.chrs["chr1"]["CDS_cnp1_gene"].transcripts["CDS_cnp1_transcript"]
        cds = list(t.CDSs.values())[0]
        assert len(cds.CDS_segments) == 2

    def test_exons_auto_generated(self, cds_no_parent_gff3_file):
        annot = Annotation(cds_no_parent_gff3_file, quiet=True)
        t = annot.chrs["chr1"]["CDS_cnp1_gene"].transcripts["CDS_cnp1_transcript"]
        assert len(t.exons) == 2
        coords = [(e.start, e.end) for e in t.exons]
        assert coords == [(1200, 2000), (3000, 4800)]

    def test_warning_raised(self, cds_no_parent_gff3_file):
        annot = Annotation(cds_no_parent_gff3_file, quiet=True)
        assert len(annot.warnings["subfeature_with_no_parent"]) == 1


# ---- 10. Multiple isoforms ----

class TestMultipleIsoformsGFF3:
    """Gene with 3 mRNA isoforms sharing exon regions but different CDS"""

    def test_single_gene(self, multiple_isoforms_gff3_file):
        annot = Annotation(multiple_isoforms_gff3_file, quiet=True)
        assert len(annot.all_gene_ids) == 1
        assert "gene_iso1" in annot.all_gene_ids

    def test_three_transcripts(self, multiple_isoforms_gff3_file):
        annot = Annotation(multiple_isoforms_gff3_file, quiet=True)
        g = annot.chrs["chr1"]["gene_iso1"]
        assert len(g.transcripts) == 3

    def test_all_isoforms_coding(self, multiple_isoforms_gff3_file):
        annot = Annotation(multiple_isoforms_gff3_file, quiet=True)
        g = annot.chrs["chr1"]["gene_iso1"]
        for t in g.transcripts.values():
            assert t.coding is True

    def test_each_isoform_has_one_cds(self, multiple_isoforms_gff3_file):
        annot = Annotation(multiple_isoforms_gff3_file, quiet=True)
        g = annot.chrs["chr1"]["gene_iso1"]
        for t in g.transcripts.values():
            assert len(t.CDSs) == 1

    def test_isoform_a_has_three_exons(self, multiple_isoforms_gff3_file):
        annot = Annotation(multiple_isoforms_gff3_file, quiet=True)
        t = annot.chrs["chr1"]["gene_iso1"].transcripts["mRNA_iso1a"]
        assert len(t.exons) == 3

    def test_isoform_b_has_two_exons(self, multiple_isoforms_gff3_file):
        annot = Annotation(multiple_isoforms_gff3_file, quiet=True)
        t = annot.chrs["chr1"]["gene_iso1"].transcripts["mRNA_iso1b"]
        assert len(t.exons) == 2

    def test_isoform_c_has_two_exons(self, multiple_isoforms_gff3_file):
        annot = Annotation(multiple_isoforms_gff3_file, quiet=True)
        t = annot.chrs["chr1"]["gene_iso1"].transcripts["mRNA_iso1c"]
        assert len(t.exons) == 2

    def test_transcript_ids_correct(self, multiple_isoforms_gff3_file):
        annot = Annotation(multiple_isoforms_gff3_file, quiet=True)
        g = annot.chrs["chr1"]["gene_iso1"]
        assert set(g.transcripts.keys()) == {"mRNA_iso1a", "mRNA_iso1b", "mRNA_iso1c"}


# ---- 11. Subfeatures reference gene as Parent (no transcript line) ----

class TestSubfeatureParentIsGene:
    """Exons and CDSs reference a gene ID as Parent with no mRNA/transcript
    feature in the GFF3. AEGIS should auto-create a transcript."""

    def test_gene_loaded(self, subfeature_parent_is_gene_gff3_file):
        annot = Annotation(subfeature_parent_is_gene_gff3_file, quiet=True)
        assert "g1" in annot.all_gene_ids

    def test_transcript_auto_created(self, subfeature_parent_is_gene_gff3_file):
        annot = Annotation(subfeature_parent_is_gene_gff3_file, quiet=True)
        g = annot.chrs["chr01"]["g1"]
        assert len(g.transcripts) == 1
        assert "g1_t1" in g.transcripts

    def test_transcript_is_coding(self, subfeature_parent_is_gene_gff3_file):
        annot = Annotation(subfeature_parent_is_gene_gff3_file, quiet=True)
        t = annot.chrs["chr01"]["g1"].transcripts["g1_t1"]
        assert t.coding is True

    def test_cds_present(self, subfeature_parent_is_gene_gff3_file):
        annot = Annotation(subfeature_parent_is_gene_gff3_file, quiet=True)
        t = annot.chrs["chr01"]["g1"].transcripts["g1_t1"]
        assert len(t.CDSs) == 1
        cds = list(t.CDSs.values())[0]
        assert len(cds.CDS_segments) == 3

    def test_exon_coordinates(self, subfeature_parent_is_gene_gff3_file):
        annot = Annotation(subfeature_parent_is_gene_gff3_file, quiet=True)
        t = annot.chrs["chr01"]["g1"].transcripts["g1_t1"]
        coords = [(e.start, e.end) for e in t.exons]
        assert coords == [(10000, 10400), (11000, 11300), (12100, 12500)]

    def test_transcript_boundaries(self, subfeature_parent_is_gene_gff3_file):
        annot = Annotation(subfeature_parent_is_gene_gff3_file, quiet=True)
        t = annot.chrs["chr01"]["g1"].transcripts["g1_t1"]
        assert t.start == 10000
        assert t.end == 12500

    def test_warning_raised(self, subfeature_parent_is_gene_gff3_file):
        annot = Annotation(subfeature_parent_is_gene_gff3_file, quiet=True)
        assert len(annot.warnings["subfeature_to_gene"]) > 0

# ---- 12. Non standard Parent attribute format ----

class TestNonStandardParentAttribute:
    """Tests proper reading of GFF3 files with no gene entries, geneID attributes and no ID on exons"""

    def test_four_genes_loaded(self, geneID_attribute_as_parent_gff3_file):
        annot = Annotation(geneID_attribute_as_parent_gff3_file, quiet=True)
        
        assert len(annot.all_gene_ids) == 4
        assert "g1" in annot.all_gene_ids
        assert "g2" in annot.all_gene_ids
        assert "g3" in annot.all_gene_ids
        assert "g4" in annot.all_gene_ids

    def test_transcripts_are_associated(self, geneID_attribute_as_parent_gff3_file):
        annot = Annotation(geneID_attribute_as_parent_gff3_file, quiet=True)
        
        g2 = annot.chrs["chr01"]["g2"]
        assert len(g2.transcripts) == 2
        assert "t2.1" in g2.transcripts
        assert "t2.2" in g2.transcripts
        
        g3 = annot.chrs["chr01"]["g3"]
        assert len(g3.transcripts) == 1
        assert "t3.1" in g3.transcripts

    def test_exons_are_parsed(self, geneID_attribute_as_parent_gff3_file):
        """Verify that exons are correctly assigned even without IDs in the GFF3"""
        annot = Annotation(geneID_attribute_as_parent_gff3_file, quiet=True)
        
        t = annot.chrs["chr01"]["g3"].transcripts["t3.1"]
        assert len(t.exons) == 4

        coords = sorted([(e.start, e.end) for e in t.exons])
        assert coords[0] == (3000, 3100)
        assert coords[-1] == (3900, 4000)

    def test_gene_boundaries(self, geneID_attribute_as_parent_gff3_file):
        """Gene boundaries should encompass all transcripts (min start and max end)"""
        annot = Annotation(geneID_attribute_as_parent_gff3_file, quiet=True)
        
        g = annot.chrs["chr01"]["g2"]
        assert g.start == 1000
        assert g.end == 2500

        g1 = annot.chrs["chr01"]["g1"]
        assert g1.start == 100
        assert g1.end == 500


# ============================================================
# Shared Exon Parents with multiple fw and rv transcripts also requiring collapse
# ============================================================

class TestAnnotationSharedExonParents:
    def test_shared_parents_are_detected_with_exons_to_collapse(self, shared_parents_gff3_file):
        annot = Annotation(shared_parents_gff3_file, quiet=True)

        assert len(annot.all_gene_ids) == 1

        assert len(annot.chrs["chr1"]["gene_ov1"].transcripts) == 5

        assert len(annot.chrs["chr1"]["gene_ov1"].transcripts["mRNA_ov1"].exons) == 2

        assert len(annot.chrs["chr1"]["gene_ov1"].transcripts["mRNA_ov2"].exons) == 3

        assert len(annot.chrs["chr1"]["gene_ov1"].transcripts["ncRNA1"].exons) == 3

        assert len(annot.chrs["chr1"]["gene_ov1"].transcripts["ncRNA2"].exons) == 4
        
        assert len(annot.chrs["chr1"]["gene_ov1"].transcripts["ncRNA3"].exons) == 4

        assert annot.chrs["chr1"]["gene_ov1"].transcripts["mRNA_ov2"].exons[0].start == 500

        assert annot.chrs["chr1"]["gene_ov1"].transcripts["mRNA_ov2"].exons[0].end == 800

        assert annot.chrs["chr1"]["gene_ov1"].transcripts["mRNA_ov2"].exons[0].parents == ["mRNA_ov2"]

        assert annot.chrs["chr1"]["gene_ov1"].transcripts["mRNA_ov1"].exons[0].start == 1000

        assert annot.chrs["chr1"]["gene_ov1"].transcripts["mRNA_ov1"].exons[0].end == 1300

        # Exon ids are numbered per transcript in the input (exon_3 is a different exon in each transcript):
        # shared exons share the first id and different exons left with the same id get <id>_<n>
        assert annot.chrs["chr1"]["gene_ov1"].transcripts["mRNA_ov2"].exons[0].id == "exon_1"

        assert annot.chrs["chr1"]["gene_ov1"].transcripts["mRNA_ov1"].exons[0].id == "exon_2"

        assert annot.chrs["chr1"]["gene_ov1"].transcripts["mRNA_ov1"].exons[0].parents == ["mRNA_ov1", "mRNA_ov2"]

        assert annot.chrs["chr1"]["gene_ov1"].transcripts["ncRNA1"].exons[0].id == "exon_3"

        assert annot.chrs["chr1"]["gene_ov1"].transcripts["ncRNA1"].exons[0].parents == ["ncRNA1", "ncRNA2", "ncRNA3"]

        assert annot.chrs["chr1"]["gene_ov1"].transcripts["ncRNA1"].exons[-1].id == "exon_1_3"
        assert annot.chrs["chr1"]["gene_ov1"].transcripts["ncRNA1"].exons[-1].parents == ["ncRNA1", "ncRNA2"]

        assert annot.chrs["chr1"]["gene_ov1"].transcripts["ncRNA3"].exons[-1].id == "exon_1_2"

        assert annot.chrs["chr1"]["gene_ov1"].transcripts["ncRNA3"].exons[-1].start == 4500

        assert annot.chrs["chr1"]["gene_ov1"].transcripts["ncRNA3"].exons[-1].end == 6000

        exon_ids = {(e.start, e.end, e.strand): e.id for t in annot.chrs["chr1"]["gene_ov1"].transcripts.values() for e in t.exons}
        assert len(set(exon_ids.values())) == len(exon_ids)

    def test_shared_parents_reformatting(self, shared_parents_gff3_file):
        annot = Annotation(shared_parents_gff3_file, quiet=True)

        assert annot.chrs["chr1"]["gene_ov1"].transcripts["mRNA_ov1"].exons[0].parents == ["mRNA_ov1", "mRNA_ov2"]

        annot.single_parent_for_exons_utrs()

        assert annot.chrs["chr1"]["gene_ov1"].transcripts["mRNA_ov1"].exons[0].parents == ["mRNA_ov1"]


# ============================================================
# Clash of IDs and removal of genes with no transcripts, pseudogene or not, also some checks on shared parents of renamed transcripts
# ============================================================

class TestAnnotationClashOfIDs:
    annot: Annotation
    def test_clash_of_ids_and_transcriptless_gene_removal(self, clash_of_ids_gff3_file):
        annot = Annotation(clash_of_ids_gff3_file, quiet=True)

        assert len(annot.all_gene_ids) == 7

        assert "g1_1" not in annot.chrs["chr8"]
        assert "g1_1_1" in annot.chrs["chr8"]
        assert "g1" in annot.chrs["chr1"]
        assert "g1" not in annot.chrs["chr2"]
        assert "g1_1" in annot.chrs["chr2"]

        assert "g1.t1" in annot.chrs["chr1"]["g1"].transcripts
        assert "g1.t1_1" in annot.chrs["chr2"]["g1_1"].transcripts

        # exon_1 is kept by g1 on chr1 (see TestAnnotationSubfeatureIdClashes)
        assert annot.chrs["chr2"]["g1_1"].transcripts["g1.t1_1"].exons[0].id == "exon_1_2"
        assert annot.chrs["chr2"]["g1_1"].transcripts["g1.t1_1"].exons[0].parents == ["g1.t1_1"]
        assert annot.chrs["chr2"]["g1_1"].transcripts["g1.t1_1"].exons[0].start == 500
        assert annot.chrs["chr2"]["g1_1"].transcripts["g1.t1_1"].exons[0].end == 2000

        assert "g1.t1" not in annot.chrs["chr2"]["g1_1"].transcripts

        assert "g1.t1" not in annot.chrs["chr3"]["g2"].transcripts
        assert "g1.t1_1" not in annot.chrs["chr3"]["g2"].transcripts
        assert "g1.t1_2" in annot.chrs["chr3"]["g2"].transcripts

        assert len(annot.chrs["chr3"]["g3"].transcripts) == 2
        assert "g3.t1" in annot.chrs["chr3"]["g3"].transcripts
        assert "g3.t1_1" in annot.chrs["chr3"]["g3"].transcripts

        assert len(annot.chrs["chr3"]["g3"].transcripts["g3.t1"].exons) == 2

        assert len(annot.chrs["chr3"]["g3"].transcripts["g3.t1_1"].exons) == 1

        assert annot.chrs["chr3"]["g3"].transcripts["g3.t1"].exons[0].parents == ["g3.t1"]
        assert annot.chrs["chr3"]["g3"].transcripts["g3.t1"].exons[1].parents == ["g3.t1", "g3.t1_1"]

        assert annot.chrs["chr3"]["g3"].transcripts["g3.t1_1"].exons[0].parents == ["g3.t1", "g3.t1_1"]
        

        annot.detect_genes_with_no_transcripts(remove=True, quiet=True)

        assert len(annot.all_gene_ids) == 5

        annot.detect_genes_with_no_transcripts(remove=True, remove_pseudogene=True, quiet=True)

        assert len(annot.all_gene_ids) == 4


class TestAnnotationSubfeatureIdClashes:
    @staticmethod
    def _annotation(tmp_path, rows, **kwargs):
        gff_file = tmp_path / "test.gff3"
        gff_file.write_text("##gff-version 3\n" + "".join("\t".join(row) + "\n" for row in rows))
        return Annotation(str(gff_file), quiet=True, **kwargs)

    @staticmethod
    def _row(feature, start, end, attributes):
        return ("chr1", "test", feature, str(start), str(end), ".", "+", "0" if feature == "CDS" else ".", attributes)

    @staticmethod
    def _exon_ids(annot):
        return {(g.id, e.start): e.id for genes in annot.chrs.values() for g in genes.values() for t in g.transcripts.values() for e in t.exons}

    def test_ids_repeated_across_genes_are_kept_by_the_first_gene(self, clash_of_ids_gff3_file):
        annot = Annotation(clash_of_ids_gff3_file, quiet=True)
        assert self._exon_ids(annot) == {
            ("g1", 500): "exon_1", ("g1", 5000): "exon_2",
            ("g1_1", 500): "exon_1_2", ("g1_1", 5000): "exon_2_2",
            ("g2", 500): "exon_1_3", ("g2", 5000): "exon_2_3",
            ("g3", 500): "exon_1_4", ("g3", 5000): "exon_2_4",
        }
        assert annot.warnings["repeated_subfeature_ids"] == {"exon_1", "exon_2"}

    def test_repeated_ids_are_recorded_when_renamed(self, clash_of_ids_gff3_file):
        annot = Annotation(clash_of_ids_gff3_file, quiet=True, rename_features=("exon",))
        assert annot.warnings["repeated_subfeature_ids"] == {"exon_1", "exon_2"}
        assert all(e_id.startswith(f"{g_id}_e") for (g_id, _), e_id in self._exon_ids(annot).items())

    def test_ids_shared_within_a_gene_are_not_repeated(self, tmp_path):
        annot = self._annotation(tmp_path, [
            self._row("gene", 1, 30, "ID=g1"),
            self._row("mRNA", 1, 18, "ID=t1;Parent=g1"),
            self._row("exon", 1, 18, "ID=e1;Parent=t1,t2"),
            self._row("mRNA", 1, 30, "ID=t2;Parent=g1"),
            self._row("exon", 25, 30, "ID=e2;Parent=t2"),
        ])
        assert self._exon_ids(annot) == {("g1", 1): "e1", ("g1", 25): "e2"}
        assert not annot.warnings["repeated_subfeature_ids"]

    def test_repeated_CDS_ids_give_unique_protein_ids(self, tmp_path):
        annot = self._annotation(tmp_path, [
            self._row("gene", 1, 18, "ID=g1"),
            self._row("mRNA", 1, 18, "ID=t1;Parent=g1"),
            self._row("exon", 1, 18, "ID=e1;Parent=t1"),
            self._row("CDS", 4, 15, "ID=cds1;Parent=t1"),
            self._row("gene", 19, 36, "ID=g2"),
            self._row("mRNA", 19, 36, "ID=t2;Parent=g2"),
            self._row("exon", 19, 36, "ID=e2;Parent=t2"),
            self._row("CDS", 22, 33, "ID=cds1;Parent=t2"),
        ], genome=MockGenome({"chr1": "CCCATGAAACCCTAAGGG" * 2}))
        t2 = annot.chrs["chr1"]["g2"].transcripts["t2"]
        assert list(t2.CDSs) == ["cds1_2"]
        assert [cs.id for cs in t2.CDSs["cds1_2"].CDS_segments] == ["cds1_2"]
        assert list(annot.chrs["chr1"]["g1"].transcripts["t1"].CDSs) == ["cds1"]
        annot.generate_proteins()
        assert sorted(c.protein.id for genes in annot.chrs.values() for g in genes.values() for t in g.transcripts.values() for c in t.CDSs.values()) == ["cds1.prot", "cds1_2.prot"]
        # Derived UTRs are named after their genes, so they do not repeat with the CDS id
        utr_ids = [u.id for genes in annot.chrs.values() for g in genes.values() for t in g.transcripts.values() for c in t.CDSs.values() for u in c.UTRs]
        assert sorted(utr_ids) == ["g1_u001", "g1_u002", "g2_u001", "g2_u002"]
        assert annot.warnings["repeated_subfeature_ids"] == {"cds1"}

    def test_gene_and_transcript_ids_are_kept_and_new_ids_are_unused(self, tmp_path):
        # Exon "g2" repeats the id of gene g2, and "g2_2" is already taken
        annot = self._annotation(tmp_path, [
            self._row("gene", 1, 18, "ID=g1"),
            self._row("mRNA", 1, 18, "ID=t1;Parent=g1"),
            self._row("exon", 1, 5, "ID=g2;Parent=t1"),
            self._row("exon", 11, 18, "ID=g2_2;Parent=t1"),
            self._row("gene", 19, 36, "ID=g2"),
            self._row("mRNA", 19, 36, "ID=t2;Parent=g2"),
            self._row("exon", 19, 36, "ID=t1;Parent=t2"),
        ])
        assert self._exon_ids(annot) == {("g1", 1): "g2_3", ("g1", 11): "g2_2", ("g2", 19): "t1_2"}
        assert annot.warnings["repeated_subfeature_ids"] == {"g2", "t1"}


# ============================================================
# MicroRNA GFF3 files in human and Arabidopsis format
# ============================================================

class TestAnnotationMiRNAs:
    annot: Annotation
    def test_miRNA_human_format(self, miRNA_human_format_gff3_file):
        annot = Annotation(miRNA_human_format_gff3_file, quiet=True)

        assert len(annot.orphaned_features) == 0

        assert "rna-NR_039937.1" in annot.all_transcript_ids
        assert annot.chrs["NC_000002.12"]["gene-MIR4777"].transcripts["rna-NR_039937.1"].exons[0].id == "exon-NR_039937.1-1"

        assert len(annot.chrs["NC_000002.12"]["gene-MIR4777"].transcripts["rna-NR_039937.1"].miRNAs) == 2

        assert annot.chrs["NC_000002.12"]["gene-MIR4777"].transcripts["rna-NR_039937.1"].miRNAs[0].id == "rna-MIR4777"

        assert annot.chrs["NC_000002.12"]["gene-MIR4777"].transcripts["rna-NR_039937.1"].miRNAs[0].start == 231362723
        assert annot.chrs["NC_000002.12"]["gene-MIR4777"].transcripts["rna-NR_039937.1"].miRNAs[0].end == 231362744

        assert annot.chrs["NC_000002.12"]["gene-MIR4777"].transcripts["rna-NR_039937.1"].miRNAs[1].id == "rna-MIR4777-2"

        assert annot.chrs["NC_000002.12"]["gene-MIR4777"].transcripts["rna-NR_039937.1"].miRNAs[1].start == 231362764
        assert annot.chrs["NC_000002.12"]["gene-MIR4777"].transcripts["rna-NR_039937.1"].miRNAs[1].end == 231362785

        annot = Annotation(miRNA_human_format_gff3_file, skip_orphaned_features=False, quiet=True)

        assert len(annot.orphaned_features) == 2

        assert annot.orphaned_features[0].id == "exon-MIR4777-1"
        assert annot.orphaned_features[0].start == 231362723
        assert annot.orphaned_features[0].end == 231362744
        assert annot.orphaned_features[1].id == "exon-MIR4777-2-1"
        assert annot.orphaned_features[1].start == 231362764
        assert annot.orphaned_features[1].end == 231362785

    def test_miRNA_arabidopsis_format(self, miRNA_arabidopsis_format_gff3_file):
        annot = Annotation(miRNA_arabidopsis_format_gff3_file, quiet=True)

        assert len(annot.orphaned_features) == 0

        assert "AT4G04095.1" in annot.all_transcript_ids
        assert annot.chrs["Chr4"]["AT4G04095"].transcripts["AT4G04095.1"].exons[0].start == 1023912
        assert annot.chrs["Chr4"]["AT4G04095"].transcripts["AT4G04095.1"].exons[0].end == 1024149

        
        assert annot.chrs["Chr4"]["AT4G04095"].transcripts["AT4G04095.1"].miRNAs[0].id == "ath-miR5635d"
        assert annot.chrs["Chr4"]["AT4G04095"].transcripts["AT4G04095.1"].miRNAs[0].parents == ["AT4G04095.1"]
        assert annot.chrs["Chr4"]["AT4G04095"].transcripts["AT4G04095.1"].miRNAs[0].start == 1024077
        assert annot.chrs["Chr4"]["AT4G04095"].transcripts["AT4G04095.1"].miRNAs[0].end == 1024097
        

# ============================================================
# Testing different merging styles
# ============================================================

class TestAnnotationMerge:
    annot: Annotation
    def test_merge_gff3(self, merge_gff3_file_1, merge_gff3_file_2):
        annot = Annotation(merge_gff3_file_1, quiet=True)
        assert len(annot.all_gene_ids) == 5
        annot2 = Annotation(merge_gff3_file_2, quiet=True)
        assert len(annot2.all_gene_ids) == 6

        annot.merge(annot2, quiet=True)
        assert len(annot.all_gene_ids) == 11

        annot = Annotation(merge_gff3_file_1, quiet=True)
        annot.merge(annot2, rename_clashing_ids=False, quiet=True)
        assert len(annot.all_gene_ids) == 6

        annot = Annotation(merge_gff3_file_1, quiet=True)
        annot.merge(annot2, max_cds_overlap=0, max_exon_overlap=0, max_gene_overlap=0, quiet=True)
        assert len(annot.all_gene_ids) == 7

        annot = Annotation(merge_gff3_file_1, quiet=True)
        annot.merge(annot2, max_cds_overlap=0, quiet=True)
        assert len(annot.all_gene_ids) == 9

        annot = Annotation(merge_gff3_file_1, quiet=True)
        annot.merge(annot2, max_exon_overlap=50, quiet=True)
        assert len(annot.all_gene_ids) == 9

        annot = Annotation(merge_gff3_file_1, quiet=True)
        annot.merge(annot2, max_gene_overlap=50, quiet=True)
        assert len(annot.all_gene_ids) == 8

# ============================================================
# Testing self overlapping genes detection
# ============================================================

class TestAnnotationOverlaps:
    annot: Annotation
    def test_self_overlaps(self, self_overlapping_genes_gff3_file):
        annot = Annotation(self_overlapping_genes_gff3_file, quiet=True)
        annot.overlaps.detect(quiet=True)

        assert annot.overlapped_annotations == set()

        assert set(annot.overlaps.self_genes) == {"g2", "g3", "g4", "g5"}
        assert annot.overlaps.other_genes == set()
        assert annot.chrs["chr1"]["g1"].overlaps == {"self" : [], "other" : []}

        assert annot.chrs["chr2"]["g2"].overlaps["self"][0].id == "g3"
        assert annot.chrs["chr2"]["g2"].overlaps["self"][0].CDSs_in_both == True
        assert annot.chrs["chr2"]["g2"].overlaps["self"][0].exons_in_both == True
        assert annot.chrs["chr2"]["g2"].overlaps["self"][0].orientation == True
        assert annot.chrs["chr2"]["g2"].overlaps["self"][0].gene_query_percent == 100.0
        assert annot.chrs["chr2"]["g2"].overlaps["self"][0].gene_target_percent == 100.0
        assert annot.chrs["chr2"]["g2"].overlaps["self"][0].min_gene_percent == 100.0
        assert annot.chrs["chr2"]["g2"].overlaps["self"][0].exon_query_percent == 100.0
        assert annot.chrs["chr2"]["g2"].overlaps["self"][0].exon_target_percent == 100.0
        assert annot.chrs["chr2"]["g2"].overlaps["self"][0].min_exon_percent == 100.0
        assert annot.chrs["chr2"]["g2"].overlaps["self"][0].CDS_query_percent == 100.0
        assert annot.chrs["chr2"]["g2"].overlaps["self"][0].CDS_target_percent == 100.0
        assert annot.chrs["chr2"]["g2"].overlaps["self"][0].min_CDS_percent == 100.0
        assert annot.chrs["chr2"]["g2"].overlaps["self"][0].score == 11

        assert annot.chrs["chr2"]["g3"].overlaps["self"][0].id == "g2"
        assert annot.chrs["chr2"]["g3"].overlaps["self"][0].CDSs_in_both == True
        assert annot.chrs["chr2"]["g3"].overlaps["self"][0].exons_in_both == True
        assert annot.chrs["chr2"]["g3"].overlaps["self"][0].orientation == True
        assert annot.chrs["chr2"]["g3"].overlaps["self"][0].gene_query_percent == 100.0
        assert annot.chrs["chr2"]["g3"].overlaps["self"][0].gene_target_percent == 100.0
        assert annot.chrs["chr2"]["g3"].overlaps["self"][0].min_gene_percent == 100.0
        assert annot.chrs["chr2"]["g3"].overlaps["self"][0].exon_query_percent == 100.0
        assert annot.chrs["chr2"]["g3"].overlaps["self"][0].exon_target_percent == 100.0
        assert annot.chrs["chr2"]["g3"].overlaps["self"][0].min_exon_percent == 100.0
        assert annot.chrs["chr2"]["g3"].overlaps["self"][0].CDS_query_percent == 100.0
        assert annot.chrs["chr2"]["g3"].overlaps["self"][0].CDS_target_percent == 100.0
        assert annot.chrs["chr2"]["g3"].overlaps["self"][0].min_CDS_percent == 100.0
        assert annot.chrs["chr2"]["g3"].overlaps["self"][0].score == 11

        assert annot.chrs["chr3"]["g4"].overlaps["self"][0].id == "g5"
        assert annot.chrs["chr3"]["g4"].overlaps["self"][0].gene_query_percent == 72.7
        assert annot.chrs["chr3"]["g4"].overlaps["self"][0].gene_target_percent == 66.7
        assert annot.chrs["chr3"]["g4"].overlaps["self"][0].min_gene_percent == 66.7
        assert annot.chrs["chr3"]["g4"].overlaps["self"][0].exon_query_percent == 86.9
        assert annot.chrs["chr3"]["g4"].overlaps["self"][0].exon_target_percent == 66.7
        assert annot.chrs["chr3"]["g4"].overlaps["self"][0].min_exon_percent == 66.7
        assert annot.chrs["chr3"]["g4"].overlaps["self"][0].CDS_query_percent == 57.7
        assert annot.chrs["chr3"]["g4"].overlaps["self"][0].CDS_target_percent == 100.0
        assert annot.chrs["chr3"]["g4"].overlaps["self"][0].min_CDS_percent == 57.7
        assert annot.chrs["chr3"]["g4"].overlaps["self"][0].score == 8

        assert annot.chrs["chr3"]["g5"].overlaps["self"][0].id == "g4"
        assert annot.chrs["chr3"]["g5"].overlaps["self"][0].gene_query_percent == 66.7
        assert annot.chrs["chr3"]["g5"].overlaps["self"][0].gene_target_percent == 72.7
        assert annot.chrs["chr3"]["g5"].overlaps["self"][0].min_gene_percent == 66.7
        assert annot.chrs["chr3"]["g5"].overlaps["self"][0].exon_query_percent == 66.7
        assert annot.chrs["chr3"]["g5"].overlaps["self"][0].exon_target_percent == 86.9
        assert annot.chrs["chr3"]["g5"].overlaps["self"][0].min_exon_percent == 66.7
        assert annot.chrs["chr3"]["g5"].overlaps["self"][0].CDS_query_percent == 100.0
        assert annot.chrs["chr3"]["g5"].overlaps["self"][0].CDS_target_percent == 57.7
        assert annot.chrs["chr3"]["g5"].overlaps["self"][0].min_CDS_percent == 57.7
        assert annot.chrs["chr3"]["g5"].overlaps["self"][0].score == 8

        annot.overlaps.clear(keep_self=True)

        assert annot.chrs["chr2"]["g2"].overlaps["self"][0].id == "g3"
        assert annot.chrs["chr2"]["g2"].overlaps["self"][0].CDSs_in_both == True
        assert annot.chrs["chr2"]["g2"].overlaps["self"][0].exons_in_both == True
        assert annot.chrs["chr2"]["g2"].overlaps["self"][0].orientation == True
        assert annot.chrs["chr2"]["g2"].overlaps["self"][0].gene_query_percent == 100.0
        assert annot.chrs["chr2"]["g2"].overlaps["self"][0].gene_target_percent == 100.0
        assert annot.chrs["chr2"]["g2"].overlaps["self"][0].min_gene_percent == 100.0
        assert annot.chrs["chr2"]["g2"].overlaps["self"][0].exon_query_percent == 100.0
        assert annot.chrs["chr2"]["g2"].overlaps["self"][0].exon_target_percent == 100.0
        assert annot.chrs["chr2"]["g2"].overlaps["self"][0].min_exon_percent == 100.0
        assert annot.chrs["chr2"]["g2"].overlaps["self"][0].CDS_query_percent == 100.0
        assert annot.chrs["chr2"]["g2"].overlaps["self"][0].CDS_target_percent == 100.0
        assert annot.chrs["chr2"]["g2"].overlaps["self"][0].min_CDS_percent == 100.0
        assert annot.chrs["chr2"]["g2"].overlaps["self"][0].score == 11

        assert annot.chrs["chr2"]["g3"].overlaps["self"][0].id == "g2"
        assert annot.chrs["chr2"]["g3"].overlaps["self"][0].CDSs_in_both == True
        assert annot.chrs["chr2"]["g3"].overlaps["self"][0].exons_in_both == True
        assert annot.chrs["chr2"]["g3"].overlaps["self"][0].orientation == True
        assert annot.chrs["chr2"]["g3"].overlaps["self"][0].gene_query_percent == 100.0
        assert annot.chrs["chr2"]["g3"].overlaps["self"][0].gene_target_percent == 100.0
        assert annot.chrs["chr2"]["g3"].overlaps["self"][0].min_gene_percent == 100.0
        assert annot.chrs["chr2"]["g3"].overlaps["self"][0].exon_query_percent == 100.0
        assert annot.chrs["chr2"]["g3"].overlaps["self"][0].exon_target_percent == 100.0
        assert annot.chrs["chr2"]["g3"].overlaps["self"][0].min_exon_percent == 100.0
        assert annot.chrs["chr2"]["g3"].overlaps["self"][0].CDS_query_percent == 100.0
        assert annot.chrs["chr2"]["g3"].overlaps["self"][0].CDS_target_percent == 100.0
        assert annot.chrs["chr2"]["g3"].overlaps["self"][0].min_CDS_percent == 100.0
        assert annot.chrs["chr2"]["g3"].overlaps["self"][0].score == 11

        assert annot.chrs["chr3"]["g4"].overlaps["self"][0].id == "g5"
        assert annot.chrs["chr3"]["g4"].overlaps["self"][0].gene_query_percent == 72.7
        assert annot.chrs["chr3"]["g4"].overlaps["self"][0].gene_target_percent == 66.7
        assert annot.chrs["chr3"]["g4"].overlaps["self"][0].min_gene_percent == 66.7
        assert annot.chrs["chr3"]["g4"].overlaps["self"][0].exon_query_percent == 86.9
        assert annot.chrs["chr3"]["g4"].overlaps["self"][0].exon_target_percent == 66.7
        assert annot.chrs["chr3"]["g4"].overlaps["self"][0].min_exon_percent == 66.7
        assert annot.chrs["chr3"]["g4"].overlaps["self"][0].CDS_query_percent == 57.7
        assert annot.chrs["chr3"]["g4"].overlaps["self"][0].CDS_target_percent == 100.0
        assert annot.chrs["chr3"]["g4"].overlaps["self"][0].min_CDS_percent == 57.7
        assert annot.chrs["chr3"]["g4"].overlaps["self"][0].score == 8

        assert annot.chrs["chr3"]["g5"].overlaps["self"][0].id == "g4"
        assert annot.chrs["chr3"]["g5"].overlaps["self"][0].gene_query_percent == 66.7
        assert annot.chrs["chr3"]["g5"].overlaps["self"][0].gene_target_percent == 72.7
        assert annot.chrs["chr3"]["g5"].overlaps["self"][0].min_gene_percent == 66.7
        assert annot.chrs["chr3"]["g5"].overlaps["self"][0].exon_query_percent == 66.7
        assert annot.chrs["chr3"]["g5"].overlaps["self"][0].exon_target_percent == 86.9
        assert annot.chrs["chr3"]["g5"].overlaps["self"][0].min_exon_percent == 66.7
        assert annot.chrs["chr3"]["g5"].overlaps["self"][0].CDS_query_percent == 100.0
        assert annot.chrs["chr3"]["g5"].overlaps["self"][0].CDS_target_percent == 57.7
        assert annot.chrs["chr3"]["g5"].overlaps["self"][0].min_CDS_percent == 57.7
        assert annot.chrs["chr3"]["g5"].overlaps["self"][0].score == 8

        annot.overlaps.clear(keep_self=False)

        assert annot.chrs["chr2"]["g2"].overlaps["self"] == []
        

    def test_other_overlaps(self, other_overlapping_genes_gff3_file_1, other_overlapping_genes_gff3_file_2):
        annot = Annotation(other_overlapping_genes_gff3_file_1, quiet=True)
        annot2 = Annotation(other_overlapping_genes_gff3_file_2, quiet=True)
        annot.overlaps.detect(other=annot2, quiet=True)

        assert annot.overlaps.self_genes == set()
        assert annot2.overlaps.self_genes == set()

        assert annot.overlapped_annotations == {"other_overlapping_genes_2"}
        assert annot2.overlapped_annotations == {"other_overlapping_genes_1"}

        assert set(annot.overlaps.other_genes) == {"g3", "g4"}
        assert set(annot2.overlaps.other_genes) == {"g2", "g5"}

        assert annot2.chrs["chr1"]["g1"].overlaps == {"self" : [], "other" : []}

        assert annot.chrs["chr2"]["g2"].overlaps["other"][0].id == "g3"
        assert annot.chrs["chr2"]["g2"].overlaps["other"][0].CDSs_in_both == True
        assert annot.chrs["chr2"]["g2"].overlaps["other"][0].exons_in_both == True
        assert annot.chrs["chr2"]["g2"].overlaps["other"][0].orientation == True
        assert annot.chrs["chr2"]["g2"].overlaps["other"][0].gene_query_percent == 100.0
        assert annot.chrs["chr2"]["g2"].overlaps["other"][0].gene_target_percent == 100.0
        assert annot.chrs["chr2"]["g2"].overlaps["other"][0].min_gene_percent == 100.0
        assert annot.chrs["chr2"]["g2"].overlaps["other"][0].exon_query_percent == 100.0
        assert annot.chrs["chr2"]["g2"].overlaps["other"][0].exon_target_percent == 100.0
        assert annot.chrs["chr2"]["g2"].overlaps["other"][0].min_exon_percent == 100.0
        assert annot.chrs["chr2"]["g2"].overlaps["other"][0].CDS_query_percent == 100.0
        assert annot.chrs["chr2"]["g2"].overlaps["other"][0].CDS_target_percent == 100.0
        assert annot.chrs["chr2"]["g2"].overlaps["other"][0].min_CDS_percent == 100.0
        assert annot.chrs["chr2"]["g2"].overlaps["other"][0].score == 11

        assert annot2.chrs["chr2"]["g3"].overlaps["other"][0].id == "g2"
        assert annot2.chrs["chr2"]["g3"].overlaps["other"][0].CDSs_in_both == True
        assert annot2.chrs["chr2"]["g3"].overlaps["other"][0].exons_in_both == True
        assert annot2.chrs["chr2"]["g3"].overlaps["other"][0].orientation == True
        assert annot2.chrs["chr2"]["g3"].overlaps["other"][0].gene_query_percent == 100.0
        assert annot2.chrs["chr2"]["g3"].overlaps["other"][0].gene_target_percent == 100.0
        assert annot2.chrs["chr2"]["g3"].overlaps["other"][0].min_gene_percent == 100.0
        assert annot2.chrs["chr2"]["g3"].overlaps["other"][0].exon_query_percent == 100.0
        assert annot2.chrs["chr2"]["g3"].overlaps["other"][0].exon_target_percent == 100.0
        assert annot2.chrs["chr2"]["g3"].overlaps["other"][0].min_exon_percent == 100.0
        assert annot2.chrs["chr2"]["g3"].overlaps["other"][0].CDS_query_percent == 100.0
        assert annot2.chrs["chr2"]["g3"].overlaps["other"][0].CDS_target_percent == 100.0
        assert annot2.chrs["chr2"]["g3"].overlaps["other"][0].min_CDS_percent == 100.0
        assert annot2.chrs["chr2"]["g3"].overlaps["other"][0].score == 11

        assert annot.chrs["chr3"]["g5"].overlaps["other"][0].id == "g4"
        assert annot.chrs["chr3"]["g5"].overlaps["other"][0].gene_query_percent == 66.7
        assert annot.chrs["chr3"]["g5"].overlaps["other"][0].gene_target_percent == 72.7
        assert annot.chrs["chr3"]["g5"].overlaps["other"][0].min_gene_percent == 66.7
        assert annot.chrs["chr3"]["g5"].overlaps["other"][0].exon_query_percent == 66.7
        assert annot.chrs["chr3"]["g5"].overlaps["other"][0].exon_target_percent == 86.9
        assert annot.chrs["chr3"]["g5"].overlaps["other"][0].min_exon_percent == 66.7
        assert annot.chrs["chr3"]["g5"].overlaps["other"][0].CDS_query_percent == 100.0
        assert annot.chrs["chr3"]["g5"].overlaps["other"][0].CDS_target_percent == 57.7
        assert annot.chrs["chr3"]["g5"].overlaps["other"][0].min_CDS_percent == 57.7
        assert annot.chrs["chr3"]["g5"].overlaps["other"][0].score == 8

        assert annot2.chrs["chr3"]["g4"].overlaps["other"][0].id == "g5"
        assert annot2.chrs["chr3"]["g4"].overlaps["other"][0].gene_query_percent == 72.7
        assert annot2.chrs["chr3"]["g4"].overlaps["other"][0].gene_target_percent == 66.7
        assert annot2.chrs["chr3"]["g4"].overlaps["other"][0].min_gene_percent == 66.7
        assert annot2.chrs["chr3"]["g4"].overlaps["other"][0].exon_query_percent == 86.9
        assert annot2.chrs["chr3"]["g4"].overlaps["other"][0].exon_target_percent == 66.7
        assert annot2.chrs["chr3"]["g4"].overlaps["other"][0].min_exon_percent == 66.7
        assert annot2.chrs["chr3"]["g4"].overlaps["other"][0].CDS_query_percent == 57.7
        assert annot2.chrs["chr3"]["g4"].overlaps["other"][0].CDS_target_percent == 100.0
        assert annot2.chrs["chr3"]["g4"].overlaps["other"][0].min_CDS_percent == 57.7
        assert annot2.chrs["chr3"]["g4"].overlaps["other"][0].score == 8

        annot.overlaps.clear(keep_other=True)

        assert annot.chrs["chr2"]["g2"].overlaps["other"][0].id == "g3"
        assert annot.chrs["chr2"]["g2"].overlaps["other"][0].CDSs_in_both == True
        assert annot.chrs["chr2"]["g2"].overlaps["other"][0].exons_in_both == True
        assert annot.chrs["chr2"]["g2"].overlaps["other"][0].orientation == True
        assert annot.chrs["chr2"]["g2"].overlaps["other"][0].gene_query_percent == 100.0
        assert annot.chrs["chr2"]["g2"].overlaps["other"][0].gene_target_percent == 100.0
        assert annot.chrs["chr2"]["g2"].overlaps["other"][0].min_gene_percent == 100.0
        assert annot.chrs["chr2"]["g2"].overlaps["other"][0].exon_query_percent == 100.0
        assert annot.chrs["chr2"]["g2"].overlaps["other"][0].exon_target_percent == 100.0
        assert annot.chrs["chr2"]["g2"].overlaps["other"][0].min_exon_percent == 100.0
        assert annot.chrs["chr2"]["g2"].overlaps["other"][0].CDS_query_percent == 100.0
        assert annot.chrs["chr2"]["g2"].overlaps["other"][0].CDS_target_percent == 100.0
        assert annot.chrs["chr2"]["g2"].overlaps["other"][0].min_CDS_percent == 100.0
        assert annot.chrs["chr2"]["g2"].overlaps["other"][0].score == 11

        assert annot2.chrs["chr2"]["g3"].overlaps["other"][0].id == "g2"
        assert annot2.chrs["chr2"]["g3"].overlaps["other"][0].CDSs_in_both == True
        assert annot2.chrs["chr2"]["g3"].overlaps["other"][0].exons_in_both == True
        assert annot2.chrs["chr2"]["g3"].overlaps["other"][0].orientation == True
        assert annot2.chrs["chr2"]["g3"].overlaps["other"][0].gene_query_percent == 100.0
        assert annot2.chrs["chr2"]["g3"].overlaps["other"][0].gene_target_percent == 100.0
        assert annot2.chrs["chr2"]["g3"].overlaps["other"][0].min_gene_percent == 100.0
        assert annot2.chrs["chr2"]["g3"].overlaps["other"][0].exon_query_percent == 100.0
        assert annot2.chrs["chr2"]["g3"].overlaps["other"][0].exon_target_percent == 100.0
        assert annot2.chrs["chr2"]["g3"].overlaps["other"][0].min_exon_percent == 100.0
        assert annot2.chrs["chr2"]["g3"].overlaps["other"][0].CDS_query_percent == 100.0
        assert annot2.chrs["chr2"]["g3"].overlaps["other"][0].CDS_target_percent == 100.0
        assert annot2.chrs["chr2"]["g3"].overlaps["other"][0].min_CDS_percent == 100.0
        assert annot2.chrs["chr2"]["g3"].overlaps["other"][0].score == 11

        assert annot.chrs["chr3"]["g5"].overlaps["other"][0].id == "g4"
        assert annot.chrs["chr3"]["g5"].overlaps["other"][0].gene_query_percent == 66.7
        assert annot.chrs["chr3"]["g5"].overlaps["other"][0].gene_target_percent == 72.7
        assert annot.chrs["chr3"]["g5"].overlaps["other"][0].min_gene_percent == 66.7
        assert annot.chrs["chr3"]["g5"].overlaps["other"][0].exon_query_percent == 66.7
        assert annot.chrs["chr3"]["g5"].overlaps["other"][0].exon_target_percent == 86.9
        assert annot.chrs["chr3"]["g5"].overlaps["other"][0].min_exon_percent == 66.7
        assert annot.chrs["chr3"]["g5"].overlaps["other"][0].CDS_query_percent == 100.0
        assert annot.chrs["chr3"]["g5"].overlaps["other"][0].CDS_target_percent == 57.7
        assert annot.chrs["chr3"]["g5"].overlaps["other"][0].min_CDS_percent == 57.7
        assert annot.chrs["chr3"]["g5"].overlaps["other"][0].score == 8

        assert annot2.chrs["chr3"]["g4"].overlaps["other"][0].id == "g5"
        assert annot2.chrs["chr3"]["g4"].overlaps["other"][0].gene_query_percent == 72.7
        assert annot2.chrs["chr3"]["g4"].overlaps["other"][0].gene_target_percent == 66.7
        assert annot2.chrs["chr3"]["g4"].overlaps["other"][0].min_gene_percent == 66.7
        assert annot2.chrs["chr3"]["g4"].overlaps["other"][0].exon_query_percent == 86.9
        assert annot2.chrs["chr3"]["g4"].overlaps["other"][0].exon_target_percent == 66.7
        assert annot2.chrs["chr3"]["g4"].overlaps["other"][0].min_exon_percent == 66.7
        assert annot2.chrs["chr3"]["g4"].overlaps["other"][0].CDS_query_percent == 57.7
        assert annot2.chrs["chr3"]["g4"].overlaps["other"][0].CDS_target_percent == 100.0
        assert annot2.chrs["chr3"]["g4"].overlaps["other"][0].min_CDS_percent == 57.7
        assert annot2.chrs["chr3"]["g4"].overlaps["other"][0].score == 8

        annot.overlaps.clear(keep_other=False)

        assert annot.chrs["chr2"]["g2"].overlaps["other"] == []

    def test_overlaps_shared_bases_and_frames(self, tmp_path):
        """
        CDS rows that overlap each other (a -1 ribosomal slippage rereads a base) count shared
        bases once, matching the covered_length CDS size, and in-frame overlap follows the
        annotated phases on both strands. The reverse hit mirrors query and target percents.
        """
        query_gff = tmp_path / "query.gff3"
        query_gff.write_text(
            "##gff-version 3\n"
            "chr1\tt\tgene\t5000\t6000\t.\t-\t.\tID=gm\n"
            "chr1\tt\tmRNA\t5000\t6000\t.\t-\t.\tID=gm.t1;Parent=gm\n"
            "chr1\tt\texon\t5000\t6000\t.\t-\t.\tID=gm.e1;Parent=gm.t1\n"
            "chr1\tt\tCDS\t5100\t5900\t.\t-\t0\tID=gm.c1;Parent=gm.t1\n"
            "chr1\tt\tgene\t8000\t9000\t.\t+\t.\tID=gs\n"
            "chr1\tt\tmRNA\t8000\t9000\t.\t+\t.\tID=gs.t1;Parent=gs\n"
            "chr1\tt\texon\t8000\t9000\t.\t+\t.\tID=gs.e1;Parent=gs.t1\n"
            "chr1\tt\tCDS\t8000\t8500\t.\t+\t0\tID=gs.c1;Parent=gs.t1\n"
            "chr1\tt\tCDS\t8500\t9000\t.\t+\t0\tID=gs.c1;Parent=gs.t1\n"
        )
        target_gff = tmp_path / "target.gff3"
        target_gff.write_text(
            "##gff-version 3\n"
            "chr1\tt\tgene\t5000\t6000\t.\t-\t.\tID=gm_inframe\n"
            "chr1\tt\tmRNA\t5000\t6000\t.\t-\t.\tID=gm_inframe.t1;Parent=gm_inframe\n"
            "chr1\tt\texon\t5000\t6000\t.\t-\t.\tID=gm_inframe.e1;Parent=gm_inframe.t1\n"
            "chr1\tt\tCDS\t5100\t5897\t.\t-\t0\tID=gm_inframe.c1;Parent=gm_inframe.t1\n"
            "chr1\tt\tgene\t5000\t6000\t.\t-\t.\tID=gm_shift\n"
            "chr1\tt\tmRNA\t5000\t6000\t.\t-\t.\tID=gm_shift.t1;Parent=gm_shift\n"
            "chr1\tt\texon\t5000\t6000\t.\t-\t.\tID=gm_shift.e1;Parent=gm_shift.t1\n"
            "chr1\tt\tCDS\t5100\t5898\t.\t-\t0\tID=gm_shift.c1;Parent=gm_shift.t1\n"
            "chr1\tt\tgene\t8000\t8600\t.\t+\t.\tID=gs2\n"
            "chr1\tt\tmRNA\t8000\t8600\t.\t+\t.\tID=gs2.t1;Parent=gs2\n"
            "chr1\tt\texon\t8000\t8600\t.\t+\t.\tID=gs2.e1;Parent=gs2.t1\n"
            "chr1\tt\tCDS\t8000\t8600\t.\t+\t0\tID=gs2.c1;Parent=gs2.t1\n"
        )
        annot = Annotation(str(query_gff), quiet=True)
        annot2 = Annotation(str(target_gff), quiet=True)
        annot.overlaps.detect(other=annot2, quiet=True)

        hits = {h.id: h for h in annot.chrs["chr1"]["gm"].overlaps["other"]}
        assert hits["gm_inframe"].CDS_query_percent == 99.6
        assert hits["gm_inframe"].protein_query_percent == 99.6
        assert hits["gm_inframe"].protein_target_percent == 100.0
        assert hits["gm_shift"].CDS_query_percent == 99.8
        assert hits["gm_shift"].protein_query_percent == 0
        assert hits["gm_shift"].protein_target_percent == 0

        hit = annot.chrs["chr1"]["gs"].overlaps["other"][0]
        assert hit.id == "gs2"
        # The base reread at 8500 is counted once: 601 shared bases of 1001 and 601
        assert hit.CDS_query_percent == 60.0
        assert hit.CDS_target_percent == 100.0
        # Only the first row (8000-8500) is read in the frame of gs2
        assert hit.protein_query_percent == 50.0
        assert hit.protein_target_percent == 83.4
        assert hit.score == 8

        reverse = annot2.chrs["chr1"]["gs2"].overlaps["other"][0]
        assert reverse.id == "gs"
        assert reverse.CDS_query_percent == 100.0
        assert reverse.CDS_target_percent == 60.0
        assert reverse.protein_query_percent == 83.4
        assert reverse.protein_target_percent == 50.0

        annot.overlaps.clear()
        annot.overlaps.detect(quiet=True)
        self_hit = annot.chrs["chr1"]["gs"].overlaps["self"]
        assert self_hit == []

        annot3 = Annotation(str(query_gff), quiet=True)
        annot.overlaps.clear()
        annot.overlaps.detect(other=annot3, quiet=True)
        same = [h for h in annot.chrs["chr1"]["gs"].overlaps["other"] if h.id == "gs"][0]
        assert same.CDS_query_percent == 100.0
        assert same.CDS_target_percent == 100.0
        assert same.score == 11


# ============================================================
# Testing transcript combining
# ============================================================

class TestTranscriptCombining:
    def test_transcripts_to_combine(self, transcripts_to_combine_gff3_file, transcripts_to_combine_fasta_file):
        g = Genome("transcripts_to_combine", transcripts_to_combine_fasta_file, quiet=True)
        annot = Annotation(transcripts_to_combine_gff3_file, genome=g, quiet=True)
        assert len(annot.chrs["chr1"]["g1"].transcripts) == 1
        assert len(annot.chrs["chr2"]["g2"].transcripts) == 3
        assert len(annot.chrs["chr7"]["g3"].transcripts) == 4
        assert len(annot.chrs["chr17"]["g4"].transcripts) == 2

        assert annot.chrs["chr17"]["g4"].start == 200
        assert annot.chrs["chr17"]["g4"].end == 1800
        assert annot.chrs["chr17"]["g4"].transcripts["g4_mRNA1"].start == 200
        assert annot.chrs["chr17"]["g4"].transcripts["g4_mRNA1"].end == 1600

        annot.combine_transcripts(quiet=True, redetect_CDS=False)
        assert len(annot.chrs["chr1"]["g1"].transcripts) == 1
        assert len(annot.chrs["chr2"]["g2"].transcripts) == 1
        assert len(annot.chrs["chr7"]["g3"].transcripts) == 1
        assert len(annot.chrs["chr17"]["g4"].transcripts) == 1

        assert "g1_t001" in annot.chrs["chr1"]["g1"].transcripts
        assert "g2_t001" in annot.chrs["chr2"]["g2"].transcripts
        assert "g3_t001" in annot.chrs["chr7"]["g3"].transcripts
        assert "g4_t001" in annot.chrs["chr17"]["g4"].transcripts

        assert len(annot.chrs["chr1"]["g1"].transcripts["g1_t001"].exons) == 2
        assert len(annot.chrs["chr2"]["g2"].transcripts["g2_t001"].exons) == 3
        assert len(annot.chrs["chr7"]["g3"].transcripts["g3_t001"].exons) == 3
        assert len(annot.chrs["chr17"]["g4"].transcripts["g4_t001"].exons) == 2

        assert len(annot.chrs["chr1"]["g1"].transcripts["g1_t001"].CDSs) == 1
        assert len(annot.chrs["chr2"]["g2"].transcripts["g2_t001"].CDSs) == 0
        assert len(annot.chrs["chr7"]["g3"].transcripts["g3_t001"].CDSs) == 0
        assert len(annot.chrs["chr17"]["g4"].transcripts["g4_t001"].CDSs) == 1

        assert annot.chrs["chr1"]["g1"].transcripts["g1_t001"].exons[0].start == 1000
        assert annot.chrs["chr1"]["g1"].transcripts["g1_t001"].exons[0].end == 4000
        assert annot.chrs["chr1"]["g1"].transcripts["g1_t001"].exons[1].start == 5000
        assert annot.chrs["chr1"]["g1"].transcripts["g1_t001"].exons[1].end == 8000

        assert annot.chrs["chr2"]["g2"].transcripts["g2_t001"].exons[0].start == 700
        assert annot.chrs["chr2"]["g2"].transcripts["g2_t001"].exons[0].end == 2000
        assert annot.chrs["chr2"]["g2"].transcripts["g2_t001"].exons[1].start == 2600
        assert annot.chrs["chr2"]["g2"].transcripts["g2_t001"].exons[1].end == 2800
        assert annot.chrs["chr2"]["g2"].transcripts["g2_t001"].exons[2].start == 3000
        assert annot.chrs["chr2"]["g2"].transcripts["g2_t001"].exons[2].end == 3200

        assert annot.chrs["chr7"]["g3"].transcripts["g3_t001"].exons[0].start == 100
        assert annot.chrs["chr7"]["g3"].transcripts["g3_t001"].exons[0].end == 600
        assert annot.chrs["chr7"]["g3"].transcripts["g3_t001"].exons[1].start == 1000
        assert annot.chrs["chr7"]["g3"].transcripts["g3_t001"].exons[1].end == 1800
        assert annot.chrs["chr7"]["g3"].transcripts["g3_t001"].exons[2].start == 2000
        assert annot.chrs["chr7"]["g3"].transcripts["g3_t001"].exons[2].end == 2400

        assert annot.chrs["chr17"]["g4"].transcripts["g4_t001"].exons[0].start == 200
        assert annot.chrs["chr17"]["g4"].transcripts["g4_t001"].exons[0].end == 1000
        assert annot.chrs["chr17"]["g4"].transcripts["g4_t001"].exons[1].start == 1200
        assert annot.chrs["chr17"]["g4"].transcripts["g4_t001"].exons[1].end == 1800

        assert annot.chrs["chr7"]["g3"].transcripts["g3_t001"].exons[1].parents == ["g3_t001"]

    # def test_transcripts_to_combine_redetect_CDS(self, transcripts_to_combine_gff3_file, transcripts_to_combine_fasta_file):
    #     g = Genome("transcripts_to_combine", transcripts_to_combine_fasta_file, quiet=True)
    #     annot = Annotation(transcripts_to_combine_gff3_file, genome=g, quiet=True)
    #     assert len(annot.chrs["chr1"]["g1"].transcripts) == 1
    #     assert len(annot.chrs["chr2"]["g2"].transcripts) == 3
    #     assert len(annot.chrs["chr7"]["g3"].transcripts) == 4
    #     assert len(annot.chrs["chr17"]["g4"].transcripts) == 2

    #     assert annot.chrs["chr17"]["g4"].start == 200
    #     assert annot.chrs["chr17"]["g4"].end == 1800
    #     assert annot.chrs["chr17"]["g4"].transcripts["g4_mRNA1"].start == 200
    #     assert annot.chrs["chr17"]["g4"].transcripts["g4_mRNA1"].end == 1600

    #     assert annot.chrs["chr1"]["g1"].transcripts["g1_mRNA1"].CDSs["g1_CDS1"].CDS_segments[0].start == 1200
    #     assert annot.chrs["chr1"]["g1"].transcripts["g1_mRNA1"].CDSs["g1_CDS1"].CDS_segments[0].end == 4000
    #     assert annot.chrs["chr1"]["g1"].transcripts["g1_mRNA1"].CDSs["g1_CDS1"].CDS_segments[1].start == 5000
    #     assert annot.chrs["chr1"]["g1"].transcripts["g1_mRNA1"].CDSs["g1_CDS1"].CDS_segments[1].end == 6000

    #     assert annot.chrs["chr17"]["g4"].transcripts["g4_mRNA1"].CDSs["g4_CDS1"].CDS_segments[0].start == 200
    #     assert annot.chrs["chr17"]["g4"].transcripts["g4_mRNA1"].CDSs["g4_CDS1"].CDS_segments[0].end == 1000
    #     assert annot.chrs["chr17"]["g4"].transcripts["g4_mRNA1"].CDSs["g4_CDS1"].CDS_segments[1].start == 1200
    #     assert annot.chrs["chr17"]["g4"].transcripts["g4_mRNA1"].CDSs["g4_CDS1"].CDS_segments[1].end == 1600

    #     annot.combine_transcripts(quiet=True, redetect_CDS=True, respect_non_coding=True, respect_non_combined=True)
    #     assert len(annot.chrs["chr1"]["g1"].transcripts) == 1
    #     assert len(annot.chrs["chr2"]["g2"].transcripts) == 1
    #     assert len(annot.chrs["chr7"]["g3"].transcripts) == 1
    #     assert len(annot.chrs["chr17"]["g4"].transcripts) == 1

    #     assert "g1_t001" in annot.chrs["chr1"]["g1"].transcripts
    #     assert "g2_t001" in annot.chrs["chr2"]["g2"].transcripts
    #     assert "g3_t001" in annot.chrs["chr7"]["g3"].transcripts
    #     assert "g4_t001" in annot.chrs["chr17"]["g4"].transcripts

    #     assert len(annot.chrs["chr1"]["g1"].transcripts["g1_t001"].exons) == 2
    #     assert len(annot.chrs["chr2"]["g2"].transcripts["g2_t001"].exons) == 3
    #     assert len(annot.chrs["chr7"]["g3"].transcripts["g3_t001"].exons) == 3
    #     assert len(annot.chrs["chr17"]["g4"].transcripts["g4_t001"].exons) == 2

    #     assert len(annot.chrs["chr1"]["g1"].transcripts["g1_t001"].CDSs) == 1
    #     assert len(annot.chrs["chr2"]["g2"].transcripts["g2_t001"].CDSs) == 0
    #     assert len(annot.chrs["chr7"]["g3"].transcripts["g3_t001"].CDSs) == 0
    #     assert len(annot.chrs["chr17"]["g4"].transcripts["g4_t001"].CDSs) == 1

    #     assert annot.chrs["chr1"]["g1"].transcripts["g1_t001"].CDSs["g1_CDS1"].CDS_segments[0].start == 1200
    #     assert annot.chrs["chr1"]["g1"].transcripts["g1_t001"].CDSs["g1_CDS1"].CDS_segments[0].end == 4000
    #     assert annot.chrs["chr1"]["g1"].transcripts["g1_t001"].CDSs["g1_CDS1"].CDS_segments[1].start == 5000
    #     assert annot.chrs["chr1"]["g1"].transcripts["g1_t001"].CDSs["g1_CDS1"].CDS_segments[1].end == 6000

    #     assert annot.chrs["chr17"]["g4"].transcripts["g4_t001"].CDSs["g4_CDS1"].CDS_segments[0].start != 200
    #     assert annot.chrs["chr17"]["g4"].transcripts["g4_t001"].CDSs["g4_CDS1"].CDS_segments[0].end != 1000
    #     assert annot.chrs["chr17"]["g4"].transcripts["g4_t001"].CDSs["g4_CDS1"].CDS_segments[1].start != 1200
    #     assert annot.chrs["chr17"]["g4"].transcripts["g4_t001"].CDSs["g4_CDS1"].CDS_segments[1].end != 1600

    #     assert annot.chrs["chr1"]["g1"].transcripts["g1_t001"].exons[0].start == 1000
    #     assert annot.chrs["chr1"]["g1"].transcripts["g1_t001"].exons[0].end == 4000
    #     assert annot.chrs["chr1"]["g1"].transcripts["g1_t001"].exons[1].start == 5000
    #     assert annot.chrs["chr1"]["g1"].transcripts["g1_t001"].exons[1].end == 8000

    #     assert annot.chrs["chr2"]["g2"].transcripts["g2_t001"].exons[0].start == 700
    #     assert annot.chrs["chr2"]["g2"].transcripts["g2_t001"].exons[0].end == 2000
    #     assert annot.chrs["chr2"]["g2"].transcripts["g2_t001"].exons[1].start == 2600
    #     assert annot.chrs["chr2"]["g2"].transcripts["g2_t001"].exons[1].end == 2800
    #     assert annot.chrs["chr2"]["g2"].transcripts["g2_t001"].exons[2].start == 3000
    #     assert annot.chrs["chr2"]["g2"].transcripts["g2_t001"].exons[2].end == 3200

    #     assert annot.chrs["chr7"]["g3"].transcripts["g3_t001"].exons[0].start == 100
    #     assert annot.chrs["chr7"]["g3"].transcripts["g3_t001"].exons[0].end == 600
    #     assert annot.chrs["chr7"]["g3"].transcripts["g3_t001"].exons[1].start == 1000
    #     assert annot.chrs["chr7"]["g3"].transcripts["g3_t001"].exons[1].end == 1800
    #     assert annot.chrs["chr7"]["g3"].transcripts["g3_t001"].exons[2].start == 2000
    #     assert annot.chrs["chr7"]["g3"].transcripts["g3_t001"].exons[2].end == 2400

    #     assert annot.chrs["chr17"]["g4"].transcripts["g4_t001"].exons[0].start == 200
    #     assert annot.chrs["chr17"]["g4"].transcripts["g4_t001"].exons[0].end == 1000
    #     assert annot.chrs["chr17"]["g4"].transcripts["g4_t001"].exons[1].start == 1200
    #     assert annot.chrs["chr17"]["g4"].transcripts["g4_t001"].exons[1].end == 1800

    #     assert annot.chrs["chr7"]["g3"].transcripts["g3_t001"].exons[1].parents == ["g3_t001"]

# ============================================================
# Testing CDS reformatting
# ============================================================

class TestCDSReformatting:
    def test_cds_reformatting(self, multiple_isoforms_gff3_file):
        annot = Annotation(multiple_isoforms_gff3_file, quiet=True)

        assert annot.chrs["chr1"]["gene_iso1"].transcripts["mRNA_iso1a"].CDSs["CDS_iso1a"].id == "CDS_iso1a"
        assert annot.chrs["chr1"]["gene_iso1"].transcripts["mRNA_iso1b"].CDSs["CDS_iso1b"].id == "CDS_iso1b"
        assert annot.chrs["chr1"]["gene_iso1"].transcripts["mRNA_iso1c"].CDSs["CDS_iso1c"].id == "CDS_iso1c"

        assert annot.chrs["chr1"]["gene_iso1"].transcripts["mRNA_iso1a"].CDSs["CDS_iso1a"].CDS_segments[0].id == "CDS_iso1a"
        assert annot.chrs["chr1"]["gene_iso1"].transcripts["mRNA_iso1a"].CDSs["CDS_iso1a"].CDS_segments[1].id == "CDS_iso1a"
        assert annot.chrs["chr1"]["gene_iso1"].transcripts["mRNA_iso1a"].CDSs["CDS_iso1a"].CDS_segments[2].id == "CDS_iso1a"

        assert annot.chrs["chr1"]["gene_iso1"].transcripts["mRNA_iso1b"].CDSs["CDS_iso1b"].CDS_segments[0].id == "CDS_iso1b"
        assert annot.chrs["chr1"]["gene_iso1"].transcripts["mRNA_iso1b"].CDSs["CDS_iso1b"].CDS_segments[1].id == "CDS_iso1b"

        assert annot.chrs["chr1"]["gene_iso1"].transcripts["mRNA_iso1c"].CDSs["CDS_iso1c"].CDS_segments[0].id == "CDS_iso1c"
        assert annot.chrs["chr1"]["gene_iso1"].transcripts["mRNA_iso1c"].CDSs["CDS_iso1c"].CDS_segments[1].id == "CDS_iso1c"

        annot.CDS_to_CDS_segment_ids()

        assert len(annot.chrs["chr1"]["gene_iso1"].transcripts["mRNA_iso1a"].CDSs) == 1
        assert len(annot.chrs["chr1"]["gene_iso1"].transcripts["mRNA_iso1b"].CDSs) == 1
        assert len(annot.chrs["chr1"]["gene_iso1"].transcripts["mRNA_iso1c"].CDSs) == 1

        assert annot.chrs["chr1"]["gene_iso1"].transcripts["mRNA_iso1a"].CDSs["mRNA_iso1a_CDS1"].id == "mRNA_iso1a_CDS1"
        assert annot.chrs["chr1"]["gene_iso1"].transcripts["mRNA_iso1b"].CDSs["mRNA_iso1b_CDS1"].id == "mRNA_iso1b_CDS1"
        assert annot.chrs["chr1"]["gene_iso1"].transcripts["mRNA_iso1c"].CDSs["mRNA_iso1c_CDS1"].id == "mRNA_iso1c_CDS1"

        assert len(annot.chrs["chr1"]["gene_iso1"].transcripts["mRNA_iso1a"].CDSs["mRNA_iso1a_CDS1"].CDS_segments) == 3
        assert len(annot.chrs["chr1"]["gene_iso1"].transcripts["mRNA_iso1b"].CDSs["mRNA_iso1b_CDS1"].CDS_segments) == 2
        assert len(annot.chrs["chr1"]["gene_iso1"].transcripts["mRNA_iso1c"].CDSs["mRNA_iso1c_CDS1"].CDS_segments) == 2

        assert annot.chrs["chr1"]["gene_iso1"].transcripts["mRNA_iso1a"].CDSs["mRNA_iso1a_CDS1"].CDS_segments[0].id == "mRNA_iso1a_CDS1_1"
        assert annot.chrs["chr1"]["gene_iso1"].transcripts["mRNA_iso1a"].CDSs["mRNA_iso1a_CDS1"].CDS_segments[1].id == "mRNA_iso1a_CDS1_2"
        assert annot.chrs["chr1"]["gene_iso1"].transcripts["mRNA_iso1a"].CDSs["mRNA_iso1a_CDS1"].CDS_segments[2].id == "mRNA_iso1a_CDS1_3"

        assert annot.chrs["chr1"]["gene_iso1"].transcripts["mRNA_iso1b"].CDSs["mRNA_iso1b_CDS1"].CDS_segments[0].id == "mRNA_iso1b_CDS1_1"
        assert annot.chrs["chr1"]["gene_iso1"].transcripts["mRNA_iso1b"].CDSs["mRNA_iso1b_CDS1"].CDS_segments[1].id == "mRNA_iso1b_CDS1_2"

        assert annot.chrs["chr1"]["gene_iso1"].transcripts["mRNA_iso1c"].CDSs["mRNA_iso1c_CDS1"].CDS_segments[0].id == "mRNA_iso1c_CDS1_1"
        assert annot.chrs["chr1"]["gene_iso1"].transcripts["mRNA_iso1c"].CDSs["mRNA_iso1c_CDS1"].CDS_segments[1].id == "mRNA_iso1c_CDS1_2"

        annot.CDS_segment_to_CDS_ids()

        assert len(annot.chrs["chr1"]["gene_iso1"].transcripts["mRNA_iso1a"].CDSs) == 1
        assert len(annot.chrs["chr1"]["gene_iso1"].transcripts["mRNA_iso1b"].CDSs) == 1
        assert len(annot.chrs["chr1"]["gene_iso1"].transcripts["mRNA_iso1c"].CDSs) == 1

        assert annot.chrs["chr1"]["gene_iso1"].transcripts["mRNA_iso1a"].CDSs["mRNA_iso1a_CDS1"].id == "mRNA_iso1a_CDS1"
        assert annot.chrs["chr1"]["gene_iso1"].transcripts["mRNA_iso1b"].CDSs["mRNA_iso1b_CDS1"].id == "mRNA_iso1b_CDS1"
        assert annot.chrs["chr1"]["gene_iso1"].transcripts["mRNA_iso1c"].CDSs["mRNA_iso1c_CDS1"].id == "mRNA_iso1c_CDS1"

        assert len(annot.chrs["chr1"]["gene_iso1"].transcripts["mRNA_iso1a"].CDSs["mRNA_iso1a_CDS1"].CDS_segments) == 3
        assert len(annot.chrs["chr1"]["gene_iso1"].transcripts["mRNA_iso1b"].CDSs["mRNA_iso1b_CDS1"].CDS_segments) == 2
        assert len(annot.chrs["chr1"]["gene_iso1"].transcripts["mRNA_iso1c"].CDSs["mRNA_iso1c_CDS1"].CDS_segments) == 2

        assert annot.chrs["chr1"]["gene_iso1"].transcripts["mRNA_iso1a"].CDSs["mRNA_iso1a_CDS1"].CDS_segments[0].id == "mRNA_iso1a_CDS1"
        assert annot.chrs["chr1"]["gene_iso1"].transcripts["mRNA_iso1a"].CDSs["mRNA_iso1a_CDS1"].CDS_segments[1].id == "mRNA_iso1a_CDS1"
        assert annot.chrs["chr1"]["gene_iso1"].transcripts["mRNA_iso1a"].CDSs["mRNA_iso1a_CDS1"].CDS_segments[2].id == "mRNA_iso1a_CDS1"

        assert annot.chrs["chr1"]["gene_iso1"].transcripts["mRNA_iso1b"].CDSs["mRNA_iso1b_CDS1"].CDS_segments[0].id == "mRNA_iso1b_CDS1"
        assert annot.chrs["chr1"]["gene_iso1"].transcripts["mRNA_iso1b"].CDSs["mRNA_iso1b_CDS1"].CDS_segments[1].id == "mRNA_iso1b_CDS1"

        assert annot.chrs["chr1"]["gene_iso1"].transcripts["mRNA_iso1c"].CDSs["mRNA_iso1c_CDS1"].CDS_segments[0].id == "mRNA_iso1c_CDS1"
        assert annot.chrs["chr1"]["gene_iso1"].transcripts["mRNA_iso1c"].CDSs["mRNA_iso1c_CDS1"].CDS_segments[1].id == "mRNA_iso1c_CDS1"

    def test_CDS_segment_to_CDS_ids_preserves_shared_ids_without_override(self, tmp_path):
        gff = tmp_path / "shared_cds.gff3"
        gff.write_text(
            "##gff-version 3\n"
            "chr1\tt\tgene\t100\t500\t.\t+\t.\tID=g1\n"
            "chr1\tt\tmRNA\t100\t500\t.\t+\t.\tID=t1;Parent=g1\n"
            "chr1\tt\texon\t100\t200\t.\t+\t.\tID=e1;Parent=t1\n"
            "chr1\tt\texon\t300\t500\t.\t+\t.\tID=e2;Parent=t1\n"
            "chr1\tt\tCDS\t100\t200\t.\t+\t0\tID=cds-NP_001;Parent=t1\n"
            "chr1\tt\tCDS\t300\t500\t.\t+\t1\tID=cds-NP_001;Parent=t1\n"
        )
        annot = Annotation(str(gff), quiet=True)
        annot.CDS_segment_to_CDS_ids(override=False)
        t = annot.chrs["chr1"]["g1"].transcripts["t1"]
        assert list(t.CDSs.keys()) == ["cds-NP_001"]
        assert [cs.id for cs in t.CDSs["cds-NP_001"].CDS_segments] == ["cds-NP_001", "cds-NP_001"]

        annot.CDS_segment_to_CDS_ids(override=True)
        assert list(t.CDSs.keys()) == ["t1_CDS1"]
        assert [cs.id for cs in t.CDSs["t1_CDS1"].CDS_segments] == ["t1_CDS1", "t1_CDS1"]

# ============================================================
# Testing synteny
# ============================================================

class TestSynteny:
    def test_synteny(self, synteny_before_liftover_gff3_file, synteny_after_liftover_gff3_file):

        annot_before = Annotation(synteny_before_liftover_gff3_file, quiet=True, define_synteny=True)

        assert annot_before.chrs["chr1"]["g1"].synteny.previous == None
        assert annot_before.chrs["chr1"]["g2"].synteny.previous == "g1"
        assert annot_before.chrs["chr1"]["g3"].synteny.previous == "g2"
        assert annot_before.chrs["chr1"]["g4"].synteny.previous == "g3"
        assert annot_before.chrs["chr1"]["g5"].synteny.previous == "g4"
        assert annot_before.chrs["chr1"]["g6"].synteny.previous == "g5"
        assert annot_before.chrs["chr1"]["g7"].synteny.previous == "g6"
        assert annot_before.chrs["chr1"]["g8"].synteny.previous == "g7"
        assert annot_before.chrs["chr1"]["g9"].synteny.previous == "g8"

        assert annot_before.chrs["chr1"]["g1"].synteny.next == "g2"
        assert annot_before.chrs["chr1"]["g2"].synteny.next == "g3"
        assert annot_before.chrs["chr1"]["g3"].synteny.next == "g4"
        assert annot_before.chrs["chr1"]["g4"].synteny.next == "g5"
        assert annot_before.chrs["chr1"]["g5"].synteny.next == "g6"
        assert annot_before.chrs["chr1"]["g6"].synteny.next == "g7"
        assert annot_before.chrs["chr1"]["g7"].synteny.next == "g8"
        assert annot_before.chrs["chr1"]["g8"].synteny.next == "g9"
        assert annot_before.chrs["chr1"]["g9"].synteny.next == None

        assert annot_before.chrs["chr1"]["g1"].synteny.order == 0
        assert annot_before.chrs["chr1"]["g2"].synteny.order == 1
        assert annot_before.chrs["chr1"]["g3"].synteny.order == 2
        assert annot_before.chrs["chr1"]["g4"].synteny.order == 3
        assert annot_before.chrs["chr1"]["g5"].synteny.order == 4
        assert annot_before.chrs["chr1"]["g6"].synteny.order == 5
        assert annot_before.chrs["chr1"]["g7"].synteny.order == 6
        assert annot_before.chrs["chr1"]["g8"].synteny.order == 7
        assert annot_before.chrs["chr1"]["g9"].synteny.order == 8

        annot_after = Annotation(synteny_after_liftover_gff3_file, quiet=True, original_annotation=annot_before, define_synteny=True)
        
        assert annot_after.unmapped == ["g6"]
        annot_after.update(quiet=True)
        assert annot_after.unmapped == ["g6"]

        assert annot_after.chrs["chr1"]["g1"].synteny.old_previous == None
        assert annot_after.chrs["chr1"]["g2"].synteny.old_previous == "g1"
        assert annot_after.chrs["chr1"]["g3"].synteny.old_previous == "g2"
        assert annot_after.chrs["chr1"]["g4"].synteny.old_previous == "g3"
        assert annot_after.chrs["chr1"]["g5"].synteny.old_previous == "g4"
        assert annot_after.chrs["chr1"]["g7"].synteny.old_previous == "g6"
        assert annot_after.chrs["chr1"]["g8"].synteny.old_previous == "g7"
        assert annot_after.chrs["chr1"]["g9"].synteny.old_previous == "g8"

        assert annot_after.chrs["chr1"]["g1"].synteny.old_next == "g2"
        assert annot_after.chrs["chr1"]["g2"].synteny.old_next == "g3"
        assert annot_after.chrs["chr1"]["g3"].synteny.old_next == "g4"
        assert annot_after.chrs["chr1"]["g4"].synteny.old_next == "g5"
        assert annot_after.chrs["chr1"]["g5"].synteny.old_next == "g6"
        assert annot_after.chrs["chr1"]["g7"].synteny.old_next == "g8"
        assert annot_after.chrs["chr1"]["g8"].synteny.old_next == "g9"
        assert annot_after.chrs["chr1"]["g9"].synteny.old_next == None

        assert annot_after.chrs["chr1"]["g1"].synteny.old_order == 0
        assert annot_after.chrs["chr1"]["g2"].synteny.old_order == 1
        assert annot_after.chrs["chr1"]["g3"].synteny.old_order == 2
        assert annot_after.chrs["chr1"]["g4"].synteny.old_order == 3
        assert annot_after.chrs["chr1"]["g5"].synteny.old_order == 4
        assert annot_after.chrs["chr1"]["g7"].synteny.old_order == 6
        assert annot_after.chrs["chr1"]["g8"].synteny.old_order == 7
        assert annot_after.chrs["chr1"]["g9"].synteny.old_order == 8

        assert annot_after.chrs["chr1"]["g1"].synteny.previous == None
        assert annot_after.chrs["chr1"]["g2"].synteny.previous == "g4"
        assert annot_after.chrs["chr1"]["g3"].synteny.previous == "g5"
        assert annot_after.chrs["chr1"]["g4"].synteny.previous == "g3"
        assert annot_after.chrs["chr1"]["g5"].synteny.previous == "g1"
        assert annot_after.chrs["chr1"]["g7"].synteny.previous == "g2"
        assert annot_after.chrs["chr1"]["g8"].synteny.previous == "g7"
        assert annot_after.chrs["chr1"]["g9"].synteny.previous == "g8"

        assert annot_after.chrs["chr1"]["g1"].synteny.next == "g5"
        assert annot_after.chrs["chr1"]["g2"].synteny.next == "g7"
        assert annot_after.chrs["chr1"]["g3"].synteny.next == "g4"
        assert annot_after.chrs["chr1"]["g4"].synteny.next == "g2"
        assert annot_after.chrs["chr1"]["g5"].synteny.next == "g3"
        assert annot_after.chrs["chr1"]["g7"].synteny.next == "g8"
        assert annot_after.chrs["chr1"]["g8"].synteny.next == "g9"
        assert annot_after.chrs["chr1"]["g9"].synteny.next == None

        assert annot_after.chrs["chr1"]["g1"].synteny.order == 0
        assert annot_after.chrs["chr1"]["g2"].synteny.order == 4
        assert annot_after.chrs["chr1"]["g3"].synteny.order == 2
        assert annot_after.chrs["chr1"]["g4"].synteny.order == 3
        assert annot_after.chrs["chr1"]["g5"].synteny.order == 1
        assert annot_after.chrs["chr1"]["g7"].synteny.order == 5
        assert annot_after.chrs["chr1"]["g8"].synteny.order == 6
        assert annot_after.chrs["chr1"]["g9"].synteny.order == 7

        assert annot_after.chrs["chr1"]["g1"].synteny.liftover_conserved == False
        assert annot_after.chrs["chr1"]["g2"].synteny.liftover_conserved == False
        assert annot_after.chrs["chr1"]["g3"].synteny.liftover_conserved == False
        assert annot_after.chrs["chr1"]["g4"].synteny.liftover_conserved == False
        assert annot_after.chrs["chr1"]["g5"].synteny.liftover_conserved == False
        assert annot_after.chrs["chr1"]["g7"].synteny.liftover_conserved == False
        assert annot_after.chrs["chr1"]["g8"].synteny.liftover_conserved == True
        assert annot_after.chrs["chr1"]["g9"].synteny.liftover_conserved == True

# ============================================================
# Testing subset
# ============================================================

class TestSubset:
    def test_subset(self, arabidopsis_araport11_gff3_file):

        annot = Annotation(arabidopsis_araport11_gff3_file, quiet=True)

        assert len(annot.all_gene_ids) == 3000

        annot.subset(gene_cap=300, quiet=True)

        assert len(annot.all_gene_ids) == 300

    def test_subset_no_gene_cap(self, arabidopsis_araport11_gff3_file):
        # gene_cap=None should retain all genes
        annot1 = Annotation(arabidopsis_araport11_gff3_file, quiet=True)
        assert len(annot1.all_gene_ids) == 3000
        annot1.subset(gene_cap=None, quiet=True)
        assert len(annot1.all_gene_ids) == 3000

        # no_gene_cap=True should retain all genes
        annot2 = Annotation(arabidopsis_araport11_gff3_file, quiet=True)
        annot2.subset(no_gene_cap=True, quiet=True)
        assert len(annot2.all_gene_ids) == 3000

        # gene_cap=0 should also disable the gene cap
        annot3 = Annotation(arabidopsis_araport11_gff3_file, quiet=True)
        annot3.subset(gene_cap=0, quiet=True)
        assert len(annot3.all_gene_ids) == 3000

    def test_subset_flexible_inputs(self, arabidopsis_araport11_gff3_file):
        # Passing list or tuple for chosen_features should work seamlessly
        annot_list = Annotation(arabidopsis_araport11_gff3_file, quiet=True)
        annot_list.subset(chosen_features=["Chr4"], no_gene_cap=True, quiet=True)
        assert len(annot_list.all_gene_ids) == 3000

        annot_tuple = Annotation(arabidopsis_araport11_gff3_file, quiet=True)
        annot_tuple.subset(chosen_features=("Chr4",), gene_cap=150, quiet=True)
        assert len(annot_tuple.all_gene_ids) == 150

    def test_subset_chr_cap_and_seed(self, test_data_dir):
        gff_path = str(test_data_dir / "input/annotation/for_merge_2.gff3")

        # chr_cap=2 with seed
        annot_a = Annotation(gff_path, quiet=True)
        chosen_a = annot_a.subset(chr_cap=2, no_gene_cap=True, no_min_genes=True, seed=42, quiet=True)
        assert len(chosen_a) == 2
        assert len(annot_a.chrs) == 2

        # Same seed should pick exact same chromosomes
        annot_b = Annotation(gff_path, quiet=True)
        chosen_b = annot_b.subset(chr_cap=2, no_gene_cap=True, no_min_genes=True, seed=42, quiet=True)
        assert chosen_a == chosen_b


# ============================================================
# Testing rework CDS
# ============================================================

class TestReworkCDS:
    def test_rework_cds(self, arabidopsis_tair10_fasta_file, arabidopsis_araport11_no_CDS_gff3_file, arabidopsis_araport11_with_CDS_gff3_file, tmp_path):

        output_dir = tmp_path

        genome = Genome("TAIR10", arabidopsis_tair10_fasta_file)
        # Renaming as aegis tidy does by default
        annot = Annotation(annot_file_path=arabidopsis_araport11_no_CDS_gff3_file, name="araport11_no_CDS", rework_all_CDSs=True, genome=genome, quiet=True, coding_ratio_threshold=0.4, rename_features=("CDS", "exon", "UTR"))

        annot.export.gff(output_dir=tmp_path, subfolder=False, quiet=True, clean_attributes=True)

        # Compare contents
        with open(arabidopsis_araport11_with_CDS_gff3_file, "r") as f:
            expected_content = f.read()
            
        with open(output_dir / "araport11_no_CDS_on_TAIR10_clean.gff3", "r") as f:
            generated_content = f.read()
            
        assert generated_content == expected_content, f"Output mismatch for {arabidopsis_araport11_with_CDS_gff3_file}"


# ============================================================
# Rework CDS Fallback and Generate Proteins Correct CDS
# ============================================================

class MockGenome:
    def __init__(self, seq_dict: dict[str, str]):
        self.name = "mock_genome"
        self.scaffolds = {k: Scaffold(k, v) for k, v in seq_dict.items()}
        self.dapfit = False
        self.dapmod = False
        self.confrenamed = False

    def get_scaffold(self, scaffold_id: str):
        return self.scaffolds.get(scaffold_id)


class TestAnnotationReworkCDSsFallback:
    def test_rework_cdss_fallback_to_trim_false(self, tmp_path):
        gff_content = (
            "##gff-version 3\n"
            "chr1\ttest\tgene\t1\t30\t.\t+\t.\tID=g1\n"
            "chr1\ttest\tmRNA\t1\t30\t.\t+\t.\tID=t1;Parent=g1\n"
            "chr1\ttest\texon\t1\t30\t.\t+\t.\tID=e1;Parent=t1\n"
        )
        gff_file = tmp_path / "test.gff3"
        gff_file.write_text(gff_content)

        genome = MockGenome({"chr1": "GGGGGGGGGGGGGGGGGGGGGGGGGGGGGG"})
        annot = Annotation(str(gff_file), genome=genome, quiet=True)

        annot.rework_CDSs(fallback_to_trim=False, quiet=True)
        t = annot.chrs["chr1"]["g1"].transcripts["t1"]
        assert t.coding is False
        assert len(t.CDSs) == 0

    def test_rework_cdss_fallback_to_trim_true(self, tmp_path):
        gff_content = (
            "##gff-version 3\n"
            "chr1\ttest\tgene\t1\t30\t.\t+\t.\tID=g1\n"
            "chr1\ttest\tmRNA\t1\t30\t.\t+\t.\tID=t1;Parent=g1\n"
            "chr1\ttest\texon\t1\t30\t.\t+\t.\tID=e1;Parent=t1\n"
        )
        gff_file = tmp_path / "test.gff3"
        gff_file.write_text(gff_content)

        genome = MockGenome({"chr1": "GGGGGGGGGGGGGGGGGGGGGGGGGGGGGG"})
        annot = Annotation(str(gff_file), genome=genome, quiet=True)

        annot.rework_CDSs(fallback_to_trim=True, quiet=True)
        t = annot.chrs["chr1"]["g1"].transcripts["t1"]
        assert t.coding is True
        assert len(t.CDSs) == 1
        cds = list(t.CDSs.values())[0]
        assert cds.protein is not None
        assert len(cds.protein) == 10


class TestAnnotationReworkCDSsRenaming:
    # The ORF (4..15) leaves a 5' and a 3' UTR
    GFF = (
        "##gff-version 3\n"
        "chr1\ttest\tgene\t1\t18\t.\t+\t.\tID=g1\n"
        "chr1\ttest\tmRNA\t1\t18\t.\t+\t.\tID=t1;Parent=g1\n"
        "chr1\ttest\texon\t1\t18\t.\t+\t.\tID=my_exon;Parent=t1\n"
    )

    def _annotation(self, tmp_path, **kwargs):
        gff_file = tmp_path / "test.gff3"
        gff_file.write_text(self.GFF)
        return Annotation(str(gff_file), genome=MockGenome({"chr1": "CCCATGAAACCCTAAGGG"}), quiet=True, **kwargs)

    @staticmethod
    def _ids(annot):
        t = annot.chrs["chr1"]["g1"].transcripts["t1"]
        return [e.id for e in t.exons], list(t.CDSs), [u.id for c in t.CDSs.values() for u in c.UTRs]

    def test_new_CDS_and_UTRs_are_named(self, tmp_path):
        annot = self._annotation(tmp_path)
        annot.rework_CDSs(quiet=True)
        assert self._ids(annot) == (["my_exon"], ["t1_CDS001"], ["g1_u001", "g1_u002"])

    def test_reworked_UTRs_shared_between_transcripts_share_their_id(self, tmp_path):
        # t1 and t2 share the 5' UTR (1..3) but not the 3' UTR
        gff_file = tmp_path / "test.gff3"
        gff_file.write_text(self.GFF.replace("\tgene\t1\t18\t", "\tgene\t1\t30\t") + (
            "chr1\ttest\tmRNA\t1\t30\t.\t+\t.\tID=t2;Parent=g1\n"
            "chr1\ttest\texon\t1\t30\t.\t+\t.\tID=e2;Parent=t2\n"
        ))
        annot = Annotation(str(gff_file), genome=MockGenome({"chr1": "CCCATGAAACCCTAAGGG" + "C" * 12}), quiet=True)
        annot.rework_CDSs(quiet=True)
        utrs = {t.id: [(u.start, u.id) for c in t.CDSs.values() for u in c.UTRs] for t in annot.chrs["chr1"]["g1"].transcripts.values()}
        assert utrs == {"t1": [(1, "g1_u001"), (16, "g1_u002")], "t2": [(1, "g1_u001"), (16, "g1_u003")]}

    def test_only_reworked_transcripts_are_renamed(self, tmp_path):
        # Without override only non-coding t1 is reworked; coding t2 keeps its CDS ID
        gff_file = tmp_path / "test.gff3"
        gff_file.write_text(self.GFF + (
            "chr1\ttest\tgene\t19\t36\t.\t+\t.\tID=g2\n"
            "chr1\ttest\tmRNA\t19\t36\t.\t+\t.\tID=t2;Parent=g2\n"
            "chr1\ttest\texon\t19\t36\t.\t+\t.\tID=e2;Parent=t2\n"
            "chr1\ttest\tCDS\t22\t33\t.\t+\t0\tID=my_cds;Parent=t2\n"
        ))
        annot = Annotation(str(gff_file), genome=MockGenome({"chr1": "CCCATGAAACCCTAAGGG" * 2}), quiet=True)
        annot.rework_CDSs(override=False, quiet=True)
        assert self._ids(annot)[1] == ["t1_CDS001"]
        assert list(annot.chrs["chr1"]["g2"].transcripts["t2"].CDSs) == ["my_cds"]

    def test_unchanged_CDS_and_UTRs_keep_their_ids_and_attributes(self, tmp_path):
        gff_file = tmp_path / "test.gff3"
        gff_file.write_text(self.GFF + (
            "chr1\ttest\tfive_prime_UTR\t1\t3\t.\t+\t.\tID=my_utr5;Parent=t1\n"
            "chr1\ttest\tCDS\t4\t15\t.\t+\t0\tID=my_cds;Parent=t1;product=foo\n"
            "chr1\ttest\tthree_prime_UTR\t16\t18\t.\t+\t.\tID=my_utr3;Parent=t1\n"
        ))
        annot = Annotation(str(gff_file), genome=MockGenome({"chr1": "CCCATGAAACCCTAAGGG"}), quiet=True)
        annot.rework_CDSs(quiet=True)
        assert self._ids(annot) == (["my_exon"], ["my_cds"], ["my_utr5", "my_utr3"])
        cds = annot.chrs["chr1"]["g1"].transcripts["t1"].CDSs["my_cds"]
        assert cds.protein.id == "my_cds.prot"
        assert all("product=foo" in cs.misc_attributes for cs in cds.CDS_segments)

    def test_changed_CDS_is_named_and_unchanged_UTRs_keep_their_ids(self, tmp_path):
        # The read CDS (4..9) lacks the stop codon, the reworked one is 4..15: the 5' UTR is unchanged
        gff_file = tmp_path / "test.gff3"
        gff_file.write_text(self.GFF + (
            "chr1\ttest\tfive_prime_UTR\t1\t3\t.\t+\t.\tID=my_utr5;Parent=t1\n"
            "chr1\ttest\tCDS\t4\t9\t.\t+\t0\tID=my_cds;Parent=t1\n"
            "chr1\ttest\tthree_prime_UTR\t10\t18\t.\t+\t.\tID=my_utr3;Parent=t1\n"
        ))
        annot = Annotation(str(gff_file), genome=MockGenome({"chr1": "CCCATGAAACCCTAAGGG"}), quiet=True, consider_read_utrs=True)
        annot.rework_CDSs(quiet=True)
        assert self._ids(annot) == (["my_exon"], ["t1_CDS001"], ["my_utr5", "g1_u001"])

    def test_UTRs_of_transcripts_not_reworked_are_kept(self, tmp_path):
        # Without override only non-coding t2 is reworked; its 5' UTR is shared with t1 and takes its id
        gff_file = tmp_path / "test.gff3"
        gff_file.write_text(self.GFF.replace("\tgene\t1\t18\t", "\tgene\t1\t30\t") + (
            "chr1\ttest\tfive_prime_UTR\t1\t3\t.\t+\t.\tID=my_utr5;Parent=t1\n"
            "chr1\ttest\tCDS\t4\t15\t.\t+\t0\tID=my_cds;Parent=t1\n"
            "chr1\ttest\tthree_prime_UTR\t16\t18\t.\t+\t.\tID=my_utr3;Parent=t1\n"
            "chr1\ttest\tmRNA\t1\t30\t.\t+\t.\tID=t2;Parent=g1\n"
            "chr1\ttest\texon\t1\t30\t.\t+\t.\tID=e2;Parent=t2\n"
        ))
        annot = Annotation(str(gff_file), genome=MockGenome({"chr1": "CCCATGAAACCCTAAGGG" + "C" * 12}), quiet=True, consider_read_utrs=True)
        annot.rework_CDSs(override=False, quiet=True)
        ids = {t.id: (list(t.CDSs), [u.id for c in t.CDSs.values() for u in c.UTRs]) for t in annot.chrs["chr1"]["g1"].transcripts.values()}
        assert ids == {"t1": (["my_cds"], ["my_utr5", "my_utr3"]), "t2": (["t2_CDS001"], ["my_utr5", "g1_u001"])}

    def test_new_UTRs_are_numbered_in_transcript_order_on_minus_strand(self, tmp_path):
        gff_file = tmp_path / "test.gff3"
        gff_file.write_text(self.GFF.replace("\t+\t", "\t-\t"))
        annot = Annotation(str(gff_file), genome=MockGenome({"chr1": "CCCTTAGGGTTTCATGGG"}), quiet=True)
        annot.rework_CDSs(quiet=True)
        t = annot.chrs["chr1"]["g1"].transcripts["t1"]
        assert sorted((u.prime, u.id) for c in t.CDSs.values() for u in c.UTRs) == [("3'", "g1_u002"), ("5'", "g1_u001")]

    def test_constructor_renames_only_reworked_features(self, tmp_path):
        # e.g. tidy (without --rename-subfeature-ids) passes rename_features=(): only new CDSs and UTRs get ids
        annot = self._annotation(tmp_path, rework_all_CDSs=True, rename_features=())
        assert self._ids(annot) == (["my_exon"], ["t1_CDS001"], ["g1_u001", "g1_u002"])


class TestAnnotationRenameKeepNumbers:
    @staticmethod
    def _annotation(tmp_path, transcripts):
        # transcripts: (transcript id, exon id, exon start, exon end)
        lines = ["##gff-version 3", "chr1\ttest\tgene\t1\t100\t.\t+\t.\tID=g1"]
        for t_id, e_id, start, end in transcripts:
            lines.append(f"chr1\ttest\tmRNA\t{start}\t{end}\t.\t+\t.\tID={t_id};Parent=g1")
            lines.append(f"chr1\ttest\texon\t{start}\t{end}\t.\t+\t.\tID={e_id};Parent={t_id}")
        gff_file = tmp_path / "test.gff3"
        gff_file.write_text("\n".join(lines) + "\n")
        return Annotation(str(gff_file), quiet=True)

    @staticmethod
    def _ids(annot):
        return sorted((t.id, [e.id for e in t.exons]) for t in annot.chrs["chr1"]["g1"].transcripts.values())

    def test_unambiguous_numbers_are_kept(self, tmp_path):
        annot = self._annotation(tmp_path, [("g1.2", "g1:exon:4", 1, 50), ("g1.3", "g1:exon:7", 60, 100)])
        annot.rename_ids(features=("transcript", "exon"), keep_subfeature_numbers=True, quiet=True)
        assert self._ids(annot) == [("g1_t002", ["g1_e004"]), ("g1_t003", ["g1_e007"])]

    def test_ambiguous_numbers_are_renumbered(self, tmp_path):
        # NCBI-like: transcript versions and per-transcript exon numbers repeat across the gene
        annot = self._annotation(tmp_path, [("rna-NM_1.2", "exon-NM_1.2-1", 1, 50), ("rna-NM_2.2", "exon-NM_2.2-1", 60, 100)])
        annot.rename_ids(features=("transcript", "exon"), keep_subfeature_numbers=True, quiet=True)
        assert self._ids(annot) == [("g1_t001", ["g1_e001"]), ("g1_t002", ["g1_e002"])]

    def test_unseparated_transcript_digits_are_numbered_sequentially(self, tmp_path):
        # 8x ('GSVIVG00029992001') and 12XNCBI ('LOC100240772') trailing digits are locus numbers, not isoform numbers
        gff = tmp_path / "unsep.gff3"
        gff.write_text(
            "##gff-version 3\n"
            "chr1\ttest\tgene\t1\t100\t.\t+\t.\tID=GSVIVG00029992001\n"
            "chr1\ttest\tmRNA\t1\t100\t.\t+\t.\tID=GSVIVG00029992001_t;Parent=GSVIVG00029992001\n"
            "chr1\ttest\texon\t1\t100\t.\t+\t.\tID=e1;Parent=GSVIVG00029992001_t\n"
            "chr1\ttest\tgene\t200\t300\t.\t+\t.\tID=GSVIVG00029992002\n"
            "chr1\ttest\tmRNA\t200\t300\t.\t+\t.\tID=GSVIVT00029992002;Parent=GSVIVG00029992002\n"
            "chr1\ttest\texon\t200\t300\t.\t+\t.\tID=e2;Parent=GSVIVT00029992002\n"
            "chr1\ttest\tgene\t400\t500\t.\t+\t.\tID=gene-LOC100240772\n"
            "chr1\ttest\tmRNA\t400\t500\t.\t+\t.\tID=LOC100240772;Parent=gene-LOC100240772\n"
            "chr1\ttest\texon\t400\t500\t.\t+\t.\tID=e3;Parent=LOC100240772\n"
            "chr1\ttest\tgene\t600\t700\t.\t+\t.\tID=G4\n"
            "chr1\ttest\tmRNA\t600\t650\t.\t+\t.\tID=G4.t03;Parent=G4\n"
            "chr1\ttest\texon\t600\t650\t.\t+\t.\tID=G4:exon:1;Parent=G4.t03\n"
            "chr1\ttest\tmRNA\t600\t700\t.\t+\t.\tID=G4-T5;Parent=G4\n"
            "chr1\ttest\texon\t600\t700\t.\t+\t.\tID=G4:exon:2;Parent=G4-T5\n"
        )
        annot = Annotation(str(gff), quiet=True)
        annot.rename_ids(features=("gene", "transcript"), strip_gene_tag=True, keep_subfeature_numbers=True, quiet=True)
        assert list(annot.chrs["chr1"]["GSVIVG00029992001"].transcripts) == ["GSVIVG00029992001_t001"]
        assert list(annot.chrs["chr1"]["GSVIVG00029992002"].transcripts) == ["GSVIVG00029992002_t001"]
        assert list(annot.chrs["chr1"]["LOC100240772"].transcripts) == ["LOC100240772_t001"]
        assert sorted(annot.chrs["chr1"]["G4"].transcripts) == ["G4_t003", "G4_t005"]


class TestAnnotationUTRIdentity:
    # Two exons (1..10, 20..40) and a CDS 25..34: UTRs 1..10 and 20..24 (5') and 35..40 (3')
    GFF = (
        "##gff-version 3\n"
        "chr1\ttest\tgene\t1\t40\t.\t+\t.\tID=g1\n"
        "chr1\ttest\tmRNA\t1\t40\t.\t+\t.\tID=t1;Parent=g1\n"
        "chr1\ttest\texon\t1\t10\t.\t+\t.\tID=e1;Parent=t1\n"
        "chr1\ttest\texon\t20\t40\t.\t+\t.\tID=e2;Parent=t1\n"
        "chr1\ttest\tCDS\t25\t34\t.\t+\t0\tID=c1;Parent=t1\n"
    )

    def _utrs(self, tmp_path, utr_lines=""):
        gff_file = tmp_path / "test.gff3"
        gff_file.write_text(self.GFF + utr_lines)
        annot = Annotation(str(gff_file), quiet=True)
        return annot, annot.chrs["chr1"]["g1"].transcripts["t1"].CDSs["c1"].UTRs

    def test_read_UTRs_keep_their_ids_and_attributes(self, tmp_path):
        _, utrs = self._utrs(tmp_path, "chr1\ttest\tfive_prime_UTR\t1\t10\t.\t+\t.\tID=utr_a;Parent=t1;Note=x\n")
        assert [(u.start, u.id) for u in utrs] == [(1, "utr_a"), (20, "g1_u001"), (35, "g1_u002")]
        assert utrs[0].misc_attributes == ["Note=x"]

    def test_new_UTRs_do_not_reuse_kept_ids(self, tmp_path):
        _, utrs = self._utrs(tmp_path, "chr1\ttest\tthree_prime_UTR\t35\t40\t.\t+\t.\tID=g1_u001;Parent=t1\n")
        assert [(u.start, u.id) for u in utrs] == [(1, "g1_u002"), (20, "g1_u003"), (35, "g1_u001")]

    def test_ids_survive_updates(self, tmp_path):
        annot, utrs = self._utrs(tmp_path)
        annot.rename_ids(features=("UTR",), quiet=True)
        renamed = [u.id for u in utrs]
        annot.update(quiet=True)
        assert [u.id for u in annot.chrs["chr1"]["g1"].transcripts["t1"].CDSs["c1"].UTRs] == renamed == ["g1_u001", "g1_u002", "g1_u003"]


class TestAnnotationDerivedUTRIds:
    # Derived UTRs are named after their gene (<gene>_u<n>), whether or not UTRs are renamed
    @staticmethod
    def _annotation(tmp_path, rows, **kwargs):
        gff_file = tmp_path / "test.gff3"
        gff_file.write_text("##gff-version 3\n" + "".join(f"chr1\ttest\t{row}\n" for row in rows))
        return Annotation(str(gff_file), quiet=True, **kwargs)

    @staticmethod
    def _utrs(annot, g_id="g1"):
        return {t.id: [(u.start, u.id) for c in t.CDSs.values() for u in c.UTRs] for t in annot.chrs["chr1"][g_id].transcripts.values()}

    def test_derived_UTRs_are_named_after_their_gene(self, tmp_path):
        annot = self._annotation(tmp_path, [
            "gene\t1\t18\t.\t+\t.\tID=g1",
            "mRNA\t1\t18\t.\t+\t.\tID=t1;Parent=g1",
            "exon\t1\t18\t.\t+\t.\tID=e1;Parent=t1",
            "CDS\t4\t15\t.\t+\t0\tID=cds-XP_1;Parent=t1",
        ])
        assert self._utrs(annot) == {"t1": [(1, "g1_u001"), (16, "g1_u002")]}
        assert not any(u.provisional for c in annot.chrs["chr1"]["g1"].transcripts["t1"].CDSs.values() for u in c.UTRs)

    def test_minus_strand_is_numbered_in_transcript_order(self, tmp_path):
        annot = self._annotation(tmp_path, [
            "gene\t1\t18\t.\t-\t.\tID=g1",
            "mRNA\t1\t18\t.\t-\t.\tID=t1;Parent=g1",
            "exon\t1\t18\t.\t-\t.\tID=e1;Parent=t1",
            "CDS\t4\t15\t.\t-\t0\tID=c1;Parent=t1",
        ])
        assert self._utrs(annot) == {"t1": [(1, "g1_u002"), (16, "g1_u001")]}

    def test_derived_UTR_takes_the_id_of_a_read_one_with_its_coordinates(self, tmp_path):
        # t2's 5' UTR is derived with the coordinates of t1's read one, listed first
        annot = self._annotation(tmp_path, [
            "gene\t1\t30\t.\t+\t.\tID=g1",
            "mRNA\t1\t30\t.\t+\t.\tID=t2;Parent=g1",
            "exon\t1\t30\t.\t+\t.\tID=e2;Parent=t2",
            "CDS\t4\t15\t.\t+\t0\tID=c2;Parent=t2",
            "mRNA\t1\t18\t.\t+\t.\tID=t1;Parent=g1",
            "exon\t1\t18\t.\t+\t.\tID=e1;Parent=t1",
            "five_prime_UTR\t1\t3\t.\t+\t.\tID=my_utr5;Parent=t1",
            "CDS\t4\t15\t.\t+\t0\tID=c1;Parent=t1",
        ])
        assert self._utrs(annot) == {"t1": [(1, "my_utr5"), (16, "g1_u001")], "t2": [(1, "my_utr5"), (16, "g1_u002")]}

    def test_UTRs_derived_after_loading_are_named_on_update(self, tmp_path):
        annot = self._annotation(tmp_path, [
            "gene\t1\t18\t.\t+\t.\tID=g1",
            "mRNA\t1\t18\t.\t+\t.\tID=t1;Parent=g1",
            "exon\t1\t18\t.\t+\t.\tID=e1;Parent=t1",
            "CDS\t4\t15\t.\t+\t0\tID=c1;Parent=t1",
        ])
        t = annot.chrs["chr1"]["g1"].transcripts["t1"]
        t.exons[0].end = 24
        t.update()
        assert [(u.end, u.id, u.provisional) for c in t.CDSs.values() for u in c.UTRs] == [(3, "g1_u001", False), (24, "c1_u1", True)]
        annot.update(quiet=True)
        assert self._utrs(annot) == {"t1": [(1, "g1_u001"), (16, "g1_u002")]}


class TestAnnotationSharedExonsUTRs:
    # Two transcripts share exon start and CDS, so their 5' UTR (1..3) is one shared feature; their exons
    # (per-transcript ids) are shared when identical
    @staticmethod
    def _annotation(tmp_path, second_exon_end):
        gff_file = tmp_path / "test.gff3"
        gff_file.write_text(
            "##gff-version 3\n"
            "chr1\ttest\tgene\t1\t30\t.\t+\t.\tID=g1\n"
            "chr1\ttest\tmRNA\t1\t18\t.\t+\t.\tID=g1.1;Parent=g1\n"
            "chr1\ttest\texon\t1\t18\t.\t+\t.\tID=g1.1_exon1;Parent=g1.1\n"
            "chr1\ttest\tCDS\t4\t15\t.\t+\t0\tID=g1.1_cds;Parent=g1.1\n"
            f"chr1\ttest\tmRNA\t1\t{second_exon_end}\t.\t+\t.\tID=g1.2;Parent=g1\n"
            f"chr1\ttest\texon\t1\t{second_exon_end}\t.\t+\t.\tID=g1.2_exon1;Parent=g1.2\n"
            "chr1\ttest\tCDS\t4\t15\t.\t+\t0\tID=g1.2_cds;Parent=g1.2\n"
        )
        return Annotation(str(gff_file), quiet=True)

    @staticmethod
    def _utr_ids(annot):
        return [[(u.start, u.id, u.parents) for c in t.CDSs.values() for u in c.UTRs] for t in annot.chrs["chr1"]["g1"].transcripts.values()]

    def test_shared_UTR_shares_its_id_without_renaming(self, tmp_path):
        # Derived UTRs are named after their gene (see TestAnnotationDerivedUTRIds)
        annot = self._annotation(tmp_path, 30)
        assert self._utr_ids(annot) == [
            [(1, "g1_u001", ["g1.1", "g1.2"]), (16, "g1_u002", ["g1.1"])],
            [(1, "g1_u001", ["g1.1", "g1.2"]), (16, "g1_u003", ["g1.2"])],
        ]

    def test_shared_UTR_shares_its_id_when_existing_ids_are_kept(self, tmp_path):
        annot = self._annotation(tmp_path, 30)
        annot.rename_ids(features=("UTR",), keep_existing_ids_if_derived_from_base_id=True, quiet=True)
        ids = [[u_id for _, u_id, _ in t] for t in self._utr_ids(annot)]
        assert ids == [["g1_u001", "g1_u002"], ["g1_u001", "g1_u003"]]

    def test_shared_exon_shares_its_id(self, tmp_path):
        annot = self._annotation(tmp_path, 18)
        exons = [e for t in annot.chrs["chr1"]["g1"].transcripts.values() for e in t.exons]
        assert [(e.id, e.parents) for e in exons] == [("g1.1_exon1", ["g1.1", "g1.2"])] * 2


class TestCDSSegmentsInIntrons:
    # Exons 1..100, 200..300, 400..500 (intron 101..199 and 301..399)
    EXONS = (
        "##gff-version 3\n"
        "chr1\ttest\tgene\t1\t500\t.\t+\t.\tID=g1\n"
        "chr1\ttest\tmRNA\t1\t500\t.\t+\t.\tID=t1;Parent=g1\n"
        "chr1\ttest\texon\t1\t100\t.\t+\t.\tID=e1;Parent=t1\n"
        "chr1\ttest\texon\t200\t300\t.\t+\t.\tID=e2;Parent={e2_parents}\n"
        "chr1\ttest\texon\t400\t500\t.\t+\t.\tID=e3;Parent=t1\n"
    )

    def _annotation(self, tmp_path, cds_rows, mode, extra="", e2_parents="t1"):
        gff_file = tmp_path / "test.gff3"
        gff_file.write_text(self.EXONS.replace("{e2_parents}", e2_parents) + extra + "".join(f"chr1\ttest\tCDS\t{a}\t{b}\t.\t+\t0\tID=c1;Parent=t1\n" for a, b in cds_rows))
        return Annotation(str(gff_file), quiet=True, coordinate_polishing=mode)

    @staticmethod
    def _exons(annot, t_id="t1"):
        return [(e.start, e.end) for e in annot.chrs["chr1"]["g1"].transcripts[t_id].exons]

    def test_row_reaching_into_intron_is_reported(self, tmp_path):
        annot = self._annotation(tmp_path, [(50, 100), (200, 320), (400, 450)], mode="none")
        assert annot.warnings["cds_segment_in_intron"] == {"c1"}
        assert annot.recheck_warnings()["cds_segment_in_intron"] == {"c1"}
        assert self._exons(annot) == [(1, 100), (200, 300), (400, 500)]

    @pytest.mark.parametrize("mode", ["contain", "trim"])
    def test_polishing_extends_the_overlapped_exon(self, tmp_path, mode):
        annot = self._annotation(tmp_path, [(50, 100), (200, 320), (400, 450)], mode=mode)
        assert annot.warnings["cds_segment_in_intron"] == {"c1"}
        assert self._exons(annot) == [(1, 100), (200, 320), (400, 500)]
        assert annot.recheck_warnings()["cds_segment_in_intron"] == set()

    @pytest.mark.parametrize("cds_rows", [
        [(50, 100), (150, 180), (200, 300)],  # a row within an intron
        [(50, 100), (250, 420), (430, 450)],  # a row spanning an intron
    ])
    def test_rows_within_or_across_introns_are_only_reported(self, tmp_path, cds_rows):
        annot = self._annotation(tmp_path, cds_rows, mode="contain")
        assert self._exons(annot) == [(1, 100), (200, 300), (400, 500)]
        assert annot.recheck_warnings()["cds_segment_in_intron"] == {"c1"}

    def test_row_reaching_the_next_exon_is_only_reported(self, tmp_path):
        # Extending exon 2 to 399 would make it touch exon 3 and remove the splice junction
        annot = self._annotation(tmp_path, [(50, 100), (200, 399), (400, 450)], mode="contain")
        assert self._exons(annot) == [(1, 100), (200, 300), (400, 500)]
        assert annot.recheck_warnings()["cds_segment_in_intron"] == {"c1"}

    def test_extended_shared_exon_keeps_only_its_own_transcript_as_parent(self, tmp_path):
        # e2 is one GFF row shared by t1 and t2; only t1's copy is extended
        t2 = (
            "chr1\ttest\tmRNA\t200\t300\t.\t+\t.\tID=t2;Parent=g1\n"
            "chr1\ttest\tCDS\t210\t290\t.\t+\t0\tID=c2;Parent=t2\n"
        )
        annot = self._annotation(tmp_path, [(50, 100), (200, 320), (400, 450)], mode="contain", extra=t2, e2_parents="t1,t2")
        annot_exons = {t.id: [(e.start, e.end, e.parents) for e in t.exons] for t in annot.chrs["chr1"]["g1"].transcripts.values()}
        assert (200, 320, ["t1"]) in annot_exons["t1"]
        assert annot_exons["t2"] == [(200, 300, ["t2"])]

    def test_extended_exon_renamed_when_its_id_would_clash(self, tmp_path):
        # e2 is shared with t2, whose CDS stays within it; extending t1's copy would leave two e2 exons
        t2 = (
            "chr1\ttest\tmRNA\t1\t500\t.\t+\t.\tID=t2;Parent=g1\n"
            "chr1\ttest\texon\t200\t300\t.\t+\t.\tID=e2;Parent=t2\n"
            "chr1\ttest\tCDS\t210\t290\t.\t+\t0\tID=c2;Parent=t2\n"
        )
        annot = self._annotation(tmp_path, [(50, 100), (200, 320), (400, 450)], mode="contain", extra=t2)
        exons = {t.id: [(e.id, e.start, e.end) for e in t.exons] for t in annot.chrs["chr1"]["g1"].transcripts.values()}
        # Only t1's extended copy of e2 gets a new id
        assert exons == {"t1": [("e1", 1, 100), ("e2_2", 200, 320), ("e3", 400, 500)], "t2": [("e2", 200, 300)]}


class TestCDSSegmentsBeyondExons:
    """CDS segments beyond the first/last exon: next to it they extend it, beyond a gap (an intron) they get their own exon."""

    @staticmethod
    def _annotation(tmp_path, exons, cds_rows, mode="contain", strand="+", extra=""):
        start = min(a for a, _ in exons + cds_rows)
        end = max(b for _, b in exons + cds_rows)
        gff_file = tmp_path / "test.gff3"
        gff_file.write_text(
            "##gff-version 3\n"
            f"chr1\ttest\tgene\t{start}\t{end}\t.\t{strand}\t.\tID=g1\n"
            f"chr1\ttest\tmRNA\t{start}\t{end}\t.\t{strand}\t.\tID=t1;Parent=g1\n"
            + "".join(f"chr1\ttest\texon\t{a}\t{b}\t.\t{strand}\t.\tID=e{n};Parent=t1\n" for n, (a, b) in enumerate(exons, 1))
            + "".join(f"chr1\ttest\tCDS\t{a}\t{b}\t.\t{strand}\t.\tID=c1;Parent=t1\n" for a, b in cds_rows)
            + extra
        )
        return Annotation(str(gff_file), quiet=True, coordinate_polishing=mode)

    @staticmethod
    def _exons(annot, t_id="t1"):
        return [(e.id, e.start, e.end) for e in annot.chrs["chr1"]["g1"].transcripts[t_id].exons]

    @pytest.mark.parametrize("mode", ["contain", "trim"])
    def test_segment_beyond_an_intron_gets_its_own_exon(self, tmp_path, mode):
        annot = self._annotation(tmp_path, [(1, 100), (200, 300)], [(50, 100), (200, 300), (400, 450)], mode=mode)
        assert self._exons(annot) == [("e1", 1, 100), ("e2", 200, 300), ("g1_e001", 400, 450)]
        t = annot.chrs["chr1"]["g1"].transcripts["t1"]
        assert (t.start, t.end) == (1, 450)
        assert t.exons[-1].coding
        c = next(iter(t.CDSs.values()))
        assert [(u.start, u.end) for u in c.UTRs] == [(1, 49)]
        assert c.full_UTR_exons == 0
        assert annot.warnings["cds_exceeds_exon"] == {"c1"}
        assert annot.recheck_warnings()["cds_exceeds_exon"] == set()

    def test_segment_before_an_intron_on_minus_strand_gets_its_own_exon(self, tmp_path):
        # As in AGAT's 36_test: the 5' CDS segment of a minus-strand transcript has no exon row
        annot = self._annotation(tmp_path, [(1, 100), (200, 300)], [(1, 100), (200, 300), (400, 450)], strand="-")
        assert self._exons(annot) == [("e1", 1, 100), ("e2", 200, 300), ("g1_e001", 400, 450)]
        annot = self._annotation(tmp_path, [(200, 300), (400, 500)], [(10, 50), (200, 300), (400, 500)], strand="-")
        assert self._exons(annot) == [("g1_e001", 10, 50), ("e1", 200, 300), ("e2", 400, 500)]

    def test_several_segments_beyond_introns_each_get_an_exon(self, tmp_path):
        annot = self._annotation(tmp_path, [(200, 300)], [(10, 30), (60, 90), (200, 300), (400, 420), (500, 520)])
        assert [(a, b) for _, a, b in self._exons(annot)] == [(10, 30), (60, 90), (200, 300), (400, 420), (500, 520)]
        assert len({e_id for e_id, _, _ in self._exons(annot)}) == 5

    @pytest.mark.parametrize("cds_rows, exons", [
        ([(50, 100), (200, 320)], [("e1", 20, 100), ("e2", 200, 320)]),  # overhang past the last exon
        ([(50, 100), (200, 290), (301, 330)], [("e1", 20, 100), ("e2", 200, 330)]),  # segment abutting it
        ([(10, 100), (200, 300)], [("e1", 10, 100), ("e2", 200, 300)]),  # overhang before the first exon
        ([(10, 19), (20, 100), (200, 300)], [("e1", 10, 100), ("e2", 200, 300)]),  # segment abutting it
    ])
    def test_segments_next_to_the_outermost_exon_extend_it(self, tmp_path, cds_rows, exons):
        annot = self._annotation(tmp_path, [(20, 100), (200, 300)], cds_rows)
        assert self._exons(annot) == exons

    def test_no_correction_leaves_exons_untouched(self, tmp_path):
        annot = self._annotation(tmp_path, [(1, 100), (200, 300)], [(50, 100), (200, 300), (400, 450)], mode="none")
        assert self._exons(annot) == [("e1", 1, 100), ("e2", 200, 300)]
        assert annot.warnings["cds_exceeds_exon"] == {"c1"}
        assert annot.recheck_warnings()["cds_exceeds_exon"] == {"c1"}

    def test_new_exon_takes_the_id_of_an_identical_exon_in_the_gene(self, tmp_path):
        t2 = (
            "chr1\ttest\tmRNA\t200\t450\t.\t+\t.\tID=t2;Parent=g1\n"
            "chr1\ttest\texon\t200\t300\t.\t+\t.\tID=t2_e1;Parent=t2\n"
            "chr1\ttest\texon\t400\t450\t.\t+\t.\tID=t2_e2;Parent=t2\n"
            "chr1\ttest\tCDS\t200\t300\t.\t+\t0\tID=c2;Parent=t2\n"
            "chr1\ttest\tCDS\t400\t450\t.\t+\t2\tID=c2;Parent=t2\n"
        )
        annot = self._annotation(tmp_path, [(1, 100), (200, 300)], [(50, 100), (200, 300), (400, 450)], extra=t2)
        new = next(e for e in annot.chrs["chr1"]["g1"].transcripts["t1"].exons if e.start == 400)
        assert new.id == "t2_e2"
        assert new.parents == ["t1", "t2"]


class TestAnnotationCollapsing:
    @staticmethod
    def _annotation(tmp_path, body):
        gff_file = tmp_path / "test.gff3"
        gff_file.write_text("##gff-version 3\nchr1\ttest\tgene\t1\t100\t.\t+\t.\tID=g1\n" + body)
        return Annotation(str(gff_file), quiet=True)

    def test_collapsing_exons_keeps_ids_and_records_warnings(self, tmp_path):
        annot = self._annotation(tmp_path, (
            "chr1\ttest\tmRNA\t1\t100\t.\t+\t.\tID=t1;Parent=g1\n"
            "chr1\ttest\texon\t1\t30\t.\t+\t.\tID=e1;Parent=t1\n"
            "chr1\ttest\texon\t31\t40\t.\t+\t.\tID=e2;Parent=t1\n"
            "chr1\ttest\texon\t60\t100\t.\t+\t.\tID=e3;Parent=t1\n"
            "chr1\ttest\tCDS\t10\t40\t.\t+\t0\tID=c1;Parent=t1\n"
            "chr1\ttest\tCDS\t60\t80\t.\t+\t2\tID=c1;Parent=t1\n"
        ))
        t = annot.chrs["chr1"]["g1"].transcripts["t1"]
        assert [(e.id, e.start, e.end) for e in t.exons] == [("e1", 1, 40), ("e3", 60, 100)]
        assert annot.warnings["abutting_exons"] == {"t1"}
        assert annot.recheck_warnings()["abutting_exons"] == set()

    def test_merging_a_shared_exon_updates_parents(self, tmp_path):
        # e1 is shared by t1 and t2, but only t1 merges it with the abutting e2
        annot = self._annotation(tmp_path, (
            "chr1\ttest\tmRNA\t1\t60\t.\t+\t.\tID=t1;Parent=g1\n"
            "chr1\ttest\tmRNA\t1\t60\t.\t+\t.\tID=t2;Parent=g1\n"
            "chr1\ttest\texon\t1\t30\t.\t+\t.\tID=e1;Parent=t1,t2\n"
            "chr1\ttest\texon\t31\t40\t.\t+\t.\tID=e2;Parent=t1\n"
            "chr1\ttest\texon\t50\t60\t.\t+\t.\tID=e3;Parent=t1,t2\n"
        ))
        exons = {t.id: [(e.start, e.end, e.parents) for e in t.exons] for t in annot.chrs["chr1"]["g1"].transcripts.values()}
        assert exons == {"t1": [(1, 40, ["t1"]), (50, 60, ["t1", "t2"])], "t2": [(1, 30, ["t2"]), (50, 60, ["t1", "t2"])]}

    def test_parents_outside_the_gene_are_kept(self, tmp_path):
        # References to transcripts that do not exist are kept unless remove_missing_transcript_parent_references
        annot = self._annotation(tmp_path, (
            "chr1\ttest\tmRNA\t1\t60\t.\t+\t.\tID=t1;Parent=g1\n"
            "chr1\ttest\texon\t1\t60\t.\t+\t.\tID=e1;Parent=t1,missing\n"
        ))
        assert annot.chrs["chr1"]["g1"].transcripts["t1"].exons[0].parents == ["missing", "t1"]

    def test_merged_exon_renamed_when_its_id_would_clash(self, tmp_path):
        # e1 is shared by t1 and t2, but only t1 also has the overlapping e2
        annot = self._annotation(tmp_path, (
            "chr1\ttest\tmRNA\t1\t60\t.\t+\t.\tID=t1;Parent=g1\n"
            "chr1\ttest\tmRNA\t1\t60\t.\t+\t.\tID=t2;Parent=g1\n"
            "chr1\ttest\texon\t1\t30\t.\t+\t.\tID=e1;Parent=t1,t2\n"
            "chr1\ttest\texon\t20\t40\t.\t+\t.\tID=e2;Parent=t1\n"
            "chr1\ttest\texon\t50\t60\t.\t+\t.\tID=e3;Parent=t1,t2\n"
        ))
        exons = {t.id: [(e.id, e.start, e.end) for e in t.exons] for t in annot.chrs["chr1"]["g1"].transcripts.values()}
        # Only t1's merged exon gets a new id; t2's unmerged e1 and the untouched e3 keep theirs
        assert exons == {"t1": [("e1_2", 1, 40), ("e3", 50, 60)], "t2": [("e1", 1, 30), ("e3", 50, 60)]}

    def test_collapsing_CDS_rows_keeps_UTR_ids(self, tmp_path):
        annot = self._annotation(tmp_path, (
            "chr1\ttest\tmRNA\t1\t100\t.\t+\t.\tID=t1;Parent=g1\n"
            "chr1\ttest\texon\t1\t100\t.\t+\t.\tID=e1;Parent=t1\n"
            "chr1\ttest\tfive_prime_UTR\t1\t9\t.\t+\t.\tID=my_utr;Parent=t1\n"
            "chr1\ttest\tCDS\t10\t39\t.\t+\t0\tID=c1;Parent=t1\n"
            "chr1\ttest\tCDS\t40\t69\t.\t+\t0\tID=c1;Parent=t1\n"
        ))
        c = annot.chrs["chr1"]["g1"].transcripts["t1"].CDSs["c1"]
        assert [(s.start, s.end) for s in c.CDS_segments] == [(10, 69)]
        assert c.UTRs[0].id == "my_utr"


class TestAnnotationUniqueSubfeatureIds:
    def test_per_transcript_exon_ids_become_unique(self, tmp_path):
        # e1 means a different exon in each transcript; nothing is merged or renamed
        gff_file = tmp_path / "test.gff3"
        gff_file.write_text(
            "##gff-version 3\n"
            "chr1\ttest\tgene\t1\t100\t.\t+\t.\tID=g1\n"
            "chr1\ttest\tmRNA\t1\t100\t.\t+\t.\tID=t1;Parent=g1\n"
            "chr1\ttest\texon\t1\t30\t.\t+\t.\tID=e1;Parent=t1\n"
            "chr1\ttest\tmRNA\t1\t100\t.\t+\t.\tID=t2;Parent=g1\n"
            "chr1\ttest\texon\t50\t100\t.\t+\t.\tID=e1;Parent=t2\n"
        )
        annot = Annotation(str(gff_file), quiet=True)
        assert [e.id for t in annot.chrs["chr1"]["g1"].transcripts.values() for e in t.exons] == ["e1", "e1_2"]


class TestAnnotationRenameUTRs:
    # Minus-strand mRNA CCC|ATGAAACCCTAA|GGG: CDS 4..15, UTRs 1..3 (3') and 16..18 (5')
    GFF = (
        "##gff-version 3\n"
        "chr1\ttest\tgene\t1\t18\t.\t-\t.\tID=g1\n"
        "chr1\ttest\tmRNA\t1\t18\t.\t-\t.\tID=t1;Parent=g1\n"
        "chr1\ttest\texon\t1\t18\t.\t-\t.\tID=e1;Parent=t1\n"
        "chr1\ttest\tCDS\t4\t15\t.\t-\t0\tID=c1;Parent=t1\n"
    )

    def test_rename_ids_renames_UTRs(self, tmp_path):
        gff_file = tmp_path / "test.gff3"
        gff_file.write_text(self.GFF)
        annot = Annotation(str(gff_file), quiet=True)
        utrs = annot.chrs["chr1"]["g1"].transcripts["t1"].CDSs["c1"].UTRs

        annot.rename_ids(features=("UTR",), quiet=True)
        renamed = sorted((u.start, u.id) for u in utrs)
        assert renamed == [(1, "g1_u002"), (16, "g1_u001")]
        assert "UTR" in annot.renamed_features

        # Keeping the numbers of already renamed minus-strand UTRs leaves them unchanged
        annot.rename_ids(features=("UTR",), keep_subfeature_numbers=True, quiet=True)
        assert sorted((u.start, u.id) for u in utrs) == renamed


class TestAnnotationGenerateProteinsCorrectCDS:
    def test_generate_proteins_without_correct_cds(self, tmp_path):
        # 32 bp: 30 bp coding (10 codons) + 2 surplus bp
        gff_content = (
            "##gff-version 3\n"
            "chr1\ttest\tgene\t1\t32\t.\t+\t.\tID=g1\n"
            "chr1\ttest\tmRNA\t1\t32\t.\t+\t.\tID=t1;Parent=g1\n"
            "chr1\ttest\texon\t1\t32\t.\t+\t.\tID=e1;Parent=t1\n"
            "chr1\ttest\tCDS\t1\t32\t.\t+\t0\tID=cds1;Parent=t1\n"
        )
        gff_file = tmp_path / "test.gff3"
        gff_file.write_text(gff_content)

        genome = MockGenome({"chr1": "ATG" + "AAA" * 9 + "CC"})
        annot = Annotation(str(gff_file), genome=genome, quiet=True)

        annot.generate_proteins(mode="end", correct_CDS=False, quiet=True)
        t = annot.chrs["chr1"]["g1"].transcripts["t1"]
        cds = t.CDSs["cds1"]
        assert cds.protein is not None
        assert cds.CDS_segments[0].start == 1
        assert cds.CDS_segments[0].end == 32

    def test_generate_proteins_with_correct_cds(self, tmp_path):
        # 32 bp: 30 bp coding + 2 surplus bp trimmed from 3' end
        gff_content = (
            "##gff-version 3\n"
            "chr1\ttest\tgene\t1\t32\t.\t+\t.\tID=g1\n"
            "chr1\ttest\tmRNA\t1\t32\t.\t+\t.\tID=t1;Parent=g1\n"
            "chr1\ttest\texon\t1\t32\t.\t+\t.\tID=e1;Parent=t1\n"
            "chr1\ttest\tCDS\t1\t32\t.\t+\t0\tID=cds1;Parent=t1\n"
        )
        gff_file = tmp_path / "test.gff3"
        gff_file.write_text(gff_content)

        genome = MockGenome({"chr1": "ATG" + "AAA" * 9 + "CC"})
        annot = Annotation(str(gff_file), genome=genome, quiet=True)

        annot.generate_proteins(mode="end", correct_CDS=True, quiet=True)
        t = annot.chrs["chr1"]["g1"].transcripts["t1"]
        cds = t.CDSs["cds1"]
        assert cds.protein is not None
        assert cds.CDS_segments[0].start == 1
        assert cds.CDS_segments[0].end == 30
        assert cds.size == 30


# ============================================================
# Organelle Translation and Genetic Codes
# ============================================================

class TestProteinFlags:
    @staticmethod
    def _protein(tmp_path, seq, segments):
        """Single-transcript annotation on chr1 = seq; segments are (start, end, phase) CDS lines."""
        lines = [
            "##gff-version 3",
            f"chr1\ttest\tgene\t1\t{len(seq)}\t.\t+\t.\tID=g1",
            f"chr1\ttest\tmRNA\t1\t{len(seq)}\t.\t+\t.\tID=t1;Parent=g1",
            f"chr1\ttest\texon\t1\t{len(seq)}\t.\t+\t.\tID=e1;Parent=t1",
        ] + [f"chr1\ttest\tCDS\t{a}\t{b}\t.\t+\t{ph}\tID=c1;Parent=t1" for a, b, ph in segments]
        gff_file = tmp_path / "flags.gff3"
        gff_file.write_text("\n".join(lines) + "\n")
        annot = Annotation(str(gff_file), genome=MockGenome({"chr1": seq}), quiet=True)
        annot.generate_proteins(quiet=True)
        return annot.chrs["chr1"]["g1"].transcripts["t1"].CDSs["c1"].protein

    def test_corrected_frameshift_is_complete(self, tmp_path):
        # ATG AAA CTT | T (skipped) | GAC TAA: +1 shift encoded by a 3n+1 first segment
        p = self._protein(tmp_path, "ATGAAACTTTGACTAA", [(1, 10, 0), (11, 16, 0)])
        assert p.seq == "MKLD*"
        assert p.frameshifts == (1,)
        assert p.tags["frameshifts"] == "+1"
        assert (p.trimmed_5p, p.trimmed_3p) == (0, 0)
        assert p.partial is False
        assert "frameshifts" in p.tags

    def test_bases_after_stop_are_not_partial(self, tmp_path):
        # ATG AAA TAA + 2 extra bases
        p = self._protein(tmp_path, "ATGAAATAAGC", [(1, 11, 0)])
        assert p.trimmed_3p == 2
        assert p.partial_3prime is False

    def test_missing_stop_is_3prime_partial(self, tmp_path):
        # ATG AAA AAA + 2 bases, no stop
        p = self._protein(tmp_path, "ATGAAAAAAGC", [(1, 11, 0)])
        assert p.trimmed_3p == 2
        assert p.partial_3prime is True
        assert p.partial_5prime is False

    def test_initial_phase_is_5prime_partial(self, tmp_path):
        # Phase 2: AT skipped, then GAA ATG TAA; the first full codon is not the annotated start
        p = self._protein(tmp_path, "ATGAAATGTAA", [(1, 11, 2)])
        assert p.trimmed_5p == 2
        assert p.start_status == "none"
        assert p.partial_5prime is True
        assert p.partial_3prime is False


class TestOrganelleGeneIds:
    @staticmethod
    def _annotation(tmp_path, chroms, **kwargs):
        # One gene per entry, genes on the same chromosome placed one after the other
        lines = ["##gff-version 3"]
        for i, chrom in enumerate(chroms):
            start = 1 + 20 * i
            lines.append(f"{chrom}\ttest\tgene\t{start}\t{start + 8}\t.\t+\t.\tID=g{i}")
            lines.append(f"{chrom}\ttest\tmRNA\t{start}\t{start + 8}\t.\t+\t.\tID=t{i};Parent=g{i}")
            lines.append(f"{chrom}\ttest\texon\t{start}\t{start + 8}\t.\t+\t.\tID=e{i};Parent=t{i}")
        gff_file = tmp_path / "organelles.gff3"
        gff_file.write_text("\n".join(lines) + "\n")
        return Annotation(str(gff_file), quiet=True, **kwargs)

    @staticmethod
    def _renamed(annot):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", UserWarning)
            annot.rename_ids(prefix="TST", quiet=True)
        return {g.original_id: g.id for genes in annot.chrs.values() for g in genes.values()}

    def test_compartments_are_detected_from_gff_chromosome_names(self, tmp_path):
        annot = self._annotation(tmp_path, ["chr1", "chrM", "ChrC"], taxonomy="vertebrate")
        assert [annot.chromosome_compartment(c) for c in ("chr1", "chrM", "ChrC")] == ["nuclear", "mitochondria", "chloroplast"]
        assert annot.translation_table("chrM") == annot.mito_table == 2

    def test_organelle_genes_are_labelled_chrMT_and_chrCP(self, tmp_path):
        annot = self._annotation(tmp_path, ["chr1", "chr1", "chrM", "ChrC"])
        ids = self._renamed(annot)
        assert ids == {"g0": "TSTchr1g00100", "g1": "TSTchr1g00200", "g2": "TSTchrMTg00100", "g3": "TSTchrCPg00100"}
        assert list(annot.chrs["chrM"]["TSTchrMTg00100"].transcripts)[0].startswith("TSTchrMTg00100")

    def test_chromosomes_of_one_organelle_continue_its_numbering(self, tmp_path):
        annot = self._annotation(tmp_path, ["chrM", "contig_9", "chr1"], mitochondria_chroms=["contig_9"])
        ids = self._renamed(annot)
        assert ids["g2"] == "TSTchr1g00100"
        assert sorted([ids["g0"], ids["g1"]]) == ["TSTchrMTg00100", "TSTchrMTg00200"]

    def test_without_auto_detection_only_listed_chromosomes_are_organelles(self, tmp_path):
        annot = self._annotation(tmp_path, ["chrM", "contig_9"], auto_organelle_detection=False, chloroplast_chroms=["contig_9"])
        assert self._renamed(annot) == {"g0": "TSTchrMg00100", "g1": "TSTchrCPg00100"}


class TestOrganelleTranslation:
    def test_autodetect_mitochondria(self, tmp_path):
        # TGA is Stop in Table 1 (Standard / Plant mitochondrial), but Trp (W) in Table 2 (Vertebrate Mitochondrial)
        # ATGTGATAA: in Table 1 -> M** (stops at TGA); in Table 2 -> MW* (stops at TAA)
        gff_content = (
            "##gff-version 3\n"
            "chrM\ttest\tgene\t1\t9\t.\t+\t.\tID=g_mito\n"
            "chrM\ttest\tmRNA\t1\t9\t.\t+\t.\tID=t_mito;Parent=g_mito\n"
            "chrM\ttest\texon\t1\t9\t.\t+\t.\tID=e_mito;Parent=t_mito\n"
            "chrM\ttest\tCDS\t1\t9\t.\t+\t0\tID=cds_mito;Parent=t_mito\n"
        )
        gff_file = tmp_path / "mito_test.gff3"
        gff_file.write_text(gff_content)

        genome = MockGenome({"chrM": "ATGTGATAA"})
        genome.scaffolds["chrM"].mitochondria = True

        # Default taxonomy="plant" uses Table 1 for mitochondria -> M**
        annot_plant = Annotation(str(gff_file), genome=genome, quiet=True)
        annot_plant.generate_proteins(mode="end", quiet=True)
        cds_plant = annot_plant.chrs["chrM"]["g_mito"].transcripts["t_mito"].CDSs["cds_mito"]
        assert cds_plant.protein is not None
        assert cds_plant.protein.seq == "M**"

        # Explicit taxonomy="vertebrate" uses Table 2 for mitochondria -> MW*
        annot_vert = Annotation(str(gff_file), genome=genome, taxonomy="vertebrate", quiet=True)
        annot_vert.generate_proteins(mode="end", quiet=True)
        cds_vert = annot_vert.chrs["chrM"]["g_mito"].transcripts["t_mito"].CDSs["cds_mito"]
        assert cds_vert.protein is not None
        assert cds_vert.protein.seq == "MW*"

    def test_disable_auto_organelle_detection(self, tmp_path):
        gff_content = (
            "##gff-version 3\n"
            "chrM\ttest\tgene\t1\t9\t.\t+\t.\tID=g_mito\n"
            "chrM\ttest\tmRNA\t1\t9\t.\t+\t.\tID=t_mito;Parent=g_mito\n"
            "chrM\ttest\texon\t1\t9\t.\t+\t.\tID=e_mito;Parent=t_mito\n"
            "chrM\ttest\tCDS\t1\t9\t.\t+\t0\tID=cds_mito;Parent=t_mito\n"
        )
        gff_file = tmp_path / "mito_test.gff3"
        gff_file.write_text(gff_content)

        genome = MockGenome({"chrM": "ATGTGATAA"})
        genome.scaffolds["chrM"].mitochondria = True

        # When auto_organelle_detection is False, Table 1 is used -> TGA is Stop (*), TAA is Stop (*) -> M**
        annot = Annotation(str(gff_file), genome=genome, auto_organelle_detection=False, quiet=True)
        annot.generate_proteins(mode="end", quiet=True)

        cds = annot.chrs["chrM"]["g_mito"].transcripts["t_mito"].CDSs["cds_mito"]
        assert cds.protein is not None
        assert cds.protein.seq == "M**"

    def test_user_specified_contig_override(self, tmp_path):
        # Scaffold has non-standard name "scaff_custom" and mitochondria=False
        gff_content = (
            "##gff-version 3\n"
            "scaff_custom\ttest\tgene\t1\t9\t.\t+\t.\tID=g1\n"
            "scaff_custom\ttest\tmRNA\t1\t9\t.\t+\t.\tID=t1;Parent=g1\n"
            "scaff_custom\ttest\texon\t1\t9\t.\t+\t.\tID=e1;Parent=t1\n"
            "scaff_custom\ttest\tCDS\t1\t9\t.\t+\t0\tID=cds1;Parent=t1\n"
        )
        gff_file = tmp_path / "custom_test.gff3"
        gff_file.write_text(gff_content)

        genome = MockGenome({"scaff_custom": "ATGTGATAA"})
        # User manually specifies scaff_custom as mitochondria with vertebrate taxonomy -> Table 2 -> MW*
        annot = Annotation(str(gff_file), genome=genome, mitochondria_chroms=["scaff_custom"], taxonomy="vertebrate", quiet=True)
        annot.generate_proteins(mode="end", quiet=True)

        cds = annot.chrs["scaff_custom"]["g1"].transcripts["t1"].CDSs["cds1"]
        assert cds.protein is not None
        assert cds.protein.seq == "MW*"

        # User explicitly overrides mito_table=2 even under default plant taxonomy
        annot2 = Annotation(str(gff_file), genome=genome, mitochondria_chroms=["scaff_custom"], mito_table=2, quiet=True)
        annot2.generate_proteins(mode="end", quiet=True)
        cds2 = annot2.chrs["scaff_custom"]["g1"].transcripts["t1"].CDSs["cds1"]
        assert cds2.protein is not None
        assert cds2.protein.seq == "MW*"

    def test_missing_contig_raises_value_error(self, tmp_path):
        gff_content = (
            "##gff-version 3\n"
            "chr1\ttest\tgene\t1\t9\t.\t+\t.\tID=g1\n"
            "chr1\ttest\tmRNA\t1\t9\t.\t+\t.\tID=t1;Parent=g1\n"
            "chr1\ttest\texon\t1\t9\t.\t+\t.\tID=e1;Parent=t1\n"
            "chr1\ttest\tCDS\t1\t9\t.\t+\t0\tID=cds1;Parent=t1\n"
        )
        gff_file = tmp_path / "test.gff3"
        gff_file.write_text(gff_content)

        genome = MockGenome({"chr1": "ATGTGATAA"})

        # Unknown mitochondrial contig
        with pytest.raises(ValueError, match="Specified mitochondrial chromosome 'nonexistent_chr' was not found"):
            annot = Annotation(str(gff_file), genome=genome, mitochondria_chroms=["nonexistent_chr"], quiet=True)
            annot.generate_proteins()

        # Unknown chloroplast contig
        with pytest.raises(ValueError, match="Specified chloroplast chromosome 'nonexistent_plastid' was not found"):
            annot = Annotation(str(gff_file), genome=genome, chloroplast_chroms=["nonexistent_plastid"], quiet=True)
            annot.generate_proteins()

    def test_autodetect_chrmt_and_chrpt_by_name(self, tmp_path):
        gff_content = (
            "##gff-version 3\n"
            "chrMT\ttest\tgene\t1\t9\t.\t+\t.\tID=g_mt\n"
            "chrMT\ttest\tmRNA\t1\t9\t.\t+\t.\tID=t_mt;Parent=g_mt\n"
            "chrMT\ttest\texon\t1\t9\t.\t+\t.\tID=e_mt;Parent=t_mt\n"
            "chrMT\ttest\tCDS\t1\t9\t.\t+\t0\tID=cds_mt;Parent=t_mt\n"
            "chrPt\ttest\tgene\t1\t9\t.\t+\t.\tID=g_pt\n"
            "chrPt\ttest\tmRNA\t1\t9\t.\t+\t.\tID=t_pt;Parent=g_pt\n"
            "chrPt\ttest\texon\t1\t9\t.\t+\t.\tID=e_pt;Parent=t_pt\n"
            "chrPt\ttest\tCDS\t1\t9\t.\t+\t0\tID=cds_pt;Parent=t_pt\n"
        )
        gff_file = tmp_path / "organelle_by_name_test.gff3"
        gff_file.write_text(gff_content)

        genome = MockGenome({"chrMT": "ATGTGATAA", "chrPt": "GTGAAATAA"})

        # Plant taxonomy (default): chrMT uses Table 1 -> M**, chrPt uses Table 11 where the
        # GTG initiator is translated as M -> MK*
        annot_plant = Annotation(str(gff_file), genome=genome, quiet=True)
        annot_plant.generate_proteins(mode="end", quiet=True)

        cds_mt_plant = annot_plant.chrs["chrMT"]["g_mt"].transcripts["t_mt"].CDSs["cds_mt"]
        assert cds_mt_plant.protein is not None
        assert cds_mt_plant.protein.seq == "M**"

        cds_pt_plant = annot_plant.chrs["chrPt"]["g_pt"].transcripts["t_pt"].CDSs["cds_pt"]
        assert cds_pt_plant.protein is not None
        assert cds_pt_plant.protein.seq == "MK*"
        assert cds_pt_plant.protein.start_status == "canonical"

        # Literal translation of the initiator when requested
        annot_literal = Annotation(str(gff_file), genome=genome, initiator_methionine=False, quiet=True)
        annot_literal.generate_proteins(mode="end", quiet=True)
        assert annot_literal.chrs["chrPt"]["g_pt"].transcripts["t_pt"].CDSs["cds_pt"].protein.seq == "VK*"

        # Vertebrate taxonomy: chrMT uses Table 2 -> MW*
        annot_vert = Annotation(str(gff_file), genome=genome, taxonomy="vertebrate", quiet=True)
        annot_vert.generate_proteins(mode="end", quiet=True)

        cds_mt_vert = annot_vert.chrs["chrMT"]["g_mt"].transcripts["t_mt"].CDSs["cds_mt"]
        assert cds_mt_vert.protein is not None
        assert cds_mt_vert.protein.seq == "MW*"

class TestReadUTRs:
    # Exon 1..200 with CDS 11..103; derived UTRs are 1..10 and 104..200, the read 3' UTR stops at 150
    HEADER = (
        "##gff-version 3\n"
        "chr1\ttest\tgene\t1\t200\t.\t+\t.\tID=g1\n"
        "chr1\ttest\tmRNA\t1\t200\t.\t+\t.\tID=t1;Parent=g1\n"
    )
    EXON = "chr1\ttest\texon\t1\t200\t.\t+\t.\tID=e1;Parent=t1\n"
    CDS = "chr1\ttest\tCDS\t11\t103\t.\t+\t0\tID=c1;Parent=t1\n"
    UTRS = (
        "chr1\ttest\tfive_prime_UTR\t1\t10\t.\t+\t.\tID=u5;Parent=t1\n"
        "chr1\ttest\tthree_prime_UTR\t104\t150\t.\t+\t.\tID=u3;Parent=t1\n"
    )
    # ATG at 11, 29 GCT codons and TAA ending at 103
    SEQ = "C" * 10 + "ATG" + "GCT" * 29 + "TAA" + "C" * 97

    def _annotation(self, tmp_path, body, genome=False, **kwargs):
        gff_file = tmp_path / "test.gff3"
        gff_file.write_text(self.HEADER + body)
        if genome:
            fasta_file = tmp_path / "genome.fasta"
            fasta_file.write_text(f">chr1\n{self.SEQ}\n")
            kwargs["genome"] = Genome("genome", str(fasta_file), quiet=True)
        return Annotation(str(gff_file), quiet=True, **kwargs)

    @staticmethod
    def _utrs(annot):
        t = annot.chrs["chr1"]["g1"].transcripts["t1"]
        return [(u.id, u.start, u.end) for c in t.CDSs.values() for u in c.UTRs]

    @pytest.mark.parametrize("collapse_CDSs", [True, False])
    def test_kept_on_load_and_after_updates(self, tmp_path, collapse_CDSs):
        annot = self._annotation(tmp_path, self.EXON + self.CDS + self.UTRS, consider_read_utrs=True, collapse_CDSs=collapse_CDSs)
        assert self._utrs(annot) == [("u5", 1, 10), ("u3", 104, 150)]
        annot.update(quiet=True)
        annot.rename_ids(features=("UTR",), quiet=True)
        annot.update(quiet=True)
        assert self._utrs(annot) == [("g1_u001", 1, 10), ("g1_u002", 104, 150)]
        assert not annot.warnings["read_utrs_inconsistent"]
        assert not annot.warnings["read_utrs_differ_from_derived"]

    def test_derived_by_default_with_a_warning(self, tmp_path):
        annot = self._annotation(tmp_path, self.EXON + self.CDS + self.UTRS)
        assert self._utrs(annot) == [("u5", 1, 10), ("g1_u001", 104, 200)]
        assert annot.warnings["read_utrs_differ_from_derived"] == {"t1"}

    def test_no_warning_when_read_UTRs_are_the_derived_ones(self, tmp_path):
        annot = self._annotation(tmp_path, self.EXON + self.CDS + self.UTRS.replace("\t150\t", "\t200\t"))
        assert self._utrs(annot) == [("u5", 1, 10), ("u3", 104, 200)]
        assert not annot.warnings["read_utrs_differ_from_derived"]

    def test_inconsistent_ones_are_derived_with_a_warning(self, tmp_path):
        # The 3' UTR overlaps the CDS
        annot = self._annotation(tmp_path, self.EXON + self.CDS + self.UTRS.replace("\t104\t150\t", "\t90\t150\t"), consider_read_utrs=True)
        assert self._utrs(annot) == [("u5", 1, 10), ("g1_u001", 104, 200)]
        assert annot.warnings["read_utrs_inconsistent"] == {"t1"}
        assert not annot.warnings["read_utrs_differ_from_derived"]

    @pytest.mark.parametrize("mode, exon_end", [("contain", 250), ("none", 200)])
    def test_UTR_beyond_the_last_exon_is_kept(self, tmp_path, mode, exon_end):
        annot = self._annotation(tmp_path, self.EXON + self.CDS + self.UTRS.replace("\t150\t", "\t250\t"), consider_read_utrs=True, coordinate_polishing=mode)
        t = annot.chrs["chr1"]["g1"].transcripts["t1"]
        assert self._utrs(annot) == [("u5", 1, 10), ("u3", 104, 250)]
        assert [(e.start, e.end) for e in t.exons] == [(1, exon_end)]
        assert annot.warnings["utr_exceeds_exon"] == {"u3"}

    @pytest.mark.parametrize("consider_read_utrs", [False, True])
    @pytest.mark.parametrize("collapse_CDSs", [True, False])
    def test_build_the_exons_of_a_transcript_without_exons(self, tmp_path, consider_read_utrs, collapse_CDSs):
        annot = self._annotation(tmp_path, self.CDS + self.UTRS, consider_read_utrs=consider_read_utrs, collapse_CDSs=collapse_CDSs)
        t = annot.chrs["chr1"]["g1"].transcripts["t1"]
        assert [(e.start, e.end) for e in t.exons] == [(1, 150)]
        assert self._utrs(annot) == [("u5", 1, 10), ("u3", 104, 150)]
        annot.update(quiet=True)
        assert self._utrs(annot) == [("u5", 1, 10), ("u3", 104, 150)]
        assert not annot.warnings["read_utrs_differ_from_derived"]

    def test_reworked_CDS_derives_its_UTRs(self, tmp_path):
        # The reworked CDS is the read one, but UTRs are only read for read CDSs
        annot = self._annotation(tmp_path, self.EXON + self.CDS + self.UTRS, genome=True, consider_read_utrs=True, rework_all_CDSs=True)
        t = annot.chrs["chr1"]["g1"].transcripts["t1"]
        c = next(iter(t.CDSs.values()))
        assert (c.start, c.end) == (11, 103)
        assert [(u.start, u.end) for u in c.UTRs] == [(1, 10), (104, 200)]


class TestCircularSequences:
    SEQ = "AAAACCCCGGGGTTTTACGT"  # 20 bp

    def _feature_seq(self, monkeypatch, name, start, end, strand="+", circular=False):
        from aegis.feature import Feature
        from aegis.genome import Scaffold
        genome = MockGenome({name: self.SEQ})
        genome.scaffolds[name].circular = circular
        monkeypatch.setattr(Feature, "_ACTIVE_GENOME", genome)
        return Feature("f1", name, "test", "exon", strand, start, end, ".", [], {})

    def test_organelle_feature_crossing_origin(self, monkeypatch):
        f = self._feature_seq(monkeypatch, "chrC", 18, 23)
        assert f.seq == "CGT" + "AAA"
        assert f.seqs == ["CGTAAA", "TTTACG"]

    def test_organelle_feature_past_end_is_shifted(self, monkeypatch):
        f = self._feature_seq(monkeypatch, "chrC", 21, 24, strand="-")
        assert f.seq == "TTTT"

    def test_linear_feature_past_end_is_truncated(self, monkeypatch):
        f = self._feature_seq(monkeypatch, "chr1", 18, 23)
        with pytest.warns(UserWarning, match="Sequence will be truncated"):
            assert f.seq == "CGT"

    def test_is_circular_region_marks_scaffold(self, tmp_path):
        gff_file = tmp_path / "test.gff3"
        gff_file.write_text(
            "##gff-version 3\n"
            "NC_1\tRefSeq\tregion\t1\t20\t.\t+\t.\tID=NC_1:1..20;Is_circular=true\n"
            "NC_1\tRefSeq\tgene\t18\t23\t.\t+\t.\tID=g1\n"
            "NC_1\tRefSeq\tmRNA\t18\t23\t.\t+\t.\tID=t1;Parent=g1\n"
            "NC_1\tRefSeq\texon\t18\t23\t.\t+\t.\tID=e1;Parent=t1\n"
        )
        genome = MockGenome({"NC_1": self.SEQ})
        annot = Annotation(str(gff_file), genome=genome, quiet=True)
        assert annot.circular_chromosomes == {"NC_1"}
        assert genome.scaffolds["NC_1"].circular is True
        assert annot.chrs["NC_1"]["g1"].transcripts["t1"].exons[0].seq == "CGTAAA"


class TestSelfParentedTranscripts:
    def test_mrna_with_gene_id_is_kept(self, tmp_path, capsys):
        gff_file = tmp_path / "test.gff3"
        gff_file.write_text(
            "##gff-version 3\n"
            "chr1\ttest\tgene\t1\t30\t.\t+\t.\tID=g1\n"
            "chr1\ttest\tmRNA\t1\t30\t.\t+\t.\tID=g1;Parent=g1;Note=kept\n"
            "chr1\ttest\texon\t1\t30\t.\t+\t.\tID=e1;Parent=g1\n"
        )
        annot = Annotation(str(gff_file), quiet=False)
        transcripts = annot.chrs["chr1"]["g1"].transcripts
        assert list(transcripts) == ["g1_t1"]
        assert transcripts["g1_t1"].feature == "mRNA"
        assert "Note=kept" in transcripts["g1_t1"].misc_attributes
        assert len(transcripts["g1_t1"].exons) == 1
        assert annot.warnings["self_parented_transcript"] == {"g1"}
        out = capsys.readouterr().out
        assert "1 transcripts had their gene's id as their own id and parent" in out
        assert "run `aegis summary` on this annotation, which exports them in the 'self_parented_transcript' column" in out
        assert "Transcript g1 has its own id as a parent" not in out

    def test_list_load_warnings_prints_each_id(self, tmp_path, capsys):
        gff_file = tmp_path / "test.gff3"
        gff_file.write_text(
            "##gff-version 3\n"
            "chr1\ttest\tgene\t1\t30\t.\t+\t.\tID=g1\n"
            "chr1\ttest\tmRNA\t1\t30\t.\t+\t.\tID=g1;Parent=g1\n"
            "chr1\ttest\texon\t1\t30\t.\t+\t.\tID=e1;Parent=g1\n"
        )
        Annotation(str(gff_file), list_load_warnings=True)
        out = capsys.readouterr().out
        assert "Transcript g1 has its own id as a parent, kept as transcript g1_t1 of gene g1" in out
        assert "aegis summary" not in out

    def test_repeated_self_parented_entry_is_ignored(self, tmp_path):
        """lifton/liftoff-style repeated entry: the gene already has its real transcript."""
        gff_file = tmp_path / "test.gff3"
        gff_file.write_text(
            "##gff-version 3\n"
            "chr1\ttest\tgene\t1\t30\t.\t+\t.\tID=g1\n"
            "chr1\ttest\tmRNA\t1\t30\t.\t+\t.\tID=t1;Parent=g1\n"
            "chr1\ttest\tmRNA\t1\t30\t.\t+\t.\tID=g1;Parent=g1\n"
            "chr1\ttest\texon\t1\t30\t.\t+\t.\tID=e1;Parent=t1\n"
        )
        annot = Annotation(str(gff_file), quiet=True)
        assert list(annot.chrs["chr1"]["g1"].transcripts) == ["t1"]
        assert annot.warnings["self_parented_transcript"] == {"g1"}


class TestCodonRows:
    """start_codon/stop_codon rows outside the CDS rows are folded into the CDS (e.g. GTF 2.2 stop codons)."""

    # 10 bp 5' flank, ATGAAACCCGGG (11-22), intron (23-40), TTTCCC (41-46), TAA (47-49), 3' flank
    GENOME = "GGGGGGGGGG" + "ATGAAACCCGGG" + "GTAAGTTTTTTTTTTCAG" + "TTTCCC" + "TAA" + "GGGGGGGGGGG"

    @staticmethod
    def _gff(tmp_path, strand, rows):
        gff_file = tmp_path / "codons.gff3"
        lines = [
            "##gff-version 3",
            f"chr1\tt\tgene\t1\t60\t.\t{strand}\t.\tID=g1",
            f"chr1\tt\tmRNA\t1\t60\t.\t{strand}\t.\tID=t1;Parent=g1",
            f"chr1\tt\texon\t1\t22\t.\t{strand}\t.\tID=e1;Parent=t1",
            f"chr1\tt\texon\t41\t60\t.\t{strand}\t.\tID=e2;Parent=t1",
        ]
        for ft, start, end, phase in rows:
            lines.append(f"chr1\tt\t{ft}\t{start}\t{end}\t.\t{strand}\t{phase}\tParent=t1")
        gff_file.write_text("\n".join(lines) + "\n")
        return str(gff_file)

    @staticmethod
    def _segments(annot):
        t = annot.chrs["chr1"]["g1"].transcripts["t1"]
        return [(s.start, s.end, s.phase) for c in t.CDSs.values() for s in sorted(c.CDS_segments)]

    def test_adjacent_stop_codon_extends_last_segment(self, tmp_path):
        gff = self._gff(tmp_path, "+", [("CDS", 11, 22, 0), ("CDS", 41, 46, 0), ("start_codon", 11, 13, 0), ("stop_codon", 47, 49, 0)])
        annot = Annotation(gff, quiet=True)
        assert self._segments(annot) == [(11, 22, 0), (41, 49, 0)]
        assert annot.warnings["codon_added_to_CDS"] == {"t1"}
        assert annot.warnings["codon_not_incorporated"] == set()

    def test_gtf_stop_codon_is_in_extracted_CDS(self, tmp_path):
        genome_file = tmp_path / "g.fa"
        genome_file.write_text(">chr1\n" + self.GENOME + "\n")
        gtf_file = tmp_path / "codons.gtf"
        attrs = 'gene_id "g1"; transcript_id "t1";'
        gtf_file.write_text(
            f"chr1\tt\texon\t1\t22\t.\t+\t.\t{attrs} exon_number \"1\";\n"
            f"chr1\tt\texon\t41\t60\t.\t+\t.\t{attrs} exon_number \"2\";\n"
            f"chr1\tt\tCDS\t11\t22\t.\t+\t0\t{attrs} exon_number \"1\";\n"
            f"chr1\tt\tCDS\t41\t46\t.\t+\t0\t{attrs} exon_number \"2\";\n"
            f"chr1\tt\tstart_codon\t11\t13\t.\t+\t0\t{attrs} exon_number \"1\";\n"
            f"chr1\tt\tstop_codon\t47\t49\t.\t+\t0\t{attrs} exon_number \"2\";\n"
        )
        annot = Annotation(str(gtf_file), genome=Genome("g", str(genome_file)), quiet=True)
        assert self._segments(annot) == [(11, 22, 0), (41, 49, 0)]
        c = next(iter(annot.chrs["chr1"]["g1"].transcripts["t1"].CDSs.values()))
        assert c.seq == "ATGAAACCCGGGTTTCCCTAA"

    def test_codons_within_CDS_change_nothing(self, tmp_path):
        gff = self._gff(tmp_path, "+", [("CDS", 11, 22, 0), ("CDS", 41, 49, 0), ("start_codon", 11, 13, 0), ("stop_codon", 47, 49, 0)])
        annot = Annotation(gff, quiet=True)
        assert self._segments(annot) == [(11, 22, 0), (41, 49, 0)]
        assert annot.warnings["codon_added_to_CDS"] == set()
        assert annot.warnings["codon_not_incorporated"] == set()

    def test_stop_codon_in_next_exon_becomes_new_segment(self, tmp_path):
        gff = self._gff(tmp_path, "+", [("CDS", 11, 22, 0), ("stop_codon", 41, 43, 0)])
        annot = Annotation(gff, quiet=True)
        assert self._segments(annot) == [(11, 22, 0), (41, 43, 0)]

    def test_split_start_codon_updates_phases(self, tmp_path):
        # Start codon split as 21-22 | 41: the 41-55 row gains one base and the 21-22 row is added
        gff = self._gff(tmp_path, "+", [("CDS", 42, 55, 0), ("start_codon", 21, 22, 0), ("start_codon", 41, 41, 2)])
        annot = Annotation(gff, quiet=True)
        assert self._segments(annot) == [(21, 22, 0), (41, 55, 1)]

    def test_minus_strand_codons(self, tmp_path):
        # Minus strand: the stop codon lies below the lowest row and the start codon above the highest
        gff = self._gff(tmp_path, "-", [("CDS", 47, 52, 0), ("CDS", 14, 22, 0), ("stop_codon", 11, 13, 0), ("start_codon", 53, 55, 0)])
        annot = Annotation(gff, quiet=True)
        assert self._segments(annot) == [(11, 22, 0), (47, 55, 0)]

    def test_minus_strand_partial_5_prime_extension_shifts_phase(self, tmp_path):
        gff = self._gff(tmp_path, "-", [("CDS", 14, 52, 0), ("start_codon", 53, 54, 0)])
        annot = Annotation(gff, quiet=True)
        assert self._segments(annot) == [(14, 54, 2)]

    def test_codon_away_from_CDS_is_not_incorporated(self, tmp_path):
        gff = self._gff(tmp_path, "+", [("CDS", 11, 22, 0), ("stop_codon", 50, 52, 0)])
        annot = Annotation(gff, quiet=True)
        assert self._segments(annot) == [(11, 22, 0)]
        assert annot.warnings["codon_not_incorporated"] == {"t1"}

    def test_codons_without_CDS_rows_are_ignored(self, tmp_path):
        gff = self._gff(tmp_path, "+", [("start_codon", 11, 13, 0), ("stop_codon", 47, 49, 0)])
        annot = Annotation(gff, quiet=True)
        assert self._segments(annot) == []
        assert annot.warnings["codon_not_incorporated"] == {"t1"}

    def test_codon_with_unknown_parent(self, tmp_path):
        gff_file = tmp_path / "orphan.gff3"
        gff_file.write_text(
            "##gff-version 3\n"
            "chr1\tt\tgene\t1\t60\t.\t+\t.\tID=g1\n"
            "chr1\tt\tmRNA\t1\t60\t.\t+\t.\tID=t1;Parent=g1\n"
            "chr1\tt\tCDS\t11\t46\t.\t+\t0\tParent=t1\n"
            "chr1\tt\tstop_codon\t47\t49\t.\t+\t0\tID=sc1;Parent=t_missing\n"
        )
        annot = Annotation(str(gff_file), quiet=True)
        assert "sc1" in annot.warnings["missing_subfeature_parent"]
        assert self._segments(annot) == [(11, 46, 0)]


class TestRemoveChromosomesFromHeader:
    def test_preserves_directives_and_matches_exact_seqid(self, tmp_path):
        gff = tmp_path / "header.gff3"
        gff.write_text(
            "##gff-version 3\n"
            "#!genome-build test\n"
            "##sequence-region chr1 1 1000\n"
            "##sequence-region chr10 1 2000\n"
            "##sequence-region 1 1 500\n"
            "##sequence-region chr2 1 500\n"
            "chr1\tt\tgene\t10\t100\t.\t+\t.\tID=g1\n"
            "chr1\tt\tmRNA\t10\t100\t.\t+\t.\tID=t1;Parent=g1\n"
            "chr1\tt\texon\t10\t100\t.\t+\t.\tID=e1;Parent=t1\n"
            "chr10\tt\tgene\t10\t100\t.\t+\t.\tID=g2\n"
            "chr10\tt\tmRNA\t10\t100\t.\t+\t.\tID=t2;Parent=g2\n"
            "chr10\tt\texon\t10\t100\t.\t+\t.\tID=e2;Parent=t2\n"
            "1\tt\tgene\t10\t100\t.\t+\t.\tID=g3\n"
            "1\tt\tmRNA\t10\t100\t.\t+\t.\tID=t3;Parent=g3\n"
            "1\tt\texon\t10\t100\t.\t+\t.\tID=e3;Parent=t3\n"
            "chr2\tt\tgene\t10\t100\t.\t+\t.\tID=g4\n"
            "chr2\tt\tmRNA\t10\t100\t.\t+\t.\tID=t4;Parent=g4\n"
            "chr2\tt\texon\t10\t100\t.\t+\t.\tID=e4;Parent=t4\n"
        )
        annot = Annotation(str(gff), quiet=True)
        del annot.chrs["chr10"]
        del annot.chrs["chr2"]
        annot.remove_chromosomes_from_header()
        assert annot.gff_header == [
            "##gff-version 3",
            "#!genome-build test",
            "##sequence-region chr1 1 1000",
            "##sequence-region 1 1 500",
        ]


class TestAddBlastHits:
    def test_propagates_hits_to_equivalent_proteins_and_validates_mode(self, tmp_path):
        fa = tmp_path / "g.fa"
        fa.write_text(">chr1\n" + "A" * 50 + "ATGGGCCCCTAA" + "A" * 50 + "ATGGGCCCCTAA" + "A" * 50 + "\n")
        gff = tmp_path / "a.gff3"
        gff.write_text(
            "##gff-version 3\n"
            "chr1\tt\tgene\t51\t62\t.\t+\t.\tID=g1\n"
            "chr1\tt\tmRNA\t51\t62\t.\t+\t.\tID=t1;Parent=g1\n"
            "chr1\tt\texon\t51\t62\t.\t+\t.\tID=e1;Parent=t1\n"
            "chr1\tt\tCDS\t51\t62\t.\t+\t0\tID=c1;Parent=t1\n"
            "chr1\tt\tgene\t113\t124\t.\t+\t.\tID=g2\n"
            "chr1\tt\tmRNA\t113\t124\t.\t+\t.\tID=t2;Parent=g2\n"
            "chr1\tt\texon\t113\t124\t.\t+\t.\tID=e2;Parent=t2\n"
            "chr1\tt\tCDS\t113\t124\t.\t+\t0\tID=c2;Parent=t2\n"
        )
        blast = tmp_path / "hits.tsv"
        blast.write_text("c1.prot\tsubj1\t100.0\t4\t0\t0\t1\t4\t1\t4\t1e-5\t50.0\n")

        genome = Genome("test", str(fa), quiet=True)
        annot = Annotation(str(gff), genome=genome, quiet=True)
        annot.add_blast_hits("swissprot", str(blast), mode="protein")

        p1 = annot.chrs["chr1"]["g1"].transcripts["t1"].CDSs["c1"].protein
        p2 = annot.chrs["chr1"]["g2"].transcripts["t2"].CDSs["c2"].protein
        assert len(p1.blast_hits) == 1
        assert len(p2.blast_hits) == 1
        assert p2.blast_hits[0].score == 50.0
        assert p2.blast_hits[0].evalue == 1e-5

        with pytest.raises(NotImplementedError):
            annot.add_blast_hits("swissprot", str(blast), mode="gene")
        with pytest.raises(ValueError):
            annot.add_blast_hits("swissprot", str(blast), mode="invalid")


class TestPartialGenomeAndTranslTable:
    def test_generate_promoters_and_rework_CDSs_skip_missing_contigs_and_use_cds_transl_table(self, tmp_path):
        # Code 4 translates TGA as Trp (W) instead of STOP
        fa = tmp_path / "partial.fa"
        fa.write_text(">chr1\n" + "A" * 30 + "ATGCCCTGACCCTAA" + "A" * 30 + "\n")
        gff = tmp_path / "partial.gff3"
        gff.write_text(
            "##gff-version 3\n"
            "chr1\tt\tgene\t31\t45\t.\t+\t.\tID=g1\n"
            "chr1\tt\tmRNA\t31\t45\t.\t+\t.\tID=t1;Parent=g1\n"
            "chr1\tt\texon\t31\t45\t.\t+\t.\tID=e1;Parent=t1\n"
            "chr1\tt\tCDS\t31\t45\t.\t+\t0\tID=c1;Parent=t1;transl_table=4\n"
            "chr_missing\tt\tgene\t10\t50\t.\t+\t.\tID=g2\n"
            "chr_missing\tt\tmRNA\t10\t50\t.\t+\t.\tID=t2;Parent=g2\n"
            "chr_missing\tt\texon\t10\t50\t.\t+\t.\tID=e2;Parent=t2\n"
            "chr_missing\tt\tCDS\t10\t50\t.\t+\t0\tID=c2;Parent=t2\n"
        )
        genome = Genome("test", str(fa), quiet=True)
        annot = Annotation(str(gff), genome=genome, quiet=True)

        annot.generate_promoters(20)
        assert annot.chrs["chr1"]["g1"].transcripts["t1"].promoter is not None
        assert annot.chrs["chr_missing"]["g2"].transcripts["t2"].promoter is None

        annot.rework_CDSs(quiet=True, allow_internal_stops=False, allow_partial=False)
        c1 = annot.chrs["chr1"]["g1"].transcripts["t1"].CDSs["c1"]
        assert c1.protein is not None and c1.protein.seq == "MPWP*"
        assert c1.transl_table == 4
        assert list(annot.chrs["chr_missing"]["g2"].transcripts["t2"].CDSs.keys()) == ["c2"]


class TestMakeAlternativeGenesIntoTranscripts:
    def test_transitive_overlap_chain_preserves_all_transcripts(self, tmp_path):
        from types import SimpleNamespace

        gff = tmp_path / "chain.gff3"
        gff.write_text(
            "##gff-version 3\n"
            "chr1\tt\tgene\t100\t300\t.\t+\t.\tID=g1\n"
            "chr1\tt\tmRNA\t100\t300\t.\t+\t.\tID=t1;Parent=g1\n"
            "chr1\tt\texon\t100\t300\t.\t+\t.\tID=e1;Parent=t1\n"
            "chr1\tt\tgene\t150\t350\t.\t+\t.\tID=g2\n"
            "chr1\tt\tmRNA\t150\t350\t.\t+\t.\tID=t2;Parent=g2\n"
            "chr1\tt\texon\t150\t350\t.\t+\t.\tID=e2;Parent=t2\n"
            "chr1\tt\tgene\t200\t400\t.\t+\t.\tID=g3\n"
            "chr1\tt\tmRNA\t200\t400\t.\t+\t.\tID=t3;Parent=g3\n"
            "chr1\tt\texon\t200\t400\t.\t+\t.\tID=e3;Parent=t3\n"
            "chr1\tt\tgene\t250\t450\t.\t+\t.\tID=g4\n"
            "chr1\tt\tmRNA\t250\t450\t.\t+\t.\tID=t4;Parent=g4\n"
            "chr1\tt\texon\t250\t450\t.\t+\t.\tID=e4;Parent=t4\n"
        )
        annot = Annotation(str(gff), quiet=True)
        hit = lambda i: SimpleNamespace(id=i, score=6)
        annot.chrs["chr1"]["g1"].overlaps["self"] = [hit("g2")]
        annot.chrs["chr1"]["g2"].overlaps["self"] = [hit("g1"), hit("g3")]
        annot.chrs["chr1"]["g3"].overlaps["self"] = [hit("g2"), hit("g4")]
        annot.chrs["chr1"]["g4"].overlaps["self"] = [hit("g3")]

        annot.make_alternative_genes_into_transcripts(quiet=True)

        assert list(annot.chrs["chr1"].keys()) == ["g1"]
        g1 = annot.chrs["chr1"]["g1"]
        assert {t.original_id for t in g1.transcripts.values()} == {"t1", "t2", "t3", "t4"}
        assert g1.start == 100 and g1.end == 450


class TestAnnotationRelease:
    def test_release_writes_named_gff3_not_hidden_dotfile(self, tmp_path):
        gff = tmp_path / "in.gff3"
        gff.write_text(
            "##gff-version 3\n"
            "chr1\tt\tgene\t100\t500\t.\t+\t.\tID=g1\n"
            "chr1\tt\tmRNA\t100\t500\t.\t+\t.\tID=t1;Parent=g1\n"
            "chr1\tt\texon\t100\t500\t.\t+\t.\tID=e1;Parent=t1\n"
            "chr1\tt\tCDS\t100\t500\t.\t+\t0\tID=c1;Parent=t1\n"
        )
        out_default = tmp_path / "out_default"
        a1 = Annotation(str(gff), quiet=True)
        a1.release(name="rel", id="rel_v1.0", source_name="src", id_prefix="REL_", custom_path=str(out_default), quiet=True)
        assert [p.name for p in out_default.iterdir()] == ["rel_v1.0.gff3"]

        out_tagged = tmp_path / "out_tagged"
        a2 = Annotation(str(gff), quiet=True)
        a2.release(name="rel", id="rel_v1", source_name="src", id_prefix="REL_", custom_path=str(out_tagged), tag="final", quiet=True)
        assert [p.name for p in out_tagged.iterdir()] == ["rel_v1_final.gff3"]


class TestRenameIdsBugFixes:
    def test_cds_segment_ids_without_cds_in_features_renames_segments(self, tmp_path):
        gff = tmp_path / "cds_seg.gff3"
        gff.write_text(
            "##gff-version 3\n"
            "chr1\tt\tgene\t100\t500\t.\t+\t.\tID=g1\n"
            "chr1\tt\tmRNA\t100\t500\t.\t+\t.\tID=t1;Parent=g1\n"
            "chr1\tt\texon\t100\t200\t.\t+\t.\tID=e1;Parent=t1\n"
            "chr1\tt\texon\t300\t500\t.\t+\t.\tID=e2;Parent=t1\n"
            "chr1\tt\tCDS\t100\t200\t.\t+\t0\tID=cds1;Parent=t1\n"
            "chr1\tt\tCDS\t300\t500\t.\t+\t1\tID=cds1;Parent=t1\n"
        )
        annot = Annotation(str(gff), quiet=True)
        with pytest.warns(UserWarning, match="cds_segment_ids"):
            annot.rename_ids(features=("gene", "transcript"), cds_segment_ids=True, quiet=True)
        t = next(iter(annot.chrs["chr1"]["g1"].transcripts.values()))
        c = next(iter(t.CDSs.values()))
        assert [cs.id for cs in c.CDS_segments] == [f"{c.id}_1", f"{c.id}_2"]
        assert "CDS" in annot.renamed_features

    def test_remove_point_suffix_and_strip_gene_tag_do_not_overwrite_colliding_genes(self, tmp_path):
        gff = tmp_path / "collide.gff3"
        gff.write_text(
            "##gff-version 3\n"
            "chr1\tt\tgene\t100\t200\t.\t+\t.\tID=g1.1\n"
            "chr1\tt\tmRNA\t100\t200\t.\t+\t.\tID=t1;Parent=g1.1\n"
            "chr1\tt\texon\t100\t200\t.\t+\t.\tID=e1;Parent=t1\n"
            "chr1\tt\tgene\t300\t400\t.\t+\t.\tID=g1.2\n"
            "chr1\tt\tmRNA\t300\t400\t.\t+\t.\tID=t2;Parent=g1.2\n"
            "chr1\tt\texon\t300\t400\t.\t+\t.\tID=e2;Parent=t2\n"
            "chr1\tt\tgene\t500\t600\t.\t+\t.\tID=gene-X\n"
            "chr1\tt\tmRNA\t500\t600\t.\t+\t.\tID=t3;Parent=gene-X\n"
            "chr1\tt\texon\t500\t600\t.\t+\t.\tID=e3;Parent=t3\n"
            "chr1\tt\tgene\t700\t800\t.\t+\t.\tID=X\n"
            "chr1\tt\tmRNA\t700\t800\t.\t+\t.\tID=t4;Parent=X\n"
            "chr1\tt\texon\t700\t800\t.\t+\t.\tID=e4;Parent=t4\n"
            "chr2\tt\tgene\t100\t200\t.\t+\t.\tID=g1.3\n"
            "chr2\tt\tmRNA\t100\t200\t.\t+\t.\tID=t5;Parent=g1.3\n"
            "chr2\tt\texon\t100\t200\t.\t+\t.\tID=e5;Parent=t5\n"
        )
        annot = Annotation(str(gff), quiet=True)
        with pytest.warns(UserWarning, match="colliding"):
            annot.rename_ids(remove_point_suffix=True, strip_gene_tag=True, quiet=True)

        assert len(annot.all_gene_ids) == 5
        assert set(annot.chrs["chr1"].keys()) == {"g1", "g1_2", "X_2", "X"}
        assert set(annot.chrs["chr2"].keys()) == {"g1_3"}
        # Unchanged gene X keeps its ID; gene-X is disambiguated to X_2
        assert annot.chrs["chr1"]["X"].original_id == "X"
        assert annot.chrs["chr1"]["X_2"].original_id == "gene-X"
        # Transcripts point to the disambiguated gene IDs
        for genes in annot.chrs.values():
            for g in genes.values():
                for t in g.transcripts.values():
                    assert t.parents == [g.id]


class TestOriginalIdSemantics:
    """Synthetic IDs must not be reported as original_id; deduplicated repeats keep the file's ID; multi-ID CDSs get original_id=None."""

    def test_synthetic_ids_have_none_original_id(self, tmp_path):
        gff = tmp_path / "synthetic.gff3"
        gff.write_text(
            "##gff-version 3\n"
            # 1. Missing ID on exon and CDS -> {parent}_{type}_{start}_{end}
            "chr1\tt\tgene\t1\t100\t.\t+\t.\tID=g_noid_sub\n"
            "chr1\tt\tmRNA\t1\t100\t.\t+\t.\tID=t_noid_sub;Parent=g_noid_sub\n"
            "chr1\tt\texon\t1\t100\t.\t+\t.\tParent=t_noid_sub\n"
            "chr1\tt\tCDS\t10\t90\t.\t+\t0\tParent=t_noid_sub\n"
            # 2. Missing ID on gene line -> {type}_{ch}_{start}_{end}
            "chr1\tt\tgene\t200\t300\t.\t+\t.\tName=nameless_gene\n"
            # 3. Parentless transcript -> inferred {t}_gene
            "chr1\tt\tmRNA\t400\t500\t.\t+\t.\tID=t_orphan\n"
            "chr1\tt\texon\t400\t500\t.\t+\t.\tID=e_orphan;Parent=t_orphan\n"
            # 4. Parentless CDS -> inferred _gene and _transcript, generated exon ('temp')
            "chr1\tt\tCDS\t600\t700\t.\t+\t0\tID=cds_orphan\n"
            # 5. Pseudogene with direct exon -> inferred pseudo_t_...
            "chr1\tt\tpseudogene\t800\t900\t.\t+\t.\tID=gene-PG1\n"
            "chr1\tt\texon\t800\t900\t.\t+\t.\tID=e_pg1;Parent=gene-PG1\n"
            # 6. Childless gene with direct exon -> inferred {gene}_t1
            "chr1\tt\tgene\t1000\t1100\t.\t+\t.\tID=g_direct\n"
            "chr1\tt\texon\t1000\t1100\t.\t+\t.\tID=e_direct;Parent=g_direct\n"
            # 7. Subfeature linked via locus_tag -> inferred gene and {gene}_t1 transcript
            "chr1\tt\texon\t1200\t1300\t.\t+\t.\tlocus_tag=LOC_LINK\n"
            # 8. CDS segment beyond an intron past last exon -> _new_exon_1
            "chr1\tt\tgene\t1400\t1600\t.\t+\t.\tID=g_newex\n"
            "chr1\tt\tmRNA\t1400\t1600\t.\t+\t.\tID=t_newex;Parent=g_newex\n"
            "chr1\tt\texon\t1400\t1450\t.\t+\t.\tID=e_newex1;Parent=t_newex\n"
            "chr1\tt\tCDS\t1400\t1450\t.\t+\t0\tID=c_newex;Parent=t_newex\n"
            "chr1\tt\tCDS\t1550\t1600\t.\t+\t0\tID=c_newex;Parent=t_newex\n"
            # 9. Transcript without exons -> generated exons from CDS ('temp')
            "chr1\tt\tgene\t1700\t1800\t.\t+\t.\tID=g_genex\n"
            "chr1\tt\tmRNA\t1700\t1800\t.\t+\t.\tID=t_genex;Parent=g_genex\n"
            "chr1\tt\tCDS\t1700\t1800\t.\t+\t0\tID=c_genex;Parent=t_genex\n"
        )
        annot = Annotation(str(gff), quiet=True)
        genes = annot.chrs["chr1"]

        # 1. Nameless subfeatures and derived UTRs
        t1 = genes["g_noid_sub"].transcripts["t_noid_sub"]
        assert genes["g_noid_sub"].original_id == "g_noid_sub"
        assert t1.original_id == "t_noid_sub"
        assert t1.exons[0].original_id is None
        cds1 = next(iter(t1.CDSs.values()))
        assert cds1.original_id is None
        assert cds1.CDS_segments[0].original_id is None
        assert all(u.original_id is None for u in cds1.UTRs)

        # 2. Nameless gene
        assert genes["gene_chr1_200_300"].original_id is None
        assert genes["gene_chr1_200_300"].non_id_names() == ["nameless_gene"]

        # 3. Parentless transcript -> inferred gene has None, transcript keeps its file ID
        assert genes["t_orphan_gene"].original_id is None
        assert genes["t_orphan_gene"].transcripts["t_orphan"].original_id == "t_orphan"
        assert genes["t_orphan_gene"].transcripts["t_orphan"].exons[0].original_id == "e_orphan"

        # 4. Parentless CDS -> inferred gene/transcript and generated exon have None; CDS keeps file ID
        assert genes["cds_orphan_gene"].original_id is None
        t4 = genes["cds_orphan_gene"].transcripts["cds_orphan_transcript"]
        assert t4.original_id is None
        assert t4.exons[0].original_id is None
        assert next(iter(t4.CDSs.values())).original_id == "cds_orphan"

        # 5. Pseudotranscript
        t5 = genes["gene-PG1"].transcripts["pseudo_t_PG1"]
        assert genes["gene-PG1"].original_id == "gene-PG1"
        assert t5.original_id is None
        assert t5.exons[0].original_id == "e_pg1"

        # 6. Auto-created transcript for direct subfeature
        t6 = genes["g_direct"].transcripts["g_direct_t1"]
        assert t6.original_id is None
        assert t6.exons[0].original_id == "e_direct"

        # 7. Linked by shared attribute (locus_tag)
        g7 = genes["LOC_LINK"]
        assert g7.original_id is None
        t7 = next(iter(g7.transcripts.values()))
        assert t7.original_id is None
        assert t7.exons[0].original_id is None

        # 8. _new_exon_1 added by coordinate_polishing='contain'
        t8 = genes["g_newex"].transcripts["t_newex"]
        assert [e.original_id for e in t8.exons] == ["e_newex1", None]

        # 9. Generated exon from CDS ('temp')
        t9 = genes["g_genex"].transcripts["t_genex"]
        assert t9.exons[0].original_id is None

    def test_deduplicated_repeats_and_self_parented_keep_file_original_id(self, tmp_path):
        gff = tmp_path / "repeats.gff3"
        gff.write_text(
            "##gff-version 3\n"
            "chr1\tt\tgene\t1\t100\t.\t+\t.\tID=X\n"
            "chr1\tt\tmRNA\t1\t100\t.\t+\t.\tID=tx;Parent=X\n"
            "chr1\tt\texon\t1\t100\t.\t+\t.\tID=e1;Parent=tx\n"
            "chr1\tt\tgene\t200\t300\t.\t+\t.\tID=X\n"
            "chr1\tt\tmRNA\t200\t300\t.\t+\t.\tID=tx;Parent=X\n"
            "chr1\tt\texon\t200\t300\t.\t+\t.\tID=e2;Parent=tx\n"
            "chr1\tt\tgene\t400\t500\t.\t+\t.\tID=G_SELF\n"
            "chr1\tt\tmRNA\t400\t500\t.\t+\t.\tID=G_SELF;Parent=G_SELF\n"
            "chr1\tt\texon\t400\t500\t.\t+\t.\tID=e3;Parent=G_SELF\n"
        )
        annot = Annotation(str(gff), quiet=True)
        genes = annot.chrs["chr1"]

        assert genes["X"].original_id == "X"
        assert genes["X_1"].original_id == "X"
        assert genes["X"].transcripts["tx"].original_id == "tx"
        assert genes["X_1"].transcripts["tx_1"].original_id == "tx"
        assert genes["G_SELF"].transcripts["G_SELF_t1"].original_id == "G_SELF"

        # Correspondences output must preserve both deduplicated genes with original_id='X'
        corr_path = tmp_path / "corr.tsv"
        annot.rename_ids(prefix="P", correspondences=True, correspondences_filepath=str(corr_path), quiet=True)
        rows = [line.split("\t") for line in corr_path.read_text().splitlines()[1:]]
        assert [old for old, _ in rows] == ["X", "X", "G_SELF"]

    def test_cds_original_id_requires_all_segments_to_share_one(self, tmp_path):
        gff = tmp_path / "cds_ids.gff3"
        gff.write_text(
            "##gff-version 3\n"
            # Shared CDS ID across segments (NCBI/GFF3 style)
            "chr1\tt\tgene\t1\t200\t.\t+\t.\tID=g_shared\n"
            "chr1\tt\tmRNA\t1\t200\t.\t+\t.\tID=t_shared;Parent=g_shared\n"
            "chr1\tt\texon\t1\t80\t.\t+\t.\tID=es1;Parent=t_shared\n"
            "chr1\tt\texon\t120\t200\t.\t+\t.\tID=es2;Parent=t_shared\n"
            "chr1\tt\tCDS\t10\t80\t.\t+\t0\tID=cds-XP_001;Parent=t_shared\n"
            "chr1\tt\tCDS\t120\t190\t.\t+\t1\tID=cds-XP_001;Parent=t_shared\n"
            # Distinct CDS ID per row (Araport11 / persica style, + strand)
            "chr1\tt\tgene\t300\t500\t.\t+\t.\tID=g_distinct_p\n"
            "chr1\tt\tmRNA\t300\t500\t.\t+\t.\tID=t_distinct_p;Parent=g_distinct_p\n"
            "chr1\tt\texon\t300\t380\t.\t+\t.\tID=ep1;Parent=t_distinct_p\n"
            "chr1\tt\texon\t420\t500\t.\t+\t.\tID=ep2;Parent=t_distinct_p\n"
            "chr1\tt\tCDS\t310\t380\t.\t+\t0\tID=AT1G:CDS:1;Parent=t_distinct_p\n"
            "chr1\tt\tCDS\t420\t490\t.\t+\t1\tID=AT1G:CDS:2;Parent=t_distinct_p\n"
            # Distinct CDS ID per row (- strand)
            "chr1\tt\tgene\t600\t800\t.\t-\t.\tID=g_distinct_m\n"
            "chr1\tt\tmRNA\t600\t800\t.\t-\t.\tID=t_distinct_m;Parent=g_distinct_m\n"
            "chr1\tt\texon\t600\t680\t.\t-\t.\tID=em1;Parent=t_distinct_m\n"
            "chr1\tt\texon\t720\t800\t.\t-\t.\tID=em2;Parent=t_distinct_m\n"
            "chr1\tt\tCDS\t610\t680\t.\t-\t0\tID=Ppe:CDS:2;Parent=t_distinct_m\n"
            "chr1\tt\tCDS\t720\t790\t.\t-\t0\tID=Ppe:CDS:1;Parent=t_distinct_m\n"
        )
        annot = Annotation(str(gff), quiet=True)
        genes = annot.chrs["chr1"]

        c_shared = next(iter(genes["g_shared"].transcripts["t_shared"].CDSs.values()))
        assert c_shared.original_id == "cds-XP_001"
        assert [cs.original_id for cs in c_shared.CDS_segments] == ["cds-XP_001", "cds-XP_001"]

        c_p = next(iter(genes["g_distinct_p"].transcripts["t_distinct_p"].CDSs.values()))
        assert c_p.original_id is None
        assert [cs.original_id for cs in c_p.CDS_segments] == ["AT1G:CDS:1", "AT1G:CDS:2"]

        c_m = next(iter(genes["g_distinct_m"].transcripts["t_distinct_m"].CDSs.values()))
        assert c_m.original_id is None
        assert [cs.original_id for cs in c_m.CDS_segments] == ["Ppe:CDS:2", "Ppe:CDS:1"]

    def test_gtf_subfeatures_have_none_original_id(self, tmp_path):
        gtf = tmp_path / "sample.gtf"
        gtf.write_text(
            'chr1\tsrc\texon\t1\t100\t.\t+\t.\tgene_id "G1"; transcript_id "T1";\n'
            'chr1\tsrc\tCDS\t10\t90\t.\t+\t0\tgene_id "G1"; transcript_id "T1";\n'
        )
        annot = Annotation(str(gtf), quiet=True)
        g = annot.chrs["chr1"]["G1"]
        t = g.transcripts["T1"]
        c = next(iter(t.CDSs.values()))
        assert g.original_id == "G1"
        assert t.original_id == "T1"
        assert t.exons[0].original_id is None
        assert c.original_id is None
        assert c.CDS_segments[0].original_id is None

    def test_strip_gene_tag_explicit_and_separated_in_rename_ids(self, tmp_path):
        gff = tmp_path / "tags.gff3"
        gff.write_text(
            "##gff-version 3\n"
            "chr1\tt\tgene\t1\t100\t.\t+\t.\tID=gene-LOC1\n"
            "chr1\tt\tmRNA\t1\t100\t.\t+\t.\tID=t1;Parent=gene-LOC1\n"
            "chr1\tt\texon\t1\t100\t.\t+\t.\tID=e1;Parent=t1\n"
            "chr1\tt\tgene\t200\t300\t.\t+\t.\tID=gene10021-v1.0-hybrid\n"
            "chr1\tt\tmRNA\t200\t300\t.\t+\t.\tID=t2;Parent=gene10021-v1.0-hybrid\n"
            "chr1\tt\texon\t200\t300\t.\t+\t.\tID=e2;Parent=t2\n"
            "chr1\tt\tgene\t400\t500\t.\t+\t.\tID=LOC3_gene\n"
            "chr1\tt\tmRNA\t400\t500\t.\t+\t.\tID=t3;Parent=LOC3_gene\n"
            "chr1\tt\texon\t400\t500\t.\t+\t.\tID=e3;Parent=t3\n"
        )
        # strip_gene_tag=True: only separated tags stripped
        a1 = Annotation(str(gff), quiet=True)
        a1.rename_ids(features=("gene", "transcript"), strip_gene_tag=True, quiet=True)
        assert set(a1.chrs["chr1"].keys()) == {"LOC1", "gene10021-v1.0-hybrid", "LOC3"}
        assert list(a1.chrs["chr1"]["gene10021-v1.0-hybrid"].transcripts) == ["gene10021-v1.0-hybrid_t001"]

        # Explicit tags ('gene-', 'gene:'): leaves LOC3_gene and gene10021-v1.0-hybrid intact
        a2 = Annotation(str(gff), quiet=True)
        a2.rename_ids(features=("gene",), strip_gene_tag=("gene-", "gene:"), quiet=True)
        assert set(a2.chrs["chr1"].keys()) == {"LOC1", "gene10021-v1.0-hybrid", "LOC3_gene"}

        # Explicit bare tag ('gene',): legacy compatibility strips gene10021-v1.0-hybrid too
        a3 = Annotation(str(gff), quiet=True)
        a3.rename_ids(features=("gene",), strip_gene_tag=("gene",), quiet=True)
        assert set(a3.chrs["chr1"].keys()) == {"LOC1", "10021-v1.0-hybrid", "LOC3"}
