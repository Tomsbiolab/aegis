from __future__ import annotations
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from .hits import OverlapHit
    from .subfeatures import UTR

from .feature import Feature
from .subfeatures import Exon
from .other_components import GeneSynteny
from .transcript import Transcript
from .utils.misc import unambiguous_numbers, covered_length

class Gene(Feature):

    __slots__ = ('pseudogene', 'transposable', 'transcripts', 'noncoding', '_overlaps', '_synteny', '_quality', 'original_base_id', 'renamed_exons', 'renamed_utrs')

    transcripts:dict[str, Transcript]
    _overlaps:dict[str, list[OverlapHit]]|None
    _synteny: GeneSynteny | None
    
    _GENE_TAG_PREFIXES = ("gene-", "gene_", "gene:", "gene.")
    _GENE_TAG_SUFFIXES = ("-gene", "_gene", ":gene", ".gene")
    _GENE_TAG_SEPARATORS = "_,.-/:;"

    def __init__(self, pseudogene:bool, transposable:bool, feature_id:str, ch:str, source:str, feature:str, strand:str, start:int, end:int, score:str, parents:list[str]=[], attributes:dict={}, original_id:str|None=Feature._UNSET):
        super().__init__(feature_id, ch, source, feature, strand, start, end, score, parents, attributes, original_id=original_id)
        self.pseudogene = pseudogene
        self.transposable = transposable
        # transcripts will be added as {"transcript_id" : transcript_object}
        self.transcripts = {}
        # A gene can have both coding and noncoding transcripts -> coding attribute is present in Feature already
        self.noncoding = False

        self._overlaps = None

        self.renamed_exons = False
        self.renamed_utrs = False

        self.original_base_id = self._strip_gene_tag(self.original_id, True) if self.original_id is not None else self.base_id

        self._synteny = None


    def update(self, quiet:bool=False):
        self.sort_transcripts()
        self.coding = False
        self.noncoding = False

        generated_exons = []
        for t in self.transcripts.values():
            if t.generated_exons:
                generated_exons.extend(t.exons)
                t.generated_exons = False
            if t.coding:
                self.coding = True
            else:
                self.noncoding = True
            if self.strand == ".":
                if t.strand != ".":
                    self.strand = t.strand

        if self.coding:
            best_id = None
            best_cds_size = -1
            best_exon_size = -1
            for t in self.transcripts.values():
                t.main = False
                cds_size = 0
                if t.CDSs != {}:
                    t.determine_main_CDS()
                    for c in t.CDSs.values():
                        if c.main:
                            cds_size = c.size
                exon_size = t.size
                # Select by largest CDS, break ties by largest exon span
                if (cds_size > best_cds_size or (cds_size == best_cds_size and exon_size > best_exon_size)):
                    best_cds_size = cds_size
                    best_exon_size = exon_size
                    best_id = t.id
            if best_id:
                self.transcripts[best_id].main = True

        elif self.noncoding:
            best_id = None
            best_exon_size = -1
            for t in self.transcripts.values():
                t.main = False
                if t.size > best_exon_size:
                    best_exon_size = t.size
                    best_id = t.id
            if best_id:
                self.transcripts[best_id].main = True
        elif not quiet and not self.pseudogene:
            print(f"Warning: gene {self.id} has no transcripts annotated")

        self.homogenise_exon_scores()

        if generated_exons:
            self.name_new_exons(generated_exons)

    def rename(self, count:int, sep:str="_", digits:int=5, prefix:str="", suffix:str="", base_id_as_id:bool|str|tuple[str, ...]|list[str]=False, remove_point_suffix:bool=False, chrom_label:str=""):
        """
        With a prefix, the id becomes {prefix}{chrom_label}g{count}{sep}{suffix}; chrom_label defaults
        to the chromosome name (Annotation.rename_ids passes chrMT/chrCP for organelles).
        base_id_as_id: True strips separated leading/trailing 'gene' tags ('gene-', 'gene_', 'gene:',
        'gene.' / '-gene', '_gene', ':gene', '.gene'); explicit tag string(s) (e.g. ('gene-', 'gene:'))
        strip only those tags.
        """
        old_id = self.id

        if remove_point_suffix:
            if "." in self.id:
                self.id = self.id.split(".")[0]

        if base_id_as_id:
            stripped = self._strip_gene_tag(self.id, base_id_as_id)
            if stripped != self.id:
                self.id = stripped

        if prefix:

            if suffix:
                suffix = f"{sep}{suffix}"

            self.id = f"{prefix}{chrom_label or self.ch}g{count:0{digits}d}{suffix}"

        if self.id != old_id:
            if self.original_id is None or self.original_id != self.id:
                self.renamed = True
            self.update_numbering()

    def sort_transcripts(self):
        sorted_transcripts = sorted(self.transcripts.values())
        self.transcripts = {t.id: t for t in sorted_transcripts}

    def homogenise_exon_scores(self):
        all_exons = {}
        for t in self.transcripts.values():
            for e in t.exons:
                tag = (e.start, e.end, e.strand)
                if tag not in all_exons:
                    all_exons[tag] = e.score
                elif e.score != ".":
                    if all_exons[tag] == ".":
                        all_exons[tag] = e.score
                    elif float(e.score) > float(all_exons[tag]):
                        all_exons[tag] = e.score

        for t in self.transcripts.values():
            for e in t.exons:
                e.score = all_exons[(e.start, e.end, e.strand)]

    def clear_UTRs(self):
        for t in self.transcripts.values():
            t.clear_UTRs()
        self.update()

    def combine_transcripts(self, respect_non_coding:bool=False, respect_non_combined:bool=False, redetect_CDS:bool=False, quiet:bool=False):
        """
        Useful for RNA-Seq read counting for transcript variants as "one" gene.
        """
        if len(self.transcripts) > 1:

            temp_fts = []
            coordinate_tuples = set()
            for t in self.transcripts.values():
                for e in t.exons:
                    if (e.start, e.end) not in coordinate_tuples:
                        temp_fts.append(e)
                        coordinate_tuples.add((e.start, e.end))

            collapsed_exons = False
            if temp_fts != []:

                temp_fts.sort()

                for t in self.transcripts.values():
                    if t.main:
                        new_transcript = t

                new_transcript.id = f"{self.id}_t001"
                new_transcript.exons = temp_fts

                self.transcripts = {new_transcript.id: new_transcript}

                new_transcript.collapse_exons()
                if new_transcript.collapsed_exons == True:
                    collapsed_exons = True

                # The main transcript's span is widened to all the combined exons, so the coordinate check in
                # the annotation update does not report the expected mismatch
                new_transcript.start = min(e.start for e in new_transcript.exons)
                new_transcript.end = max(e.end for e in new_transcript.exons)

                if collapsed_exons:
                    self.rename_exons()

                self.update(quiet=quiet)

            for t in self.transcripts.values():

                if not redetect_CDS:
                    continue

                if respect_non_combined:
                    if not collapsed_exons:
                        continue

                if respect_non_coding:
                    if not self.coding:
                        continue

                t.generate_best_protein(quiet=quiet)
                t.update(quiet=quiet)

                if t.coding_ratio < 0.80:
                    t.generate_best_protein(tolerated_stops=1, quiet=quiet)
                t.update(quiet=quiet)

                if t.coding_ratio < 0.80:
                    t.generate_best_protein(must_have_stop=False, quiet=quiet)
                t.update(quiet=quiet)

                if t.coding_ratio < 0.80:
                    t.generate_best_protein(mode="orf_or_end", must_have_stop=False, quiet=quiet)
                t.update(quiet=quiet)
            
            self.update(quiet=quiet)

    def longer_CDS(self, other:Gene):
        for t1 in self.transcripts.values():
            if t1.main:
                for c1 in t1.CDSs.values():
                    if c1.main:
                        for t2 in other.transcripts.values():
                            if t2.main:
                                for c2 in t2.CDSs.values():
                                    if c2.main:
                                        if c1.longer(c2):
                                            return True
                                        else:
                                            return False
                                        
    def compare_protein_blast_hits(self, other:Gene, source_priority:list, quiet:bool=True):
        """
        Method required to deal with the fact that a gene may have several blast hits due to several proteins...
        """
        self_proteins = [c.protein for t in self.transcripts.values() for c in t.CDSs.values() if c.protein]
        other_proteins = [c.protein for t in other.transcripts.values() for c in t.CDSs.values() if c.protein]

        if not self_proteins and not other_proteins:
            if not quiet:
                print(f"Warning: {self.id} and {other.id} genes have no associated proteins.")
            return None
        elif not self_proteins:
            if not quiet:
                print(f"Warning: {self.id} gene has no associated proteins.")
            return False
        elif not other_proteins:
            if not quiet:
                print(f"Warning: {other.id} gene has no associated proteins.")
            return True

        if not source_priority:
            return True

        best_self_protein = min(self_proteins, key=lambda p: p.get_blast_hits_key(source_priority))
        best_other_protein = min(other_proteins, key=lambda p: p.get_blast_hits_key(source_priority))

        return best_self_protein.compare_blast_hits(best_other_protein, source_priority)

    @property
    def exonic_size(self) -> int:
        """
        Bases covered by the exons of all its transcripts, each counted once: the gene length when its reads
        are counted on all its exons (as featureCounts counts exons grouped by gene_id). size is its genomic span.
        """
        return covered_length((e.start, e.end) for t in self.transcripts.values() for e in t.exons)

    @property
    def coding_exonic_size(self) -> int:
        """Bases covered by the exons of its coding transcripts, each counted once (0 without coding transcripts)."""
        return covered_length((e.start, e.end) for t in self.transcripts.values() if t.coding for e in t.exons)

    @property
    def main_transcript_size(self) -> int:
        """Mature length of its main transcript (0 without transcripts)."""
        return next((t.size for t in self.transcripts.values() if t.main), 0)

    def get_main_CDS_range(self):
        for t in self.transcripts.values():
            if t.main:
                for c in t.CDSs.values():
                    if c.main:
                        return c.start, c.end
                break

        return None

    def rename_exons(self, base_id:str="", sep:str="_", digits:int=3, keep_numbering:bool=False, keep_existing_ids_if_derived_from_base_id:bool=False, name_exons_independently_for_each_transcript:bool=False):
        """
        Deals with gene level naming of exons, making sure shared exons receive the same numbering, also considering strand orientation.
        """

        if base_id == "":
            base_id = self.base_id

        rename = False
        # as long as any of the exons does not contain the base id, rename is triggered
        if keep_existing_ids_if_derived_from_base_id:
            for t in self.transcripts.values():
                for e in t.exons:
                    if base_id not in e.id:
                        rename = True
        else:
            rename = True

        if rename:

            if name_exons_independently_for_each_transcript:
                for t in self.transcripts.values():
                    t.rename_exons(base_id=self.id, sep=sep, digits=digits, keep_numbering=keep_numbering, keep_existing_ids_if_derived_from_base_id=keep_existing_ids_if_derived_from_base_id)
                    if t.renamed_exons:
                        self.renamed_exons = True

            else:
                keep_numbering = keep_numbering and unambiguous_numbers(((e.start, e.end, e.ch, e.strand), e.id_number) for t in self.transcripts.values() for e in t.exons)

                exon_names: dict[tuple[int, int, str, str], str] = {}

                exon_d:dict[str, list[Exon]] = {"+":[], "-":[], ".": []}

                for t in self.transcripts.values():
                    for e in t.exons:
                        exon_d[t.strand].append(e)
                for exons in exon_d.values():
                    exons.sort()

                x = 0

                for e in exon_d["+"]:
                    key = (e.start, e.end, e.ch, e.strand)
                    if key not in exon_names:
                        if keep_numbering and e.id_number != None:
                            exon_names[key] = f"{base_id}{sep}e{e.id_number:0{digits}d}"
                        else:
                            x += 1
                            exon_names[key] = f"{base_id}{sep}e{x:0{digits}d}"


                rev_exon_names = {}
                for e in exon_d["-"]:

                    key = (e.start, e.end, e.ch, e.strand)
                    if key not in rev_exon_names:
                        if keep_numbering and e.id_number != None:
                            rev_exon_names[key] = e.id_number
                        else:
                            rev_exon_names[key] = ""

                total = x + sum(1 for v in rev_exon_names.values() if v == "")
                x = total + 1

                for key in rev_exon_names:
                    if rev_exon_names[key] == "":
                        x -= 1
                        exon_names[key] = f"{base_id}{sep}e{x:0{digits}d}"
                    else:
                        exon_names[key] = f"{base_id}{sep}e{rev_exon_names[key]:0{digits}d}"

                x = total

                for e in exon_d["."]:
                    key = (e.start, e.end, e.ch, e.strand)
                    if key not in exon_names:
                        if keep_numbering and e.id_number != None:
                            exon_names[key] = f"{base_id}{sep}e{e.id_number:0{digits}d}"
                        else:
                            x += 1
                            exon_names[key] = f"{base_id}{sep}e{x:0{digits}d}"

                for t in self.transcripts.values():
                    t.generated_exons = False
                    for e in t.exons:
                        key = (e.start, e.end, e.ch, e.strand)
                        e.id = exon_names[key]

                        if e.original_id != e.id:
                            self.renamed_exons = True
                            t.renamed_exons = True
                            e.update_numbering()



    def name_new_UTRs(self, new_UTRs:list[UTR], sep:str="_", digits:int=3):
        """
        Names UTRs added to the gene (derived with provisional ids, see UTR.provisional) without renaming
        the others: a new UTR with the coordinates of an existing one takes its id, and the rest take the
        free <gene>_u<n> numbers in transcript order, new UTRs shared between transcripts sharing their id.
        """
        new = {id(u) for u in new_UTRs}
        names: dict[tuple[int, int, str, str], str] = {}
        used = set()
        for t in self.transcripts.values():
            for c in t.CDSs.values():
                for u in c.UTRs:
                    if id(u) not in new:
                        names.setdefault((u.start, u.end, u.ch, u.strand), u.id)
                        used.add(u.id)
        n = 0
        for u in sorted(new_UTRs, key=lambda u: -u.end if u.strand == "-" else u.start):
            key = (u.start, u.end, u.ch, u.strand)
            if key not in names:
                n += 1
                while f"{self.base_id}{sep}u{n:0{digits}d}" in used:
                    n += 1
                names[key] = f"{self.base_id}{sep}u{n:0{digits}d}"
                used.add(names[key])
            u.id = names[key]
            u.provisional = False
            u.update_numbering()

    def name_new_exons(self, new_exons:list[Exon], sep:str="_", digits:int=3):
        """
        Names exons added to the gene (with provisional ids, see Transcript.cover_CDS_segments_beyond_exons)
        without renaming the others: a new exon with the coordinates of an existing one takes its id, and the
        rest take the free <gene>_e<n> numbers in transcript order, new exons shared between transcripts
        sharing their id.
        """
        new = {id(e) for e in new_exons}
        names: dict[tuple[int, int, str, str], str] = {}
        used = set()
        for t in self.transcripts.values():
            for e in t.exons:
                if id(e) not in new:
                    names.setdefault((e.start, e.end, e.ch, e.strand), e.id)
                    used.add(e.id)
        n = 0
        for e in sorted(new_exons, key=lambda e: -e.end if e.strand == "-" else e.start):
            key = (e.start, e.end, e.ch, e.strand)
            if key not in names:
                n += 1
                while f"{self.base_id}{sep}e{n:0{digits}d}" in used:
                    n += 1
                names[key] = f"{self.base_id}{sep}e{n:0{digits}d}"
                used.add(names[key])
            e.id = names[key]
            e.update_numbering()

    def rename_utrs(self, base_id:str="", sep:str="_", digits:int=3, keep_numbering:bool=False, keep_existing_ids_if_derived_from_base_id:bool=False, name_exons_independently_for_each_transcript:bool=False):
        """
        Deals with gene level naming of utrs, making sure shared utrs receive the same numbering, also considering strand orientation.
        """

        if base_id == "":
            base_id = self.base_id

        rename = False
        # as long as any of the exons does not contain the base id, rename is triggered
        if keep_existing_ids_if_derived_from_base_id:
            for t in self.transcripts.values():
                for c in t.CDSs.values():
                    for u in c.UTRs:
                        if base_id not in u.id:
                            rename = True
        else:
            rename = True

        if rename:

            if name_exons_independently_for_each_transcript:
                for t in self.transcripts.values():
                    t.rename_utrs(base_id=self.id, sep=sep, digits=digits, keep_numbering=keep_numbering, keep_existing_ids_if_derived_from_base_id=keep_existing_ids_if_derived_from_base_id)
                    if t.renamed_utrs:
                        self.renamed_utrs = True

            else:
                keep_numbering = keep_numbering and unambiguous_numbers(((u.start, u.end, u.ch, u.strand), u.id_number) for t in self.transcripts.values() for c in t.CDSs.values() for u in c.UTRs)

                utr_names: dict[tuple[int, int, str, str], str] = {}

                utr_d:dict[str, list[UTR]] = {"+":[], "-":[], ".": []}

                for t in self.transcripts.values():
                    for c in t.CDSs.values():
                        for u in c.UTRs:
                            utr_d[t.strand].append(u)
                for utrs in utr_d.values():
                    utrs.sort()

                x = 0

                for u in utr_d["+"]:
                    key = (u.start, u.end, u.ch, u.strand)
                    if key not in utr_names:
                        if keep_numbering and u.id_number != None:
                            utr_names[key] = f"{base_id}{sep}u{u.id_number:0{digits}d}"
                        else:
                            x += 1
                            utr_names[key] = f"{base_id}{sep}u{x:0{digits}d}"

                rev_utr_names = {}
                for u in utr_d["-"]:

                    
                    key = (u.start, u.end, u.ch, u.strand)
                    if key not in rev_utr_names:
                        if keep_numbering and u.id_number != None:
                            rev_utr_names[key] = u.id_number
                        else:
                            rev_utr_names[key] = ""

                total = x + sum(1 for v in rev_utr_names.values() if v == "")
                x = total + 1

                for key in rev_utr_names:
                    if rev_utr_names[key] == "":
                        x -= 1
                        utr_names[key] = f"{base_id}{sep}u{x:0{digits}d}"
                    else:
                        utr_names[key] = f"{base_id}{sep}u{rev_utr_names[key]:0{digits}d}"

                x = total

                for u in utr_d["."]:
                    key = (u.start, u.end, u.ch, u.strand)
                    if key not in utr_names:
                        if keep_numbering and u.id_number != None:
                            utr_names[key] = f"{base_id}{sep}u{u.id_number:0{digits}d}"
                        else:
                            x += 1
                            utr_names[key] = f"{base_id}{sep}u{x:0{digits}d}"

                for t in self.transcripts.values():
                    for c in t.CDSs.values():
                        for u in c.UTRs:
                            key = (u.start, u.end, u.ch, u.strand)
                            u.id = utr_names[key]
                            u.provisional = False

                            if u.original_id != u.id:
                                self.renamed_utrs = True
                                t.renamed_utrs = True
                                u.update_numbering()

    def collapse_subfeatures(self, exons:bool=True, CDSs:bool=True, quiet:bool=False):

        collapsed_exons = False
        collapsed_CDS_segments = False
        merged_exons = []
        for t in self.transcripts.values():
            if exons:
                merged_exons.extend(t.collapse_exons())
                if t.collapsed_exons == True:
                    collapsed_exons = True
            if CDSs:
                t.collapse_CDS_segments()
                if t.collapsed_CDS_segments:
                    collapsed_CDS_segments = True

        if collapsed_exons or collapsed_CDS_segments:
            # Merged exons keep the id of their 5'-most exon unless it is still used by another exon
            self.resolve_exon_id_clashes(merged_exons)
            self.update(quiet=quiet)

    def resolve_exon_id_clashes(self, changed:list[Exon]):
        """
        Gives exons whose coordinates were changed (merged or extended) a new id, <id>_<n>, when their
        id is also used by an exon with other coordinates, e.g. the unchanged copy of a shared exon in
        another transcript. Changed copies with the same coordinates get the same new id; all other
        exons keep theirs.
        """
        coordinates: dict[str, set[tuple[int, int]]] = {}
        for t in self.transcripts.values():
            for e in t.exons:
                coordinates.setdefault(e.id, set()).add((e.start, e.end))
        used_ids = set(coordinates)
        new_ids = {}
        for e in changed:
            if len(coordinates.get(e.id, ())) <= 1:
                continue
            key = (e.id, e.start, e.end)
            if key not in new_ids:
                n = 2
                while f"{e.id}_{n}" in used_ids:
                    n += 1
                new_ids[key] = f"{e.id}_{n}"
                used_ids.add(new_ids[key])
            e.id = new_ids[key]
            e.update_numbering()

    def print_gff(self, clean:bool=False, names:bool=False, symbols:bool=False, aliases:bool=False, symbols_as_description:bool=False, extra_attributes:bool=False, print_empty_attributes:bool=False):

        temp_attributes = [f"ID={self.id}"]

        temp_attributes.extend(self.identity_gff_attributes(names=names, symbols=symbols, aliases=aliases, symbols_as_description=symbols_as_description, print_empty_attributes=print_empty_attributes, misc=(None if clean else self.misc_attributes), keep_order=not clean, missing_as_empty=print_empty_attributes))

        # Only when neither the feature type nor a kept attribute already says so
        if self.pseudogene and "pseudo" not in self.feature and (clean or not self.has_misc_attribute({"pseudogene", "pseudo"})):
            temp_attributes.append(f"Pseudogene={self.pseudogene}")
        if self.transposable and "transpos" not in self.feature and (clean or not self.has_misc_attribute({"transposable", "transposon"})):
            temp_attributes.append(f"Transposable={self.transposable}")

        if extra_attributes:
            extra = self.quality.get_attributes()
            temp_attributes.extend(extra)

        attribute_string = ";".join(temp_attributes)
        phase = "."
        return(f"{self.ch}\t{self.source}\t{self.feature}\t{self.start}\t{self.end}\t{self.score}\t{self.strand}\t{phase}\t{attribute_string}\n")

    def __str__(self):
        if self.symbols:
            return f"{self.id}: {self.symbols}"
        elif self.names:
            return f"{self.id}: {self.names}"
        else:
            return f"{self.id}"

    # all of these gene properties are cached-like -> compatible with slots
    @property
    def overlaps(self) -> dict[str, list[OverlapHit]]:
        if self._overlaps is None:
            self._overlaps = {"self": [], "other":[]}
        return self._overlaps

    @property
    def synteny(self) -> GeneSynteny:
        if self._synteny is None:
            self._synteny = GeneSynteny()
        return self._synteny

    @classmethod
    def _strip_gene_tag(cls, gene_id: str, tags: bool | str | tuple[str, ...] | list[str] = True) -> str:
        """
        Removes a leading or trailing gene tag from gene_id, leaving gene_id untouched if stripping
        would leave an empty string.
        With tags=True, only strips 'gene' when separated by '-', '_', ':' or '.' (e.g. 'gene-LOC100'
        -> 'LOC100', 'foo_gene' -> 'foo', while 'gene10021-v1.0-hybrid' stays intact).
        With explicit tag string(s) (e.g. ('gene-', 'gene:') or ('gene',)), strips only matching tags:
        a tag ending with a separator matches as a prefix, one starting with a separator matches as a
        suffix, and a bare tag matches either end (also trimming any adjacent separator).
        """
        if not tags:
            return gene_id

        if tags is True:
            for suffix in cls._GENE_TAG_SUFFIXES:
                if gene_id.endswith(suffix) and len(gene_id) > len(suffix):
                    return gene_id[:-len(suffix)]
            for prefix in cls._GENE_TAG_PREFIXES:
                if gene_id.startswith(prefix) and len(gene_id) > len(prefix):
                    return gene_id[len(prefix):]
            return gene_id

        tag_list = (tags,) if isinstance(tags, str) else tuple(tags)
        seps = cls._GENE_TAG_SEPARATORS
        for tag in tag_list:
            if not tag:
                continue
            starts_sep = tag[0] in seps
            ends_sep = tag[-1] in seps
            if starts_sep and not ends_sep:
                if gene_id.endswith(tag) and len(gene_id) > len(tag):
                    return gene_id[:-len(tag)]
            elif ends_sep and not starts_sep:
                if gene_id.startswith(tag) and len(gene_id) > len(tag):
                    return gene_id[len(tag):]
            else:
                if gene_id.endswith(tag):
                    candidate = gene_id[:-len(tag)].rstrip(seps)
                    if candidate:
                        return candidate
                if gene_id.startswith(tag):
                    candidate = gene_id[len(tag):].lstrip(seps)
                    if candidate:
                        return candidate
        return gene_id

    @property
    def base_id(self) -> str:
        return self._strip_gene_tag(self.id, True)

    @property
    def alternative_transcript_rescue(self) -> list:
        return self.quality.alternative_transcript_rescue

