"""Test GTF annotation on coding, splice and transcript priority examples."""

from dataclasses import replace
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import pysam

from nextneopi.native_runtime import Runtime
from nextneopi.native_variants import annotate
from nextneopi.transcript_consequences import (
    CSQ_FIELDS, Edit, TranscriptModel, _can_shift_indels, _pick_key, _splice_terms, _vcf_display_alts,
    annotate_small_variants, consequence, minimal_edit, transcript_models,
)


def annotations(path: Path) -> list[list[dict[str, str]]]:
    with pysam.VariantFile(str(path)) as vcf:
        layout = vcf.header.info["CSQ"].description.split("Format: ", 1)[1].split("|")
        return [[dict(zip(layout, entry.split("|"), strict=True)) for entry in record.info["CSQ"]]
                for record in vcf]


class TranscriptConsequencesTest(unittest.TestCase):
    def test_gtf_reuses_only_the_exact_transcript_prefix(self):
        canonical = 'gene_id "g"; transcript_id "tx"; '
        with TemporaryDirectory() as tmp:
            gtf = Path(tmp) / "transcripts.gtf"
            gtf.write_text("".join(
                f"1\tfixture\t{feature}\t{start}\t{stop}\t.\t+\t{phase}\t{attributes}\n"
                for feature, start, stop, phase, attributes in (
                    ("transcript", 1, 24, ".", canonical + 'gene_name "Before"; tag "basic";'),
                    ("exon", 1, 8, ".", canonical),
                    ("CDS", 3, 8, 2, canonical),
                    ("exon", 10, 13, ".", 'gene_id "g"; transcript_id "tx-alt";'),
                    ("exon", 16, 21, ".", 'transcript_id "tx"; gene_id "g";'),
                    ("transcript", 1, 24, ".", canonical + 'gene_name "After"; tag "second";'),
                    ("stop_codon", 22, 24, 0, canonical),
                )
            ))
            models = transcript_models(gtf)
        self.assertEqual(list(models), ["tx", "tx-alt"])
        self.assertEqual(models["tx"].exons, [(0, 8), (15, 21)])
        self.assertEqual(models["tx"].cds, [(2, 8, 2)])
        self.assertEqual(models["tx"].stops, [(21, 24)])
        self.assertEqual(models["tx-alt"].exons, [(9, 13)])
        self.assertEqual(models["tx"].metadata["gene_name"], "After")
        self.assertEqual(models["tx"].tags, {"basic", "second"})

    def test_frameshift_intron_masks_tract_near_other_exon(self):
        model = TranscriptModel(
            "1", "-", "tx", {"transcript_type": "protein_coding"},
            exons=[(110, 125), (30, 45), (15, 28)], cds=[(110, 125, 0), (30, 45, 0)],
        )
        edit = minimal_edit(54, "G", "A")
        result = consequence(model, edit, lambda _: "", include_plugins=False)
        self.assertEqual((result["Consequence"], result["IMPACT"]), ("intron_variant", "MODIFIER"))

    def test_codon_boundary_insertion_has_empty_reference_peptide(self):
        sequence = "ATGGATTAA"
        model = TranscriptModel("1", "+", "tx", {"transcript_type": "protein_coding"},
                                exons=[(0, len(sequence))], cds=[(0, len(sequence), 0)])
        edit = minimal_edit(3, "G", "GGACTAAAC")
        result = consequence(model, edit, lambda _: sequence, include_plugins=True)
        self.assertEqual(result["Consequence"], "stop_gained&frameshift_variant")
        self.assertEqual(result["Amino_acids"], "-/D*X")
        self.assertIn("FrameshiftSequence", result)

    def test_parallel_annotation_preserves_record_order_and_headers(self):
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            reference = root / "GRCh38.fa"
            reference.write_text(">1\nATGAAATAG\n>2\nATGGCCTAG\n")
            pysam.faidx(str(reference))
            gtf = root / "transcripts.gtf"
            gtf.write_text("".join(
                f'{chrom}\tfixture\texon\t1\t9\t.\t+\t.\ttranscript_id "tx{chrom}";\n'
                for chrom in ("1", "2")
            ))
            variants = root / "input.vcf"
            variants.write_text(
                "##fileformat=VCFv4.2\n"
                "##contig=<ID=1,length=9>\n##contig=<ID=2,length=9>\n"
                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
                "1\t4\t.\tA\tT\t.\tPASS\t.\n"
                "2\t5\t.\tC\tT\t.\tPASS\t.\n"
                "1\t6\t.\tA\tG\t.\tPASS\t.\n"
            )
            serial, parallel = root / "serial.vcf", root / "parallel.vcf"
            annotate_small_variants(variants, gtf, reference, serial, pick=True)
            annotate_small_variants(variants, gtf, reference, parallel, pick=True, workers=2)
            self.assertEqual(serial.read_bytes(), parallel.read_bytes())
            self.assertEqual([line for line in serial.read_text().splitlines() if line.startswith("##reference=")],
                             [f"##reference={reference.as_uri()}"])
            variants.write_text(variants.read_text().replace("##fileformat=VCFv4.2\n",
                                                            "##fileformat=VCFv4.2\n##reference=original.fa\n"))
            annotate_small_variants(variants, gtf, reference, serial, pick=True)
            annotate_small_variants(variants, gtf, reference, parallel, pick=True, workers=2)
            self.assertEqual(serial.read_bytes(), parallel.read_bytes())
            self.assertEqual([line for line in serial.read_text().splitlines() if line.startswith("##reference=")],
                             ["##reference=original.fa"])

    def test_hgvsc_retains_substitution_and_intron_offset_in_vcf(self):
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            ref = root / "ref.fa"
            ref.write_text(">1\n" + "A" * 50 + "\n")
            pysam.faidx(str(ref))
            gtf = root / "features.gtf"
            gtf.write_text("".join(
                f'1\tfixture\texon\t{start}\t{end}\t.\t+\t.\ttranscript_id "tx";\n'
                for start, end in ((1, 10), (41, 50))
            ))
            vcf = root / "in.vcf"
            vcf.write_text("##fileformat=VCFv4.2\n##contig=<ID=1,length=50>\n"
                           "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
                           "1\t12\t.\tA\tT\t.\tPASS\t.\n")
            for pick in (False, True):
                dest = root / f"out-{pick}.vcf"
                annotate_small_variants(vcf, gtf, ref, dest, pick=pick)
                self.assertEqual(annotations(dest)[0][0]["HGVSc"], "tx:n.10+2A>T")

    def test_display_allele_uses_record_wide_anchor(self):
        self.assertEqual(_vcf_display_alts("A", ["ATT", "T"]), ["ATT", "T"])
        self.assertEqual(_vcf_display_alts("TAA", ["TA", "T"]), ["A", "-"])
        self.assertEqual(_vcf_display_alts("T", ["*", "TG"]), ["*", "G"])
        self.assertEqual(_vcf_display_alts("AC", ["AT"]), ["AT"])

    def test_unshifted_insertion_can_duplicate_downstream_reference(self):
        model = TranscriptModel("1", "+", "tx", exons=[(0, 8)])
        genome = "ATTCATGA"
        result = consequence(model, minimal_edit(1, "A", "ATT"), lambda _: genome, include_plugins=False,
                             genomic_fetch=lambda start, end: genome[start:end], shift_indels=False)
        self.assertEqual(result["HGVSc"], "tx:n.2_3dup")
        self.assertNotIn("HGVS_OFFSET", result)

    def test_repeat_shift_outside_transcript_omits_hgvs_only(self):
        model = TranscriptModel("1", "+", "tx", exons=[(0, 8)])
        genome = "ATGCCAAAAAAAT"
        result = consequence(model, minimal_edit(5, "CA", "C"), lambda _: genome[:8],
                             include_plugins=False, genomic_fetch=lambda start, end: genome[start:end])
        self.assertEqual(result["Consequence"], "non_coding_transcript_exon_variant")
        self.assertEqual(result["cDNA_position"], "6")
        self.assertNotIn("HGVSc", result)
        self.assertNotIn("HGVS_OFFSET", result)
        truncated = TranscriptModel("1", "+", "truncated", exons=[(6, 12)])
        entering = consequence(truncated, minimal_edit(5, "CAA", "C"), lambda _: genome[6:12],
                               include_plugins=False, genomic_fetch=lambda start, end: genome[start:end])
        self.assertNotIn("HGVSc", entering)

    def test_inframe_edit_replacing_original_residue_is_protein_altering(self):
        model = TranscriptModel("1", "+", "tx", {"transcript_type": "protein_coding", "protein_id": "protein.1"},
                                exons=[(0, 9)], cds=[(0, 9, 0)])
        result = consequence(model, minimal_edit(4, "G", "GAAA"), lambda _: "ATGGCTTAA",
                             include_plugins=False)
        self.assertEqual(result["Consequence"], "protein_altering_variant")
        self.assertEqual(result["Amino_acids"], "A/ET")
        self.assertEqual(result["HGVSp"], "protein.1:p.Ala2delinsGluThr")

    def test_hgvsp_reports_start_loss_and_translation_into_utr(self):
        sequence = "ATGGCTTAAGGTAA"
        model = TranscriptModel("1", "+", "tx", {"transcript_type": "protein_coding", "protein_id": "protein.1"},
                                exons=[(0, len(sequence))], cds=[(0, 9, 0)])
        for position, ref, alt, expected_consequence, protein in (
            (2, "T", "C", "start_lost", "Met1?"),
            (3, "G", "GA", "frameshift_variant", "Ala2SerfsTer4"),
            (7, "T", "C", "stop_lost", "Ter3GlnextTer?"),
        ):
            with self.subTest(position=position):
                result = consequence(model, minimal_edit(position, ref, alt), lambda _: sequence,
                                     include_plugins=False, shift_indels=False)
                self.assertEqual(result["Consequence"], expected_consequence)
                self.assertEqual(result["HGVSp"], f"protein.1:p.{protein}")

    def test_stop_changes_use_the_affected_codon_after_an_internal_stop(self):
        sequence = "ATGTAACAATAAGGGTAA"
        model = TranscriptModel("1", "+", "tx", {"protein_id": "protein.1"},
                                exons=[(0, len(sequence))], cds=[(0, 12, 0)])
        for pos, ref, alt, term, notation in (
            (7, "C", "T", "stop_gained", "Gln3Ter"),
            (10, "T", "C", "stop_lost", "Ter4GlnextTer?"),
        ):
            with self.subTest(term=term):
                result = consequence(model, minimal_edit(pos, ref, alt), lambda _: sequence, include_plugins=False)
                self.assertEqual((result["Consequence"], result["HGVSp"]), (term, f"protein.1:p.{notation}"))

    def test_deletion_with_one_mapped_endpoint_reports_partial_utr_coordinate(self):
        for strand, cds, start in (("+", (15, 24, 0), 8), ("-", (11, 20, 0), 22)):
            with self.subTest(strand=strand):
                model = TranscriptModel("1", strand, "tx", exons=[(10, 25)], cds=[cds])
                result = consequence(model, Edit(start, "AAAAA", ""), lambda _: "", include_plugins=False)
                self.assertEqual((result["Consequence"], result["cDNA_position"]), ("5_prime_UTR_variant", "?-3"))
                self.assertNotIn("CDS_position", result)

    def test_stop_codon_can_be_retained_by_a_deletion_into_the_utr(self):
        sequence = "ATGGCTTAACAATAG"
        model = TranscriptModel("1", "+", "tx", exons=[(0, len(sequence))], cds=[(0, 9, 0)])
        result = consequence(model, minimal_edit(7, "TAAC", "T"), lambda _: sequence, include_plugins=False)
        self.assertEqual(result["Consequence"], "stop_retained_variant&3_prime_UTR_variant")
        self.assertEqual((result["CDS_position"], result["Protein_position"]), ("8-?", "3-?"))

    def test_repeat_shift_into_an_intron_omits_protein_hgvs(self):
        genome = "ATGCCAAAAAAATCCCGGGTAA"
        model = TranscriptModel("1", "+", "tx", {"protein_id": "protein.1"},
                                exons=[(0, 8), (14, len(genome))],
                                cds=[(0, 8, 0), (14, len(genome), 1)])
        cdna = lambda _: genome[:8] + genome[14:]
        fetch = lambda start, end: genome[start:end]
        edit = minimal_edit(5, "CA", "C")
        raw = consequence(model, edit, cdna, include_plugins=False, genomic_fetch=fetch, shift_indels=False)
        shifted = consequence(model, edit, cdna, include_plugins=False, genomic_fetch=fetch)
        self.assertIn("HGVSp", raw)
        self.assertNotIn("HGVSp", shifted)
        self.assertEqual(shifted["Consequence"], raw["Consequence"])
        self.assertEqual(shifted["HGVS_OFFSET"], "6")

    def test_short_introns_are_gaps_in_coding_overlap_on_both_strands(self):
        for strand in ("+", "-"):
            for gap in range(1, 6):
                with self.subTest(strand=strand, gap=gap):
                    exons = [(0, 9), (9 + gap, 21 + gap)]
                    if strand == "-":
                        exons.reverse()
                    model = TranscriptModel("1", strand, "tx", exons=exons,
                                            cds=[(first, last, 0) for first, last in exons])
                    result = consequence(model, Edit(9, "A" * gap, ""), lambda _: "", include_plugins=False)
                    self.assertEqual((result["Consequence"], result["INTRON"]), ("coding_sequence_variant", "1/1"))
                    self.assertNotIn("CDS_position", result)

    def test_short_intron_splice_windows_extend_into_the_opposite_exon(self):
        case = (
            ("+", [(0, 9), (11, 24)], 11, "splice_donor_region_variant"),
            ("-", [(11, 24), (0, 9)], 8, "splice_donor_region_variant"),
            ("+", [(0, 9), (10, 24)], 8, "splice_acceptor_variant"),
        )
        for strand, exons, position, expected in case:
            with self.subTest(strand=strand, position=position):
                model = TranscriptModel("1", strand, "tx", exons=exons)
                self.assertEqual(_splice_terms(model, position, position + 1), ({expected}, "", False))

    def test_frameshift_plugin_translates_the_padded_first_codon(self):
        sequence = "CATGAAACCGTAAGG"
        model = TranscriptModel("1", "+", "tx", tags={"cds_start_NF"},
                                exons=[(0, len(sequence))], cds=[(0, 13, 1)])
        result = consequence(model, minimal_edit(4, "GA", "G"), lambda _: sequence, include_plugins=True)
        self.assertEqual(result["FrameshiftSequence"], "XMNRK")

    def test_inserted_base_can_preserve_the_terminal_stop(self):
        sequence = "ATGAAATGAAAAAAATAA"
        model = TranscriptModel("1", "+", "tx", {"protein_id": "protein.1"},
                                exons=[(0, len(sequence))], cds=[(0, 9, 0)])
        result = consequence(model, minimal_edit(8, "G", "GA"), lambda _: sequence, include_plugins=True)
        self.assertEqual((result["Consequence"], result["Amino_acids"]),
                         ("inframe_insertion&stop_retained_variant", "*"))
        self.assertNotIn("FrameshiftSequence", result)
        self.assertNotIn("HGVSp", result)

    def test_multiallelic_single_base_alt_keeps_parsed_splice_span(self):
        model = TranscriptModel("1", "+", "tx", exons=[(0, 6), (50, 56)])
        edit = minimal_edit(13, "TAA", "TA")
        clipped = consequence(model, edit, lambda _: "", include_plugins=False)
        parsed = consequence(model, replace(edit, splice_span=(13, 15)), lambda _: "", include_plugins=False)
        self.assertEqual(clipped["Consequence"], "intron_variant")
        self.assertEqual(parsed["Consequence"], "splice_region_variant&intron_variant")
        self.assertEqual(parsed["HGVSc"], clipped["HGVSc"])

    def test_partial_cds_hgvs_uses_distinct_snp_and_indel_origins(self):
        model = TranscriptModel("1", "+", "partial", {"transcript_type": "protein_coding"},
                                {"cds_start_NF"}, exons=[(0, 10), (20, 27)],
                                cds=[(0, 10, 2), (20, 27, 1)])
        genome = "CAATGCAAAC" + "T" * 10 + "CCTGTAA"
        sequence = lambda _: genome[:10] + genome[20:]
        fetch = lambda start, end: genome[start:end]
        snp = consequence(model, minimal_edit(5, "G", "A"), sequence, include_plugins=False, genomic_fetch=fetch)
        deletion = consequence(model, minimal_edit(4, "TG", "T"), sequence, include_plugins=False,
                               genomic_fetch=fetch, shift_indels=False)
        intronic = consequence(model, minimal_edit(12, "T", "A"), sequence, include_plugins=False,
                               genomic_fetch=fetch)
        self.assertEqual(snp["HGVSc"], "partial:c.6G>A")
        self.assertEqual(deletion["HGVSc"], "partial:c.5del")
        self.assertEqual(intronic["HGVSc"], "partial:c.10+2T>A")

    def test_specific_donor_annotations_exclude_generic_splice_region(self):
        for strand in ("+", "-"):
            exons = [(0, 6), (30, 36)]
            if strand == "-":
                exons.reverse()
            model = TranscriptModel("1", strand, "tx", exons=exons)
            for distance, term in ((3, "splice_donor_region_variant"), (5, "splice_donor_5th_base_variant")):
                position = 6 + distance if strand == "+" else 31 - distance
                result = consequence(model, minimal_edit(position, "A", "G"), lambda _: "", include_plugins=False)
                self.assertEqual(result["Consequence"], term + "&intron_variant")
            boundary = 8 if strand == "+" else 28
            result = consequence(model, minimal_edit(boundary, "A", "AG"), lambda _: "", include_plugins=False)
            self.assertEqual(result["Consequence"], "splice_region_variant&intron_variant")

    def test_pick_prioritizes_appris_alternative_over_missing(self):
        call = {"Consequence": "intron_variant", "TSL": "1"}
        missing = TranscriptModel("1", "+", "missing", exons=[(0, 40)])
        alternative = TranscriptModel("1", "+", "alternative", tags={"appris_alternative_2"}, exons=[(0, 20)])
        principal = TranscriptModel("1", "+", "principal", tags={"appris_principal_5"}, exons=[(0, 10)])
        ordered = sorted((missing, alternative, principal), key=lambda model: _pick_key(call, model))
        self.assertEqual([model.name for model in ordered], ["principal", "alternative", "missing"])

    def test_cache_pick_uses_release_values(self):
        call = {"Consequence": "missense_variant", "TSL": "1"}
        first = TranscriptModel("1", "+", "Z", tags={"Ensembl_canonical"}, exons=[(0, 10)])
        second = TranscriptModel("1", "+", "A", tags={"MANE_Select"}, exons=[(0, 10)])
        metadata = {"mane_select": "0", "mane_plus_clinical": "0", "canonical": "0", "appris": "",
                    "tsl": "3", "biotype": "protein_coding", "ccds": "0", "length": "9", "source": "ensembl"}
        self.assertEqual(_pick_key(call, first, metadata), _pick_key(call, second, metadata))
        self.assertLess(_pick_key(call, first, dict(metadata, canonical="1")), _pick_key(call, second, metadata))

    def test_mature_mirna_consequence_uses_cache_interval(self):
        model = TranscriptModel("1", "-", "rna.1", {"transcript_type": "miRNA"},
                                exons=[(10, 30)], mature_mirna=((18, 23),))
        inside = consequence(model, minimal_edit(19, "A", "G"), lambda _: "", include_plugins=False)
        outside = consequence(model, minimal_edit(18, "A", "G"), lambda _: "", include_plugins=False)
        self.assertEqual(inside["Consequence"], "mature_miRNA_variant")
        self.assertEqual(outside["Consequence"], "non_coding_transcript_exon_variant")
        self.assertLess(_pick_key(inside, model), _pick_key(outside, model))

    def test_insertions_at_transcript_edges_have_zero_flanking_distance(self):
        for strand, expected in (("+", ("upstream", "downstream")), ("-", ("downstream", "upstream"))):
            model = TranscriptModel("1", strand, "tx", exons=[(10, 30)])
            for position, direction in zip((10, 30), expected, strict=True):
                with self.subTest(strand=strand, position=position):
                    result = consequence(model, minimal_edit(position, "A", "ATT"), lambda _: "",
                                         include_plugins=False)
                    self.assertEqual(result["Consequence"], f"{direction}_gene_variant")
                    self.assertEqual(result["DISTANCE"], "0")
                    self.assertNotIn("HGVSc", result)

    def test_hgvs_repeat_shift_respects_strand_and_keeps_csq_positions(self):
        genome = "CAGAGAGT"
        for strand, notation in (("+", "plus:n.6_7del"), ("-", "minus:n.6_7del")):
            name = "plus" if strand == "+" else "minus"
            model = TranscriptModel("1", strand, name, exons=[(0, len(genome))])
            edit = minimal_edit(3, "GAG", "G")
            result = consequence(model, edit, lambda _: model.orient(genome), include_plugins=False,
                                 genomic_fetch=lambda start, end: genome[start:end])
            with self.subTest(strand=strand):
                self.assertEqual(result["HGVSc"], notation)
                self.assertEqual(result["HGVS_OFFSET"], "2")
                self.assertEqual(result["cDNA_position"], "4-5")

    def test_hgvs_intronic_duplication_and_mixed_splice_span(self):
        genome = "CCCAAAAACCCTTTTGGGGG"
        model = TranscriptModel("1", "+", "spliced", exons=[(0, 5), (15, 20)])
        fetch = lambda start, end: genome[start:end]
        insertion = consequence(model, minimal_edit(6, "A", "AA"), lambda _: "",
                                include_plugins=False, genomic_fetch=fetch)
        self.assertEqual(insertion["HGVSc"], "spliced:n.5+3dup")
        self.assertEqual(insertion["HGVS_OFFSET"], "2")
        deletion = consequence(model, minimal_edit(3, "CAAAA", "C"), lambda _: "",
                               include_plugins=False, genomic_fetch=fetch)
        self.assertEqual(deletion["HGVSc"], "spliced:n.5_5+3del")
        self.assertEqual(deletion["HGVS_OFFSET"], "1")

    def test_mixed_multiallelic_record_keeps_original_hgvs_position(self):
        genome = "ATGGGGGA"
        model = TranscriptModel("1", "+", "mixed", exons=[(0, len(genome))])
        result = consequence(model, minimal_edit(2, "TGGG", "T"), lambda _: "",
                             include_plugins=False, genomic_fetch=lambda start, end: genome[start:end],
                             shift_indels=_can_shift_indels("TGGG", ["T", "TG"]))
        self.assertEqual(result["HGVSc"], "mixed:n.3_5del")
        self.assertNotIn("HGVS_OFFSET", result)
        self.assertTrue(_can_shift_indels("T", ["TG", "TGG"]))

    def test_reverse_strand_reports_genomic_alt_and_coding_orientation(self):
        model = TranscriptModel("21", "-", "ENST00000352957",
                                {"protein_id": "ENSP00000345807", "transcript_type": "protein_coding"},
                                exons=[(20, 29)], cds=[(20, 29, 0)])
        result = consequence(model, minimal_edit(26, "C", "T"), lambda name: "ATGGCATAA", include_plugins=True)
        self.assertEqual((result["Consequence"], result["Allele"]), ("missense_variant", "T"))
        self.assertEqual((result["CDS_position"], result["Protein_position"]), ("4", "2"))
        self.assertEqual((result["Codons"], result["Amino_acids"]), ("Gca/Aca", "A/T"))
        self.assertEqual(result["WildtypeProtein"], "MA")

    def test_frameshift_reports_x_and_protein_hgvs(self):
        model = TranscriptModel(
            "chr1", "+", "transcript.1",
            {"protein_id": "protein.1", "transcript_type": "protein_coding"},
            exons=[(0, 15)], cds=[(0, 15, 0)],
        )
        result = consequence(model, minimal_edit(3, "GC", "G"),
                             lambda name: "ATGCAAATGAAATAA", include_plugins=False)
        self.assertEqual(result["Consequence"], "frameshift_variant")
        self.assertEqual(result["Amino_acids"], "Q/X")
        self.assertEqual(result["HGVSp"], "protein.1:p.Gln2LysfsTer2")

    def test_inframe_deletion_and_duplication_protein_hgvs(self):
        model = TranscriptModel(
            "chr1", "+", "transcript.1",
            {"protein_id": "protein.1", "transcript_type": "protein_coding"},
            exons=[(0, 15)], cds=[(0, 15, 0)],
        )
        sequence = lambda name: "ATGAAAGAATTTTAA"
        deletion = consequence(model, minimal_edit(6, "AGAA", "A"), sequence, include_plugins=False)
        duplication = consequence(model, minimal_edit(6, "A", "AGAA"), sequence, include_plugins=False)
        self.assertEqual((deletion["Consequence"], deletion["HGVSp"]),
                         ("inframe_deletion", "protein.1:p.Glu3del"))
        self.assertEqual((duplication["Consequence"], duplication["HGVSp"]),
                         ("inframe_insertion", "protein.1:p.Glu3dup"))

    def test_protein_fields_describe_input_codons_instead_of_hgvs_peptide(self):
        sequence = "ATGAAAGAATTTTAA"
        model = TranscriptModel("1", "+", "tx", {"protein_id": "protein.1"},
                                exons=[(0, len(sequence))], cds=[(0, len(sequence), 0)])
        for ref, alt, protein, amino_acids, codons, hgvs in (
            ("A", "AAAA", "2", "K/KK", "aaa/aAAAaa", "Lys2dup"),
            ("AAAG", "A", "2-3", "KE/K", "aAAGaa/aaa", "Glu3del"),
        ):
            with self.subTest(ref=ref, alt=alt):
                result = consequence(model, minimal_edit(4, ref, alt), lambda _: sequence,
                                     include_plugins=False)
                self.assertEqual((result["Protein_position"], result["Amino_acids"], result["Codons"],
                                  result["HGVSp"]), (protein, amino_acids, codons, f"protein.1:p.{hgvs}"))

    def test_frameshift_peptide_keeps_complete_codons_before_partial_codon(self):
        sequence = "ATGCAAGGTTAA"
        model = TranscriptModel("1", "+", "tx", exons=[(0, len(sequence))], cds=[(0, len(sequence), 0)])
        for position, alt, protein, amino_acids, codons in (
            (5, "AGC", "2", "Q/QX", "caa/caGCa"),
            (6, "AG", "2-3", "-/X", "-/G"),
        ):
            with self.subTest(position=position):
                result = consequence(model, minimal_edit(position, "A", alt), lambda _: sequence,
                                     include_plugins=False)
                self.assertEqual((result["Protein_position"], result["Amino_acids"], result["Codons"]),
                                 (protein, amino_acids, codons))

    def test_partial_first_codon_keeps_translation_coordinates(self):
        sequence = "CATGCAAGGTTAA"
        model = TranscriptModel("1", "+", "tx", {"protein_id": "protein.1"}, {"cds_start_NF"},
                                exons=[(0, len(sequence))], cds=[(0, len(sequence), 1)])
        result = consequence(model, minimal_edit(5, "C", "G"), lambda _: sequence, include_plugins=False)
        self.assertEqual((result["CDS_position"], result["Protein_position"], result["Amino_acids"],
                          result["HGVSp"]), ("7", "3", "Q/E", "protein.1:p.Gln3Glu"))
        insertion = consequence(model, minimal_edit(6, "A", "AGC"), lambda _: sequence, include_plugins=False)
        self.assertEqual((insertion["CDS_position"], insertion["Protein_position"], insertion["Amino_acids"]),
                         ("8-9", "3", "Q/QX"))

    def test_splice_boundaries_use_transcript_strand(self):
        plus = TranscriptModel("chr1", "+", "forward", exons=[(0, 6), (30, 36)])
        minus = TranscriptModel("chr1", "-", "reverse", exons=[(30, 36), (0, 6)])
        edits = (minimal_edit(7, "C", "T"), minimal_edit(30, "G", "A"))
        for model, labels in ((plus, ("splice_donor_variant", "splice_acceptor_variant")),
                              (minus, ("splice_acceptor_variant", "splice_donor_variant"))):
            for edit, label in zip(edits, labels, strict=True):
                result = consequence(model, edit, lambda name: "", include_plugins=False)
                self.assertEqual(result["Consequence"], label)
                self.assertEqual(result["INTRON"], "1/1")

    def test_intronic_hgvs_noncoding_term_and_incomplete_cds_flags(self):
        plus = TranscriptModel(
            "chr1", "+", "coding.1",
            {"transcript_type": "protein_coding", "protein_id": "protein.1"},
            {"cds_start_NF", "cds_end_NF"}, exons=[(0, 6), (30, 36)], cds=[(0, 6, 0), (30, 36, 0)],
        )
        minus = TranscriptModel(
            "chr1", "-", "noncoding.1", {"transcript_type": "lncRNA"},
            exons=[(30, 36), (0, 6)],
        )
        forward = consequence(plus, minimal_edit(19, "A", "G"), lambda name: "", include_plugins=False)
        reverse = consequence(minus, minimal_edit(19, "A", "G"), lambda name: "", include_plugins=False)
        self.assertEqual(forward["HGVSc"], "coding.1:c.7-12A>G")
        self.assertEqual(forward["FLAGS"], "cds_start_NF&cds_end_NF")
        self.assertEqual(reverse["HGVSc"], "noncoding.1:n.6+12T>C")
        self.assertEqual(reverse["Consequence"],
                         "splice_polypyrimidine_tract_variant&intron_variant&non_coding_transcript_variant")

    def test_vcf_coding_stop_and_frameshift_and_pick_priority(self):
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            reference = root / "reference.fa"
            reference.write_text(">chr1\nATGAAACCGTAAGG\n")
            pysam.faidx(str(reference))
            rows = []
            for name, tag in (("T1.1", "basic"), ("T2.3", "MANE_Select")):
                gene = "Z.1" if name == "T1.1" else "A.1"
                attrs = (f'gene_id "{gene}"; transcript_id "{name}"; gene_name "TEST"; '
                         f'transcript_type "protein_coding"; transcript_support_level "1"; '
                         f'hgnc_id "HGNC:5"; tag "{tag}";')
                for feature, start, end, phase in (("transcript", 1, 14, "."), ("exon", 1, 14, "."),
                                                   ("CDS", 1, 9, "0"), ("stop_codon", 10, 12, "0")):
                    rows.append(f"chr1\tfixture\t{feature}\t{start}\t{end}\t.\t+\t{phase}\t{attrs}\n")
            gtf = root / "transcripts.gtf"
            gtf.write_text("".join(rows))
            variants = root / "input.vcf"
            variants.write_text("##fileformat=VCFv4.2\n##contig=<ID=chr1,length=14>\n"
                                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
                                "chr1\t3\t.\tGA\tG\t.\tPASS\t.\n"
                                "chr1\t4\t.\tA\t*,T\t.\tPASS\t.\n")
            picked, all_calls = root / "picked.vcf", root / "all.vcf"
            annotate_small_variants(variants, gtf, reference, all_calls, pick=False)
            annotate_small_variants(variants, gtf, reference, picked, pick=True)
            self.assertEqual(set(annotations(all_calls)[0][0]), set(CSQ_FIELDS))
            self.assertEqual(len(annotations(all_calls)[0]), 2)
            self.assertEqual([call["Feature"] for call in annotations(all_calls)[0]], ["T1.1", "T2.3"])
            (frameshift,), (stop,) = annotations(picked)
            self.assertEqual((frameshift["Feature"], frameshift["Consequence"]), ("T2.3", "frameshift_variant"))
            self.assertEqual(frameshift["WildtypeProtein"], "MKP")
            self.assertEqual(frameshift["FrameshiftSequence"], "MNRK")
            self.assertEqual((stop["Consequence"], stop["Codons"], stop["Amino_acids"]),
                             ("stop_gained", "Aaa/Taa", "K/*"))
            cache = root / "cache.tsv"
            cache.write_text("transcript\tmane_select\tmane_plus_clinical\tcanonical\tappris\ttsl\tbiotype\t"
                             "ccds\tlength\tsource\nT1.1\t0\t0\t0\t\t1\tprotein_coding\t0\t12\tensembl\n")
            annotate_small_variants(variants, gtf, reference, picked, pick=True, pick_cache=cache)
            annotate_small_variants(variants, gtf, reference, all_calls, pick=False, pick_cache=cache)
            self.assertEqual([calls[0]["Feature"] for calls in annotations(picked)], ["T1.1", "T1.1"])
            self.assertEqual([[call["Feature"] for call in calls] for calls in annotations(all_calls)],
                             [["T1.1"], ["T1.1"]])
            runtime = Runtime(root, {"gtf": gtf, "vep_fasta": reference, "vep_pick_cache": cache},
                              {}, {"vep_engine": "python"}, 1, 4, 1)
            product = root / "workflow.vcf.gz"
            with patch.object(Runtime, "run", side_effect=AssertionError("unexpected external analysis")):
                annotate(runtime, "sample", variants, product, root / "work", pick=True)
            self.assertTrue(product.with_suffix(product.suffix + ".tbi").is_file())
            self.assertEqual([calls[0]["Feature"] for calls in annotations(product)], ["T1.1", "T1.1"])
            with cache.open("a") as stream:
                stream.write("T2.3\t0\t0\t0\t\t1\tprotein_coding\t0\t12\tensembl\n")
            annotate_small_variants(variants, gtf, reference, picked, pick=True, pick_cache=cache)
            self.assertEqual([calls[0]["Feature"] for calls in annotations(picked)], ["T1.1", "T1.1"])
            self.assertEqual(annotations(picked)[0][0]["HGNC_ID"], "HGNC:5")
            cache.write_text("transcript\tmane_select\tmane_plus_clinical\tcanonical\tappris\ttsl\tbiotype\t"
                             "ccds\tlength\tsource\twildtype_protein\thgnc_id\tsymbol_source\n"
                             "T1.1\t0\t0\t0\t\t1\tprotein_coding\t0\t12\tensembl\tXMKP\t\tEntrezGene\n")
            annotate_small_variants(variants, gtf, reference, picked, pick=True, pick_cache=cache)
            (frameshift,), _ = annotations(picked)
            self.assertEqual(frameshift["WildtypeProtein"], "XMKP")
            self.assertEqual(frameshift["FrameshiftSequence"], "MNRK")
            self.assertEqual((frameshift["HGNC_ID"], frameshift["SYMBOL_SOURCE"]), ("", "EntrezGene"))
            for pick in (True, False):
                product = root / f"cache-fields-{pick}.vcf.gz"
                with patch.object(Runtime, "run", side_effect=AssertionError("unexpected external analysis")):
                    annotate(runtime, "sample", variants, product, root / "work", pick=pick)
                cached = annotations(product)[0][0]
                self.assertEqual((cached["HGNC_ID"], cached["SYMBOL_SOURCE"]), ("", "EntrezGene"))
