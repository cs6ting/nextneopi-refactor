"""Install Python candidate stages in a version-pinned prediction process."""

from functools import lru_cache
from importlib.metadata import version
from inspect import Parameter, signature
from pathlib import Path
from shutil import copyfile
import sys

from .aggregate_candidates import copy_aggregate_view, write_aggregate_candidates, write_aggregate_splice
from .candidate_filter import Settings, filter_table, load_allele_cutoffs, load_anchor_positions
from .peptide_fasta import PeptideFastaGenerator
from .peptide_properties import write_peptide_properties, write_problematic_positions
from .pvac_inputs import VariantInputConverter
from .pvac_reports import combine_scored_chunks
from .pvac_scores import PredictionReplyParser, write_scored_splice


def check_version():
    installed = version("pvactools")
    if installed != "5.3.0":
        raise ValueError(f"Expected pVACtools 5.3.0, found {installed}")


def install():
    """Install adapters for tests that deliberately execute the upstream pipeline."""
    check_version()
    from pvactools.lib import pipeline
    from pvactools.lib.post_processor import PostProcessor
    from pvactools.tools.pvacseq import generate_protein_fasta
    from .pvac_scheduler import variant_table_chunks
    data = Path(generate_protein_fasta.__file__).parents[1]
    cutoffs = lru_cache(maxsize=1)(load_allele_cutoffs)
    anchors = lru_cache(maxsize=4)(load_anchor_positions)

    class PythonPostProcessor(PostProcessor):
        def aggregate_all_epitopes(self):
            if self.file_type == "pVACsplice":
                el_only = bool(getattr(self, "el_only", False))
                allele_cutoffs = (cutoffs(data / "pvacseq" / "iedb_alleles" / "cutoffs.csv")
                                  if not el_only and self.allele_specific_binding_thresholds else {})
                settings = Settings(file_type="pVACsplice", metric=self.top_score_metric,
                                    binding_threshold=self.binding_threshold, percentile_threshold=self.percentile_threshold,
                                    percentile_strategy=self.percentile_threshold_strategy,
                                    max_tsl=self.maximum_transcript_support_level, expression=self.expn_val,
                                    allele_cutoffs=allele_cutoffs)
                count = write_aggregate_splice(
                    Path(self.input_file), Path(self.aggregate_report), tumor_purity=self.tumor_purity or 0.95,
                    settings=settings, inclusion_threshold=getattr(self, "aggregate_inclusion_binding_threshold", 5000),
                    inclusion_limit=getattr(self, "aggregate_inclusion_count_limit", 15), el_only=el_only or None)
                print(f"nextNEOpi Python pVACsplice aggregate: {count} splice events", flush=True)
                return
            if self.file_type != "pVACseq":
                return super().aggregate_all_epitopes()
            destination = Path(self.aggregate_report)
            cutoff_path = data / "pvacseq" / "iedb_alleles" / "cutoffs.csv"
            allele_cutoffs = cutoffs(cutoff_path) if not self.el_only and self.allele_specific_binding_thresholds else {}
            anchor_positions = (anchors(data / "pvacview" / "data", self.anchor_contribution_threshold)
                                if not self.el_only and self.allele_specific_anchors else {})
            settings = Settings(binding_threshold=self.binding_threshold, percentile_threshold=self.percentile_threshold,
                                percentile_strategy=self.percentile_threshold_strategy, metric=self.top_score_metric,
                                tumor_rna_cov=self.trna_cov, tumor_rna_vaf=self.trna_vaf,
                                max_tsl=self.maximum_transcript_support_level,
                                allele_cutoffs=allele_cutoffs, anchor_positions=anchor_positions)
            count = write_aggregate_candidates(
                Path(self.input_file), destination, tumor_purity=self.tumor_purity or 0.95,
                metrics_output=destination.with_suffix(".metrics.json"), allele_cutoffs=cutoff_path,
                settings=settings, inclusion_threshold=self.aggregate_inclusion_binding_threshold,
                inclusion_limit=self.aggregate_inclusion_count_limit,
                allele_expression_threshold=getattr(self, "allele_expr_threshold", 2.5),
                anchor_contribution_threshold=self.anchor_contribution_threshold, el_only=self.el_only,
            )
            copy_aggregate_view(data / "pvacview", destination.parent)
            print(f"nextNEOpi Python pVACseq aggregate: {count} mutations", flush=True)

        def identify_problematic_amino_acids(self):
            if self.problematic_amino_acids:
                destination = Path(self.identify_problematic_amino_acids_fh.name)
                write_problematic_positions(Path(self.input_file), destination, self.problematic_amino_acids,
                                            file_type=self.file_type)
                copyfile(destination, self.input_file)

        def calculate_manufacturability(self):
            if self.run_manufacturability_metrics:
                destination = Path(self.manufacturability_fh.name)
                write_peptide_properties(Path(self.input_file), destination, self.file_type)
                copyfile(destination, self.input_file)

        def select_report(self, source, destination, stage):
            allele_cutoffs = {}
            if stage in ("binding", "top-score") and self.allele_specific_binding_thresholds:
                allele_cutoffs = cutoffs(data / "pvacseq" / "iedb_alleles" / "cutoffs.csv")
            anchor_positions = {}
            if stage == "top-score" and getattr(self, "allele_specific_anchors", False):
                anchor_positions = anchors(data / "pvacview" / "data", self.anchor_contribution_threshold)
            settings = Settings(
                binding_threshold=self.binding_threshold, minimum_fold_change=self.minimum_fold_change,
                percentile_threshold=self.percentile_threshold, percentile_strategy=self.percentile_threshold_strategy,
                metric=self.top_score_metric, exclude_na=self.exclude_NAs, max_tsl=self.maximum_transcript_support_level,
                normal_cov=self.normal_cov, tumor_dna_cov=self.tdna_cov, tumor_rna_cov=self.trna_cov,
                normal_vaf=self.normal_vaf, tumor_dna_vaf=self.tdna_vaf, tumor_rna_vaf=self.trna_vaf,
                expression=self.expn_val, file_type=self.file_type,
                allele_cutoffs=allele_cutoffs, anchor_positions=anchor_positions,
            )
            count = filter_table(Path(source), Path(destination.name), stage, settings)
            print(f"nextNEOpi Python {self.file_type} {stage}: {count} candidates", flush=True)

        def execute_binding_filter(self):
            if self.file_type not in {"pVACseq", "pVACsplice"}:
                return super().execute_binding_filter()
            if self.el_only:
                copyfile(self.input_file, self.binding_filter_fh.name)
                return
            self.select_report(self.input_file, self.binding_filter_fh, "binding")

        def execute_coverage_filter(self):
            if self.file_type not in {"pVACseq", "pVACsplice"}:
                return super().execute_coverage_filter()
            if not self.run_coverage_filter:
                copyfile(self.binding_filter_fh.name, self.coverage_filter_fh.name)
                return
            self.select_report(self.binding_filter_fh.name, self.coverage_filter_fh, "coverage")

        def execute_transcript_support_level_filter(self):
            if self.file_type not in {"pVACseq", "pVACsplice"}:
                return super().execute_transcript_support_level_filter()
            if not self.run_transcript_support_level_filter:
                copyfile(self.coverage_filter_fh.name, self.transcript_support_level_filter_fh.name)
                return
            self.select_report(self.coverage_filter_fh.name, self.transcript_support_level_filter_fh, "transcript")

        def execute_top_score_filter(self):
            if self.file_type not in {"pVACseq", "pVACsplice"}:
                return super().execute_top_score_filter()
            if self.el_only:
                copyfile(self.transcript_support_level_filter_fh.name, self.top_score_filter_fh.name)
                return
            self.select_report(self.transcript_support_level_filter_fh.name, self.top_score_filter_fh, "top-score")

    def combine_prediction_chunks(self, chunks):
        combine_scored_chunks(chunks, self.combined_parsed_path())

    def split_variant_table(self, total):
        return variant_table_chunks(Path(self.tsv_file_path()), total, self.fasta_size // 2)

    pipeline.PostProcessor = PythonPostProcessor
    pipeline.FastaGenerator = PeptideFastaGenerator
    pipeline.VcfConverter = VariantInputConverter
    pipeline.DefaultOutputParser = PredictionReplyParser
    pipeline.Pipeline.split_tsv_file = split_variant_table
    pipeline.Pipeline.combined_parsed_outputs = combine_prediction_chunks
    generate_protein_fasta.FastaGenerator = PeptideFastaGenerator
    generate_protein_fasta.VcfConverter = VariantInputConverter
    return PythonPostProcessor


def install_splice_reply_parser(*modules):
    original = next((module.UnmatchedSequenceOutputParser for module in modules
                     if hasattr(module, "UnmatchedSequenceOutputParser")), None)
    positional = ("input_iedb_files", "input_tsv_file", "key_file", "output_file", "sample_name")
    if original is not None:
        declared = tuple(name for name, field in signature(original).parameters.items()
                         if field.kind in {Parameter.POSITIONAL_ONLY, Parameter.POSITIONAL_OR_KEYWORD})
        positional = declared or positional

    class PythonSpliceParser:
        release_layout = False

        def __init__(self, *args, **request):
            if len(args) == 1 and isinstance(args[0], dict):
                request = {**args[0], **request}
            elif args:
                request = {**dict(zip(positional[:len(args)], args, strict=True)), **request}
            self.predictions = request.get("input_iedb_files", request.get("prediction_files"))
            self.output = request.get("output_file") or request.get("output")
            self.sample = request.get("sample_name") or request.get("sample")
            self.annotations = request.get("input_tsv_file") or request.get("annotation_tsv")
            self.key = request.get("key_file") or request.get("fasta_key")
            self.fasta = request.get("input_fasta_file") or request.get("fasta_file") or request.get("input_fasta")
            self.flurry_state = request.get("flurry_state")
            self.sample_column = request.get("add_sample_name_column", False)
            if self.predictions is None or self.output is None or self.sample is None:
                raise ValueError("pVACsplice reply parsing needs prediction files, a sample name and an output path")

        def execute(self):
            return write_scored_splice(self.predictions, self.annotations, self.key, self.output, self.sample,
                                       flurry_state=self.flurry_state, sample_column=self.sample_column, fasta=self.fasta,
                                       release_layout=self.release_layout)

    class ReleaseSpliceParser(PythonSpliceParser):
        release_layout = True

    for module in modules:
        module.UnmatchedSequenceOutputParser = PythonSpliceParser
        if hasattr(module, "PvacspliceOutputParser"):
            module.PvacspliceOutputParser = ReleaseSpliceParser
        if hasattr(module, "SpliceOutputParser"):
            module.SpliceOutputParser = ReleaseSpliceParser


def main():
    from .pvac_scheduler import main as schedule

    arguments = sys.argv[1:]
    splice = arguments[:1] == ["splice"]
    if splice:
        arguments = arguments[1:]
    if arguments[:1] == ["run"]:
        arguments = arguments[1:]
    schedule(arguments, splice=splice)


if __name__ == "__main__":
    main()
