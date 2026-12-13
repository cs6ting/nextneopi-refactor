"""Prepare, schedule and report pVAC sequence and splice predictions locally."""

from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
from contextlib import nullcontext
import csv
from dataclasses import dataclass
from itertools import islice
from multiprocessing import get_context
from pathlib import Path
import re
from shutil import copyfile
from tempfile import TemporaryDirectory, mkdtemp
from textwrap import wrap

from pysam import FastxFile
from yaml import safe_dump, safe_load

from .aggregate_candidates import copy_aggregate_view, write_aggregate_candidates, write_aggregate_splice
from .candidate_filter import Settings, filter_table, load_allele_cutoffs, load_anchor_positions
from .peptide_fasta import PeptideFastaGenerator
from .peptide_properties import write_peptide_properties, write_problematic_positions
from .pvac_inputs import SpliceVariantInputConverter, write_variant_inputs
from .pvac_models import ModelJob, installed_tools, model_groups, predict_cleavage, predict_model, predict_stability
from .pvac_reference import annotate_reference_matches
from .pvac_reports import combine_scored_chunks
from .pvac_scores import PredictionReplyParser, write_scored_splice
from .splice_inputs import CombineSpliceInputs, SpliceGtfTable, SpliceJunctionFilter
from .splice_peptides import JunctionPeptides, write_splice_kmers


@dataclass(frozen=True)
class PeptideBatch:
    start: int
    label: str
    length: int
    fasta: Path
    variants: Path


def _csv_list(value):
    return value.split(",")


def _lengths(value):
    return tuple(dict.fromkeys(map(int, value.split(","))))


def _anchor_options(arguments):
    normalized = []
    index = 0
    anchors = {"A", "D", "NDA", "DA", "N"}
    while index < len(arguments):
        flag = arguments[index]
        index += 1
        if flag != "--anchor-types":
            normalized.append(flag)
            continue
        selected = []
        while index < len(arguments):
            candidates = _csv_list(arguments[index])
            if any(value not in anchors for value in candidates):
                break
            selected.extend(candidates)
            index += 1
        normalized.append(f"--anchor-types={','.join(selected)}")
    return normalized


def _argument_parser(splice):
    parser = ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("input_file", type=Path)
    parser.add_argument("sample_name")
    parser.add_argument("allele", type=_csv_list)
    parser.add_argument("prediction_algorithms", nargs="+")
    parser.add_argument("output_dir", type=Path)
    parser.add_argument("--iedb-install-directory", type=Path)
    parser.add_argument("--mhcflurry-assets", type=Path,
                        help="Use local MHCflurry presentation-model weights and calibration files")
    parser.add_argument("--mhcnuggets-assets", type=Path,
                        help="Use local MHCnuggets weights and explicit model-allele mappings")
    parser.add_argument("--bigmhc-assets", type=Path, help="Use local BigMHC 1.0 IM weights and HLA encodings")
    parser.add_argument("--bigmhc-reference-fasta", type=Path, help="Override the generated BC009 peptide source FASTA")
    parser.add_argument("--deepimmuno-assets", type=Path,
                        help="Use the local DeepImmuno scorer with this release data and checkpoint directory")
    parser.add_argument("--netmhcstabpan-assets", type=Path,
                        help="Use the local NetMHCstabpan scorer with this release data directory")
    parser.add_argument("-r", "--iedb-retries", type=int, default=5)
    parser.add_argument("-k", "--keep-tmp-files", action="store_true")
    parser.add_argument("-t", "--n-threads", type=int, default=1)
    parser.add_argument("--netmhciipan-version", choices=("4.3", "4.2", "4.1", "4.0"), default="4.1")
    parser.add_argument("-e1", "--class-i-epitope-length", type=_lengths, default=(8, 9, 10, 11))
    parser.add_argument("-e2", "--class-ii-epitope-length", type=_lengths, default=tuple(range(12, 19)))
    parser.add_argument("-m", "--top-score-metric", choices=("lowest", "median"), default="median")
    parser.add_argument("--percentile-threshold-strategy", choices=("conservative", "exploratory"), default="conservative")
    parser.add_argument("--net-chop-method", choices=("cterm", "20s"))
    parser.add_argument("--problematic-amino-acids", type=_csv_list)
    parser.add_argument("--blastp-path")
    parser.add_argument("--blastp-db", choices=("refseq_select_prot", "refseq_protein"), default="refseq_select_prot")
    parser.add_argument("--peptide-fasta")
    parser.add_argument("-a", "--additional-report-columns", choices=("sample_name",))
    parser.add_argument("--normal-sample-name")
    parser.add_argument("--biotypes", type=_csv_list, default=("protein_coding",))
    parser.add_argument("--maximum-transcript-support-level", type=int, choices=range(1, 6), default=1)
    parser.add_argument("-s", "--fasta-size", type=int, default=200)
    parser.add_argument("-b", "--binding-threshold", type=int, default=500)
    parser.add_argument("--aggregate-inclusion-binding-threshold", type=int, default=5000)
    parser.add_argument("--aggregate-inclusion-count-limit", type=int, default=15)
    for flag, default in (("normal-cov", 5), ("tdna-cov", 10), ("trna-cov", 10)):
        parser.add_argument(f"--{flag}", type=int, default=default)
    for flag, default in (("normal-vaf", .02), ("tdna-vaf", .25), ("trna-vaf", .25), ("expn-val", 1.),
                          ("percentile-threshold", None), ("tumor-purity", None), ("net-chop-threshold", .5)):
        parser.add_argument(f"--{flag}", type=float, default=default)
    for flag in ("allele-specific-binding-thresholds", "netmhc-stab", "run-reference-proteome-similarity", "exclude-NAs",
                 "pass-only"):
        parser.add_argument(f"--{flag}", action="store_true")
    if splice:
        parser.add_argument("annotated_vcf", type=Path)
        parser.add_argument("ref_fasta", type=Path)
        parser.add_argument("gtf_file", type=Path)
        parser.add_argument("-j", "--junction-score", type=int, default=10)
        parser.add_argument("-v", "--variant-distance", type=int, default=100)
        parser.add_argument("-g", "--save-gtf", action="store_true")
        parser.add_argument("--anchor-types", type=_csv_list, default=("A", "D", "NDA"))
    else:
        parser.add_argument("-p", "--phased-proximal-variants-vcf", type=Path)
        parser.add_argument("-d", "--downstream-sequence-length", default="1000")
        parser.add_argument("-c", "--minimum-fold-change", type=float, default=0.0)
        parser.add_argument("--allele-specific-anchors", action="store_true")
        parser.add_argument("--anchor-contribution-threshold", type=float, default=.8)
    return parser


def _iedb_executable(root, label):
    if root is None:
        return None
    executable = root / ("mhc_i/src/predict_binding.py" if label == "I" else "mhc_II/mhc_II_binding.py")
    if not executable.is_file():
        raise FileNotFoundError(f"IEDB MHC class {label} executable path does not exist: {executable}")
    return str(executable.resolve())


def _write_model_fasta(variants, fasta, proximal, args, *, flank, minimum_length):
    PeptideFastaGenerator(input_file=variants, flanking_sequence_length=flank, epitope_length=minimum_length,
                         output_file=fasta, output_key_file=Path(f"{fasta}.key"),
                         downstream_sequence_length=args.downstream_sequence_length, proximal_variants_file=proximal).execute()


def _canonical_files(args, work, flank):
    work.mkdir(parents=True, exist_ok=True)
    variants = work / f"{args.sample_name}.tsv"
    nearby = work / f"{args.sample_name}.proximal_variants.tsv" if args.phased_proximal_variants_vcf else None
    write_variant_inputs(args.input_file, variants, sample=args.sample_name, normal_sample=args.normal_sample_name,
                         pass_only=args.pass_only, biotypes=args.biotypes, phased=args.phased_proximal_variants_vcf,
                         proximal_output=nearby, flanking_bases=(flank + 1) * 4 if nearby else None)
    return variants, nearby


def variant_table_chunks(source, total, size):
    chunks = []
    with source.open(encoding="utf-8", newline="") as stream:
        rows = csv.DictReader(stream, delimiter="\t")
        for first in range(1, total + 1, size):
            last = min(total, first + size - 1)
            chunk = list(islice(rows, last - first + 1))
            if len(chunk) != last - first + 1:
                raise ValueError(f"The variant TSV changed while splitting {source}")
            with Path(f"{source}_{first}-{last}").open("w", encoding="utf-8", newline="") as target:
                writer = csv.DictWriter(target, rows.fieldnames, delimiter="\t")
                writer.writeheader()
                writer.writerows(chunk)
            chunks.append((first, last))
    return chunks


def _canonical_batches(args, variants, nearby, lengths, directory):
    with variants.open(encoding="utf-8", newline="") as stream:
        total = sum(1 for _ in csv.DictReader(stream, delimiter="\t"))
    for start, stop in variant_table_chunks(variants, total, args.fasta_size // 2):
        annotation = Path(f"{variants}_{start}-{stop}")
        label = f"{start * 2 - 1}-{stop * 2}"
        for length in lengths:
            fasta = directory / f"{args.sample_name}.{length}.fa.split_{label}"
            _write_model_fasta(annotation, fasta, nearby, args, flank=length - 1, minimum_length=length)
            if fasta.stat().st_size:
                yield PeptideBatch(start, label, length, fasta, annotation)


def _expanded_proteins(args, lengths, directory, work, *, cleavage=False):
    base = f"{args.sample_name}.{'net_chop.fa' if cleavage else 'fasta'}"
    output = directory / base
    flank = max(lengths) - 1 + (9 if cleavage else 0)
    variants, nearby = _canonical_files(args, work, flank)
    encoded = work / "proteins.fa"
    _write_model_fasta(variants, encoded, nearby, args, flank=flank, minimum_length=0)
    mapping = safe_load(Path(f"{encoded}.key").read_text(encoding="utf-8")) or {}
    with FastxFile(str(encoded)) as proteins, output.open("w", encoding="utf-8") as target:
        for record in proteins:
            for identifier in mapping[int(record.name)]:
                target.write(f">{identifier}\n" + "\n".join(wrap(record.sequence, 60, break_on_hyphens=False)) + "\n")
    if nearby is not None:
        copyfile(nearby, Path(f"{output}.proximal_variants.tsv"))
    return output


def _splice_files(args, root, work, lengths):
    sample = args.sample_name
    gtf_path = root / f"{sample}_gtf.tsv"
    if gtf_path.is_file() and gtf_path.stat().st_size:
        import pandas as pd

        gtf = pd.read_csv(gtf_path, sep="\t", dtype={"transcript_support_level": str})
    else:
        gtf = SpliceGtfTable(gtf_file=args.gtf_file, output_file=gtf_path, save_gtf=args.save_gtf, biotypes=args.biotypes).execute()
    junctions = SpliceJunctionFilter(input_file=args.input_file, output_file=work / "junctions.tsv", gtf_data=gtf,
                                     score=args.junction_score, distance=args.variant_distance).execute()
    junctions = junctions.loc[junctions["anchor"].isin(args.anchor_types)]
    if junctions.empty:
        return None
    variants = work / "annotated.tsv"
    SpliceVariantInputConverter(input_file=args.annotated_vcf, output_file=variants, sample_name=sample,
                                normal_sample_name=args.normal_sample_name, pass_only=args.pass_only).execute()
    combined = root / f"{sample}_combined.tsv"
    rows = CombineSpliceInputs(junctions_df=junctions, variant_file=variants, output_dir=root, output_file=combined).execute()
    proteins = root / f"{sample}.transcripts.fa"
    proteins.write_text("", encoding="utf-8")
    for index, row in zip(rows.index, rows.itertuples(index=False), strict=True):
        junction = JunctionPeptides(fasta_path=args.ref_fasta, vcf=args.annotated_vcf, sample_name=sample,
                                    chrom=row.junction_chrom, junction_coors=(row.junction_start, row.junction_stop),
                                    anchor=row.anchor, strand=row.strand, fasta_index=row.index,
                                    output_file=proteins, tscript_id=row.transcript_id, gtf_df=gtf)
        wildtype = junction.create_wt_df()
        if wildtype.empty:
            continue
        alternate = junction.create_alt_df()
        wt, _ = junction.get_aa_sequence(wildtype)
        alt, frameshift = junction.get_aa_sequence(alternate)
        if wt and alt:
            junction.create_sequence_fasta(wt, alt)
            rows.loc[index, ["wt_protein_length", "alt_protein_length", "frameshift_event"]] = [len(wt), len(alt), frameshift]
    rows = rows.dropna(subset=["wt_protein_length", "alt_protein_length", "frameshift_event"])
    if rows.empty:
        return None
    rows.to_csv(combined, sep="\t", index=False, na_rep="NA")
    fasta_by_length = write_splice_kmers(proteins, work, sample, lengths)
    return proteins, combined, fasta_by_length


def _splice_fasta_chunks(source, prefix, size):
    first = 1
    with FastxFile(str(source)) as records:
        while block := list(islice(records, size)):
            last = first + len(block) - 1
            by_sequence, identifiers = {}, set()
            for record in block:
                if record.name in identifiers:
                    raise ValueError(f"Duplicate peptide FASTA identifier {record.name}")
                identifiers.add(record.name)
                by_sequence.setdefault(record.sequence, []).append(record.name)
            keys = {}
            with Path(f"{prefix}_{first}-{last}").open("w", encoding="utf-8") as target:
                for number, (sequence, aliases) in enumerate(by_sequence.items(), 1):
                    keys[number] = aliases
                    target.write(f">{number}\n" + "\n".join(wrap(sequence, 60)) + "\n")
            with Path(f"{prefix}_{first}-{last}.key").open("w", encoding="utf-8") as target:
                safe_dump(keys, target)
            yield first, last
            first = last + 1


def _splice_batches(args, prepared, lengths, directory):
    _, variants, fasta_by_length = prepared
    for length in lengths:
        if length not in fasta_by_length:
            continue
        prefix = directory / f"{args.sample_name}.{length}.fa.split"
        for start, stop in _splice_fasta_chunks(fasta_by_length[length], prefix, args.fasta_size):
            label = f"{start}-{stop}"
            yield PeptideBatch(start, label, length, Path(f"{prefix}_{label}"), variants)


def _model_jobs(args, group, batches, directory, *, splice, bigmhc_reference):
    executable = _iedb_executable(args.iedb_install_directory, group.label)
    logs = directory / "log"
    logs.mkdir(exist_ok=True)
    # Model capabilities are constant across the FASTA chunks.
    supported = {}
    for allele in group.alleles:
        supported[allele] = []
        for name, model in group.models.items():
            if allele in model.valid_allele_names():
                method = getattr(model, "iedb_prediction_method", name)
                supported[allele].append((name, method, set(model.valid_lengths_for_allele(allele))))
    length_order = {size: i for i, size in enumerate(dict.fromkeys(batch.length for batch in batches))}
    ordered = [(batch, allele) for batch in batches for allele in group.alleles]
    if not splice:
        ordered.sort(key=lambda entry: (entry[0].start, entry[1], length_order[entry[0].length]))
    replies, scheduled = {}, {}
    for batch, allele in ordered:
        outputs = {}
        for model, method, lengths in supported[allele]:
            if batch.length in lengths:
                name = f"{args.sample_name}.{method}.{allele}.{batch.length}.tsv_{batch.label}"
                output = directory / name
                job = ModelJob(model, allele, batch.length, batch.fasta, output, logs,
                               args.netmhciipan_version, executable, args.iedb_retries,
                               deepimmuno_assets=getattr(args, "deepimmuno_assets", None),
                               mhcflurry_assets=getattr(args, "mhcflurry_assets", None),
                               mhcnuggets_assets=getattr(args, "mhcnuggets_assets", None),
                               bigmhc_assets=getattr(args, "bigmhc_assets", None),
                               bigmhc_reference_fasta=bigmhc_reference)
                scheduled.setdefault(output, job)
                outputs[output] = None
        if outputs:
            replies[batch, allele] = tuple(outputs)
    return tuple(scheduled.values()), replies


def score_peptide_batches(args, group, batches, directory, *, splice, bigmhc_reference=None, predict=predict_model):
    directory.mkdir(parents=True, exist_ok=True)
    jobs, replies = _model_jobs(args, group, tuple(batches), directory, splice=splice,
                               bigmhc_reference=bigmhc_reference)
    if not jobs:
        return []
    workers = min(args.n_threads, len(jobs))
    if workers == 1:
        for job in jobs:
            predict(job)
    else:
        with ProcessPoolExecutor(max_workers=workers, mp_context=get_context("spawn")) as pool:
            for _ in pool.map(predict, jobs):
                pass
    parts = []
    for (batch, allele), scores in replies.items():
        output = directory / f"{args.sample_name}.{allele}.{batch.length}.parsed.tsv_{batch.label}"
        key = Path(f"{batch.fasta}.key")
        sample_column = args.additional_report_columns == "sample_name"
        if splice:
            write_scored_splice(scores, batch.variants, key, output, args.sample_name, flurry_state=group.flurry_state,
                                sample_column=sample_column, release_layout=True)
        else:
            PredictionReplyParser(input_iedb_files=scores, input_tsv_file=batch.variants, key_file=key, output_file=output,
                                  sample_name=args.sample_name, flurry_state=group.flurry_state,
                                  add_sample_name_column=sample_column).execute()
        parts.append(output)
    return parts


def _reports(args, scored, destination, work, data, *, splice, el_only, label, species,
             fasta, cleavage_fasta=None, combined=False):
    sample = args.sample_name
    file_type = "pVACsplice" if splice else "pVACseq"
    output, filtered = (destination / f"{sample}.{name}.tsv" for name in ("all_epitopes", "filtered"))
    if scored != output:
        copyfile(scored, output)
    if args.problematic_amino_acids and not combined:
        annotated = work / "problematic.tsv"
        write_problematic_positions(output, annotated, args.problematic_amino_acids, file_type=file_type)
        copyfile(annotated, output)

    cutoffs_path = data / "pvacseq" / "iedb_alleles" / "cutoffs.csv"
    cutoffs = load_allele_cutoffs(cutoffs_path) if args.allele_specific_binding_thresholds and not el_only else {}
    anchor_threshold = getattr(args, "anchor_contribution_threshold", .8)
    anchors = (load_anchor_positions(data / "pvacview" / "data", anchor_threshold)
               if getattr(args, "allele_specific_anchors", False) and not el_only else {})
    settings = Settings(binding_threshold=args.binding_threshold, minimum_fold_change=getattr(args, "minimum_fold_change", None),
                        percentile_threshold=args.percentile_threshold, percentile_strategy=args.percentile_threshold_strategy,
                        metric=args.top_score_metric, exclude_na=args.exclude_NAs, max_tsl=args.maximum_transcript_support_level,
                        normal_cov=args.normal_cov, tumor_dna_cov=args.tdna_cov, tumor_rna_cov=args.trna_cov,
                        normal_vaf=args.normal_vaf, tumor_dna_vaf=args.tdna_vaf, tumor_rna_vaf=args.trna_vaf,
                        expression=args.expn_val, file_type=file_type, allele_cutoffs=cutoffs, anchor_positions=anchors)
    aggregate = destination / f"{sample}.all_epitopes.aggregated.tsv"
    metric_path = None
    aggregate_options = dict(tumor_purity=args.tumor_purity or .95, settings=settings,
                             inclusion_threshold=args.aggregate_inclusion_binding_threshold,
                             inclusion_limit=args.aggregate_inclusion_count_limit, el_only=el_only)
    if splice:
        write_aggregate_splice(output, aggregate, **aggregate_options)
    else:
        metric_path = aggregate.with_suffix(".metrics.json")
        write_aggregate_candidates(output, aggregate, allele_cutoffs=cutoffs_path, metrics_output=metric_path,
                                   anchor_contribution_threshold=anchor_threshold, **aggregate_options)
        copy_aggregate_view(data / "pvacview", destination)

    if not combined:
        properties = work / "manufacturability.tsv"
        write_peptide_properties(output, properties, file_type)
        copyfile(properties, output)
    pending = output
    stages = ("coverage", "transcript") if el_only else ("binding", "coverage", "transcript", "top-score")
    for stage in stages:
        selected = work / f"selected-{stage}.tsv"
        filter_table(pending, selected, stage, settings)
        pending = selected
    if args.net_chop_method and not combined:
        selected = work / "cleavage.tsv"
        predict_cleavage(pending, cleavage_fasta, selected, args.net_chop_method, args.net_chop_threshold, file_type)
        pending = selected
    if args.netmhc_stab and label == "I" and not combined:
        selected = work / "stability.tsv"
        predict_stability(pending, selected, file_type, args.top_score_metric,
                          assets=getattr(args, "netmhcstabpan_assets", None), el_only=el_only)
        pending = selected
    if args.run_reference_proteome_similarity and not el_only and not combined:
        annotate_reference_matches(aggregate, fasta, metric_path, species=species, splice=splice,
                                   reference=args.peptide_fasta, blastp=args.blastp_path, database=args.blastp_db, work=work)
    copyfile(pending, filtered)
    return output


def schedule(args, *, splice, catalog=None, data=None, predict=predict_model):
    """Run model-capability planning and deterministic report stages around the adapter."""
    data = installed_tools() if data is None else data
    groups, species = (catalog or model_groups)(args.prediction_algorithms, args.allele, args.netmhciipan_version)
    if not groups:
        return
    root = args.output_dir.absolute()
    root.mkdir(parents=True, exist_ok=True)
    work_dir = (nullcontext(mkdtemp(prefix="pvac-work-", dir=root)) if args.keep_tmp_files
                else TemporaryDirectory(prefix=".pvac-work-", dir=root))
    with work_dir as scratch:
        work = Path(scratch)
        outputs = []
        length_by_class = {"I": args.class_i_epitope_length, "II": args.class_ii_epitope_length}
        lengths = tuple(dict.fromkeys(length for group in groups for length in length_by_class[group.label]))
        prepared = _splice_files(args, root, work, lengths) if splice else None
        if splice and prepared is None:
            return
        for group in groups:
            class_lengths = length_by_class[group.label]
            directory = root / f"MHC_Class_{group.label}"
            directory.mkdir(exist_ok=True)
            jobs = work / group.label
            jobs.mkdir()
            fasta = None
            bigmhc_reference = getattr(args, "bigmhc_reference_fasta", None)
            if splice:
                batches = _splice_batches(args, prepared, class_lengths, jobs)
            else:
                needs_bigmhc = getattr(args, "bigmhc_assets", None) is not None and "BigMHC_IM" in group.models
                if needs_bigmhc and bigmhc_reference is None:
                    fasta = _expanded_proteins(args, class_lengths, directory, jobs / "proteins")
                    bigmhc_reference = fasta
                variants, nearby = _canonical_files(args, jobs, max(class_lengths) - 1)
                batches = _canonical_batches(args, variants, nearby, class_lengths, jobs)
            scores = score_peptide_batches(args, group, batches, jobs, splice=splice,
                                           bigmhc_reference=bigmhc_reference, predict=predict)
            if not scores:
                continue
            scored = jobs / "scored.tsv"
            combine_scored_chunks(scores, scored)
            if splice:
                fasta = cleavage = prepared[0]
            else:
                if fasta is None:
                    fasta = _expanded_proteins(args, class_lengths, directory, jobs / "proteins")
                cleavage = (_expanded_proteins(args, class_lengths, directory, jobs / "net-chop", cleavage=True)
                            if args.net_chop_method else None)
            outputs.append(_reports(args, scored, directory, jobs, data, splice=splice, el_only=group.el_only,
                                    label=group.label, species=species, fasta=fasta, cleavage_fasta=cleavage))
        if len(outputs) == 2:
            destination = root / "combined"
            destination.mkdir(exist_ok=True)
            scored = work / "combined-scored.tsv"
            combine_scored_chunks(outputs, scored)
            _reports(args, scored, destination, work, data, splice=splice, el_only=all(group.el_only for group in groups),
                     label=None, species=species, fasta=None, combined=True)


def main(arguments, *, splice):
    parser = _argument_parser(splice)
    args = parser.parse_args(_anchor_options(arguments) if splice else arguments)
    if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", args.sample_name):
        parser.error("Invalid pVAC tumor sample name")
    if any(not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9*:+_.-]*", allele) for allele in args.allele):
        parser.error("Invalid pVAC allele name")
    if args.fasta_size < 2 or args.fasta_size % 2 or args.n_threads < 1 or not 0 <= args.iedb_retries <= 100:
        parser.error("Provide a positive even FASTA batch size, positive thread count, and 0–100 retries")
    if any(not 8 <= value <= 30 for value in (*args.class_i_epitope_length, *args.class_ii_epitope_length)):
        parser.error("Epitope lengths must be from 8 to 30")
    if args.netmhciipan_version == "4.0" and args.iedb_install_directory:
        parser.error("Standalone IEDB does not support NetMHCIIpan 4.0")
    for value, limit in ((args.tumor_purity, 1), (args.normal_vaf, 1), (args.tdna_vaf, 1), (args.trna_vaf, 1),
                         (args.percentile_threshold, 100)):
        if value is not None and not 0 <= value <= limit:
            parser.error(f"Expected a value from 0 to {limit}")
    if not splice:
        length = args.downstream_sequence_length
        if length != "full" and not length.isdecimal():
            parser.error("The downstream sequence length must be an integer or 'full'")
        args.downstream_sequence_length = None if length == "full" else int(length)
    schedule(args, splice=splice)
