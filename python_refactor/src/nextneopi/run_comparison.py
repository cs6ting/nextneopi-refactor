"""Compare published artifacts from two runs of the same nextNEOpi test cases."""

from collections import Counter
import csv
from dataclasses import dataclass
from hashlib import sha256
import math
from pathlib import Path
from zipfile import BadZipFile, ZipFile

from .acceptance import compare_tsv
from .application import encode_json, read_json, write_atomic
from .config import IDENTIFIER, sha256_file
from .dna_workflow import CORE_TASKS, DNA_ROLES, SAMPLE_STATUS_SUFFIX
from .native_pipeline import RUN_STATUS
from .prediction_workflow import MHC_CLASSES, SPLICE_SUMMARY, SUMMARY, TABLES
from .upstream_ports import DNA_ALIGN_PROCESSES, DNA_RECAL_PROCESSES


@dataclass(frozen=True)
class Module:
    name: str
    patterns: tuple[str, ...]
    required: bool = True


MODULES = {
    "MOD-02": Module("参考资源与区间", ("supplemental/00_prepare_Intervals/*.interval_list",)),
    "MOD-03": Module("读段与质控", ("{analysis}/QC/fastqc/zips/*_fastqc.zip",)),
    "MOD-04": Module("DNA 比对与重校准", (
        "{analysis}/01_preprocessing/*_DNA_unaligned.bam", "{analysis}/02_alignments/*_DNA_aligned.bam",
        "{analysis}/02_alignments/*_DNA_aligned_uBAM_merged.bam", "{analysis}/02_alignments/*_DNA_aligned_sort_mkdp.bam",
        "{analysis}/02_alignments/*_DNA_aligned_sort_mkdp.bai",
        "{analysis}/03_baserecalibration/*_recalibrated.bam", "{analysis}/03_baserecalibration/*_recalibrated.bam.bai",
        "{analysis}/03_baserecalibration/*_DNA_bqsr.table",
    )),
    "MOD-05": Module("体细胞变异", (
        "{analysis}/04_variations/mutect2/*_final.vcf.gz", "{analysis}/04_variations/varscan/*hc.filtered.vcf.gz",
        "{analysis}/04_variations/strelka/*_somatic_final.vcf.gz", "{analysis}/04_variations/high_confidence/*.vcf.gz",
    )),
    "MOD-06": Module("注释与定相", (
        "{analysis}/05_vep/vcf/high_confidence/*.vcf.gz",
        "{analysis}/04_variations/high_confidence_readbacked_phased/*_phased.vcf.gz",
    )),
    "MOD-07": Module("HLA 分型", ("{neo}/Final_HLAcalls/*_hlas.txt",)),
    "MOD-08": Module("拷贝数与纯度", (
        "{analysis}/08_CNVs/ASCAT3/*purityploidy.txt", "{analysis}/08_CNVs/Sequenza/*confints_CP.txt",
        "{analysis}/08_CNVs/Sequenza/*segments.txt", "{analysis}/08_CNVs/CNVkit/*.cns",
    )),
    "MOD-09": Module("克隆性与突变负荷", (
        "{analysis}/09_CCF/*_CCFest.tsv", "{analysis}/07_MutationalBurden/*_mutational_burden*.txt",
    )),
    "MOD-10": Module("RNA 表达", ("{analysis}/04_expression/*.tpm.txt",), required=False),
    "MOD-11": Module("融合与剪接", (
        "{analysis}/11_Fusions/NeoFuse/*/*.tsv", "{analysis}/11_regtools/*_regtools.tsv",
        "{analysis}/12_pVACsplice/MHC_*/*_epitopes.tsv", "{analysis}/12_pVACsplice/MHC_*/*_filtered.tsv",
    ), required=False),
    "MOD-12": Module("短肽候选", ("{analysis}/12_pVACseq/MHC_*/*_all_epitopes.tsv", "{analysis}/12_pVACseq/MHC_*/*_filtered.tsv")),
    "MOD-13": Module("免疫原性与免疫组库", (
        "{analysis}/14_CSiN/*_CSiN.tsv", "{analysis}/14_IGS/*.tsv", "{analysis}/15_BCR_TCR/**/*.tsv",
        "{neo}/Class_*/**/*_ref_match.tsv",
    ), required=False),
    "MOD-14": Module("病例报告", ("{neo}/*_sample_info.tsv",)),
}


def outputs(path: Path) -> Path:
    for directory in (path, path / "results", path / "data"):
        if ((directory / "pipeline_info/icbi/nextNEOpi_trace.txt").is_file()
                or (directory / "pipeline_info" / RUN_STATUS).is_file()):
            return directory.resolve()
    raise ValueError(f"在 {path} 找不到分析目录和运行记录")


def trace(directory: Path) -> tuple[Counter, list[dict]]:
    completed, incomplete = Counter(), []
    with (directory / "pipeline_info/icbi/nextNEOpi_trace.txt").open(newline="") as stream:
        rows = csv.DictReader(stream, delimiter="\t")
        if not {"name", "status", "exit"} <= set(rows.fieldnames or ()):
            raise ValueError(f"{directory}: 运行 trace 缺少字段")
        for row in rows:
            name = row["name"].partition(" (")[0]
            if row["status"] in {"COMPLETED", "CACHED"} and row["exit"] == "0":
                completed[name] += 1
            else:
                incomplete.append({key: row[key] for key in ("name", "status", "exit")})
    if not (completed or incomplete):
        raise ValueError(f"{directory}: 运行 trace 未记录任何任务")
    return completed, incomplete


def manifest_cases(manifest: Path) -> dict[str, bool]:
    roles = {}
    with manifest.open(newline="", encoding="utf-8-sig") as stream:
        rows = csv.DictReader(stream)
        if not {"sampleName", "sampleType"} <= set(rows.fieldnames or ()):
            raise ValueError("病例清单缺少 sampleName 或 sampleType")
        for row in rows:
            case, role = (row["sampleName"] or "").strip(), (row["sampleType"] or "").strip()
            if not IDENTIFIER.fullmatch(case) or role not in {"tumor_DNA", "normal_DNA", "tumor_RNA"}:
                raise ValueError(f"病例清单第 {rows.line_num} 行的病例名称或样本类型不合法")
            roles.setdefault(case, set()).add(role)
    if not roles or any(not {"tumor_DNA", "normal_DNA"} <= values for values in roles.values()):
        raise ValueError("验收清单需要至少一例，每例须有肿瘤和正常 DNA")
    return {case: "tumor_RNA" in values for case, values in roles.items()}


def artifacts(directory: Path, module: Module, case: str) -> set[Path]:
    return {
        path.relative_to(directory)
        for pattern in module.patterns
        for path in directory.glob(pattern.format(analysis=f"analyses/{case}", neo=f"neoantigens/{case}"))
        if path.is_file()
    }


def sequence_digest(path: Path) -> dict:
    import pysam

    digest = sha256()
    count = 0
    if path.suffix == ".bam":
        with pysam.AlignmentFile(str(path), "rb", check_sq=False) as stream:
            digest.update(repr(tuple(zip(stream.references, stream.lengths))).encode())
            for record in stream.fetch(until_eof=True):
                fields = record.to_string().split("\t")
                digest.update(("\t".join([*fields[:11], *sorted(fields[11:])]) + "\n").encode())
                count += 1
    else:
        with pysam.VariantFile(str(path)) as stream:
            digest.update(repr(tuple(stream.header.samples)).encode())
            for record in stream:
                fields = str(record).rstrip("\r\n").split("\t")
                fields[7] = ";".join(sorted(fields[7].split(";")))
                fields[6] = ";".join(sorted(fields[6].split(";")))
                digest.update(("\t".join(fields) + "\n").encode())
                count += 1
    return {"records": count, "ordered_records_sha256": digest.hexdigest()}


def same_numeric(left: str, right: str) -> bool:
    if left == right:
        return True
    try:
        return math.isclose(float(left), float(right), rel_tol=1e-9, abs_tol=1e-12)
    except ValueError:
        return False


def tabular_metric(reference: Path, actual: Path) -> tuple[bool, dict]:
    original_lines, current_lines = reference.read_text().splitlines(), actual.read_text().splitlines()
    if reference.name.endswith("_hlas.txt"):
        lhs, rhs = set(original_lines), set(current_lines)
        return lhs == rhs, {"reference_alleles": sorted(lhs), "actual_alleles": sorted(rhs)}
    changed = 0
    for before, after in zip(original_lines, current_lines):
        lhs, rhs = before.split("\t"), after.split("\t")
        if len(lhs) != len(rhs) or not all(same_numeric(a, b) for a, b in zip(lhs, rhs)):
            changed += 1
    changed += abs(len(original_lines) - len(current_lines))
    return not changed, {"reference_lines": len(original_lines), "actual_lines": len(current_lines), "changed_lines": changed}


def unordered_table_metric(reference: Path, actual: Path) -> tuple[bool, dict]:
    def read(path):
        with path.open(newline="") as stream:
            rows = csv.DictReader(stream, delimiter="\t")
            columns = sorted(rows.fieldnames or ())
            return columns, [tuple(row[name] for name in columns) for row in rows]

    columns_before, rows_before = read(reference)
    columns_after, rows_after = read(actual)
    before, after = Counter(rows_before), Counter(rows_after)
    missing, extra = (before - after).total(), (after - before).total()
    same_columns = bool(columns_before) and columns_before == columns_after
    return same_columns and not (missing or extra), {
        "same_columns": same_columns, "rows_only_reference": missing, "rows_only_python": extra,
        "row_order_exact": rows_before == rows_after,
    }


def fastqc_pairs(reference: set[Path], actual: set[Path], case: str) -> list[tuple[Path, Path]]:
    remaining = set(actual - reference)
    pairs = [(path, path) for path in sorted(reference & actual)]
    for path in sorted(reference - actual):
        if path.name.startswith(case + "_"):
            unprefixed = path.with_name(path.name.removeprefix(case + "_"))
            if unprefixed in remaining:
                pairs.append((path, unprefixed))
                remaining.remove(unprefixed)
    return pairs


def compare_artifact(reference: Path, actual: Path, module: str, *, fastqc_prefix: str = "") -> dict:
    if module == "MOD-12":
        detail = compare_tsv(reference, actual)
        equal = (detail["same_columns"] and detail["binding_ic50_exact"]
                 and detail["full_rows_only_reference"] == detail["full_rows_only_python"] == 0)
    elif ((module == "MOD-11" and reference.parent.parent.name in {"12_pVACsplice", "NeoFuse"})
          or (module == "MOD-13" and reference.parent.name == "Fusions")):
        equal, detail = unordered_table_metric(reference, actual)
    elif reference.name.endswith((".bam", ".vcf.gz")):
        original, current = sequence_digest(reference), sequence_digest(actual)
        detail = {"reference": original, "actual": current}
        equal = original == current
    elif module == "MOD-04" and reference.suffix == ".bai":
        import pysam

        def index_counts(index):
            bam = index.with_suffix("") if index.name.endswith(".bam.bai") else index.with_suffix(".bam")
            with pysam.AlignmentFile(str(bam), "rb", index_filename=str(index), require_index=True) as stream:
                return {"contigs": [list(row) for row in stream.get_index_statistics()], "unmapped_without_position": stream.nocoordinate}

        original, current = index_counts(reference), index_counts(actual)
        detail = {"reference": original, "actual": current}
        equal = original == current
    elif reference.suffix == ".zip":
        def fastqc_data(path):
            with ZipFile(path) as archive:
                entries = [item for item in archive.namelist() if item.rsplit("/", 1)[-1] in {"fastqc_data.txt", "summary.txt"}]
                if len(entries) != 2:
                    raise ValueError(f"{path}: FastQC 报告缺少指标文件")
                digests = {}
                for entry in entries:
                    name = entry.rsplit("/", 1)[-1]
                    content = archive.read(entry)
                    if fastqc_prefix and path == reference:
                        prefix = fastqc_prefix.encode()
                        if name == "fastqc_data.txt":
                            content = content.replace(b"\nFilename\t" + prefix, b"\nFilename\t", 1)
                        else:
                            rows = [row.split(b"\t", 2) for row in content.splitlines(keepends=True)]
                            content = b"".join(b"\t".join([*row[:2], row[2].removeprefix(prefix)]) if len(row) == 3
                                               else b"\t".join(row) for row in rows)
                    digests[name] = sha256(content).hexdigest()
                return digests
        original, current = fastqc_data(reference), fastqc_data(actual)
        detail = {"reference": original, "actual": current}
        equal = original == current
    elif reference.suffix in {".tsv", ".txt", ".cns"}:
        equal, detail = tabular_metric(reference, actual)
    else:
        before, after = sha256_file(reference), sha256_file(actual)
        equal, detail = before == after, {"reference_sha256": before, "actual_sha256": after}
    return {"equivalent": equal, **detail}


def expression_coverage(directory: Path, case: str) -> dict:
    files = sorted(directory.glob(f"analyses/{case}/12_pVACseq/MHC_*/*_all_epitopes.tsv"))
    eligible, populated = 0, 0
    for path in files:
        with path.open(newline="") as stream:
            for row in csv.DictReader(stream, delimiter="\t"):
                eligible += 1
                try:
                    value = float(row.get("Gene Expression") or "nan")
                except ValueError:
                    continue
                populated += math.isfinite(value) and value >= 0
    return {"candidate_rows": eligible, "with_gene_expression": populated}


def dna_migration(
    baseline: Path, actual: Path, cases: dict[str, bool], expected: Counter, observed: Counter,
) -> dict | None:
    paths = {(case, role): actual / f"analyses/{case}/{case}_{role}{SAMPLE_STATUS_SUFFIX}"
             for case in cases for role in DNA_ROLES}
    if not any(path.is_file() for path in paths.values()):
        return None
    completed, errors = {}, {}
    shards = {path.name for path in (baseline / "supplemental/00_prepare_Intervals/SplitIntervals").rglob(
        "*-scattered.interval_list")}
    for (case, role), path in paths.items():
        key = f"{case}/{role}"
        try:
            receipt = read_json(path)
            if receipt["case"] != case or receipt["role"] != role or receipt["state"] != "SUCCEEDED":
                raise ValueError("The DNA sample did not complete")
            intervals = receipt["intervals"]
            if (not isinstance(intervals, list) or not intervals or len(intervals) != len(set(intervals))
                    or (shards and set(intervals) != shards)):
                raise ValueError("The DNA interval list differs from the original inputs")
            tasks = receipt["tasks"]
            required = set(CORE_TASKS) | {f"{stage}_{interval}" for stage in ("apply", "recalibration")
                                         for interval in intervals}
            if not isinstance(tasks, dict) or set(tasks) != required or any(
                    state not in ("SUCCEEDED", "CACHED") for state in tasks.values()):
                raise ValueError("The DNA workflow did not complete every required step")
            completed[key] = {"intervals": len(intervals), "python_tasks": len(tasks)}
        except (KeyError, OSError, TypeError, ValueError) as error:
            errors[key] = str(error)

    n_samples = len(paths)
    n_shards = sum(item["intervals"] for item in completed.values())
    per_shard = {"scatterBaseRecalGATK4", "scatterGATK4applyBQSRS"}
    processes = (*DNA_ALIGN_PROCESSES, *DNA_RECAL_PROCESSES)
    original = {name: expected[name] for name in processes}
    wanted = {name: n_shards if name in per_shard else n_samples for name in processes}
    outer = {name: observed[name] for name in processes if observed[name]}
    valid = not errors and original == wanted and outer == {"Bwa": n_samples}
    return {"state": "PASS" if valid else "DIFFERENCE", "samples": completed, "errors": errors,
            "reference_tasks": original, "expected_reference_tasks": wanted, "nextflow_tasks": outer}


def prediction_migration(
    baseline: Path, actual: Path, cases: dict[str, bool], expected: Counter, observed: Counter, *, splice: bool = False,
) -> dict | None:
    process = "pVACsplice" if splice else "pVACseq"
    merge_task = f"concat_{process}_files"
    summary = SPLICE_SUMMARY if splice else SUMMARY
    paths = {case: actual / f"analyses/{case}/12_{process}/{summary}" for case in cases}
    if not any(path.is_file() for path in paths.values()):
        return None
    if splice:
        paths = {case: path for case, path in paths.items() if path.is_file()
                 or any((baseline / f"analyses/{case}/11_regtools").glob("*_regtools.tsv"))}
    evidence = {}
    errors = {}
    for case, path in paths.items():
        try:
            report = read_json(path)
            if report["case"] != case or report["state"] != "SUCCEEDED":
                raise ValueError(f"Prediction workflow did not complete cleanly: {report.get('tool_errors', {})}")
            hla_calls = artifacts(baseline, MODULES["MOD-07"], case)
            reference_hlas = {line.strip() for call in hla_calls
                              for line in (baseline / call).read_text().splitlines() if line.strip()}
            alleles = report["alleles"]
            if not isinstance(alleles, dict) or set(alleles) != reference_hlas:
                raise ValueError("Prediction jobs do not cover the original HLA calls")
            if any(not isinstance(classes, list) or len(classes) != len(set(classes))
                   or set(classes).difference(MHC_CLASSES) for classes in alleles.values()):
                raise ValueError("Invalid MHC class list for a prediction job")
            classes = {mhc: sorted(allele for allele in alleles if mhc in alleles[allele]) for mhc in MHC_CLASSES}
            classes = {mhc: contributors for mhc, contributors in classes.items() if contributors}
            if report["classes"] != classes:
                raise ValueError("Merged candidate classes do not match the per-allele receipts")
            expected_tables = {path.parent / mhc / f"{case}_{mhc}_{kind}.tsv" for mhc in classes for kind in TABLES}
            actual_tables = {table for table in path.parent.glob("MHC_*/*.tsv") if table.is_file()
                             and table.name.endswith(tuple(f"_{kind}.tsv" for kind in TABLES))}
            if expected_tables != actual_tables:
                raise ValueError("Published candidate tables do not match the prediction receipt")
            evidence[case] = {"alleles": len(alleles), "classes": list(classes)}
        except (KeyError, OSError, TypeError, ValueError) as error:
            errors[case] = str(error)
    native_alleles = sum(item["alleles"] for item in evidence.values())
    native_classes = sum(len(item["classes"]) for item in evidence.values())
    valid = (not errors and observed[process] == len(paths) and not observed[merge_task]
             and native_alleles == expected[process] and native_classes == expected[merge_task])
    return {"state": "PASS" if valid else "DIFFERENCE", "cases": evidence, "errors": errors,
            "reference_allele_tasks": expected[process], "python_allele_tasks": native_alleles,
            "reference_merge_tasks": expected[merge_task], "python_merged_classes": native_classes,
            "nextflow_case_tasks": observed[process]}


def compare_runs(baseline: Path, actual: Path, manifest: Path, output: Path) -> dict:
    baseline, actual = outputs(baseline), outputs(actual)
    if baseline == actual:
        raise ValueError("请选择独立的原版和新版运行目录")
    if output.exists():
        raise ValueError(f"验收输出已存在：{output}")
    cases = manifest_cases(manifest)
    expected_tasks, expected_incomplete = trace(baseline)
    native_status = actual / "pipeline_info" / RUN_STATUS
    native = None
    if native_status.is_file():
        native = read_json(native_status)
        observed_tasks = Counter()
        observed_incomplete = []
        required = {"reference"} | {f"{case}/sample_report" for case in cases}
        required.update(f"{case}/rna_evidence" for case, rna in cases.items() if rna)
        remaining = required.difference(native["tasks"])
        for name, report in native["tasks"].items():
            if report["state"] in {"SUCCEEDED", "CACHED"}:
                observed_tasks[name] += 1
            else:
                observed_incomplete.append({"name": name, "status": report["state"]})
        observed_incomplete.extend({"name": name, "status": "MISSING"} for name in sorted(remaining))
        if native.get("state") != "SUCCEEDED":
            observed_incomplete.append({"name": "native workflow", "status": native.get("state")})
    else:
        observed_tasks, observed_incomplete = trace(actual)
    missing_tasks, extra_tasks = expected_tasks - observed_tasks, observed_tasks - expected_tasks
    migrated_tasks = {"choose_tumor_purity": extra_tasks.pop("choose_tumor_purity", 0)}
    if migrated_tasks["choose_tumor_purity"] not in (0, len(cases)):
        extra_tasks.update(migrated_tasks)
    dna = dna_migration(baseline, actual, cases, expected_tasks, observed_tasks) if native is None else None
    if dna:
        migrated_tasks["dna_preparation"] = dna
        if dna["state"] == "PASS":
            for task in (*DNA_ALIGN_PROCESSES, *DNA_RECAL_PROCESSES):
                missing_tasks.pop(task, None)
                extra_tasks.pop(task, None)
    prediction_ok = True
    for process in (() if native is not None else ("pVACseq", "pVACsplice")):
        prediction = prediction_migration(baseline, actual, cases, expected_tasks, observed_tasks, splice=(process == "pVACsplice"))
        if prediction is None:
            continue
        migrated_tasks[process] = prediction
        prediction_ok &= prediction["state"] == "PASS"
        if prediction["state"] == "PASS":
            for task in (process, f"concat_{process}_files"):
                missing_tasks.pop(task, None)
                extra_tasks.pop(task, None)
    if native is not None:
        # The two engines use different task boundaries. Validate complete
        # native execution plus the common scientific artifacts and report
        # both sets of task names for auditing.
        missing_tasks, extra_tasks = Counter(), Counter()
        migrated_tasks["engine"] = {"reference_tasks": dict(expected_tasks), "python_tasks": dict(observed_tasks)}
    good = ((dna is None or dna["state"] == "PASS") and prediction_ok
            and not (missing_tasks or extra_tasks or expected_incomplete or observed_incomplete))
    reports = {}
    for case, rna in cases.items():
        modules = {"MOD-01": {"name": "输入与病例清单", "state": "MANIFEST_CHECKED", "tumor_rna": rna}}
        for code, module in MODULES.items():
            reference_files, actual_files = artifacts(baseline, module, case), artifacts(actual, module, case)
            results = {}
            pairs = (fastqc_pairs(reference_files, actual_files, case) if code == "MOD-03" else
                     [(path, path) for path in sorted(reference_files & actual_files)])
            for relative, observed in pairs:
                try:
                    prefix = case + "_" if relative != observed else ""
                    results[str(relative)] = compare_artifact(baseline / relative, actual / observed, code, fastqc_prefix=prefix)
                    if prefix:
                        results[str(relative)]["actual_artifact"] = str(observed)
                except (BadZipFile, OSError, ValueError) as error:
                    results[str(relative)] = {"equivalent": False, "error": str(error)}
            only_reference = sorted(map(str, reference_files - {reference for reference, _ in pairs}))
            only_actual = sorted(map(str, actual_files - {observed for _, observed in pairs}))
            state = "PASS"
            if only_reference or only_actual or any(not item["equivalent"] for item in results.values()):
                state = "DIFFERENCE"
            elif not results:
                state = "MISSING" if module.required or (rna and code in {"MOD-10", "MOD-11"}) else "NOT_OBSERVED"
            good &= state in {"PASS", "NOT_OBSERVED"}
            modules[code] = {"name": module.name, "state": state, "files": results,
                             "only_reference": only_reference, "only_actual": only_actual}
        if rna:
            before, after = expression_coverage(baseline, case), expression_coverage(actual, case)
            observed = after["with_gene_expression"] > 0
            good &= observed
            modules["MOD-10"]["candidate_expression"] = {
                "reference": before, "actual": after, "state": "OBSERVED" if observed else "NOT_OBSERVED",
            }
            evidence_dir = actual / f"analyses/{case}/04_expression"
            if native is None:
                evidence_dir /= "python_evidence"
            if evidence_dir.is_dir():
                try:
                    expression = read_json(evidence_dir / "expression-evidence.json")
                    executed = read_json(evidence_dir / "rna-evidence.json")
                    total = expression["variant_records"]
                    mapped = expression["with_gene_expression"]
                    valid = (expression["case"] == case and type(total) is int and type(mapped) is int
                             and 0 < mapped <= total and executed["state"] == "SUCCEEDED")
                    modules["MOD-10"]["variant_expression"] = {"variant_records": total, "with_gene_expression": mapped,
                                                               "workflow": executed["state"]}
                    good &= valid
                except (KeyError, OSError, ValueError, TypeError) as error:
                    modules["MOD-10"]["variant_expression"] = {"error": str(error)}
                    good = False
        reports[case] = modules
    report = {"state": "PASS" if good else "REVIEW_REQUIRED", "baseline": str(baseline), "actual": str(actual),
              "manifest": str(manifest.resolve()), "cases": reports,
              "trace": {"missing_tasks": dict(missing_tasks), "extra_tasks": dict(extra_tasks),
                        "migration_tasks": migrated_tasks,
                        "reference_incomplete": expected_incomplete, "actual_incomplete": observed_incomplete}}
    output.mkdir(parents=True)
    write_atomic(output / "comparison.json", encode_json(report))
    return report
