"""Validate and normalize the two sample sheets used by upstream nextNEOpi."""

from collections import defaultdict
import csv
from dataclasses import dataclass
import gzip
from pathlib import Path
import zlib

from .application import encode_json, write_atomic
from .config import IDENTIFIER
from .sequence_inputs import FASTQ_SUFFIXES, UploadError, bam_layout, check_fastq, hla_lines


HEADERS = {
    "fastq": ("sampleName", "reads1", "reads2", "sampleType", "HLAfile", "sex"),
    "bam": ("sampleName", "bam", "sampleType", "HLAfile", "sex"),
}
ROLES = ("tumor_DNA", "normal_DNA", "tumor_RNA")
SEX = {"female": "female", "xx": "female", "male": "male", "xy": "male", "na": None, "none": None, "": None}


@dataclass(frozen=True)
class SampleLane:
    case: str
    role: str
    first: Path
    second: Path | None
    layout: str
    hla: Path | None
    sex: str | None


@dataclass(frozen=True)
class CaseInputs:
    name: str
    lanes: tuple[SampleLane, ...]
    hla: Path | None
    sex: str


@dataclass(frozen=True)
class InputBatch:
    container: str
    assay: str
    rna_protocol: str
    capture_kit: str | None
    cases: tuple[CaseInputs, ...]

    def summary(self) -> dict:
        return {
            "format": self.container.upper(), "assay": self.assay.upper(), "rna_protocol": self.rna_protocol,
            "capture_kit": self.capture_kit, "cases": [
                {
                    "case_id": case.name, "sex": case.sex, "known_hla": case.hla is not None,
                    "samples": [
                        {"role": role, "layout": items[0].layout, "lanes": len(items)}
                        for role in ROLES if (items := [lane for lane in case.lanes if lane.role == role])
                    ],
                }
                for case in self.cases
            ],
        }

    def write(self, destination: Path, published: Path | None = None) -> dict:
        """Write portable settings and server-absolute paths for Nextflow."""
        inputs_root = published or destination

        def path(value: Path | None) -> str:
            if value is None:
                return ""
            if published is not None and value.is_relative_to(destination):
                return str(published / value.relative_to(destination))
            return str(value)

        with (destination / "batch.csv").open("x", encoding="utf-8", newline="") as stream:
            writer = csv.writer(stream)
            writer.writerow(HEADERS[self.container])
            for case in self.cases:
                hla_path = ""
                if case.hla is not None:
                    name = f"hla-{case.name}.txt"
                    write_atomic(destination / name, ("\n".join(hla_lines(case.hla)) + "\n").encode())
                    hla_path = str(inputs_root / name)
                for role in ROLES:
                    lanes = [lane for lane in case.lanes if lane.role == role]
                    if not lanes:
                        continue
                    first = lanes[0]
                    if len(lanes) > 1:
                        starts = merge_reads([lane.first for lane in lanes], destination / f"{case.name}-{role}-R1.fastq.gz")
                        ends = None
                        if first.layout == "paired":
                            ends = merge_reads([lane.second for lane in lanes if lane.second], destination / f"{case.name}-{role}-R2.fastq.gz")
                        reads = (path(starts), path(ends))
                    elif self.container == "fastq":
                        reads = (path(first.first), path(first.second))
                    else:
                        reads = (path(first.first),)
                    writer.writerow((case.name, *reads, role, hla_path, case.sex))
        params = {"batchFile": str(inputs_root / "batch.csv"), "WES": self.assay == "wes", "RNA_tag_seq": self.rna_protocol == "tag3"}
        if self.capture_kit:
            params["exomeCaptureKit"] = self.capture_kit
        write_atomic(destination / "params.json", encode_json(params))
        summary = self.summary()
        write_atomic(destination / "summary.json", encode_json(summary))
        return summary


def read_file(value: str, base: Path, label: str) -> Path:
    path = (base / value).resolve()
    if not value or not path.is_file() or path.stat().st_size == 0:
        raise UploadError(f"{label} 必须指向非空文件。")
    return path


def merge_reads(sources: list[Path], destination: Path) -> Path:
    """Combine lanes in the same order for both ends, irrespective of compression."""
    with destination.open("xb") as stream, gzip.GzipFile(filename="", fileobj=stream, mode="wb", mtime=0) as output:
        for path in sources:
            opener = gzip.open if path.suffix.lower() == ".gz" else open
            try:
                with opener(path, "rb") as input_file:
                    last = b""
                    while chunk := input_file.read(1024 * 1024):
                        output.write(chunk)
                        last = chunk[-1:]
                    if last and last != b"\n":
                        output.write(b"\n")
            except (gzip.BadGzipFile, EOFError, zlib.error) as exc:
                raise UploadError(f"合并组文件时发现 {path.name} 的 gzip 数据损坏。") from exc
    return destination


def parse_batch(path: Path, assay: str, rna_protocol: str = "standard", capture_kit: str | None = None) -> InputBatch:
    path = path.resolve()
    if assay not in {"wes", "wgs"} or rna_protocol not in {"standard", "tag3"}:
        raise UploadError("请选择 WES 或 WGS，以及常规 RNA-seq 或 3′ tag-seq。")
    if capture_kit and (assay != "wes" or not IDENTIFIER.fullmatch(capture_kit)):
        raise UploadError("捕获试剂盒名称只适用于 WES，须使用上游配置中的标识符。")
    grouped: dict[str, list[SampleLane]] = defaultdict(list)
    layouts: dict[Path, str] = {}
    checked_hla: dict[Path, tuple[str, ...]] = {}
    with path.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream, strict=True)
        names = reader.fieldnames or []
        container = next((key for key, header in HEADERS.items() if len(names) == len(header) and set(names) == set(header)), None)
        if container is None:
            raise UploadError("CSV 表头应使用上游 FASTQ 或 BAM 清单格式，同一批次使用一种格式。")
        for values in reader:
            try:
                if None in values or any(value is None for value in values.values()):
                    raise UploadError("列数与表头不匹配。")
                row = {key: value.strip() for key, value in values.items()}
                case, role = row["sampleName"], row["sampleType"]
                if not IDENTIFIER.fullmatch(case) or role not in ROLES:
                    raise UploadError("病例编号无效，或样本角色不是 tumor_DNA、normal_DNA、tumor_RNA。")
                sex = row["sex"].lower()
                if sex not in SEX:
                    raise UploadError("sex 可填写 female、male、XX、XY 或 NA。")
                hla = read_file(row["HLAfile"], path.parent, "HLAfile") if row["HLAfile"] else None
                if hla is not None and hla not in checked_hla:
                    checked_hla[hla] = hla_lines(hla)
                if container == "bam":
                    first = read_file(row["bam"], path.parent, "bam")
                    if first.suffix.lower() != ".bam":
                        raise UploadError(f"{first.name} 不是原版支持的 .bam 输入。")
                    if first not in layouts:
                        layouts[first] = bam_layout(first)
                    second = None
                    layout = layouts[first]
                else:
                    first = read_file(row["reads1"], path.parent, "reads1")
                    second = read_file(row["reads2"], path.parent, "reads2") if row["reads2"] else None
                    if first == second:
                        raise UploadError("R1 和 R2 不能引用同一文件。")
                    for file in (first, second):
                        if file is not None and file not in layouts:
                            if not file.name.lower().endswith(FASTQ_SUFFIXES):
                                raise UploadError(f"{file.name} 不是支持的 FASTQ 文件。")
                            check_fastq(file, file.name)
                            layouts[file] = "fastq"
                    layout = "paired" if second else "single"
                grouped[case].append(SampleLane(case, role, first, second, layout, hla, SEX[sex]))
            except UploadError as exc:
                raise UploadError(f"{path.name} 第 {reader.line_num} 行：{exc}") from exc
    if not grouped:
        raise UploadError("样本清单为空。")
    cases = []
    for name, lanes in grouped.items():
        roles = {lane.role for lane in lanes}
        if not set(ROLES[:2]) <= roles:
            raise UploadError(f"{name} 缺少配对的肿瘤或正常 DNA。")
        dna_layouts = {lane.layout for lane in lanes if lane.role != "tumor_RNA"}
        rna_layouts = {lane.layout for lane in lanes if lane.role == "tumor_RNA"}
        if len(dna_layouts) > 1 or len(rna_layouts) > 1:
            raise UploadError(f"{name} 的肿瘤与正常 DNA 须使用相同端型，RNA 的各组读段也须一致。")
        if container == "bam" and len(roles) != len(lanes):
            raise UploadError(f"{name} 的每种样本角色应提供一份 BAM。")
        if len({(lane.role, lane.first, lane.second) for lane in lanes}) != len(lanes):
            raise UploadError(f"{name} 包含重复的样本文件行。")
        used = {}
        for lane in lanes:
            for path in (lane.first, lane.second):
                if path is None:
                    continue
                stat = path.stat()
                file_id = stat.st_dev, stat.st_ino
                if file_id in used:
                    raise UploadError(f"{name} 重复使用读段文件 {path.name}（{used[file_id]}、{lane.role}）。")
                used[file_id] = lane.role
        hla_files = {lane.hla for lane in lanes if lane.hla is not None}
        hla_content = {frozenset(checked_hla[file]) for file in hla_files}
        known_sex = {lane.sex for lane in lanes if lane.sex is not None}
        if len(hla_content) > 1 or len(known_sex) > 1:
            raise UploadError(f"{name} 的多行 HLA 或 sex 值不一致。")
        cases.append(CaseInputs(name, tuple(lanes), min(hla_files, default=None), next(iter(known_sex), "NA")))
    if rna_protocol == "tag3" and not any(lane.role == "tumor_RNA" for case in cases for lane in case.lanes):
        raise UploadError("使用 3′ tag-seq 选项时需提供肿瘤 RNA。")
    return InputBatch(container, assay, rna_protocol, capture_kit, tuple(cases))
