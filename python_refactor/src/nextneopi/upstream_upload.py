"""Translate the web intake form into the same official batch accepted by the CLI."""

from collections import defaultdict
import csv
from pathlib import Path
import re
from typing import BinaryIO

from .config import IDENTIFIER
from .sequence_inputs import UploadError, read_suffix
from .upstream_inputs import HEADERS, InputBatch, parse_batch
from .web_inputs import receive_parts


FORM_FIELDS = {"case_id", "assay", "container", "dna_layout", "rna_layout", "rna_protocol", "capture_kit", "sex"}
ROLE_NAMES = {"tumor": "tumor_DNA", "normal": "normal_DNA", "rna": "tumor_RNA"}
SLOT = re.compile(r"(tumor|normal|rna)_([1-9][0-9]{0,2})_(r1|r2|bam)")


def formats(name: str) -> tuple[str, ...] | None:
    return () if name == "hla" or SLOT.fullmatch(name) else None


def prepare_upload(source: BinaryIO, boundary: str, length: int, staging: Path) -> InputBatch:
    fields, files = receive_parts(source, boundary, length, staging, FORM_FIELDS, formats, 384)
    case = fields.get("case_id", "")
    if not IDENTIFIER.fullmatch(case):
        raise UploadError("请填写有效的病例编号。")
    hla = files.pop("hla", None)
    if not files:
        raise UploadError("请上传肿瘤 DNA 和正常 DNA 文件。")
    containers = set()
    lanes = defaultdict(dict)
    for key, file in files.items():
        role, index, slot = SLOT.fullmatch(key).groups()
        # Existing API clients may still use the old BAM slot.
        slot = "r1" if slot == "bam" else slot
        reads = lanes[(role, int(index))]
        if slot in reads:
            raise UploadError(f"{ROLE_NAMES[role]} 第 {index} 组重复上传了主文件。")
        label = f"{ROLE_NAMES[role]}第 {index} 组{'主文件' if slot == 'r1' else '配对文件'}"
        suffix = read_suffix(file, label)
        containers.add("bam" if suffix == ".bam" else "fastq")
        reads[slot] = file.rename(file.with_suffix(suffix)).name

    if len(containers) != 1:
        raise UploadError("检测到 FASTQ 和 BAM 混用。同一批次的 DNA 与 RNA 须使用同一种文件格式。")
    container = containers.pop()

    manifest = staging / "received.csv"
    with manifest.open("x", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(HEADERS[container])
        for (role, index), reads in sorted(lanes.items()):
            if "r1" not in reads:
                raise UploadError(f"{ROLE_NAMES[role]} 第 {index} 组缺少主文件。")
            if container == "bam" and "r2" in reads:
                raise UploadError(f"{ROLE_NAMES[role]} 检测到 BAM，每种样本只需上传一个主文件。")
            values = (reads["r1"],) if container == "bam" else (reads["r1"], reads.get("r2", ""))
            writer.writerow((case, *values, ROLE_NAMES[role], hla.name if hla else "", fields.get("sex", "NA")))
    return parse_batch(manifest, fields.get("assay", ""), fields.get("rna_protocol", "standard"), fields.get("capture_kit"))
