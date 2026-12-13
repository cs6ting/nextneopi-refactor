"""Stage a paired FASTQ upload as a regular workflow config and sample manifest."""

import csv
from collections.abc import Callable
from dataclasses import asdict
from io import BytesIO
from pathlib import Path
from typing import BinaryIO

from multipart import MultipartError, MultipartSegment, PushMultipartParser
from yaml import safe_dump

from .config import IDENTIFIER
from .models import Case, RunConfig
from .sequence_inputs import FASTQ_SUFFIXES, UploadError, check_fastq


TEXT_FIELDS = {"case_id", "layout"}
READ_FIELDS = {"tumor_r1", "tumor_r2", "normal_r1", "normal_r2"}


def receive_parts(
    source: BinaryIO, boundary: str, length: int, folder: Path, text_fields: set[str],
    accepted_suffixes: Callable[[str], tuple[str, ...] | None], max_parts: int,
) -> tuple[dict[str, str], dict[str, Path]]:
    """Stage known upload fields. An empty suffix list accepts any filename."""
    fields: dict[str, str] = {}
    files: dict[str, Path] = {}
    current: BinaryIO | None = None
    name = ""
    parser = PushMultipartParser(boundary, content_length=length, max_segment_count=max_parts, strict=True)
    try:
        for event in parser.parse_blocking(source.read, chunk_size=1024 * 1024):
            if isinstance(event, MultipartSegment):
                name = event.name
                if name in text_fields and event.filename is None and name not in fields:
                    current = BytesIO()
                elif event.filename and name not in files and (formats := accepted_suffixes(name)) is not None:
                    suffix = next((value for value in formats if event.filename.lower().endswith(value)), "")
                    if formats and not suffix:
                        raise UploadError(f"文件格式与输入栏不匹配。支持 {', '.join(formats)}。")
                    files[name] = folder / f"{name}{suffix}"
                    current = files[name].open("xb")
                else:
                    raise UploadError("上传字段有重复或缺少文件，请重新选择样本。")
            elif event is None:
                if isinstance(current, BytesIO):
                    fields[name] = current.getvalue().decode("utf-8").strip()
                current.close()
                current = None
            else:
                if isinstance(current, BytesIO) and current.tell() + len(event) > 256:
                    raise UploadError("表单字段过长。")
                current.write(event)
    except (MultipartError, UnicodeError) as exc:
        raise UploadError("无法读取上传内容，请重新选择文件。") from exc
    finally:
        if current is not None:
            current.close()
        parser.close(check_complete=False)
    return fields, files


def receive_upload(
    source: BinaryIO, boundary: str, length: int, folder: Path, config: RunConfig,
    expected_layout: str | None = None,
) -> tuple[str, str]:
    fields, files = receive_parts(
        source, boundary, length, folder, TEXT_FIELDS,
        lambda name: FASTQ_SUFFIXES if name in READ_FIELDS else None, 6,
    )

    case_id = fields.get("case_id", "")
    if not IDENTIFIER.fullmatch(case_id):
        raise UploadError("病例编号须以字母或数字开头，最多 64 位，可含下划线和连字符。")
    layout = fields.get("layout")
    if layout not in {"single", "paired"}:
        raise UploadError("请选择单端或双端测序。")
    if expected_layout is not None and layout != expected_layout:
        raise UploadError("样本类型与所选上传入口不一致。")
    required = READ_FIELDS if layout == "paired" else {"tumor_r1", "normal_r1"}
    if files.keys() != required:
        raise UploadError("双端样本需提供两组 R1 和 R2，单端样本需提供两份 R1。")
    labels = {"tumor_r1": "肿瘤 R1", "tumor_r2": "肿瘤 R2", "normal_r1": "正常 R1", "normal_r2": "正常 R2"}
    for slot, path in files.items():
        check_fastq(path, labels[slot])

    rows = []
    for role in ("tumor", "normal"):
        read2 = files.get(f"{role}_r2")
        rows.append((case_id, files[f"{role}_r1"].name, read2.name if read2 else "", f"{role}_DNA", "", ""))
    write_inputs(folder, config, rows, {"purity": config.simulated_purity, "empty_candidate_cases": []})
    return case_id, layout


def stage_example(folder: Path, config: RunConfig, case: Case) -> None:
    rows = [
        (case.case_id, lane.read1.path, lane.read2.path if lane.read2 else "", f"{role}_DNA", "", "")
        for role, lanes in (("tumor", case.tumor), ("normal", case.normal))
        for lane in lanes
    ]
    empty = [case.case_id] if case.case_id in config.empty_candidate_cases else []
    simulation = {"purity": config.simulated_purity, "empty_candidate_cases": empty}
    if case.case_id in config.candidate_profiles:
        simulation["candidate_profiles"] = {case.case_id: asdict(config.candidates_for(case.case_id))}
    write_inputs(folder, config, rows, simulation)


def write_inputs(folder: Path, config: RunConfig, rows: list[tuple[str, ...]], simulation: dict) -> None:
    with (folder / "samples.csv").open("x", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["sampleName", "reads1", "reads2", "sampleType", "HLAfile", "sex"])
        writer.writerows(rows)
    settings = {
        "workflow": config.workflow, "mode": "demo", "case_manifest": "samples.csv",
        "reference_id": config.reference_id, "output": str(config.output),
        "simulation": simulation,
        "execution": {"backend": "pydra-local", "workers": config.workers, "max_attempts": config.max_attempts},
    }
    (folder / "run.yaml").write_text(safe_dump(settings), encoding="utf-8")
