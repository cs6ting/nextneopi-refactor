"""Validate the demo config and group the upstream FASTQ CSV by case and role."""

import csv
from hashlib import file_digest
from pathlib import Path
import re

import yaml

from .models import CandidateProfile, Case, FileRef, ReadLane, RunConfig

IDENTIFIER = re.compile(r"[A-Za-z0-9][A-Za-z0-9_-]{0,63}")
MANIFEST_COLUMNS = {"sampleName", "reads1", "reads2", "sampleType", "HLAfile", "sex"}
ROLES = ("tumor_DNA", "normal_DNA")


def sha256_file(path: Path) -> str:
    with path.open("rb") as stream:
        return file_digest(stream, "sha256").hexdigest()


def read_ref(value: str, base: Path) -> FileRef:
    path = (base / value).resolve()
    if not value or not path.is_file() or path.stat().st_size == 0:
        raise ValueError(f"测序输入必须是非空文件：{path}")
    return FileRef(str(path), sha256_file(path))


def load_manifest(path: Path) -> tuple[Case, ...]:
    grouped: dict[str, dict[str, list[ReadLane]]] = {}
    seen: set[tuple[str, str, ReadLane]] = set()
    with path.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream, strict=True)
        if len(reader.fieldnames or ()) != len(MANIFEST_COLUMNS) or set(reader.fieldnames) != MANIFEST_COLUMNS:
            raise ValueError(f"CSV 表头应包含 {', '.join(sorted(MANIFEST_COLUMNS))}")
        for row in reader:
            try:
                if None in row or any(value is None for value in row.values()):
                    raise ValueError("列数与表头不匹配")
                case_id, role = row["sampleName"].strip(), row["sampleType"].strip()
                if not IDENTIFIER.fullmatch(case_id):
                    raise ValueError(f"病例 ID 无效：{case_id!r}")
                if role not in ROLES:
                    raise ValueError(f"演示只接受 tumor_DNA 和 normal_DNA：{role!r}")
                if row["HLAfile"].strip():
                    raise ValueError("演示的 HLAfile 列需留空")
                read1 = read_ref(row["reads1"].strip(), path.parent)
                read2_value = row["reads2"].strip()
                read2 = read_ref(read2_value, path.parent) if read2_value else None
                lane = ReadLane(read1, read2)
                key = (case_id, role, lane)
                if key in seen:
                    raise ValueError(f"{case_id} {role} 的测序文件重复")
                seen.add(key)
                grouped.setdefault(case_id, {role: [] for role in ROLES})[role].append(lane)
            except ValueError as exc:
                raise ValueError(f"{path.name} 第 {reader.line_num} 行：{exc}") from exc

    if not grouped:
        raise ValueError("病例清单为空")
    cases = []
    for case_id, samples in sorted(grouped.items()):
        tumor, normal = (tuple(samples[role]) for role in ROLES)
        if not tumor or not normal:
            missing = "tumor_DNA" if not tumor else "normal_DNA"
            raise ValueError(f"{case_id} 缺少 {missing}")
        if len({lane.read2 is not None for lane in (*tumor, *normal)}) != 1:
            raise ValueError(f"{case_id} 的测序输入混用了单端和双端格式")
        cases.append(Case(case_id, tumor, normal))
    return tuple(cases)


def load_config(path: Path) -> RunConfig:
    path = path.resolve()
    data = yaml.safe_load(path.read_text(encoding="utf-8"))
    keys = {"workflow", "mode", "case_manifest", "reference_id", "simulation", "execution", "output"}
    if not isinstance(data, dict) or set(data) != keys:
        raise ValueError(f"配置字段应为 {', '.join(sorted(keys))}")
    if data["workflow"] != "wes_dna_canonical" or data["mode"] != "demo":
        raise ValueError("当前支持 wes_dna_canonical 的 demo 模式")
    for key in ("case_manifest", "reference_id", "output"):
        if not isinstance(data[key], str) or not data[key].strip():
            raise ValueError(f"{key} 必须是非空字符串")

    simulation = data["simulation"]
    required_simulation = {"purity", "empty_candidate_cases"}
    allowed_simulation = required_simulation | {"candidate_profiles"}
    if not isinstance(simulation, dict) or not required_simulation <= simulation.keys() <= allowed_simulation:
        raise ValueError("simulation 应包含 purity 和 empty_candidate_cases，可选 candidate_profiles")
    purity = simulation["purity"]
    if type(purity) not in (int, float) or not 0 < purity <= 1:
        raise ValueError("simulation.purity 必须大于 0 且不超过 1")

    execution = data["execution"]
    if not isinstance(execution, dict) or set(execution) != {"backend", "workers", "max_attempts"}:
        raise ValueError("execution 应包含 backend、workers 和 max_attempts")
    if execution["backend"] != "pydra-local":
        raise ValueError("当前只支持 pydra-local")
    for key, limit in (("workers", 16), ("max_attempts", 5)):
        if type(execution[key]) is not int or not 1 <= execution[key] <= limit:
            raise ValueError(f"execution.{key} 必须是 1 至 {limit} 的整数")

    manifest = (path.parent / data["case_manifest"]).resolve()
    cases = load_manifest(manifest)
    empty_cases = simulation["empty_candidate_cases"]
    case_ids = {case.case_id for case in cases}
    if not isinstance(empty_cases, list) or any(
        not isinstance(case_id, str) or case_id not in case_ids for case_id in empty_cases
    ):
        raise ValueError("simulation.empty_candidate_cases 必须是清单中的病例 ID 列表")
    settings = simulation.get("candidate_profiles", {})
    if not isinstance(settings, dict) or not settings.keys() <= case_ids - set(empty_cases):
        raise ValueError("candidate_profiles 只能配置清单中未列为候选为空的病例")
    profiles = {}
    for case_id, profile in settings.items():
        if not isinstance(profile, dict) or profile.keys() != {"total", "kept"} or any(
            type(value) is not int for value in profile.values()
        ) or not 0 <= profile["kept"] <= profile["total"]:
            raise ValueError(f"{case_id} 的 candidate_profiles 需要非负整数 total 和 kept，且 kept 不超过 total")
        profiles[case_id] = CandidateProfile(profile["total"], profile["kept"])
    return RunConfig(
        path, manifest, (path.parent / data["output"]).resolve(),
        data["workflow"], data["reference_id"], float(purity), tuple(sorted(set(empty_cases))),
        execution["workers"], execution["max_attempts"], cases, profiles,
    )
