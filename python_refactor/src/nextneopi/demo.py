"""Demonstration adapters that exchange typed placeholders without running tools."""

from dataclasses import asdict
from itertools import islice
from uuid import uuid4

from .models import TaskRequest, TaskResult


CANDIDATES_PER_VARIANT = 2


class DemoTransientError(RuntimeError):
    """A deliberate fault used to exercise the task retry path."""


def demo_payload(request: TaskRequest, parents: dict[str, TaskResult]) -> dict:
    step = request.step
    if request.lanes:
        return {"role": step.role, "lanes": [asdict(lane) for lane in request.lanes]}
    if step.name == "reference":
        return {"reference_id": request.reference_id}
    if step.name == "intervals":
        return {"reference_id": parents["reference"].payload["reference_id"], "demo_shards": [1, 2]}
    if step.shard is not None:
        if step.shard not in parents["intervals"].payload["demo_shards"]:
            raise ValueError(f"Unknown demo shard {step.shard}")
        return {"shard": step.shard}
    if step.output_kind == "RecalibratedBam":
        return {"gathered_shards": sorted(parent.payload["shard"] for parent in parents.values())}
    if step.name == "purity":
        return {"value": request.simulated_purity, "source": "demo.simulation.purity"}
    if step.name in {"mutect2", "varscan2"}:
        count = request.candidate_profile.total
        shared_count = max(2, (count + CANDIDATES_PER_VARIANT - 1) // CANDIDATES_PER_VARIANT)
        shared = [f"{request.case_id}-variant-{number}" for number in range(1, shared_count + 1)]
        return {"variant_ids": [*shared, f"{request.case_id}-{step.name}-only"]}
    if step.name in {"normalize_mutect2", "normalize_varscan2"}:
        caller = step.name.removeprefix("normalize_")
        return {"variant_ids": parents[caller].payload["variant_ids"]}
    if step.name == "consensus":
        primary = parents["normalize_mutect2"].payload["variant_ids"]
        support = set(parents["normalize_varscan2"].payload["variant_ids"])
        return {"variant_ids": [variant for variant in primary if variant in support]}
    if step.name == "annotate":
        variants = parents["consensus"].payload["variant_ids"]
        return {"annotations": [
            {"variant_id": variant, "transcript": f"TX-DEMO-{index:02d}"}
            for index, variant in enumerate(variants, start=1)
        ]}
    if step.name == "phase":
        return {"phases": [
            {"variant_id": entry["variant_id"], "phase_group": f"PHASE-DEMO-{index // 2 + 1:02d}"}
            for index, entry in enumerate(parents["annotate"].payload["annotations"])
        ]}
    if step.name == "predict":
        profile = request.candidate_profile
        sources = (phase for phase in parents["phase"].payload["phases"] for _ in range(CANDIDATES_PER_VARIANT))
        candidates = [
            {"id": f"{request.case_id}-synthetic-{rank}", **phase, "rank": rank}
            for rank, phase in enumerate(islice(sources, profile.total), start=1)
        ]
        kept = [row["id"] for row in candidates[:profile.kept]]
        return {"all_ids": [row["id"] for row in candidates], "filtered_ids": kept, "candidates": candidates}
    if step.name == "report":
        candidates = parents["predict"]
        return {
            "case_id": request.case_id,
            "mode": "demo",
            "candidate_artifact_status": candidates.artifact_status,
            "all_candidate_count": len(candidates.payload["all_ids"]),
            "filtered_candidate_count": len(candidates.payload["filtered_ids"]),
        }
    return {"simulated": True}


def run_demo_task(request: TaskRequest, **parents: TaskResult) -> TaskResult:
    step = request.step
    if set(parents) != {edge.source for edge in step.inputs}:
        raise ValueError(f"{step.name} 的输入与工作流定义不一致")
    for edge in step.inputs:
        result = parents[edge.source]
        if (result.case_id, result.task, result.kind) != (request.case_id, edge.source, edge.kind):
            raise ValueError(f"{step.name} 收到不兼容的上游产物 {edge.source}")

    identity = {
        "case_id": request.case_id,
        "task": step.name,
        "kind": step.output_kind,
        "execution_id": uuid4().hex,
        "parent_execution_ids": {name: parent.execution_id for name, parent in parents.items()},
    }
    blockers = [name for name, result in parents.items() if result.state != "SUCCEEDED"]
    if blockers:
        return TaskResult(**identity, state="SKIPPED", artifact_status=None,
                          message=f"Blocked by {', '.join(blockers)}")

    attempts = []
    for number in range(1, request.max_attempts + 1):
        try:
            if number <= request.simulated_failures:
                raise DemoTransientError("Injected transient failure")
            payload = demo_payload(request, parents)
        except DemoTransientError:
            attempts.append("TRANSIENT_DEMO_ERROR")
            continue
        attempts.append("SUCCEEDED")
        status = "EMPTY" if step.name == "predict" and not payload["all_ids"] else "MATERIALIZED"
        return TaskResult(**identity, state="SUCCEEDED", artifact_status=status,
                          attempts=tuple(attempts), payload=payload)
    return TaskResult(**identity, state="FAILED", artifact_status="FAILED", attempts=tuple(attempts),
                      message="Injected transient failure exhausted the retry budget")
