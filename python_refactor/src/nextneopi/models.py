"""Engine-independent inputs, DAG contracts, and results for the local demo."""

from dataclasses import dataclass, field
from pathlib import Path
from typing import Literal


@dataclass(frozen=True)
class FileRef:
    path: str
    sha256: str


@dataclass(frozen=True)
class ReadLane:
    read1: FileRef
    read2: FileRef | None


@dataclass(frozen=True)
class Case:
    case_id: str
    tumor: tuple[ReadLane, ...]
    normal: tuple[ReadLane, ...]


@dataclass(frozen=True)
class CandidateProfile:
    total: int = 2
    kept: int = 1


@dataclass(frozen=True)
class RunConfig:
    source: Path
    manifest: Path
    output: Path
    workflow: str
    reference_id: str
    simulated_purity: float
    empty_candidate_cases: tuple[str, ...]
    workers: int
    max_attempts: int
    cases: tuple[Case, ...]
    candidate_profiles: dict[str, CandidateProfile] = field(default_factory=dict)

    def candidates_for(self, case_id: str) -> CandidateProfile:
        if case_id in self.empty_candidate_cases:
            return CandidateProfile(0, 0)
        return self.candidate_profiles.get(case_id, CandidateProfile())


@dataclass(frozen=True)
class Edge:
    source: str
    kind: str


@dataclass(frozen=True)
class Step:
    name: str
    capability: str
    upstream_method: str
    output_kind: str
    inputs: tuple[Edge, ...] = ()
    role: str | None = None
    shard: int | None = None


@dataclass(frozen=True)
class ExecutionPlan:
    config: RunConfig
    recipe_version: str
    steps: tuple[Step, ...]


@dataclass(frozen=True)
class TaskRequest:
    case_id: str
    step: Step
    recipe_version: str
    simulated_failures: int
    max_attempts: int
    lanes: tuple[ReadLane, ...] = ()
    reference_id: str | None = None
    simulated_purity: float | None = None
    candidate_profile: CandidateProfile = CandidateProfile()


@dataclass(frozen=True)
class TaskResult:
    case_id: str
    task: str
    kind: str
    execution_id: str
    state: Literal["SUCCEEDED", "FAILED", "SKIPPED"]
    artifact_status: Literal["MATERIALIZED", "EMPTY", "FAILED"] | None
    parent_execution_ids: dict[str, str]
    attempts: tuple[str, ...] = ()
    payload: dict = field(default_factory=dict)
    message: str | None = None
