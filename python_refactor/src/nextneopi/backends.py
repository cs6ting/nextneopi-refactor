"""Build and submit a Pydra DAG from the engine-independent plan."""

from hashlib import sha256
import os
from pathlib import Path
from typing import Protocol

from .demo import run_demo_task
from .models import ExecutionPlan, TaskRequest, TaskResult

Fault = tuple[str, str, int]  # case ID, task name, number of simulated failures


class ExecutionBackend(Protocol):
    def execute(
        self, plan: ExecutionPlan, cache: Path, plan_id: str, fault: Fault | None,
    ) -> list[TaskResult]: ...


class PydraLocalBackend:
    def execute(
        self, plan: ExecutionPlan, cache: Path, plan_id: str, fault: Fault | None,
    ) -> list[TaskResult]:
        os.environ.setdefault("NO_ET", "1")
        from pydra import Workflow
        from pydra.engine.specs import BaseSpec, SpecInfo
        from pydra.engine.task import FunctionTask

        invocation = sha256(repr((plan_id, fault)).encode()).hexdigest()
        flow = Workflow(
            name="wes_dna_canonical", cache_dir=cache,
            input_spec={"invocation": str}, invocation=invocation,
        )
        outputs = []
        for index, case in enumerate(plan.config.cases):
            upstream = {}
            candidate_profile = plan.config.candidates_for(case.case_id)
            for step in plan.steps:
                simulated_failures = fault[2] if fault and fault[:2] == (case.case_id, step.name) else 0
                request = TaskRequest(
                    case_id=case.case_id,
                    step=step,
                    recipe_version=plan.recipe_version,
                    simulated_failures=simulated_failures,
                    max_attempts=plan.config.max_attempts,
                    lanes=getattr(case, step.role) if step.role else (),
                    reference_id=plan.config.reference_id if step.name == "reference" else None,
                    simulated_purity=plan.config.simulated_purity if step.name == "purity" else None,
                    candidate_profile=candidate_profile,
                )
                name = f"case_{index}_{step.name}"
                task = FunctionTask(
                    run_demo_task, name=name,
                    input_spec=SpecInfo(
                        name="TaskInputs",
                        fields=[("request", TaskRequest), *((edge.source, TaskResult) for edge in step.inputs)],
                        bases=(BaseSpec,),
                    ),
                    output_spec=SpecInfo(name="TaskOutput", fields=[("out", TaskResult)], bases=(BaseSpec,)),
                    request=request,
                    **{edge.source: upstream[edge.source] for edge in step.inputs},
                )
                flow.add(task)
                upstream[step.name] = task.lzout.out
                outputs.append((name, task.lzout.out))

        flow.set_output(outputs)
        if plan.config.workers == 1:
            result = flow(plugin="serial")
        else:
            result = flow(plugin="cf", plugin_kwargs={"n_procs": plan.config.workers})
        return [getattr(result.output, name) for name, _ in outputs]
