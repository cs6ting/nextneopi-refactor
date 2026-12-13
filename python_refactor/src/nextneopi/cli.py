"""Command-line entry point for the local nextNEOpi workflow."""

import argparse
import csv
from datetime import datetime, timezone
from pathlib import Path
import sys
from uuid import uuid4

from yaml import YAMLError

from . import acceptance, candidate_filter, dna_workflow, native_pipeline, prediction_workflow, rna_workflow, run_comparison, upstream_checks
from .application import ExecutionError, encode_json, plan_document, read_json, resume_run, start_run
from .backends import Fault, PydraLocalBackend
from .config import load_config
from .models import ExecutionPlan
from .upstream_inputs import parse_batch
from .upstream_runner import launch as launch_upstream, resume as resume_upstream
from .workflows import build_plan


def parser() -> argparse.ArgumentParser:
    cli = argparse.ArgumentParser(description="nextNEOpi 本地工作流")
    commands = cli.add_subparsers(dest="command", required=True)

    for name, description in (
        ("validate", "检查配置、病例配对和输入文件"),
        ("plan", "输出含依赖和产物类型的工作流计划"),
        ("run", "运行解析后的工作流"),
    ):
        command = commands.add_parser(name, help=description)
        command.add_argument("--config", required=True, type=Path)
        if name == "run":
            command.add_argument("--run-id", help="运行目录名称，默认自动生成")
            command.add_argument("--fail", metavar="CASE/TASK", help="为指定任务注入模拟失败")
            command.add_argument("--fail-count", type=int, default=2, help="模拟失败次数，默认 2")

    status = commands.add_parser("status", help="查看最近一轮的执行结果")
    status.add_argument("run_dir", type=Path)
    status.add_argument("--json", action="store_true")

    resume = commands.add_parser("resume", help="使用同一配置和输入续跑，清除模拟失败")
    resume.add_argument("run_dir", type=Path)
    verify = commands.add_parser("verify", help="运行上游发布的测试或评价程序")
    verify.add_argument("--config", required=True, type=Path)
    verify.add_argument("--output", required=True, type=Path)
    compare = commands.add_parser("compare-upstream", help="比对同一官方样例在原版和新版运行中的分模块产物")
    for argument in ("manifest", "baseline", "actual", "output"):
        compare.add_argument(f"--{argument}", required=True, type=Path)
    native_dna = commands.add_parser("native-dna", help="用 Python 调度配对 FASTQ 从比对到重校准 BAM")
    dna_workflow.add_arguments(native_dna)
    native = commands.add_parser("native-run", help="直接用 Python 调度 DNA 或 DNA＋RNA 分析")
    native_pipeline.add_arguments(native)
    native_rna = commands.add_parser("native-rna", help="用 Python 调度变异表达量和 RNA 读段支持")
    rna_workflow.add_arguments(native_rna)
    native_prediction = commands.add_parser("native-predict", help="用 Python 调度每个 HLA 的 pVACseq 及候选合并")
    prediction_workflow.add_arguments(native_prediction)
    filter_candidates = commands.add_parser("filter-candidates", help="筛选和排序已打分的 pVACseq I 类候选表")
    candidate_filter.add_arguments(filter_candidates)
    for name, description in (
        ("upstream-inputs", "校验并整理上游 FASTQ 或 BAM 样本清单"),
        ("upstream-run", "在已配置的 Nextflow 环境执行原版 nextNEOpi"),
    ):
        command = commands.add_parser(name, help=description)
        command.add_argument("--manifest", type=Path, required=True)
        command.add_argument("--assay", choices=["wes", "wgs"], required=True)
        command.add_argument("--rna-protocol", choices=["standard", "tag3"], default="standard")
        command.add_argument("--capture-kit")
        command.add_argument("--output", type=Path, required=True)
        if name == "upstream-run":
            command.add_argument("--pipeline", type=Path, required=True)
            command.add_argument("--config", type=Path, required=True)
            command.add_argument("--nextflow", default="nextflow")
            command.add_argument("--profile", default="singularity")
            command.add_argument("--accept-license", action="store_true")
            command.add_argument("--disable-tcr", action="store_true")
            command.add_argument("--disable-cnvkit", action="store_true")
            command.add_argument("--full-output", action="store_true", help="同时保留作者流程支持的中间结果")
            migration = command.add_mutually_exclusive_group()
            migration.add_argument("--python-pvacseq", action="store_true", help="启用 Python 短肽生成和候选筛选")
            migration.add_argument("--python-workflow", action="store_true", help="启用统一入口的 Python 迁移模块")
    return cli


def requested_fault(args: argparse.Namespace, plan: ExecutionPlan) -> Fault | None:
    if args.fail is None:
        return None
    case_id, _, task = args.fail.partition("/")
    if case_id not in {case.case_id for case in plan.config.cases} or task not in {step.name for step in plan.steps}:
        raise ValueError("--fail 应指定计划中的 CASE/TASK")
    if args.fail_count < 1:
        raise ValueError("--fail-count 必须大于 0")
    return case_id, task, args.fail_count


def show_summary(summary: dict) -> None:
    print(f"{summary['run_id']} | 第 {summary['attempt']} 轮 | {summary['state']} | {summary.get('mode', 'demo').upper()}")
    for case in summary["cases"]:
        counts = "，".join(f"{state} {count}" for state, count in sorted(case["task_counts"].items()))
        print(f"  {case['case_id']} {case['state']}  ({counts})")
    if summary.get("error"):
        print(summary["error"])
    print(f"结果目录 {summary['attempt_dir']}")


def main(argv: list[str] | None = None) -> int:
    args = parser().parse_args(argv)
    try:
        if args.command in {"upstream-inputs", "upstream-run"}:
            batch = parse_batch(args.manifest, args.assay, args.rna_protocol, args.capture_kit)
            if args.command == "upstream-run":
                code = launch_upstream(batch, args.output, args.pipeline, args.config, args.nextflow,
                                       args.profile, args.accept_license, args.disable_tcr,
                                       python_pvacseq=args.python_pvacseq, python_workflow=args.python_workflow,
                                       disable_cnvkit=args.disable_cnvkit, full_output=args.full_output)
                print(f"运行记录 {args.output.resolve() / 'execution.json'}")
                return code
            output = args.output.resolve()
            output.mkdir(parents=True, exist_ok=False)
            sys.stdout.buffer.write(encode_json(batch.write(output)))
            return 0
        if args.command == "verify":
            report = upstream_checks.verify(args.config, args.output)
            sys.stdout.buffer.write(encode_json(report))
            return 4 if any(check["exit_code"] for check in report["checks"]) else 0

        if args.command == "compare-upstream":
            report = run_comparison.compare_runs(args.baseline, args.actual, args.manifest, args.output)
            print(f"{report['state']} | {args.output.resolve() / 'comparison.json'}")
            return 0 if report["state"] == "PASS" else 4

        if args.command == "native-run":
            try:
                report = native_pipeline.launch(args)
            except RuntimeError as error:
                raise ExecutionError(str(error)) from error
            if args.plan_only:
                sys.stdout.buffer.write(encode_json(report))
            else:
                print(f"{report['state']} | {args.output.resolve() / 'results/pipeline_info' / native_pipeline.RUN_STATUS}")
            return 0

        if args.command == "native-dna":
            batch = parse_batch(args.manifest, args.assay)
            try:
                report = dna_workflow.launch(args, batch)
            except RuntimeError as error:
                raise ExecutionError(str(error)) from error
            if args.plan_only:
                sys.stdout.buffer.write(encode_json(report))
            else:
                print(f"{report['state']} | {args.output.resolve() / 'dna-preparation.json'}")
            return 0

        if args.command == "native-rna":
            try:
                report = rna_workflow.launch(args)
            except RuntimeError as error:
                raise ExecutionError(str(error)) from error
            print(f"{report['state']} | {args.output.resolve() / 'rna-evidence.json'}")
            return 0

        if args.command == "native-predict":
            try:
                report = prediction_workflow.launch(args)
            except RuntimeError as error:
                raise ExecutionError(str(error)) from error
            summary = prediction_workflow.SPLICE_SUMMARY if args.splice_junctions else prediction_workflow.SUMMARY
            print(f"{report['state']} | {args.output.resolve() / summary}")
            return 0 if report["state"] == "SUCCEEDED" else 4

        if args.command == "filter-candidates":
            options = vars(args).copy()
            for field in ("command", "input", "output", "stage"):
                options.pop(field)
            count = candidate_filter.filter_table(args.input, args.output, args.stage, candidate_filter.Settings(**options))
            print(f"保留 {count} 条候选，已写入 {args.output}")
            return 0

        if args.command == "status":
            status_path = args.run_dir / "status.json"
            if not status_path.exists():
                native = next((args.run_dir / name for name in ("dna-preparation.json", "rna-evidence.json",
                                                                 "results/pipeline_info/" + native_pipeline.RUN_STATUS,
                                                                 "prediction-work/prediction-execution.json",
                                                                 prediction_workflow.SPLICE_SUMMARY,
                                                                 "splice-prediction-work/prediction-execution.json")
                               if (args.run_dir / name).is_file()), None)
                if native is not None:
                    report = read_json(native)
                    if args.json:
                        sys.stdout.buffer.write(encode_json(report))
                    else:
                        print(f"{args.run_dir.name} | {report['state']} | {native}")
                    return 0
                report = read_json(args.run_dir / "execution.json")
                if args.json:
                    sys.stdout.buffer.write(encode_json(report))
                else:
                    print(f"{args.run_dir.name} | {report['state']} | NEXTFLOW")
                    print(f"运行记录 {args.run_dir / 'execution.json'}")
                return 0
            summary = read_json(status_path)
            if args.json:
                sys.stdout.buffer.write(encode_json(summary))
            else:
                show_summary(summary)
            return 0

        backend = PydraLocalBackend()
        if args.command == "resume":
            run_dir = args.run_dir.resolve()
            if (run_dir / "execution.json").is_file():
                return resume_upstream(run_dir)
            metadata = read_json(run_dir / "run.json")
            if metadata.get("mode") == acceptance.MODE:
                summary = acceptance.resume(run_dir, metadata)
            else:
                summary = resume_run(backend, run_dir)
        elif acceptance.config_document(args.config).get("mode") == acceptance.MODE:
            plan = acceptance.build_plan(args.config)
            if args.command == "validate":
                print(f"固定参考病例验证通过，包含 {len(plan.tasks)} 项工具任务。")
                return 0
            if args.command == "plan":
                sys.stdout.buffer.write(encode_json(plan.document))
                return 0
            if args.fail is not None:
                raise ValueError("真实工具运行不支持模拟故障注入")
            summary = acceptance.start(plan, args.run_id or f"reference-{uuid4().hex[:8]}")
        else:
            plan = build_plan(load_config(args.config))
            if args.command == "validate":
                print(f"配置有效。{len(plan.config.cases)} 个配对病例，每例 {len(plan.steps)} 项演示任务。")
                return 0
            if args.command == "plan":
                sys.stdout.buffer.write(encode_json(plan_document(plan)))
                return 0
            run_id = args.run_id
            if run_id is None:
                timestamp = datetime.now(timezone.utc).strftime("%Y%m%d-%H%M%SZ")
                run_id = f"demo-{timestamp}-{uuid4().hex[:8]}"
            summary = start_run(backend, plan, run_id, requested_fault(args, plan))
        show_summary(summary)
        return {"SUCCEEDED": 0, "FAILED": 4, "PARTIAL_SUCCESS": 5}[summary["state"]]
    except (OSError, ValueError, YAMLError, csv.Error) as exc:
        print(f"输入或配置错误。{exc}", file=sys.stderr)
        return 2
    except ExecutionError as exc:
        print(f"执行错误。{exc}", file=sys.stderr)
        return 6
    except KeyboardInterrupt:
        print("运行已中断。", file=sys.stderr)
        return 130


if __name__ == "__main__":
    raise SystemExit(main())
