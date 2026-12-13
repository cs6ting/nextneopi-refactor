"""The paired WES DNA recipe. Method names describe planned adapters."""

from .models import Edge, ExecutionPlan, RunConfig, Step

RECIPE_VERSION = "0.1.0"


def wes_dna_canonical() -> tuple[Step, ...]:
    reference = Edge("reference", "ReferenceBundleRef")
    intervals = Edge("intervals", "CallableIntervalPlan")
    steps = [
        Step("reference", "IF-REF-001", "reference bundle", reference.kind),
        Step("intervals", "IF-REF-002", "WES target intervals", intervals.kind, (reference,)),
    ]
    for role in ("tumor", "normal"):
        reads = Edge(f"reads_{role}", "CanonicalReadSet")
        aligned = Edge(f"align_{role}", "AlignedBam")
        marked = Edge(f"markdup_{role}", "DuplicateMarkedBam")
        shards = tuple(Edge(f"bqsr_{role}_{shard}", "RecalibratedBamShard") for shard in (1, 2))
        steps.extend((
            Step(reads.source, "IF-READ-001", "FASTQ materializer", reads.kind, role=role),
            Step(f"qc_{role}", "IF-QC-001", "FastQC", "ReadQcMetrics", (reads,)),
            Step(aligned.source, "IF-ALN-001", "BWA-MEM", aligned.kind, (reads, reference)),
            Step(marked.source, "IF-ALN-002", "GATK/Picard/sambamba", marked.kind, (aligned,)),
            Step(shards[0].source, "IF-ALN-003", "GATK BQSR shard", shards[0].kind,
                 (marked, intervals, reference), shard=1),
            Step(shards[1].source, "IF-ALN-003", "GATK BQSR shard", shards[1].kind,
                 (marked, intervals, reference), shard=2),
            Step(f"bqsr_{role}", "IF-ALN-003", "GATK BQSR gather", "RecalibratedBam", shards),
        ))

    tumor = Edge("bqsr_tumor", "RecalibratedBam")
    normal = Edge("bqsr_normal", "RecalibratedBam")
    for caller in ("mutect2", "varscan2"):
        native = Edge(caller, "NativeSomaticCallset")
        steps.extend((
            Step(caller, "IF-VAR-001", caller, native.kind, (tumor, normal, reference, intervals)),
            Step(f"normalize_{caller}", "IF-VAR-003", "variant normalization",
                 "CanonicalSomaticCallset", (native, reference)),
        ))

    consensus = Edge("consensus", "ConsensusSomaticCallset")
    germline = Edge("germline", "GermlineContextCallset")
    annotated = Edge("annotate", "AnnotatedSomaticCallset")
    phase = Edge("phase", "PhaseContext")
    hla_evidence = Edge("hla_evidence", "HlaEvidence")
    hla_calls = Edge("hla_calls", "HlaCallset")
    hla = Edge("hla_resolve", "ResolvedHlaGenotype")
    purity = Edge("purity", "PurityPloidyResult")
    candidates = Edge("predict", "NeoantigenTable")
    steps.extend((
        Step(consensus.source, "IF-VAR-004", "primary-confirmed consensus", consensus.kind, (
            Edge("normalize_mutect2", "CanonicalSomaticCallset"),
            Edge("normalize_varscan2", "CanonicalSomaticCallset"),
        )),
        Step(germline.source, "IF-VAR-005", "GATK normal germline context",
             germline.kind, (normal, reference, intervals)),
        Step(annotated.source, "IF-ANN-001", "VEP", annotated.kind, (consensus, germline, reference)),
        Step(phase.source, "IF-PHS-001", "read-backed phasing", phase.kind,
             (annotated, germline, tumor, reference)),
        Step(hla_evidence.source, "IF-HLA-001", "DNA HLA evidence", hla_evidence.kind, (
            Edge("markdup_tumor", "DuplicateMarkedBam"),
            reference,
        )),
        Step(hla_calls.source, "IF-HLA-002", "OptiType/HLA-HD", hla_calls.kind, (hla_evidence,)),
        Step(hla.source, "IF-HLA-003", "HLA resolution", hla.kind, (hla_calls,)),
        Step(purity.source, "IF-PUR-001", "configured purity", purity.kind),
        Step(candidates.source, "IF-NEO-001", "pVACseq", candidates.kind,
             (annotated, phase, hla, purity, reference)),
        Step("report", "IF-RPT-002", "canonical candidate report", "ScientificReportBundle", (
            candidates, Edge("qc_tumor", "ReadQcMetrics"), Edge("qc_normal", "ReadQcMetrics"),
        )),
    ))
    return tuple(steps)


def build_plan(config: RunConfig) -> ExecutionPlan:
    steps = wes_dna_canonical()
    output_kinds: dict[str, str] = {}
    for step in steps:
        if step.name in output_kinds:
            raise ValueError(f"工作流包含重复任务 {step.name}")
        for edge in step.inputs:
            if output_kinds.get(edge.source) != edge.kind:
                raise ValueError(f"{step.name} 的上游 {edge.source} 应产生 {edge.kind}")
        output_kinds[step.name] = step.output_kind
    return ExecutionPlan(config, RECIPE_VERSION, steps)
