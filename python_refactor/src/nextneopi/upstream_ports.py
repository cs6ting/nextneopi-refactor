"""Bindings for Python tasks at nextNEOpi 9f34698's tool boundaries."""

from pathlib import Path
import re
from textwrap import dedent, indent


PYTHON = 'PYTHONPATH="${pythonPvacseq}" python -m nextneopi.'
RUNTIME_INPUT = 'path pythonPvacseq from Channel.value(file(\'{runtime}\'))'
BASE_ARGS = '--threads ${task.cpus} --memory ${task.memory.toGiga()} --tmp "${tmpDir}"'
PURITY_MAP = "purity_estimate = Ascat_out_Clonality_ch0.join(Sequenza_out_Clonality_ch0, by: [0])"
PURITY_SPLIT = "(purity_estimate_ch0, purity_estimate) = purity_estimate.into(2)"
PVAC_PROCESS = "process 'pVACseq' {"
PVAC_SPLIT = "(pVACseq_out_concat_ch0, pVACseq_out_concat_ch1, pVACseq_out_concat_ch2) = pVACseq_out_concat.into(3)"
DNA_ALIGN_PROCESSES = ("make_uBAM", "Bwa", "merge_uBAM_BAM", "MarkDuplicates")
DNA_RECAL_PROCESSES = ("scatterBaseRecalGATK4", "gatherGATK4scsatteredBQSRtables",
                       "scatterGATK4applyBQSRS", "GatherRecalBamFiles")
DNA_ALIGN_END = "// prepare channel for mhc_extract"
DNA_RECAL_END = "// GetPileupSummaries (GATK4)"


def runtime_binding(runtime: Path) -> str:
    quote_path = str(runtime).replace("\\", "\\\\").replace("'", "\\'")
    return RUNTIME_INPUT.format(runtime=quote_path)

# For these tasks the surrounding Nextflow input/output and naming rules are
# unchanged. Only the shell block that invokes the tools is replaced.
DNA_BLOCKS = {
    **{
        f"process '{process}' {{": {"BedToIntervalList ": (
            f'dna_steps bed-to-intervals --bed "${{{kind}Bed}}" --dictionary "$RefDict" '
            f'--output "${{{kind}Bed.baseName}}.interval_list" --memory ${{task.memory.toGiga()}}'
        )}
        for process, kind in (("RegionsBedToIntervalList", "Regions"), ("BaitsBedToIntervalList", "Baits"))
    },
    "process 'preprocessIntervalList' {": {
        "PreprocessIntervals ": 'dna_steps prepare-intervals --reference "$RefFasta" --wes-intervals "${interval_list}" '
                                '--padding ${padding} --memory ${task.memory.toGiga()} --output "${outFileName}"',
        "ScatterIntervalsByNs ": 'dna_steps prepare-intervals --reference "$RefFasta" --padding 0 '
                                  '--memory ${task.memory.toGiga()} --output "${outFileName}"',
    },
    "process 'SplitIntervals' {": {"gatk SplitIntervals ": (
        'dna_steps split-intervals --tmp "${tmpDir}" --reference "${RefFasta}" '
        '--scatter "${x}" --intervals "${IntervalsList}" --output "${IntervalName}"'
    )},
    "process 'mkCombinedVCF' {": {"SelectVariants ": (
        f'dna_steps prepare-phasing-input {BASE_ARGS} --sample "${{meta.sampleName}}" --somatic "${{tumorVCF[0]}}" '
        '--germline "${germlineVCF[0]}" --reference "${RefFasta}" --output "${meta.sampleName}_tumor_germline_combined_sorted.vcf.gz"'
    )},
}


def patch_process(script: str, marker: str, runtime: Path, commands: dict[str, str], *, whole_block=False) -> str:
    matches = list(re.finditer(rf"^([ \t]*){re.escape(marker)}[ \t]*$", script, re.MULTILINE))
    if len(matches) != 1:
        raise ValueError(f"当前上游脚本缺少可识别的 {marker.removesuffix(' {')} 入口")
    process = matches[0]
    closing = re.compile(rf"^{re.escape(process[1])}\}}[ \t]*$", re.MULTILINE).search(script, process.end())
    if closing is None:
        raise ValueError(f"{marker.removesuffix(' {')} 缺少结束标记")
    block = script[process.start():closing.start()]
    inputs = list(re.finditer(r"^([ \t]+)input:\n", block, re.MULTILINE))
    if len(inputs) != 1:
        raise ValueError(f"{marker.removesuffix(' {')} 缺少可识别的输入声明")
    input_end = inputs[0].end()
    binding = inputs[0][1] + runtime_binding(runtime) + "\n"
    block = block[:input_end] + binding + block[input_end:]
    for entry, replacement in commands.items():
        if whole_block:
            sections = [match for match in re.finditer(
                r'^([ \t]+)"""[ \t]*\n(.*?)^\1"""[ \t]*$', block, re.MULTILINE | re.DOTALL,
            ) if entry in match[2]]
            if len(sections) == 1:
                section = sections[0]
                block = block[:section.start(2)] + section[1] + PYTHON + replacement + "\n" + block[section.end(2):]
                continue
        elif block.count(entry) == 1:
            block = block.replace(entry, replacement, 1)
            continue
        raise ValueError(f"{marker.removesuffix(' {')} 的原版命令与 Python 模块不匹配")
    return script[:process.start()] + block + script[closing.start():]


def port_dna_workflow(script: str, runtime: Path) -> str:
    # Keep the Bwa process name for the author's container and resource profile.
    align_start, align_end = dna_region(script, DNA_ALIGN_PROCESSES, DNA_ALIGN_END)
    recal_start, recal_end = dna_region(script, DNA_RECAL_PROCESSES, DNA_RECAL_END)
    block = '''dna_intervals = SplitIntervals_out_scatterBaseRecalTumorGATK4_ch.map { paths -> [paths] }

process 'Bwa' {
    label 'nextNEOpiENV'
    tag "$meta.sampleName : $meta.sampleType"

    publishDir "$params.outputDir/analyses/${meta.sampleName}/", mode: publishDirMode,
        saveAs: { filename ->
            if (!params.fullOutput && (filename.endsWith("_aligned_uBAM_merged.bam") || filename.endsWith("_bqsr.table"))) {
                return null
            }
            return filename
        }

    input:
    tuple val(meta), path(reads), path(intervals) from reads_BAM_ch.combine(dna_intervals)
    tuple path(RefFasta), path(RefIdx), path(RefDict), path(BwaRef) from Channel.value(
        [reference.RefFasta, reference.RefIdx, reference.RefDict, reference.BwaRef])
    tuple path(MillsGold), path(MillsGoldIdx), path(DBSNP), path(DBSNPIdx), path(KnownIndels), path(KnownIndelsIdx) from Channel.value(
        [database.MillsGold, database.MillsGoldIdx, database.DBSNP, database.DBSNPIdx, database.KnownIndels, database.KnownIndelsIdx])
    val (nextNEOpiENV_setup) from nextNEOpiENV_setup_ch0
    @RUNTIME@

    output:
    tuple val(meta), path(marked) into (MarkDuplicates_out_ch0, MarkDuplicates_out_ch3, MarkDuplicates_out_ch4)
    tuple val(meta), path(recalibrated) into (
        BaseRecalGATK4_out_ch0, BaseRecalGATK4_out_ch1, GatherRecalBamFiles_out_IndelRealignerIntervals_ch0)
    path("${stem}_dna_preparation.json")
    path("01_preprocessing/${stem}_unaligned.bam")
    path("02_alignments/${stem}_aligned.bam")
    path("02_alignments/${stem}_aligned_uBAM_merged.bam")
    path("03_baserecalibration/${stem}_bqsr.table")

    script:
    stem = meta.sampleName + "_" + meta.sampleType
    marked = ["02_alignments/" + stem + "_aligned_sort_mkdp.bam",
              "02_alignments/" + stem + "_aligned_sort_mkdp.bai"]
    recalibrated = ["03_baserecalibration/" + stem + "_recalibrated.bam",
                    "03_baserecalibration/" + stem + "_recalibrated.bam.bai"]
    def dna_reads = reads instanceof List ? reads : [reads]
    def shards = intervals instanceof List ? intervals : [intervals]
    def dna_read_args = '"' + dna_reads.join('" "') + '"'
    def interval_args = '"' + shards.join('" "') + '"'
    """
    @PYTHON@dna_workflow --case "${meta.sampleName}" --role "${meta.sampleType}" --reads ${dna_read_args} \\
        --reference "${RefFasta}" --intervals ${interval_args} --known-sites "${DBSNP}" "${KnownIndels}" "${MillsGold}" \\
        --threads ${task.cpus} --memory ${task.memory.toGiga()} --max-records ${params.maxRecordsInRam} \\
        --merge-records ${params.maxRecordsInRamMerge} --hash-size ${params.SB_hash_table_size} \\
        --overflow-size ${params.SB_overflow_list_size} --buffer-size ${params.SB_io_buffer_size}
    """
}

'''
    block = block.replace("@RUNTIME@", runtime_binding(runtime)).replace("@PYTHON@", PYTHON)
    return script[:align_start] + block + script[align_end:recal_start] + script[recal_end:]


def dna_region(script: str, processes: tuple[str, ...], end_marker: str) -> tuple[int, int]:
    markers = [f"process '{name}' {{" for name in processes]
    if any(script.count(marker) != 1 for marker in (*markers, end_marker)):
        raise ValueError("The pinned upstream DNA processes do not match the Python workflow")
    positions = [script.index(marker) for marker in (*markers, end_marker)]
    if sorted(positions) != positions:
        raise ValueError("The pinned upstream DNA processes are out of order")
    return positions[0], positions[-1]


def port_purity(script: str, runtime: Path) -> str:
    if script.count(PURITY_MAP) != 1 or script.count(PURITY_SPLIT) != 1:
        raise ValueError("当前上游脚本的纯度选择入口与 Python 模块不匹配")
    start = script.index(PURITY_MAP)
    end = script.index(PURITY_SPLIT, start)
    block = '''process choose_tumor_purity {
    label 'nextNEOpiENV'
    tag "${meta.sampleName}"

    input:
    tuple val(meta), val(ascat_segments), path(ascat_purity), val(sequenza_segments), path(sequenza_purity) from Ascat_out_Clonality_ch0.join(Sequenza_out_Clonality_ch0, by: [0])
    @RUNTIME@

    output:
    tuple val(meta), stdout into selected_purity

    script:
    def prefer = params.use_sequenza_cnvs ? '--prefer-sequenza' : ''
    """
    @PYTHON@scientific_steps choose-purity --ascat "${ascat_purity}" --sequenza "${sequenza_purity}" ${prefer}
    """
}

purity_estimate = selected_purity.map { meta, purity -> [ meta, purity.trim() ] }

'''
    return script[:start] + block.replace("@RUNTIME@", runtime_binding(runtime)).replace("@PYTHON@", PYTHON) + script[end:]


def port_rna_evidence(script: str, runtime: Path) -> str:
    marker = "process gene_annotator {"
    script = patch_process(script, marker, runtime, {
        "vcf-expression-annotator ":
            'rna_workflow --case "${meta.sampleName}" --vcf "${vep_somatic_vcf_gz[0]}" --tpm "${final_tpm}" '
            '--reference "${RefFasta}" --rna-bam "${RNA_bam[0]}" --output .',
    }, whole_block=True)
    start = script.index(marker)
    finish = script.index("\n}", start)
    block = script[start:finish]
    publish = ('    publishDir "$params.outputDir/analyses/${meta.sampleName}/04_expression/python_evidence",\n'
               '        mode: publishDirMode, pattern: "*evidence.json"\n\n')
    if "\n    output:\n" not in block:
        raise ValueError("The RNA evidence process must declare its original VCF output")
    block = block.replace("    input:\n", publish + "    input:\n", 1)
    block = block.replace("    script:\n", '    path("*evidence.json")\n\n    script:\n', 1)
    return script[:start] + block + script[finish:]


def port_prediction_workflow(script: str, runtime: Path, *, splice: bool = False) -> str:
    name = "pVACsplice" if splice else "pVACseq"
    prefix = name.lower()
    marker = "    process pVACsplice {" if splice else PVAC_PROCESS
    closing = "\n}\n\n\nadd_CCF_ch" if splice else PVAC_SPLIT
    padding = "    " if splice else ""
    channel = "hlas_ch1" if splice else "hlas_ch0"
    summary = "splice-prediction-summary.json" if splice else "prediction-summary.json"
    start = script.index(marker)
    end = script.index(closing, start)
    original = dedent(script[start:end])
    block = original[:original.index(f"    {prefix}_class_I_out = ")]
    changes = {
        "        val(hla_types),": "        path(hla_file),",
        f".combine({channel}.splitText(), by: 0)": f".combine({channel}, by: 0)",
        "    input:\n": (
            f'    publishDir "$params.outputDir/analyses/${{meta.sampleName}}/12_{name}/", mode: publishDirMode\n\n'
            "    input:\n    " + runtime_binding(runtime) + "\n"
        ),
        "    script:\n": f'    path("{summary}")\n\n    script:\n',
    }
    if not splice:
        changes['"-p " + vep_phased_vcf_gz[0]'] = '"--phased-vcf " + vep_phased_vcf_gz[0]'
    for source, replacement in changes.items():
        if block.count(source) != 1:
            raise ValueError(f"The pinned {name} process is missing {source!r}")
        block = block.replace(source, replacement, 1)
    block = re.sub(r"^    def hla_type = .*\n", "", block, flags=re.MULTILINE)
    for mhc in ("Class_I", "Class_II"):
        destination = f"MHC_{mhc}"
        block += (
            f'    {prefix}_{mhc.replace("Class", "class")}_out = [ "{destination}/" + meta.sampleName + "_{destination}_filtered.tsv",\n'
            f'                            "{destination}/" + meta.sampleName + "_{destination}_all_epitopes.tsv"]\n'
        )
    mode = '--splice-junctions "${splice_junctions}" --reference "${RefFasta}" --gtf "${AnnoFile}"' if splice else '${phased_vcf_opt}'
    splice_options = ' ${params.pVACsplice_extopts}' if splice else ""
    output_prefix = "pvacsplice_" if splice else ""
    block += (
        '\n'
        '    """\n'
        f'    {PYTHON}prediction_workflow --case "${{meta.sampleName}}" --vcf "${{anno_vcf[0]}}" '
        f'--hla-file "${{hla_file}}" --algorithms "${{params.epitope_prediction_tools}}" --output . {mode} -- '
        '--iedb-install-directory /opt/iedb -t ${task.cpus} -e1 ${params.mhci_epitope_len} '
        '-e2 ${params.mhcii_epitope_len} --normal-sample-name ${meta.sampleName}_normal '
        f'--tumor-purity ${{tumor_purity}} ${{NetChop}} ${{NetMHCstab}} ${{filter_set}}{splice_options}\n'
        '    """\n'
        '}\n\n'
        f'{name}_out_concat = {output_prefix}mhcI_out_f.mix({output_prefix}mhcII_out_f)\n\n'
    )
    return script[:start] + indent(block, padding) + script[end:]


def port_additional_steps(script: str, runtime: Path) -> str:
    for process, commands in DNA_BLOCKS.items():
        script = patch_process(script, process, runtime, commands, whole_block=True)
    script = patch_process(script, "process 'mkHCsomaticVCF' {", runtime, {
        "make_hc_vcf.py ": PYTHON + "decision_steps consensus ",
    })
    script = patch_process(script, "process get_vhla {", runtime, {
        "HLA_parser.py ": PYTHON + "decision_steps resolve-hla ",
    })
    script = patch_process(script, "process 'Clonality' {", runtime, {
        'Rscript \\\\\n            ${baseDir}/bin/CCF.R \\\\\n            ${meta.sampleName}_segments_CCF_input.txt \\\\\n            ${meta.sampleName}_CCFest.tsv':
            PYTHON + 'scientific_steps ccf "${meta.sampleName}_segments_CCF_input.txt" "${meta.sampleName}_CCFest.tsv"',
    })
    for process in ("MutationalBurden", "MutationalBurdenCoding"):
        script = patch_process(script, f"process '{process}' {{", runtime, {
            "mutationalLoad.py ": PYTHON + "mutational_burden ",
        })
    script = patch_process(script, "process add_XS_tag {", runtime, {
        'awk -v strType=2 -f ${add_XS_awk}': PYTHON + 'scientific_steps tag-splice-strand --matching-mate 2',
    })
    script = patch_process(script, "process infer_experiment {", runtime, {
        "parse_infer_experiment.py ": PYTHON + "scientific_steps infer-splice-strand ",
    })
    script = port_rna_evidence(script, runtime)
    script = port_purity(script, runtime)
    script = patch_process(script, "process csin {", runtime, {
        "CSiN.py ": PYTHON + "scientific_steps csin ",
    })
    script = patch_process(script, "process make_epitopes_fasta {", runtime, {
        "make_peptide_fasta.py ": PYTHON + "protein_evidence make-queries ",
    })
    script = patch_process(script, "process add_blast_hits {", runtime, {
        "parse_blast_result.py ": PYTHON + "protein_evidence attach-matches ",
    })
    return patch_process(script, "process collectSampleInfo {", runtime, {
        "mkSampleInfo.py ": PYTHON + "scientific_steps sample-report ",
    })
