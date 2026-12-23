"""Read-only full workflow snapshot. Contains no case, path, job or result data.

Source: validation/20261216-acb2f72e-full67/review/coverage-full/tasks-67.tsv
Only task, stage and parents are copied. The extra display labels are for navigation.
"""

VERSION = "2026-12-16 · full67"

_STAGES = {
    "输入、质控与 DNA 比对": [
        ("reference", "参考文件", []),
        ("normal_DNA.reads", "正常 DNA 读段", []),
        ("normal_DNA.fastqc", "正常 DNA 原始质控", ["normal_DNA.reads"]),
        ("normal_DNA.trim", "正常 DNA 剪切", ["normal_DNA.reads"]),
        ("normal_DNA.trimmed.fastqc", "正常 DNA 剪切后质控", ["normal_DNA.trim"]),
        ("normal_DNA.dna", "正常 DNA 比对", ["reference", "normal_DNA.trim"]),
        ("normal_DNA.alignment_qc", "正常 DNA 比对质控", ["normal_DNA.dna"]),
        ("tumor_DNA.reads", "肿瘤 DNA 读段", []),
        ("tumor_DNA.fastqc", "肿瘤 DNA 原始质控", ["tumor_DNA.reads"]),
        ("tumor_DNA.trim", "肿瘤 DNA 剪切", ["tumor_DNA.reads"]),
        ("tumor_DNA.trimmed.fastqc", "肿瘤 DNA 剪切后质控", ["tumor_DNA.trim"]),
        ("tumor_DNA.dna", "肿瘤 DNA 比对", ["reference", "tumor_DNA.trim"]),
        ("tumor_DNA.alignment_qc", "肿瘤 DNA 比对质控", ["tumor_DNA.dna"]),
        ("tumor_RNA.reads", "肿瘤 RNA 读段", []),
        ("tumor_RNA.fastqc", "肿瘤 RNA 原始质控", ["tumor_RNA.reads"]),
        ("tumor_RNA.trim", "肿瘤 RNA 剪切", ["tumor_RNA.reads"]),
        ("tumor_RNA.trimmed.fastqc", "肿瘤 RNA 剪切后质控", ["tumor_RNA.trim"]),
    ],
    "重比对、变异与注释": [
        ("normal_DNA.realign", "正常 DNA 重比对", ["normal_DNA.dna"]),
        ("tumor_DNA.realign", "肿瘤 DNA 重比对", ["tumor_DNA.dna"]),
        ("manta", "Manta 结构变异", ["tumor_DNA.dna", "normal_DNA.dna"]),
        ("mutect2", "Mutect2 变异检测", ["tumor_DNA.dna", "normal_DNA.dna"]),
        ("strelka", "Strelka 变异检测", ["tumor_DNA.dna", "normal_DNA.dna", "manta"]),
        ("varscan", "VarScan 变异检测", ["tumor_DNA.realign", "normal_DNA.realign"]),
        ("consensus", "变异结果汇总", ["mutect2", "varscan", "strelka"]),
        ("germline", "胚系变异", ["normal_DNA.dna"]),
        ("vep", "共识变异注释", ["consensus"]),
        ("vep_pick", "注释选择", ["consensus"]),
        ("vep_tab_hc", "共识注释表", ["vep"]),
        ("vep_tab_mutect2", "Mutect2 注释表", ["mutect2"]),
        ("vep_tab_strelka", "Strelka 注释表", ["strelka"]),
        ("vep_tab_varscan", "VarScan 注释表", ["varscan"]),
        ("phasing", "变异定相", ["germline", "consensus", "tumor_DNA.realign"]),
    ],
    "拷贝数、纯度与 CCF": [
        ("ascat_inputs", "ASCAT 输入", ["tumor_DNA.realign", "normal_DNA.realign"]),
        ("ascat_corrected", "ASCAT 校正", ["ascat_inputs"]),
        ("ascat_segmented", "ASCAT 分段", ["ascat_corrected"]),
        ("ascat", "ASCAT 拷贝数", ["ascat_segmented"]),
        ("sequenza", "Sequenza 拷贝数", ["tumor_DNA.realign", "normal_DNA.realign"]),
        ("purity", "肿瘤纯度", ["ascat", "sequenza"]),
        ("ccf", "癌细胞比例", ["purity", "vep"]),
    ],
    "HLA、RNA、融合与 MiXCR": [
        ("hla_extract", "HLA 读段提取", ["tumor_DNA.dna"]),
        ("hla_dna", "DNA 分型", ["hla_extract"]),
        ("hla_rna", "RNA 分型", ["tumor_RNA.trim"]),
        ("hla_hd_dna", "HLA-HD 分型", ["hla_extract"]),
        ("hla", "HLA 分型汇总", ["hla_dna", "hla_rna", "hla_hd_dna"]),
        ("rna_chimeric", "RNA 嵌合比对", ["tumor_RNA.trim"]),
        ("rna_expression_alignment", "表达量比对", ["tumor_RNA.trim"]),
        ("rna_expression", "RNA 表达量", ["rna_expression_alignment"]),
        ("expression_table", "表达量汇总表", ["rna_expression"]),
        ("arriba_native_evidence", "融合事件证据", ["rna_chimeric", "manta"]),
        ("fusion_reports", "融合事件报告", ["arriba_native_evidence", "hla", "rna_expression"]),
        ("fusion_I_filtered", "融合候选 I 类 · 已过滤", ["fusion_reports"]),
        ("fusion_I_unfiltered", "融合候选 I 类 · 未过滤", ["fusion_reports"]),
        ("fusion_II_filtered", "融合候选 II 类 · 已过滤", ["fusion_reports"]),
        ("fusion_II_unfiltered", "融合候选 II 类 · 未过滤", ["fusion_reports"]),
        ("normal_DNA.mixcr", "正常 DNA 免疫组库", ["normal_DNA.trim"]),
        ("tumor_DNA.mixcr", "肿瘤 DNA 免疫组库", ["tumor_DNA.trim"]),
        ("tumor_RNA.mixcr", "肿瘤 RNA 免疫组库", ["tumor_RNA.trim"]),
    ],
    "候选预测与剪接": [
        ("rna_evidence", "RNA 支持证据", ["vep_pick", "rna_expression"]),
        ("regtools", "剪接位点", ["rna_expression_alignment", "phasing"]),
        ("pvacseq", "常规候选预测", ["vep_pick", "hla", "purity", "phasing", "rna_evidence"]),
        ("pvacsplice", "剪接候选预测", ["regtools", "rna_evidence", "purity", "hla"]),
        ("mixmhc_canonical", "常规候选 MixMHC", ["hla_hd_dna", "rna_evidence", "phasing"]),
        ("mixmhc_splicing", "剪接候选 MixMHC", ["hla_hd_dna", "rna_evidence", "regtools"]),
    ],
    "蛋白匹配、TMB 与报告": [
        ("protein_matches", "蛋白匹配", [
            "ccf", "pvacseq", "pvacsplice",
            "fusion_I_filtered", "fusion_I_unfiltered", "fusion_II_filtered",
            "fusion_II_unfiltered",
        ]),
        ("immunogenicity", "免疫原性", ["pvacseq"]),
        ("sample_report", "样本报告", ["ccf", "pvacseq", "vep"]),
        ("multiqc", "质控汇总", [
            "tumor_DNA.fastqc", "tumor_DNA.trim", "tumor_DNA.trimmed.fastqc",
            "tumor_DNA.alignment_qc", "normal_DNA.fastqc", "normal_DNA.trim",
            "normal_DNA.trimmed.fastqc", "normal_DNA.alignment_qc", "tumor_RNA.fastqc",
            "tumor_RNA.trim", "tumor_RNA.trimmed.fastqc",
        ]),
    ],
}


def workflow_map() -> dict:
    return {
        "version": VERSION,
        "tasks": [{"id": key, "label": label, "stage": stage, "parents": list(parents)}
                  for stage, tasks in _STAGES.items() for key, label, parents in tasks],
    }
