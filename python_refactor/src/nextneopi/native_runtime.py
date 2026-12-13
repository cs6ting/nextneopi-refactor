"""Tool and resource bindings for the Python-only workflow."""

from dataclasses import dataclass
import json
import os
from pathlib import Path
import subprocess

import yaml

from .optitype_reference import discover_optitype_assets


REFERENCE = "references/hg38/gdc/GRCh38.d1.vd1"
GATK_BUNDLE = "databases/GATKresourceBundle"
PATHS = {
    "fasta": f"{REFERENCE}/fasta/GRCh38.d1.vd1.fa",
    "bwa_index": f"{REFERENCE}/index/bwa/GRCh38.d1.vd1.fa",
    "dbsnp": f"{GATK_BUNDLE}/Homo_sapiens_assembly38.dbsnp138.vcf",
    "known_indels": f"{GATK_BUNDLE}/Homo_sapiens_assembly38.known_indels.vcf",
    "mills": f"{GATK_BUNDLE}/Mills_and_1000G_gold_standard.indels.hg38.vcf",
    "common_sites": f"{GATK_BUNDLE}/Mutect2/GetPileupSummaries/small_exac_common_3.hg38.vcf",
    "germline_sites": f"{GATK_BUNDLE}/Mutect2/gnomAD/af-only-gnomad.hg38.vcf.gz",
    "hc_snps": f"{GATK_BUNDLE}/1000G_phase1.snps.high_confidence.hg38.vcf.gz",
    "hapmap": f"{GATK_BUNDLE}/hapmap_3.3.hg38.vcf.gz",
    "gtf": "references/hg38/annotation/gencode.v47.primary_assembly.annotation.gtf",
    "gene_models": "references/hg38/annotation/hg38_GENCODE_V47.bed",
    "exons": "references/hg38/annotation/gencode.v47.primary_assembly.annotation.exon_merged.bed",
    "vep_cache": "databases/vep_cache",
    "star": f"{REFERENCE}/index/star",
    "hla_dna": "references/yara/hla_reference_dna",
    "hla_rna": "references/yara/hla_reference_rna",
    "blast_db": "references/blast/hs_refseq_uniprot",
    "chromosomes": f"{REFERENCE}/fasta/chromosomes",
    "chrom_sizes": f"{REFERENCE}/fasta/hg38.len",
    "sequenza_gc": "references/Sequenza/GRCh38.d1.vd1.gc50Base_3.0.txt.gz",
}
KITS = {
    "sureSelectV6": ("Agilent", "S07604514_Regions.bed", "S07604514_Covered.bed"),
    "sureSelectV7": ("Agilent", "S31285117_Regions.bed", "S31285117_Covered.bed"),
    "Twist": ("Twist", "Twist_ComprehensiveExome_targets_hg38.bed", "Twist_ComprehensiveExome_baits_hg38.bed"),
}


@dataclass(frozen=True)
class Runtime:
    bundle: Path
    paths: dict[str, Path]
    prefixes: dict[str, list[str]]
    options: dict
    threads: int
    memory: int
    scatter: int

    def path(self, name: str) -> Path:
        return self.paths[name]

    def resource_engine(self, tool: str, *python_resources: str) -> str:
        default = "python" if any(name in self.paths for name in python_resources) else tool
        return self.options.get(f"{tool}_engine", default)

    def run(self, group: str, *arguments, cwd: Path, output: Path | None = None, stdin: Path | None = None,
            environment: dict | None = None) -> None:
        cwd.mkdir(parents=True, exist_ok=True)
        if output is not None:
            output.parent.mkdir(parents=True, exist_ok=True)
        command = [*self.prefixes.get(group, []), *(str(value) for value in arguments)]
        env = {**os.environ, **(environment or {})}
        code_root = str(Path(__file__).resolve().parents[1])
        env["PYTHONPATH"] = os.pathsep.join(filter(None, (code_root, env.get("PYTHONPATH"))))
        if self.prefixes.get(group):
            env["APPTAINERENV_PYTHONPATH"] = env["PYTHONPATH"]
            if "NEXTNEOPI_EXPECTED_SOURCE_SHA256" in env:
                env["APPTAINERENV_PYTHONNOUSERSITE"] = "1"
                env["APPTAINERENV_PYTHONSAFEPATH"] = "1"
        with (cwd / "tools.log").open("ab") as log:
            log.write((json.dumps(command) + "\n").encode())
            log.flush()
            source = stdin.open("rb") if stdin else None
            destination = output.open("wb") if output else log
            try:
                result = subprocess.run(command, cwd=cwd, env=env, stdin=source,
                                        stdout=destination, stderr=log, check=False)
            finally:
                if source is not None:
                    source.close()
                if destination is not log:
                    destination.close()
            if result.returncode:
                raise RuntimeError(f"{arguments[0]} exited with {result.returncode}. See {log.name}")

    def python(self, group: str, module: str, *arguments, **kwargs) -> None:
        self.run(group, "python", "-m", f"nextneopi.{module}", *arguments, **kwargs)

    def author_script(self, name: str, *arguments, **kwargs) -> None:
        directory = self.paths.get("tool_scripts")
        if directory is None and "sequenza_script" in self.paths:
            directory = self.path("sequenza_script").parent
        script = directory / name if directory is not None else None
        if script is not None and script.is_file():
            interpreter = {".R": "Rscript", ".py": "python"}[script.suffix]
            self.run("dna", interpreter, script, *arguments, **kwargs)
        else:
            self.run("dna", name, *arguments, **kwargs)

    def dna_command(self, log: Path, command: list[str], cwd: Path) -> None:
        self.run("dna", "python", *command[1:], cwd=cwd)


def load_runtime(config: Path, assay: str, capture_kit: str | None) -> Runtime:
    settings = yaml.safe_load(config.read_text())
    permitted = {"bundle", "paths", "prefixes", "options", "threads", "memory", "scatter"}
    if not isinstance(settings, dict) or not settings.keys() <= permitted or "bundle" not in settings:
        raise ValueError("Native config requires bundle and supports paths, prefixes, options, threads, memory and scatter")

    def locate(value: str) -> Path:
        if not isinstance(value, str) or not value.strip():
            raise ValueError("Resource paths must be non-empty strings")
        return (config.parent / value).absolute()

    bundle = locate(settings["bundle"])
    settings_paths = settings.get("paths", {})
    if not isinstance(settings_paths, dict):
        raise ValueError("paths must be a mapping")
    paths = {key: bundle / relative for key, relative in PATHS.items()}
    group = assay.upper()
    paths.update({f"ascat_{key}": bundle / f"references/ASCAT/{group}" / value for key, value in {
        "alleles": "G1000_allelesAll_hg38", "loci": "G1000_lociAll_hg38",
        "gc": "GC_G1000_hg38.txt", "rt": "RT_G1000_hg38.txt",
    }.items()})
    if capture_kit in KITS:
        company, regions, baits = KITS[capture_kit]
        capture = bundle / "ExomeCaptureKits" / company / "hg38"
        paths.update(targets=capture / regions, baits=capture / baits)
    paths.update({name: locate(value) for name, value in settings_paths.items()})
    paths.update(discover_optitype_assets(bundle, paths))
    if "fasta" in settings_paths and "bwa_index" not in settings_paths:
        paths["bwa_index"] = paths["fasta"]
    release = paths["vep_cache"]
    if not (release / "info.txt").is_file():
        release /= "homo_sapiens/113_GRCh38"
    release_fasta = release / "Homo_sapiens.GRCh38.dna.toplevel.fa.gz"
    paths.setdefault("vep_fasta", release_fasta if release_fasta.is_file() else paths["fasta"])
    if assay == "wes" and not paths.get("targets"):
        raise ValueError("Supply a WES capture kit or paths.targets")
    threads, memory, scatter = (settings.get(key, default) for key, default in (("threads", 8), ("memory", 64), ("scatter", 20)))
    if any(type(n) is not int or n < 1 for n in (threads, memory, scatter)):
        raise ValueError("threads, memory and scatter must be positive integers")
    prefixes = settings.get("prefixes", {})
    if not isinstance(prefixes, dict) or any(
        not isinstance(command, list) or any(not isinstance(item, str) for item in command)
        for command in prefixes.values()
    ):
        raise ValueError("Tool prefixes must be argument lists")
    options = settings.get("options", {})
    if not isinstance(options, dict):
        raise ValueError("options must be a mapping")
    flags = options.get("fastp_flags")
    if flags is not None and options.get("fastp_engine", "python") == "python":
        if not isinstance(flags, list) or any(not isinstance(flag, str) for flag in flags):
            raise ValueError("options.fastp_flags must be an argument list")
        flags = list(flags)
        for index, flag in enumerate(flags):
            if flag == "--":
                break
            if flag == "--adapter_fasta" and index + 1 < len(flags):
                adapter = locate(flags[index + 1])
                flags[index + 1] = str(adapter)
                paths["fastp_adapter_fasta"] = adapter
            elif flag.startswith("--adapter_fasta="):
                adapter = locate(flag.partition("=")[2])
                flags[index] = f"--adapter_fasta={adapter}"
                paths["fastp_adapter_fasta"] = adapter
        options = {**options, "fastp_flags": flags}
    return Runtime(bundle, paths, prefixes, options, threads, memory, scatter)
