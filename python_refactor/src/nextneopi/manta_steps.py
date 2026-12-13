"""Run native Manta candidate, scoring and publishing stages."""

from argparse import ArgumentParser
from pathlib import Path

from .manta_calling import call_manta
from .manta_output import publish_manta_vcfs
from .manta_vcf import select_small_indels, write_candidate_variants


def generate_candidates(reference: Path, normal: Path, tumor: Path, targets: Path | None,
                        candidates: Path, small_indels: Path, *, workers: int = 1, exome: bool = True,
                        paired_samples=(True, True)) -> tuple[int, int]:
    """Write both candidate VCFs from coordinate-sorted DNA BAMs."""
    if workers < 1:
        raise ValueError("Manta candidate discovery requires at least one worker")
    if candidates.resolve() == small_indels.resolve():
        raise ValueError("Candidate and small-indel outputs need different paths")
    count = write_candidate_variants(reference, normal, tumor, targets, candidates, workers=workers, exome=exome,
                                     paired_samples=paired_samples)
    return count, select_small_indels(candidates, small_indels)


def main(argv=None) -> None:
    parser = ArgumentParser(description=__doc__)
    subparsers = parser.add_subparsers(dest="stage", required=True)
    discover = subparsers.add_parser("candidates", help="Discover variants from indexed DNA BAMs")
    discover.add_argument("--candidates", type=Path, required=True)
    discover.add_argument("--small-indels", type=Path, required=True)
    call = subparsers.add_parser("call", help="Discover and genotype DNA variants")
    call.add_argument("--output", type=Path, required=True)
    for command in (discover, call):
        for flag in ("reference", "normal", "tumor"):
            command.add_argument(f"--{flag}", type=Path, required=True)
        command.add_argument("--targets", type=Path)
        command.add_argument("--wgs", action="store_true", help="Enable whole-genome depth filtering")
        command.add_argument("--single-end", action="store_true", help="Use split-read and assembly evidence for both BAMs")
        command.add_argument("--workers", type=int, default=1)
    publish = subparsers.add_parser("publish", help="Finalize already generated raw VCF shards")
    publish.add_argument("--mode", choices=("candidate", "diploid", "somatic"), required=True)
    publish.add_argument("--output", type=Path, required=True)
    publish.add_argument("shards", type=Path, nargs="+")
    args = parser.parse_args(argv)
    if args.stage == "publish":
        publish_manta_vcfs(tuple(args.shards), args.output, args.mode)
        return
    inputs = args.reference, args.normal, args.tumor, args.targets
    options = {"exome": not args.wgs, "paired_samples": (not args.single_end,) * 2, "workers": args.workers}
    if args.stage == "candidates":
        generate_candidates(*inputs, args.candidates, args.small_indels, **options)
    else:
        call_manta(*inputs, args.output, **options)


if __name__ == "__main__":
    main()
