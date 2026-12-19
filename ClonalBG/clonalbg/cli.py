"""Unified command-line interface for ClonalBG."""

from __future__ import annotations

import argparse
from pathlib import Path
import sys

from clonalbg import __version__, benchmark, count, grade, intake, partner_review, qc_markers, sample_qc


def run_all(args: argparse.Namespace):
    out = args.out_dir
    out.mkdir(parents=True, exist_ok=True)
    bg_path = out / "background.tsv.gz"
    intake_path = out / "intake.tsv.gz"
    frag_path = out / "fragments.tsv.gz"
    markers_path = out / "markers.tsv"
    mcounts_path = out / "marker_counts.tsv.gz"
    qc_path = out / "sample_qc.tsv"
    grades_path = out / "grades.tsv.gz"
    counts_path = out / "counts.tsv"

    intake_args = argparse.Namespace(
        vcf=args.vcf, samples=args.samples, output=intake_path, background=bg_path,
        engine=args.engine, include_nonpass=args.include_nonpass,
        max_missing=args.max_missing, p_bg=args.p_bg,
        min_samples=args.min_samples, min_groups=args.min_groups,
        min_dp=args.min_dp, min_ad=args.min_ad, hom_dp=args.hom_dp,
    )
    intake.run(intake_args)

    count_args = argparse.Namespace(
        intake=intake_path, samples=args.samples, bams=args.bams, reference=args.reference,
        output=frag_path, batch_size=args.batch_size,
        max_raw=args.max_raw, min_broad=args.min_broad, min_stringent=args.min_stringent,
        min_vaf=args.min_vaf, pair_vaf=args.pair_vaf, min_tight_n=args.min_tight_n,
        outgroup_min_broad_n=args.outgroup_min_broad_n, ignore_rg_sm=args.ignore_rg_sm,
    )
    count.run(count_args)

    if args.sample_qc:
        qc_file = args.sample_qc
    else:
        sel_args = argparse.Namespace(
            background=bg_path, samples=args.samples, reference=args.reference,
            chromosomes=args.chromosomes, output=markers_path,
            min_marker_samples=args.min_marker_samples,
            min_marker_groups=args.min_marker_groups,
            min_marker_agreement=args.min_marker_agreement,
            target_bins=args.target_bins,
        )
        qc_markers.run_select(sel_args)
        cnt_args = argparse.Namespace(
            markers=markers_path, samples=args.samples, bams=args.bams,
            reference=args.reference, output=mcounts_path, ignore_rg_sm=args.ignore_rg_sm,
        )
        qc_markers.run_count(cnt_args)
        sqc_args = argparse.Namespace(
            samples=args.samples, markers=markers_path, counts=mcounts_path,
            output=qc_path, max_raw=args.max_raw, min_dp=args.min_dp, tail_cutoff=args.tail_cutoff,
        )
        sample_qc.run(sqc_args)
        qc_file = qc_path

    grade_args = argparse.Namespace(
        intake=intake_path, evidence=frag_path, sample_qc=qc_file,
        counterevidence=args.counterevidence, samples=args.samples,
        total_groups=args.total_groups, min_eval_groups=args.min_eval_groups,
        max_credible_groups=args.max_credible_groups, max_weak_groups=args.max_weak_groups,
        max_share_frac=args.max_share_frac, counts_out=counts_path, output=grades_path,
    )
    grade.run(grade_args)


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="clonalbg",
        description="ClonalBG: Cohort working-background filtering & 7-class variant routing for clonal crops",
    )
    parser.add_argument("--version", action="version", version=f"%(prog)s {__version__}")
    sub = parser.add_subparsers(dest="subcommand", required=True)

    p_in = sub.add_parser("intake", help="Estimate working background and route VCF calls to M1-M7")
    intake.add_arguments(p_in)
    p_in.set_defaults(func=intake.run)

    p_cnt = sub.add_parser("count", help="Count dual-protocol focal fragments & outgroup sharing in BAMs")
    count.add_arguments(p_cnt)
    p_cnt.set_defaults(func=count.run)

    p_qc_sel = sub.add_parser("qc-select", help="Select consensus QC markers from working background")
    p_qc_sel.add_argument("--background", type=Path, required=True)
    p_qc_sel.add_argument("--samples", type=Path)
    p_qc_sel.add_argument("--chromosomes", type=Path)
    p_qc_sel.add_argument("--reference", type=Path, required=True)
    p_qc_sel.add_argument("--output", type=Path, required=True)
    p_qc_sel.add_argument("--min-marker-samples", type=int)
    p_qc_sel.add_argument("--min-marker-groups", type=int)
    p_qc_sel.add_argument("--min-marker-agreement", type=float, default=0.98)
    p_qc_sel.add_argument("--target-bins", type=int, default=3200)
    p_qc_sel.set_defaults(func=qc_markers.run_select)

    p_qc_cnt = sub.add_parser("qc-count", help="Count stringent fragments at QC markers")
    for k in ("markers", "samples", "bams", "reference", "output"):
        p_qc_cnt.add_argument("--" + k, type=Path, required=True)
    p_qc_cnt.add_argument("--ignore-rg-sm", action="store_true")
    p_qc_cnt.set_defaults(func=qc_markers.run_count)

    p_sqc = sub.add_parser("sample-qc", help="Score sample-level QC via group cross-validated Huber regression")
    sample_qc.add_arguments(p_sqc)
    p_sqc.set_defaults(func=sample_qc.run)

    p_pr = sub.add_parser("partner-review", help="Process C01/C02 partner redetection assays")
    partner_review.add_arguments(p_pr)
    p_pr.set_defaults(func=partner_review.run)

    p_gr = sub.add_parser("grade", help="Assign STRICT / LENIENT_PRIORITY / PENDING / NOT_QUALIFIED tiers")
    grade.add_arguments(p_gr)
    p_gr.set_defaults(func=grade.run)

    p_bm = sub.add_parser("benchmark", help="Run 3-way subtraction comparison (cross-group, within-group, cohort)")
    benchmark.add_arguments(p_bm)
    p_bm.set_defaults(func=lambda a: benchmark.run_benchmark(
        a.vcf, a.samples, a.out_dir, background_path=a.background, grades_path=a.grades,
        min_samples=a.min_samples, min_groups=a.min_groups, max_missing=a.max_missing, p_bg=a.p_bg, seed=a.seed, max_focal=a.max_focal
    ))

    p_all = sub.add_parser("run-all", help="Run intake, count, sample-qc, and grade sequentially")
    p_all.add_argument("--vcf", required=True, type=Path)
    p_all.add_argument("--samples", required=True, type=Path)
    p_all.add_argument("--bams", required=True, type=Path)
    p_all.add_argument("--reference", required=True, type=Path)
    p_all.add_argument("--out-dir", required=True, type=Path)
    p_all.add_argument("--chromosomes", type=Path)
    p_all.add_argument("--sample-qc", type=Path, help="precomputed sample_qc.tsv (skip marker selection/counting)")
    p_all.add_argument("--counterevidence", type=Path)
    p_all.add_argument("--engine", type=Path)
    p_all.add_argument("--include-nonpass", action="store_true")
    p_all.add_argument("--max-missing", type=float, default=0.50)
    p_all.add_argument("--p-bg", type=float, default=0.99)
    p_all.add_argument("--min-samples", type=int, default=5)
    p_all.add_argument("--min-groups", type=int, default=3)
    p_all.add_argument("--min-dp", type=int, default=8)
    p_all.add_argument("--min-ad", type=int, default=2)
    p_all.add_argument("--hom-dp", type=int, default=20)
    p_all.add_argument("--batch-size", type=int, default=256)
    p_all.add_argument("--max-raw", type=int, default=200)
    p_all.add_argument("--min-broad", type=int, default=3)
    p_all.add_argument("--min-stringent", type=int, default=4)
    p_all.add_argument("--min-vaf", type=float, default=0.10)
    p_all.add_argument("--pair-vaf", type=float, default=0.20)
    p_all.add_argument("--min-tight-n", type=int, default=12)
    p_all.add_argument("--outgroup-min-broad-n", type=int, default=10)
    p_all.add_argument("--ignore-rg-sm", action="store_true")
    p_all.add_argument("--min-marker-samples", type=int)
    p_all.add_argument("--min-marker-groups", type=int)
    p_all.add_argument("--min-marker-agreement", type=float, default=0.98)
    p_all.add_argument("--target-bins", type=int, default=3200)
    p_all.add_argument("--tail-cutoff", type=float, default=0.05)
    p_all.add_argument("--total-groups", type=int)
    p_all.add_argument("--min-eval-groups", type=int)
    p_all.add_argument("--max-credible-groups", type=int)
    p_all.add_argument("--max-weak-groups", type=int)
    p_all.add_argument("--max-share-frac", type=float, default=0.25)
    p_all.set_defaults(func=run_all)

    return parser


def main(argv=None):
    parser = build_parser()
    args = parser.parse_args(argv)
    try:
        args.func(args)
    except (OSError, ValueError, KeyError) as exc:
        parser.exit(1, f"clonalbg {args.subcommand}: {exc}\n")


if __name__ == "__main__":
    main()
