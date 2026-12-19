"""Three-way subtraction benchmark, threshold sensitivity, and panel convergence."""

from __future__ import annotations

import argparse
import csv
import gzip
import math
import random
from collections import Counter, defaultdict
from pathlib import Path
from statistics import median

from clonalbg.roster import derived_groups

DNA = set("ACGT")


def open_text(path: Path):
    opener = gzip.open if path.suffix.lower() in {".gz", ".bgz", ".bgzf"} else open
    return opener(path, "rt", encoding="utf-8-sig", newline="")


def is_explicit_dna(allele: str) -> bool:
    return bool(allele) and set(allele) <= DNA


def parse_gt(gt_str: str, n_alleles: int):
    if not gt_str or "." in gt_str:
        return None
    sep = "/" if "/" in gt_str else ("|" if "|" in gt_str else None)
    if not sep:
        return None
    a_s, b_s = gt_str.split(sep, 1)
    if not (a_s.isdigit() and b_s.isdigit()):
        return None
    a, b = int(a_s), int(b_s)
    if a >= n_alleles or b >= n_alleles:
        return None
    return (a, b) if a <= b else (b, a)


def pl_strong_gt(pl_str: str, n_gt: int, p_bg: float = 0.99):
    if not pl_str or pl_str == ".":
        return None
    parts = pl_str.split(",")
    if len(parts) != n_gt:
        return None
    try:
        vals = [int(x) for x in parts]
    except ValueError:
        return None
    lo = min(vals)
    hi = max(vals)
    if lo == hi:
        return None
    best = vals.index(lo)
    alt_sum = 0.0
    for i, v in enumerate(vals):
        if i != best:
            d = v - lo
            alt_sum += 10.0 ** (-0.1 * d) if d < 330 else 0.0
    if abs(p_bg - 0.99) < 1e-12:
        return best if alt_sum * 99.0 <= 1.0 else None
    return best if (1.0 / (1.0 + alt_sum)) >= p_bg else None


def select_benchmark_pairs(groups: dict[str, str], seed: int = 42, max_focal: int = 50):
    rng = random.Random(seed)
    by_group = defaultdict(list)
    for s, g in sorted(groups.items()):
        by_group[g].append(s)
    multi = [s for s, g in sorted(groups.items()) if len(by_group[g]) >= 2]
    if not multi:
        raise ValueError("Benchmark requires at least one clonal group with >= 2 samples for within-group control.")
    if max_focal > 0 and len(multi) > max_focal:
        focal_list = sorted(rng.sample(multi, max_focal))
    else:
        focal_list = sorted(multi)

    all_samples = sorted(groups)
    pairs = []
    for focal in focal_list:
        fg = groups[focal]
        within_cands = [s for s in by_group[fg] if s != focal]
        cross_cands = [s for s in all_samples if groups[s] != fg]
        if not within_cands or not cross_cands:
            continue
        pairs.append((focal, fg, rng.choice(within_cands), rng.choice(cross_cands)))
    if not pairs:
        raise ValueError("Could not form any valid (focal, within_control, cross_control) triples.")
    return pairs


def run_benchmark(
    vcf_path: Path,
    samples_path: Path,
    out_dir: Path,
    *,
    background_path: Path | None = None,
    grades_path: Path | None = None,
    min_samples: int = 5,
    min_groups: int = 3,
    max_missing: float = 0.50,
    p_bg: float = 0.99,
    seed: int = 42,
    max_focal: int = 50,
):
    out_dir.mkdir(parents=True, exist_ok=True)
    groups = derived_groups(samples_path)
    pairs = select_benchmark_pairs(groups, seed=seed, max_focal=max_focal)
    all_samples = sorted(groups)

    # Optional priority counts from grades.tsv(.gz)
    priority_counts = Counter()
    hc_counts = Counter()
    cand_counts = Counter()
    if grades_path and grades_path.is_file():
        with open_text(grades_path) as gf:
            r = csv.DictReader(gf, delimiter="\t")
            for row in r:
                if row["indexed"] == "1":
                    if row["tier"] == "STRICT":
                        hc_counts[row["sample"]] += 1
                        priority_counts[row["sample"]] += 1
                    elif row["tier"] == "LENIENT_PRIORITY":
                        cand_counts[row["sample"]] += 1
                        priority_counts[row["sample"]] += 1

    # Load qualifying background genotypes per record if background_path supplied, else compute inline from VCF
    bg_map = {}
    if background_path and background_path.is_file():
        with open_text(background_path) as bf:
            r = csv.DictReader(bf, delimiter="\t")
            for row in r:
                if row["SITE_COVERAGE"] == "PASS" and row["BACKGROUND_GT"] not in {"", "."}:
                    key = (row["#CHROM"], int(row["POS"]), row["REF"], row["ALT"])
                    bg_map[key] = set(row["BACKGROUND_GT"].split(","))

    focal_stats = {
        focal: Counter(
            {"evaluable_sites": 0, "focal_alt_alleles": 0, "cross_kept": 0, "within_kept": 0,
             "cohort_bg_kept": 0, "cross_shared_3grp": 0, "within_shared_3grp": 0}
        )
        for focal, _, _, _ in pairs
    }

    with open_text(vcf_path) as vf:
        header_samples = None
        sample_idx = {}
        for line in vf:
            if line.startswith("##"):
                continue
            if line.startswith("#CHROM"):
                cols = line.rstrip("\r\n").split("\t")[9:]
                header_samples = cols
                sample_idx = {s: i for i, s in enumerate(cols)}
                missing_samples = set(groups) - set(sample_idx)
                if missing_samples:
                    raise ValueError(f"VCF missing samples from roster: {sorted(missing_samples)[:5]}")
                continue
            parts = line.rstrip("\r\n").split("\t")
            chrom, pos_s, _, ref, alt, _, _, _, fmt = parts[:9]
            pos = int(pos_s)
            if alt == ".":
                continue
            alleles = [ref] + alt.split(",")
            if not all(is_explicit_dna(a) for a in alleles):
                continue
            m = len(alleles)
            n_gt = m * (m + 1) // 2
            gt_list = [f"{a}/{b}" for b in range(m) for a in range(b + 1)]

            fmt_parts = fmt.split(":")
            if "GT" not in fmt_parts or "DP" not in fmt_parts:
                continue
            gt_i = fmt_parts.index("GT")
            dp_i = fmt_parts.index("DP")
            ft_i = fmt_parts.index("FT") if "FT" in fmt_parts else -1
            pl_i = fmt_parts.index("PL") if "PL" in fmt_parts else -1

            cells = parts[9:]
            callable_gt = {}
            bg_support = Counter()
            bg_groups = defaultdict(set)
            n_obs = 0
            for s in all_samples:
                c = cells[sample_idx[s]].split(":")
                if len(c) <= max(gt_i, dp_i):
                    continue
                gt = parse_gt(c[gt_i], m)
                if gt is None:
                    continue
                try:
                    dp = int(c[dp_i])
                except ValueError:
                    continue
                if dp <= 0:
                    continue
                n_obs += 1
                if ft_i >= 0 and len(c) > ft_i and c[ft_i] not in {"", ".", "PASS"}:
                    continue
                callable_gt[s] = gt
                if not bg_map and pl_i >= 0 and len(c) > pl_i:
                    sg = pl_strong_gt(c[pl_i], n_gt, p_bg=p_bg)
                    if sg is not None:
                        bg_support[gt_list[sg]] += 1
                        bg_groups[gt_list[sg]].add(groups[s])

            rec_key = (chrom, pos, ref, alt)
            if bg_map:
                bgs = bg_map.get(rec_key)
                if not bgs:
                    continue
            else:
                if n_obs + 1e-12 < (1.0 - max_missing) * len(all_samples):
                    continue
                bgs = {g for g, cnt in bg_support.items() if cnt >= min_samples and len(bg_groups[g]) >= min_groups}
                if not bgs:
                    continue

            bg_alleles = set()
            for g in bgs:
                ga, gb = map(int, g.split("/"))
                bg_alleles.add(ga)
                bg_alleles.add(gb)

            # Precompute allele -> set of carrier groups for recurrence check
            allele_groups = defaultdict(set)
            for s, (ga, gb) in callable_gt.items():
                if ga > 0:
                    allele_groups[ga].add(groups[s])
                if gb > 0:
                    allele_groups[gb].add(groups[s])

            for focal, fg, within_c, cross_c in pairs:
                if focal not in callable_gt or within_c not in callable_gt or cross_c not in callable_gt:
                    continue
                st = focal_stats[focal]
                st["evaluable_sites"] += 1
                f_gt = callable_gt[focal]
                w_set = set(callable_gt[within_c])
                c_set = set(callable_gt[cross_c])
                f_gt_str = f"{f_gt[0]}/{f_gt[1]}"
                gt_compat = f_gt_str in bgs

                nonref = {a for a in f_gt if a > 0}
                for a in nonref:
                    st["focal_alt_alleles"] += 1
                    other_grps_cross = len(allele_groups[a] - {fg, groups[cross_c]})
                    other_grps_within = len(allele_groups[a] - {fg, groups[within_c]})
                    if a not in c_set:
                        st["cross_kept"] += 1
                        if other_grps_cross >= 3:
                            st["cross_shared_3grp"] += 1
                    if a not in w_set:
                        st["within_kept"] += 1
                        if other_grps_within >= 3:
                            st["within_shared_3grp"] += 1
                    if not gt_compat and a not in bg_alleles:
                        st["cohort_bg_kept"] += 1

    rows = []
    for focal, fg, within_c, cross_c in pairs:
        st = focal_stats[focal]
        rows.append({
            "focal_sample": focal,
            "focal_group": fg,
            "within_control": within_c,
            "cross_control": cross_c,
            "evaluable_sites": st["evaluable_sites"],
            "focal_alt_alleles": st["focal_alt_alleles"],
            "cross_control_kept": st["cross_kept"],
            "within_control_kept": st["within_kept"],
            "cohort_bg_kept": st["cohort_bg_kept"],
            "priority_targets": priority_counts.get(focal, 0),
            "high_confidence_targets": hc_counts.get(focal, 0),
            "candidate_targets": cand_counts.get(focal, 0),
            "cross_shared_ge3groups": st["cross_shared_3grp"],
            "within_shared_ge3groups": st["within_shared_3grp"],
        })

    per_sample_tsv = out_dir / "three_way_per_sample.tsv"
    with per_sample_tsv.open("w", encoding="utf-8", newline="\n") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)

    summary_tsv = out_dir / "three_way_summary.tsv"
    metrics = [
        ("cross_control_kept", "Cross-group single control"),
        ("within_control_kept", "Within-group single control"),
        ("cohort_bg_kept", "ClonalBG cohort background (pre-read)"),
        ("priority_targets", "ClonalBG priority (HC + Candidate)"),
        ("high_confidence_targets", "ClonalBG High-confidence"),
    ]
    def q_linear(xs, p):
        s = sorted(xs)
        pos = p * (len(s) - 1)
        i = int(pos)
        return s[i] + (pos - i) * (s[math.ceil(pos)] - s[i])

    with summary_tsv.open("w", encoding="utf-8", newline="\n") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["method_key", "label", "n_samples", "median", "q25", "q75", "min", "max"])
        for k, label in metrics:
            vals = [r[k] for r in rows]
            w.writerow([
                k, label, len(vals),
                round(float(q_linear(vals, 0.50)), 2),
                round(float(q_linear(vals, 0.25)), 2),
                round(float(q_linear(vals, 0.75)), 2),
                min(vals), max(vals),
            ])
    return per_sample_tsv, summary_tsv


def add_arguments(parser: argparse.ArgumentParser):
    parser.add_argument("--vcf", required=True, type=Path, help="coordinate-sorted joint VCF (.vcf or .vcf.gz)")
    parser.add_argument("--samples", required=True, type=Path, help="sample_groups.tsv or samples.tsv")
    parser.add_argument("--background", type=Path, help="optional background.tsv(.gz) from clonalbg intake")
    parser.add_argument("--grades", type=Path, help="optional grades.tsv(.gz) from clonalbg grade")
    parser.add_argument("--out-dir", required=True, type=Path, help="directory to write benchmark TSVs")
    parser.add_argument("--min-samples", type=int, default=5)
    parser.add_argument("--min-groups", type=int, default=3)
    parser.add_argument("--max-missing", type=float, default=0.50)
    parser.add_argument("--p-bg", type=float, default=0.99)
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--max-focal", type=int, default=50, help="max focal samples (<=0 evaluates all multi-sample-group samples)")


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    add_arguments(parser)
    args = parser.parse_args(argv)
    run_benchmark(
        args.vcf, args.samples, args.out_dir,
        background_path=args.background, grades_path=args.grades,
        min_samples=args.min_samples, min_groups=args.min_groups,
        max_missing=args.max_missing, p_bg=args.p_bg, seed=args.seed, max_focal=args.max_focal,
    )


if __name__ == "__main__":
    main()
