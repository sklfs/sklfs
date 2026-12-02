"""Score first-collection plants from stringent fragment counts at panel markers."""
import argparse
from collections import Counter
import csv
import gzip
from hashlib import sha256
import math
import os
from pathlib import Path
import tempfile

import numpy as np


def table(path, fields):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8-sig", newline="") as src:
        rows = csv.DictReader(src, delimiter="\t")
        if not set(fields).issubset(rows.fieldnames or ()):
            raise ValueError(f"{path}: required columns are {', '.join(fields)}")
        yield from rows


def read_inputs(args):
    groups = {}
    seen_samples = set()
    for row in table(args.samples, ("sample", "mother_group", "role")):
        sample = row["sample"]
        if not sample or sample in seen_samples or row["role"] not in {"control", "derived"}:
            raise ValueError(f"Invalid or duplicate roster entry: {sample!r}")
        seen_samples.add(sample)
        if row["role"] == "derived":
            if row["mother_group"] in ("", ".", "NA"):
                raise ValueError(f"Missing mother group for {sample}")
            groups[sample] = row["mother_group"]
    names = sorted(groups)
    sample_index = {name: i for i, name in enumerate(names)}
    markers = []
    marker_index = {}
    for row in table(args.markers, ("chrom", "pos", "ref", "alt", "consensus_gt", "gc")):
        key = (row["chrom"], int(row["pos"]))
        gc = float(row["gc"])
        if (not key[0] or key[1] < 1 or key in marker_index or not 0 <= gc <= 1 or
                row["ref"] not in tuple("ACGT") or row["alt"] not in tuple("ACGT") or
                row["ref"] == row["alt"] or row["consensus_gt"] not in {"0/0", "0/1", "1/1"}):
            raise ValueError(f"Invalid or duplicate biallelic QC marker: {key}")
        marker_index[key] = len(markers)
        markers.append((row["chrom"], row["ref"], row["alt"], row["consensus_gt"], gc))
    if not names or not markers:
        raise ValueError("A nonempty marker panel and derived-plant roster are required")
    counts = np.zeros((len(names), len(markers), 5), dtype=np.uint16)
    seen = np.zeros(counts.shape[:2], dtype=bool)
    for row in table(args.counts, ("sample", "chrom", "pos", "raw", *"ACGT")):
        sample = row["sample"]
        locus = (row["chrom"], int(row["pos"]))
        if sample not in sample_index or locus not in marker_index:
            raise ValueError(f"Count outside the supplied roster or marker panel: {sample} {locus}")
        key = (sample_index[sample], marker_index[locus])
        values = [int(row[n]) for n in ("raw", *"ACGT")]
        if seen[key] or min(values) < 0 or sum(values[1:]) > values[0]:
            raise ValueError(f"Invalid or duplicate counts: {sample} {locus}")
        seen[key] = True
        counts[key] = [min(n, 65535) for n in values]
    if not seen.all():
        raise ValueError("Supply one count row per derived sample and marker, including zero coverage")
    return names, groups, markers, counts


def fold_number(group):
    # Match the study's deterministic ordering of propagation groups.
    return sha256(f"20261122|fold|{group}".encode()).digest()[:8]


def robust_fit(design, response, weights):
    """Fit a Huber regression with inverse mother-group size as the starting weight."""
    working = weights.copy()
    for _ in range(9):
        root = np.sqrt(working)
        beta = np.linalg.lstsq(design * root[:, None], response * root, rcond=None)[0]
        residual = response - design @ beta
        mad = np.median(np.abs(residual - np.median(residual)))
        scale = max(1e-12, 1.4826 * mad)
        working = weights * np.minimum(1, 1.345 * scale / np.maximum(1e-12, np.abs(residual)))
    return beta, scale


def empirical_tails(response, design, fold, groups, weights):
    """Compare each held-out residual with the largest residual in each other group."""
    depth = design[:, 1]
    scores = np.full(len(response), np.nan)
    for k in range(5):
        train = (fold != k) & np.isfinite(response)
        if train.sum() < 100:
            continue
        test = ((fold == k) & np.isfinite(response) &
                (depth >= depth[train].min()) & (depth <= depth[train].max()))
        beta, scale = robust_fit(design[train], response[train], weights[train])
        scores[test] = (response[test] - design[test] @ beta) / scale
    maxima = {}
    for group, score in zip(groups, scores):
        if np.isfinite(score):
            maxima[group] = max(maxima.get(group, -math.inf), score)
    tails = np.full(len(response), np.nan)
    for i, score in enumerate(scores):
        if np.isfinite(score):
            others = [value for group, value in maxima.items() if group != groups[i]]
            if len(others) >= 25:
                tails[i] = (1 + sum(v >= score for v in others)) / (len(others) + 1)
    return tails


def score(names, registry, markers, counts):
    bases = "ACGT"
    chrom = np.array([m[0] for m in markers])
    gc = np.array([m[4] for m in markers])
    heterozygous = np.array([m[3] == "0/1" for m in markers])
    expected = np.array([[base in (ref, alt) if gt == "0/1" else base == (ref if gt == "0/0" else alt)
                          for base in bases] for _, ref, alt, gt, _ in markers])
    # Axis order is plant, marker, base. The first count is depth before stringent read filters.
    called = counts[:, :, 1:]
    depth = called.sum(axis=2).astype(np.float32)
    off = (called * ~expected).sum(axis=2)
    pair = depth - off
    alt_index = [bases.index(m[2]) for m in markers]
    alt_count = called[:, np.arange(len(markers)), alt_index]
    valid = (counts[:, :, 0] <= 200) & (depth >= 8)
    het_valid = valid & (pair >= 8) & heterozygous
    off_fraction = np.divide(off, depth, out=np.zeros_like(depth), where=depth > 0)
    balance = np.divide(alt_count, pair, out=np.zeros_like(depth), where=pair > 0)

    groups = [registry[sample] for sample in names]
    sizes = Counter(groups)
    weights = np.array([1 / sizes[g] for g in groups])
    fold_ids = {g: i % 5 for i, g in enumerate(sorted(sizes, key=fold_number))}
    folds = np.array([fold_ids[g] for g in groups])
    off_response = np.full(len(names), np.nan)
    het_response = np.full(len(names), np.nan)
    for k in range(5):
        train = folds != k
        w = weights[train, None]
        good, het = valid[train], het_valid[train]
        support = (good * w).sum(axis=0)
        het_support = (het * w).sum(axis=0)
        # Estimate the unexpected-base rate and heterozygote balance from training groups only.
        train_depth = (depth[train] * good).sum(axis=0)
        q = np.maximum(1 / (train_depth + 1),
                       (np.minimum(off_fraction[train], .10) * good * w).sum(axis=0) /
                       np.maximum(support, 1e-10))
        denominator = np.maximum(het_support, 1e-10)
        b0 = np.clip((balance[train] * het * w).sum(axis=0) / denominator, .01, .99)
        expected_binomial = b0 * (1 - b0) / np.maximum(pair[train], 1)
        variance = np.maximum(0, (((balance[train] - b0)**2) * het * w).sum(axis=0) / denominator -
                              (expected_binomial * het * w).sum(axis=0) / denominator)
        for i in np.flatnonzero(folds == k):
            use = valid[i] & (support >= 25)
            if use.sum() >= 200 and len(set(chrom[use])) >= 8:
                off_response[i] = (off[i, use] - q[use] * depth[i, use]).sum() / depth[i, use].sum()
            use = het_valid[i] & (het_support >= 25)
            if use.sum() >= 100 and len(set(chrom[use])) >= 6:
                expected_dev = np.sqrt(2 / math.pi) * np.sqrt(b0[use] * (1 - b0[use]) / pair[i, use] +
                                                              variance[use])
                het_response[i] = np.mean(np.abs(balance[i, use] - b0[use]) - expected_dev)
    log_depth = np.log1p([float(row.mean()) for row in depth])
    callable_gc = [(float(gc[row].mean()) or .5) if row.any() else .5 for row in valid]
    design = np.column_stack((np.ones(len(names)), log_depth, log_depth**2, valid.mean(axis=1), callable_gc))
    off_tail = empirical_tails(off_response, design, folds, groups, weights)
    het_tail = empirical_tails(het_response, design, folds, groups, weights)
    for name, o, h in zip(names, off_tail, het_tail):
        available = [value for value in (o, h) if np.isfinite(value)]
        tail = min(1, len(available) * min(available)) if available else None
        state = "UNABLE_TO_EVAL" if tail is None else ("FAIL_THRESHOLD" if tail <= .05 else "PASS")
        yield name, state, "." if tail is None else tail


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("samples", "markers", "counts", "output"):
        parser.add_argument("--" + key, type=Path, required=True)
    args = parser.parse_args()
    if args.output.resolve() in {p.resolve() for p in (args.samples, args.markers, args.counts)}:
        parser.error("Use a separate output file")
    tmp = None
    try:
        inputs = read_inputs(args)
        with tempfile.NamedTemporaryFile(dir=args.output.parent, delete=False) as temp:
            tmp = Path(temp.name)
        opener = gzip.open if args.output.suffix == ".gz" else open
        with opener(tmp, "wt", encoding="utf-8", newline="") as handle:
            writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
            writer.writerow(("sample", "qc_state", "joint_tail"))
            writer.writerows(score(*inputs))
        os.replace(tmp, args.output)
    except (ValueError, OSError) as exc:
        parser.exit(1, f"sample_qc: {exc}\n")
    finally:
        if tmp is not None:
            tmp.unlink(missing_ok=True)


if __name__ == "__main__":
    main()
