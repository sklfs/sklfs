"""Read support for explicit indels over the full equivalent-placement interval."""

from collections import defaultdict
from dataclasses import dataclass

from fragments import BASES, _covers_skip, _orientation, _skip_read, _template


@dataclass(frozen=True)
class Window:
    chrom: str
    original_left: int
    original_right: int
    left: int
    right: int
    left_anchor: str
    right_anchor: str
    cores: tuple
    normalized_width: int


def all_equivalent_extents(reference, allele, delta):
    """Enumerate single-gap descriptions yielding exactly the same local haplotype."""
    if delta > 0:
        return [
            (p, p)
            for p in range(len(reference) + 1)
            if reference[:p] == allele[:p] and reference[p:] == allele[p + delta :]
        ]
    deletion = -delta
    return [
        (p, p + deletion)
        for p in range(len(reference) - deletion + 1)
        if reference[:p] == allele[:p] and reference[p + deletion :] == allele[p:]
    ]


def make_window(fasta, query):
    chrom, pos, ref, alt = query
    origin = pos - 1
    stop = origin + len(ref)
    start = max(0, origin - 100)
    end = min(fasta.get_reference_length(chrom), stop + 100)
    context = fasta.fetch(chrom, start, end).upper()
    o, e = origin - start, stop - start
    if context[o:e] != ref:
        raise ValueError(f"REF does not match FASTA at {chrom}:{pos}")
    haps = [context]
    lo, hi = o, e
    offsets = [0]
    for a in alt.split(","):
        hap = context[:o] + a + context[e:]
        delta = len(a) - len(ref)
        if delta == 0:
            raise ValueError(f"Expected alleles of different lengths at {chrom}:{pos}")
        spans = all_equivalent_extents(context, hap, delta)
        if not spans:
            raise ValueError(f"Expected an explicit single insertion or deletion at {chrom}:{pos}")
        lo = min(lo, spans[0][0])
        hi = max(hi, spans[-1][1])
        haps.append(hap)
        offsets.append(delta)
    anchor = 5
    if lo < anchor or hi + anchor > len(context):
        return None, "equivalent_span_beyond_available_anchors"
    left, right = lo - anchor, hi + anchor
    anchored_ref = context[left:right]
    if not set(anchored_ref) <= BASES:
        return None, "non_acgt_reference_or_anchor"
    cores = tuple(hap[lo : hi + offset] for hap, offset in zip(haps, offsets))
    if len(set(cores)) != len(cores):
        return None, "indistinguishable_explicit_haplotypes"
    return Window(
        chrom,
        origin,
        stop,
        start + left,
        start + right,
        context[left:lo],
        context[hi:right],
        cores,
        hi - lo,
    ), None


def score_at_most_one(observation, allele):
    """Levenshtein distance capped at two, enough to verify a unique 0/1 winner."""
    if observation == allele:
        return 0
    if abs(len(observation) - len(allele)) > 1:
        return 2
    if len(observation) == len(allele):
        k = 0
        for a, b in zip(observation, allele):
            k += a != b
            if k >= 2:
                return 2
        return 1
    if len(observation) > len(allele):
        observation, allele = allele, observation
    for i, (a, b) in enumerate(zip(observation, allele)):
        if a != b:
            return 1 if observation[i:] == allele[i + 1 :] else 2
    return 1


def read_observation(read, window):
    if _skip_read(read, stringent=False):
        return None
    seq = read.query_sequence
    qualities = read.query_qualities
    if (
        seq is None
        or qualities is None
        or read.reference_start > window.left
        or read.reference_end is None
        or read.reference_end < window.right
        or _covers_skip(read, window.left, window.right)
    ):
        return None
    anchor = 5
    lp = range(window.left, window.left + anchor)
    rp = range(window.right - anchor, window.right)
    coords = {
        ri: qi for qi, ri in read.get_aligned_pairs(matches_only=True) if ri in lp or ri in rp
    }
    if len(coords) != 2 * anchor:
        return None
    begin = coords[lp.start]
    end = coords[rp.stop - 1] + 1
    if (
        [coords[i] for i in lp] != list(range(begin, begin + anchor))
        or [coords[i] for i in rp] != list(range(end - anchor, end))
        or end - begin < 2 * anchor
    ):
        return None
    observed = seq[begin:end]
    if not observed.startswith(window.left_anchor) or not observed.endswith(window.right_anchor):
        return None
    if not set(observed) <= BASES:
        return None
    bq = min(qualities[begin:end])
    if bq < 20:
        return None
    core = observed[anchor:-anchor]
    scores = [score_at_most_one(core, a) for a in window.cores]
    best = min(scores)
    known = (
        best <= 1 and scores.count(best) == 1 and len(core) == len(window.cores[scores.index(best)])
    )
    allele = scores.index(best) if known else core
    tight = (
        known
        and best == 0
        and bq >= 30
        and read.mapping_quality >= 30
        and read.is_proper_pair
        and not read.has_tag("XA")
        and not read.has_tag("SA")
    )
    return (allele, _orientation(read, False), tight, bq, read.mapping_quality, bool(read.is_read1))


def summarize(observations, known_count):
    broad = [[0, 0, 0] for _ in range(known_count)]
    tight = [[0, 0, 0] for _ in range(known_count)]
    other = defaultdict(lambda: [0, 0, 0])
    conflicts = 0
    for pile in observations.values():
        if len({x[0] for x in pile}) != 1:
            conflicts += 1
            continue
        observations_tight = [obs for obs in pile if obs[2]]
        allele, direction, *_ = max(pile, key=lambda row: row[3:])
        display = direction if len({x[1] for x in pile}) == 1 else "unknown"
        counts = broad[allele] if isinstance(allele, int) else other[allele]
        counts[0] += 1
        if display in ("fwd", "rev"):
            counts[1 if display == "fwd" else 2] += 1
        if observations_tight:
            tight[allele][0] += 1
            if display in ("fwd", "rev"):
                tight[allele][1 if display == "fwd" else 2] += 1
    return broad, tight, dict(other), conflicts


def count_window(bam, window, *, focal_depth_hold=True):
    raw = set()
    observations = defaultdict(list)
    for read in bam.fetch(window.chrom, window.left, window.right):
        key = _template(read)
        # Primary overlapping fragments are counted before duplicate, QC, MAPQ or base filters.
        if (
            not read.flag & 0x904
            and read.reference_end is not None
            and (
                read.reference_start < window.original_right
                and read.reference_end > window.original_left
            )
        ):
            raw.add(key)
            if focal_depth_hold and len(raw) > 200:
                return {
                    "why": "raw_templates_gt200",
                    "raw_at_least": len(raw),
                    "normalized_width": window.normalized_width,
                }
        call = read_observation(read, window)
        if call is not None:
            observations[key].append(call)
    broad, tight, other, conflict = summarize(observations, len(window.cores))
    return dict(
        why=None,
        raw=len(raw),
        broad=broad,
        tight=tight,
        known_broad_n=sum(x[0] for x in broad),
        broad_n=sum(x[0] for x in broad) + sum(x[0] for x in other.values()),
        tight_n=sum(x[0] for x in tight),
        unmodeled=other,
        discordant_mate_templates=conflict,
        normalized_width=window.normalized_width,
    )


def qualified(triplet, n, minimum):
    k, f, r = triplet
    return k >= minimum and f > 0 and r > 0 and 10 * k >= n


def focal_outcome(e, focus):
    if e["why"]:
        return e["why"]
    if e["tight_n"] < 12:
        return "focal_tight_templates_lt12"
    counts = list(e["broad"]) + list(e["unmodeled"].values())
    if sum(qualified(item, e["broad_n"], 3) for item in counts) > 2:
        return "focal_credible_third_haplotype"
    if not qualified(e["broad"][focus], e["broad_n"], 3):
        return "focal_target_broad_requirement"
    if not qualified(e["tight"][focus], e["tight_n"], 4):
        return "focal_target_tight_requirement"
    return "focal_technical_pass"
