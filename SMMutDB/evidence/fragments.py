"""Fragment counts for focal SNPs and exact-anchored short indels."""

from collections import Counter, defaultdict
from dataclasses import dataclass

BASES = frozenset("ACGT")
BROAD_MAPQ_MIN = 20
BROAD_BQ_MIN = 20
BROAD_END_MIN = 5
MAX_WINDOW = 512
READ_EXCLUDE_MASK = 0xF04


@dataclass(frozen=True)
class Observation:
    allele: str
    qual: int
    mapq: int
    distance: int
    read1: bool
    strand: str

    @property
    def rank(self):
        return (self.qual, self.mapq, self.distance, self.read1)


def _template(read):
    return (read.get_tag("RG") if read.has_tag("RG") else "", read.query_name)


def _orientation(read, stringent):
    if stringent:
        return "rev" if read.is_reverse else "fwd"
    if not read.is_paired or read.is_read1 == read.is_read2:
        return "unknown"
    return "rev" if bool(read.is_reverse) != bool(read.is_read2) else "fwd"


def _softclip_frac(read):
    cigar = read.cigartuples or []
    soft = sum(n for op, n in cigar if op == 4)
    qlen = read.query_length
    return (soft / qlen) if qlen else 0.0


def _skip_read(read, stringent):
    if read.flag & READ_EXCLUDE_MASK:
        return "flag_excluded"
    if read.mapping_quality == 255:
        return "mapq_unknown"
    if read.mapping_quality < (30 if stringent else BROAD_MAPQ_MIN):
        return "mapq_low"
    if stringent:
        if not read.is_proper_pair:
            return "improper_pair"
        if read.has_tag("XA") or read.has_tag("SA"):
            return "alternate_alignment_tag"
    elif _softclip_frac(read) > 0.25:
        return "softclip_heavy"
    return None


def _snp_read(read, zero_pos, stringent):
    reason = _skip_read(read, stringent)
    if reason:
        return None, reason
    seq, quals = read.query_sequence, read.query_qualities
    if seq is None or quals is None:
        return None, "no_sequence_quality"
    for qi, ri in read.get_aligned_pairs(matches_only=True):
        if ri != zero_pos:
            continue
        # The stringent protocol uses the aligned ends; broad uses the physical read ends.
        if stringent:
            end_dist = min(qi - read.query_alignment_start, read.query_alignment_end - 1 - qi)
        else:
            end_dist = min(qi, len(seq) - 1 - qi)
        if end_dist < (10 if stringent else BROAD_END_MIN):
            return None, "end_proximal"
        b = seq[qi]
        if b not in BASES:
            return None, "non_acgt"
        if stringent and quals[qi] < 30:
            return None, "bq_low"
        return Observation(
            b,
            quals[qi],
            read.mapping_quality,
            end_dist,
            bool(read.is_read1),
            _orientation(read, stringent),
        ), None
    return None, "not_distinguishing"


def _edit_distance(first, second):
    """Unit mismatch/indel distance, using shared prefix/suffix for speed."""
    if first == second:
        return 0
    lo = 0
    hi = min(len(first), len(second))
    while lo < hi and first[lo] == second[lo]:
        lo += 1
    if lo == hi:
        return abs(len(first) - len(second))
    first, second = first[lo:], second[lo:]
    trim = 0
    hi = min(len(first), len(second))
    while trim < hi and first[-trim - 1] == second[-trim - 1]:
        trim += 1
    if trim:
        first, second = first[:-trim], second[:-trim]
    if len(first) < len(second):
        first, second = second, first
    previous = list(range(len(second) + 1))
    for i, a in enumerate(first, 1):
        current = [i]
        for j, b in enumerate(second, 1):
            current.append(min(previous[j] + 1, current[j - 1] + 1, previous[j - 1] + (a != b)))
        previous = current
    return previous[-1]


def _covers_skip(read, left, right):
    at = read.reference_start
    for op, size in read.cigartuples or []:
        if op == 3 and at < right and at + size > left:
            return True
        if op in (0, 2, 3, 7, 8):
            at += size
        if at >= right:
            break
    return False


def _event_read(read, left, right, anchor, left_ref, right_ref, targets):
    reason = _skip_read(read, stringent=False)
    if reason:
        return None, reason
    seq, quals = read.query_sequence, read.query_qualities
    if seq is None or quals is None:
        return None, "no_sequence_quality"
    if (
        read.reference_start > left
        or read.reference_end is None
        or read.reference_end < right
        or _covers_skip(read, left, right)
    ):
        return None, "not_spanning"
    flank_positions = list(range(left, left + anchor)) + list(range(right - anchor, right))
    flank_set = set(flank_positions)
    coords = {ri: qi for qi, ri in read.get_aligned_pairs(matches_only=True) if ri in flank_set}
    if len(coords) != 2 * anchor:
        return None, "flank_unaligned"
    ql = [coords[p] for p in flank_positions[:anchor]]
    qr = [coords[p] for p in flank_positions[anchor:]]
    if ql != list(range(ql[0], ql[0] + anchor)) or qr != list(range(qr[0], qr[0] + anchor)):
        return None, "flank_unaligned"
    qstart, qend = ql[0], qr[-1] + 1
    observed = seq[qstart:qend]
    if len(observed) < 2 * anchor or len(observed) > MAX_WINDOW or not set(observed) <= BASES:
        return None, "not_distinguishing"
    if not observed.startswith(left_ref) or not observed.endswith(right_ref):
        return None, "flank_sequence_conflict"
    qual = min(quals[qstart:qend])
    if qual < BROAD_BQ_MIN:
        return None, "bq_low"
    # The entire same read spans both exact flanks. Scores compare every
    # explicit source allele on that window; minimum margin is one edit.
    core = observed[anchor:-anchor]
    scores = sorted((_edit_distance(core, allele), allele) for allele in targets)
    best, allele = scores[0]
    if len(scores) < 2 or scores[1][0] - best < 1 or best > 1:
        return None, "ambiguous_alignment"
    end_dist = min(qstart, len(seq) - qend)
    return Observation(
        allele, qual, read.mapping_quality, end_dist, bool(read.is_read1), _orientation(read, False)
    ), None


def _collect(observations, skips, *, stringent):
    counts = Counter()
    strands = defaultdict(Counter)
    for key in observations.keys() | skips.keys():
        group = observations.get(key, ())
        seen = {obs.allele for obs in group}
        if not group:
            continue
        if len(seen) > 1:
            # Only one low-quality opposite observation can be rescued; when
            # there are more than two observations the template is ambiguous.
            choices = sorted(group, key=lambda o: o.rank)
            rescue = (
                not stringent
                and len(choices) == 2
                and choices[0].qual < BROAD_BQ_MIN
                and choices[1].qual >= 25
            )
            if not rescue:
                continue
            selected = choices[1]
        else:
            selected = max(group, key=lambda o: o.rank)
            if not stringent and selected.qual < BROAD_BQ_MIN:
                continue
        counts[selected.allele] += 1
        strands[selected.allele][selected.strand] += 1
    return {
        "counts": counts,
        "strands": strands,
        "n": sum(counts.values()),
        "total": len(observations.keys() | skips.keys()),
    }


def _record(target_obs, target_skips, key, observation_and_reason):
    obs, reason = observation_and_reason
    if obs is None:
        target_skips[key].append(reason)
    else:
        target_obs[key].append(obs)


def snp_counts(bam, chrom, pos):
    """Broad and stringent fragment counts at a one-based VCF coordinate."""
    pos0 = pos - 1
    broad, broad_skips = defaultdict(list), defaultdict(list)
    tight, tight_skips = defaultdict(list), defaultdict(list)
    for read in bam.fetch(chrom, pos0, pos):
        key = _template(read)
        _record(broad, broad_skips, key, _snp_read(read, pos0, stringent=False))
        _record(tight, tight_skips, key, _snp_read(read, pos0, stringent=True))
    broad = _collect(broad, broad_skips, stringent=False)
    tight = _collect(tight, tight_skips, stringent=True)
    return broad, tight


def exact_indel_counts(bam, fasta, chrom, pos, alleles):
    """Require an exact event and both five-base anchors on the same read."""
    anchor = 5
    left = pos - 1 - anchor
    right = pos - 1 + len(alleles[0]) + anchor
    if left < 0:
        return None
    window = fasta.fetch(chrom, left, right).upper()
    if (
        len(window) != right - left
        or not set(window) <= BASES
        or window[anchor:-anchor] != alleles[0]
    ):
        return None

    prefix, suffix = window[:anchor], window[-anchor:]
    broad, skipped = defaultdict(list), defaultdict(list)
    exact, stringent = defaultdict(list), defaultdict(list)
    for read in bam.fetch(chrom, left, right):
        key = _template(read)
        call = _event_read(read, left, right, anchor, prefix, suffix, alleles)
        _record(broad, skipped, key, call)
        obs, _ = call
        if obs is None:
            continue
        edges = {
            r: q for q, r in read.get_aligned_pairs(matches_only=True) if r in (left, right - 1)
        }
        span = read.query_sequence[edges[left] : edges[right - 1] + 1]
        if span != prefix + obs.allele + suffix:
            continue
        exact[key].append(obs)
        if (
            obs.mapq >= 30
            and obs.qual >= 30
            and read.is_proper_pair
            and not read.has_tag("SA")
            and not read.has_tag("XA")
        ):
            stringent[key].append(obs)

    def collapse(candidates):
        # Disagreement in the broader alignment calls invalidates the fragment
        # even when only one mate passes the exact sequence filter.
        admitted = {
            key: reads
            for key, reads in candidates.items()
            if len({obs.allele for obs in broad[key]}) == 1
        }
        return _collect(admitted, {}, stringent=False)

    return _collect(broad, skipped, stringent=False), collapse(exact), collapse(stringent)
