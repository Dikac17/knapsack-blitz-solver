"""Exact 0/1 knapsack batch solver.

Reads the single batch file in /input (<id>.in) and writes one exact
maximum total value per case to /output/<id>.out.  Standard library
only, no network, deterministic.

Method, chosen per case by estimated cost (every case in the task
meets at least one bound that makes one of these fast):

* all usable items fit          -> their total value;
* capacity DP packed into one big integer (SWAR: one lane per
  capacity, lane-wise max done with a guard bit per lane), used when
  the capacity is not large; a fractional-knapsack upper bound on
  the answer keeps the lanes narrow when the DP is big enough for
  the bound to pay for its sort;
* value DP packed the same way (one lane per total value, storing
  the minimum weight, lane-wise min), used when the total value is
  not large; lanes above the same fractional bound are dropped,
  since the optimum cannot reach them;
* otherwise (few items, huge capacity and values) a Pareto-frontier
  merge, falling back to meet-in-the-middle if the frontier grows
  too large.

When there are very many items but a tiny capacity, items sharing a
weight are first compressed: at most floor(W / w) items of weight w
can ever be taken, so only that many of the most valuable ones are
kept.  That never changes the optimum.
"""

import os
import sys
from bisect import bisect_right
from heapq import nlargest
from itertools import repeat


def _repunit(lanes, lane_bits):
    """Integer with a 1 at the base of each of `lanes` lanes."""
    rep = 1
    block = 1
    while block < lanes:
        rep |= rep << (lane_bits * block)
        block <<= 1
    return rep & ((1 << (lane_bits * lanes)) - 1)


# Packed-DP setup (repunit, all-ones mask, guard bits) depends only
# on the lane geometry, and a batch of many small cases reuses the
# same few geometries, so small setups are cached across cases.
# Large setups are rebuilt each time instead of pinning big integers
# in memory for geometries that may never repeat.
_SETUP_CACHE = {}


def _packed_setup(lanes, lane_bits):
    key = (lanes, lane_bits)
    setup = _SETUP_CACHE.get(key)
    if setup is None:
        rep = _repunit(lanes, lane_bits)
        setup = (rep, (1 << (lane_bits * lanes)) - 1, rep << (lane_bits - 1))
        if lane_bits * lanes <= 8192:
            _SETUP_CACHE[key] = setup
    return setup


def _fractional_bound(items, cap, total_value):
    """Upper bound on the optimum from the fractional knapsack.

    Items are taken in decreasing value/weight ratio (float ratios
    only order the items; near-ties may swap, which moves the bound
    by a relative ~2**-50 at most) and the last item fractionally.
    The +2 and the relative margin absorb that ordering effect and
    float rounding, so the result never drops below the true
    optimum.  It is also never above the total value.
    """
    remaining = cap
    frac = 0.0
    # (Weight 0 is outside the spec, but sorting it first as an
    # infinite ratio keeps the bound correct even if it appears.)
    for w, v in sorted(
            items, key=lambda x: x[1] / x[0] if x[0] else float("inf"),
            reverse=True):
        if w <= remaining:
            remaining -= w
            frac += v
        else:
            frac += v * remaining / w
            break
    whole = int(frac)
    bound = whole + 2 + (whole >> 42)
    return bound if bound < total_value else total_value


def _capacity_dp(items, cap, total_value, max_value):
    """Exact optimum by DP over capacities, SWAR-packed.

    Lane c stores C + (best value within capacity c), where
    C = max_value + 1.  The bias makes the lanes below an item's
    weight harmless: shifting the packed integer left by w lanes
    leaves zeros there, adding the item's value to every lane gives
    v < C in those lanes, so the lane-wise max keeps the old lane.
    Lane width leaves one guard bit above every stored value; the
    stored values are bounded by C plus a fractional-knapsack upper
    bound on the answer, which keeps lanes narrow.
    """
    bound = total_value
    if len(items) * (cap + 1) >= 50_000:
        # The fractional bound (valid for every capacity up to cap,
        # hence for every lane) narrows the lanes; below this DP
        # size its sort costs more than the narrower lanes save.
        bound = _fractional_bound(items, cap, total_value)
    bias = max_value + 1
    lane_bits = (bias + bound).bit_length() + 1
    lanes = cap + 1
    rep, full, guard = _packed_setup(lanes, lane_bits)
    dp = rep * bias
    # Items are usable (w <= cap, v > 0) by solve_case's contract,
    # so the hot loop needs no per-item validity check.
    for w, v in items:
        cand = ((dp << (w * lane_bits)) + rep * v) & full
        # Lane-wise max(dp, cand): the guard bit of (dp|guard)-cand
        # is set exactly in lanes where dp >= cand (no lane borrows,
        # both sides stay below the guard bit).  Expanding that bit
        # to the lane's low bits gives a select mask.
        mask = ((dp | guard) - cand) & guard
        mask -= mask >> (lane_bits - 1)
        dp = cand ^ ((dp ^ cand) & mask)
    return ((dp >> (cap * lane_bits)) & ((1 << lane_bits) - 1)) - bias


def _value_dp(items, cap, total_value, max_weight):
    """Exact optimum by DP over total values, SWAR-packed.

    Lane t stores the minimum weight achieving total value t, or
    cap + 1 (infinity) when t is unreachable within the capacity
    that matters.  Lane-wise min uses the same guard-bit trick.
    Lanes above a fractional-knapsack upper bound on the answer
    are not stored at all: the optimum cannot reach them, and
    transitions into the kept lanes never pass through them.
    """
    bound = total_value
    if total_value >= 64:
        bound = _fractional_bound(items, cap, total_value)
    inf = cap + 1
    lane_bits = (inf + max_weight).bit_length() + 1
    lanes = bound + 1
    rep, full, guard = _packed_setup(lanes, lane_bits)
    dp = (rep * inf) & ~((1 << lane_bits) - 1)  # lane 0: weight 0
    masks = {}
    for w, v in items:
        if v > bound:
            continue  # above the bound (items are usable otherwise)
        cand = (dp << (v * lane_bits)) + rep * w
        # Lanes below v have no predecessor: force them to infinity
        # and drop lanes above the bound.
        pair = masks.get(v)
        if pair is None:
            low = (1 << (v * lane_bits)) - 1
            pair = (full ^ low, (rep * inf) & low)
            masks[v] = pair
        cand = (cand & pair[0]) | pair[1]
        # Lane-wise min(dp, cand): guard bit set where cand >= dp.
        mask = ((cand | guard) - dp) & guard
        mask -= mask >> (lane_bits - 1)
        dp = cand ^ ((dp ^ cand) & mask)
    # Every lane holds at most inf = cap + 1, so the guard bit of
    # (rep*cap | guard) - dp survives exactly in lanes whose weight
    # fits the capacity (lane 0 always does).  The highest such
    # lane is the answer; reading it off the bit length replaces a
    # lane-by-lane scan that repeatedly shifts the packed integer.
    fits = ((rep * cap | guard) - dp) & guard
    return (fits.bit_length() - lane_bits) // lane_bits


def _frontier(items, cap, total_value, limit_size=3000):
    """Pareto-frontier merge; returns None if the frontier explodes.

    Subsets are packed as (weight << vb) | value and kept sorted by
    weight with strictly increasing values (nondominated pairs).
    For random large items this frontier stays tiny; for strongly
    correlated items it can grow exponentially, hence the cap and
    the meet-in-the-middle fallback.
    """
    vb = total_value.bit_length() or 1
    vmask = (1 << vb) - 1
    limit = (cap << vb) | vmask
    frontier = [0]
    for w, v in items:
        delta = (w << vb) | v
        shifted = [y for s in frontier if (y := s + delta) <= limit]
        merged = sorted(frontier + shifted)
        out = []
        append = out.append
        best = -1
        for s in merged:
            value = s & vmask
            if value > best:
                best = value
                append(s)
        frontier = out
        if len(frontier) > limit_size:
            return None
    return frontier[-1] & vmask


def _meet_in_the_middle(items, cap, total_value):
    """Exact optimum by enumerating both halves (packed subsets)."""
    vb = total_value.bit_length() or 1
    vmask = (1 << vb) - 1
    limit = (cap << vb) | vmask

    def enumerate_half(part):
        subsets = [0]
        for w, v in part:
            delta = (w << vb) | v
            subsets += [y for s in subsets if (y := s + delta) <= limit]
        return subsets

    half = len(items) // 2
    second = enumerate_half(items[half:])
    second.sort()
    weights = []
    values = []
    wappend = weights.append
    vappend = values.append
    best = -1
    for s in second:
        value = s & vmask
        if value > best:
            best = value
            wappend(s >> vb)
            vappend(value)
    answer = 0
    for s in enumerate_half(items[:half]):
        i = bisect_right(weights, cap - (s >> vb)) - 1
        total = (s & vmask) + values[i]
        if total > answer:
            answer = total
    return answer


def _compress(items, cap):
    """Keep only the floor(cap/w) most valuable items of each weight."""
    buckets = [[] for _ in range(cap + 1)]
    for w, v in items:
        buckets[w].append(v)
    out = []
    for w in range(1, cap + 1):
        bucket = buckets[w]
        if not bucket:
            continue
        keep = cap // w
        if len(bucket) > keep:
            if len(bucket) > 64 and keep * keep < len(bucket):
                # Keeping very few of many: a heap selection beats
                # sorting the whole bucket.  (Measured crossover;
                # for larger keep fractions the sort wins.)
                bucket = nlargest(keep, bucket)
            else:
                bucket.sort(reverse=True)
                del bucket[keep:]
        out.extend(zip(repeat(w), bucket))
    return out


def solve_case(items, cap, total_weight=None, total_value=None,
               max_value=None, max_weight=None):
    """Exact optimum for one case; items are usable (w <= cap, v > 0).

    The caller may pass the items' totals and maxima when it already
    knows them (main does, whenever no item was filtered out: its
    separate weight/value lists let the C-level sum/max builtins do
    that work instead of a Python pass over the item tuples here).
    Compression, when it applies, shrinks the list first and the
    statistics are then recomputed on the survivors.
    """
    if total_weight is None:
        # One explicit pass beats four generator passes (sum/max
        # over w and over v) at every item count measured.
        total_weight = total_value = max_value = max_weight = 0
        for w, v in items:
            total_weight += w
            total_value += v
            if v > max_value:
                max_value = v
            if w > max_weight:
                max_weight = w
    if total_weight <= cap:
        return total_value
    if cap <= 1024 and len(items) > 2000:
        items = _compress(items, cap)
        total_value = max_value = max_weight = 0
        for w, v in items:
            total_value += v
            if v > max_value:
                max_value = v
            if w > max_weight:
                max_weight = w
    elif max_value is None:
        max_value = max_weight = 0
        for w, v in items:
            if v > max_value:
                max_value = v
            if w > max_weight:
                max_weight = w
    # Estimated packed-DP sizes in bits; the cheaper one wins, and
    # meet-in-the-middle takes over when both are huge but the item
    # count is small (the only remaining shape the task allows).
    cap_bits = (cap + 1) * ((total_value + max_value).bit_length() + 1)
    val_bits = (total_value + 1) * (
        (min(total_weight, cap + 1) + max_weight).bit_length() + 1
    )
    if len(items) <= 34 and cap_bits > 400_000 and val_bits > 400_000:
        answer = _frontier(items, cap, total_value)
        if answer is None:
            answer = _meet_in_the_middle(items, cap, total_value)
        return answer
    if cap_bits <= val_bits:
        return _capacity_dp(items, cap, total_value, max_value)
    return _value_dp(items, cap, total_value, max_weight)


def main():
    in_path = None
    out_path = None
    if os.path.isdir("/input"):
        names = [n for n in os.listdir("/input") if n.endswith(".in")]
        if names:
            in_path = "/input/" + names[0]
            out_path = "/output/" + names[0][:-3] + ".out"
    if in_path is None and len(sys.argv) > 1:
        # Local-testing fallback only; the grader passes no arguments
        # and always provides the file under /input.
        in_path = sys.argv[1]
        out_path = sys.argv[2] if len(sys.argv) > 2 else None
    if in_path is None:
        return
    with open(in_path, "rb") as fh:
        nums = list(map(int, fh.read().split()))
    answers = []
    pos = 1
    for _ in range(nums[0]):
        n = nums[pos]
        cap = nums[pos + 1]
        pos += 2
        if n == 0:
            answers.append(0)
            continue
        weights = nums[pos:pos + 2 * n:2]
        values = nums[pos + 1:pos + 2 * n:2]
        pos += 2 * n
        total_weight = sum(weights)
        if total_weight <= cap:
            answers.append(sum(values))
            continue
        items = [(w, v) for w, v in zip(weights, values) if w <= cap and v]
        if not items:
            answers.append(0)
        elif len(items) == n:
            # Nothing was filtered out, so the totals computed here
            # are the items' totals; hand them over instead of
            # letting solve_case recompute them.  The maxima come
            # from C-level max() over the lists already in hand --
            # except on the compression shape (tiny capacity, very
            # many items), where solve_case recomputes statistics on
            # the compressed survivors and maxima here would be
            # wasted work.
            if cap <= 1024 and n > 2000:
                answers.append(
                    solve_case(items, cap, total_weight, sum(values)))
            else:
                answers.append(solve_case(
                    items, cap, total_weight, sum(values),
                    max(values), max(weights)))
        else:
            answers.append(solve_case(items, cap))
    text = "\n".join(map(str, answers)) + "\n"
    if out_path is None:
        sys.stdout.write(text)
    else:
        directory = os.path.dirname(out_path)
        if directory:
            os.makedirs(directory, exist_ok=True)
        with open(out_path, "w") as fh:
            fh.write(text)


if __name__ == "__main__":
    main()
