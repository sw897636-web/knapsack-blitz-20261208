"""Exact 0/1 knapsack solver for the make.fun "Knapsack Blitz" bounty.

Reads one batch of cases from /input/<id>.in and writes one answer per
case to /output/<id>.out.  Standard library only, deterministic, no
network access, and no use of standard input or standard output.

Dispatch per case (n = usable items, Weff = min(W, total weight)):
  * everything fits          -> total value
  * n <= 30                   -> meet in the middle (split by count)
  * otherwise                 -> sparse Pareto frontier first; when the
    frontier grows too wide it hands over to a windowed dense DP, picking
    the capacity DP or the value DP whichever is cheaper, and only when
    building that table is affordable.

Two fixes that must stay in place:
  * seeding a dense capacity DP from a Pareto frontier takes, for each
    weight, the largest value among frontier points of that weight;
  * the Pareto-to-dense handover only fires when the dense table is
    affordable (small outright, or small next to the frontier window).
"""

import os
from bisect import bisect_right

_INF = 1 << 62  # "infinity" for the min-weight value DP


# ---------------------------------------------------------------------------
# meet in the middle (n <= 30)
# ---------------------------------------------------------------------------


def _mitm(items, wcap):
    """Exact meet in the middle with halves split by count, not weight.

    Splitting by count keeps both halves near 2**(n/2) subsets even for
    skewed weights (one huge item plus many tiny ones), where a split by
    total weight would degenerate into 1 vs n-1 and blow up.

    Each half is reduced to its Pareto frontier: points packed into one
    int as (weight << sh) | value, with sh chosen so no value sum can
    carry into the weight bits.  The frontier is sorted by weight with
    strictly increasing values, so for any remaining capacity the best
    partner on the other side is found with one binary search.
    """

    def enum_half(part):
        pts = [0]
        for w, v in part:
            add = (w << sh) | v
            grown = [p + add for p in pts]
            # grown stays sorted, so cut the tail that no longer fits
            cut = bisect_right(grown, (wcap << sh) | mask)
            if cut < len(grown):
                grown = grown[:cut]
            pts += grown
            # keep pts sorted: the bisect cut above assumes grown is
            # sorted, which only holds when pts is sorted on entry
            pts.sort()
        pts.sort()
        out = []
        best = -1
        total = len(pts)
        for idx, p in enumerate(pts):
            # keep only the last (largest value) point of each weight
            if idx + 1 < total and (pts[idx + 1] >> sh) == (p >> sh):
                continue
            val = p & mask
            if val > best:
                out.append(p)
                best = val
        return out

    n = len(items)
    half = n // 2
    total_value = 0
    for _, v in items:
        total_value += v
    sh = total_value.bit_length()
    if sh < 1:
        sh = 1
    mask = (1 << sh) - 1
    left = enum_half(items[:half])
    right = enum_half(items[half:])
    best = 0
    for p in left:
        room = wcap - (p >> sh)
        idx = bisect_right(right, (room << sh) | mask) - 1
        if idx >= 0:
            val = (p & mask) + (right[idx] & mask)
            if val > best:
                best = val
    return best


# ---------------------------------------------------------------------------
# dense DP seeded from a Pareto frontier
# ---------------------------------------------------------------------------


def _cap_from(lst, sh, mask, rest, wcap, rem):
    """Dense capacity DP seeded from a Pareto frontier, then the rest.

    lst holds packed (weight, value) frontier points, sorted by weight
    with strictly increasing values.  dp[c] is the best value with total
    weight at most c.  Seeding fills each capacity interval between two
    frontier weights with the running best value; when several frontier
    points share one weight, only the largest of their values seeds the
    table (the same-weight fix).  The table only spans the reachable
    window [0, min(wcap, max frontier weight + rest weight)].
    """
    maxw = (lst[-1] >> sh) if lst else 0
    hi = maxw + rem
    if hi > wcap:
        hi = wcap
    dp = [0] * (hi + 1)
    pv = 0
    pw = 0
    for x in lst:
        w = x >> sh
        v = x & mask
        if w > pw:
            if pv:
                dp[pw:w] = [pv] * (w - pw)
            pw = w
        if v > pv:
            pv = v
    if pv and pw <= hi:
        dp[pw:hi + 1] = [pv] * (hi + 1 - pw)
    for w, v in rest:
        if w > hi:
            continue
        dp[w:] = [a if a >= d + v else d + v
                  for a, d in zip(dp[w:], dp[:hi + 1 - w])]
    return dp[hi]


def _val_from(lst, sh, mask, rest, wcap, cur, vrem, lb):
    """Dense value DP seeded from a Pareto frontier, then the rest.

    dp[val] is the lightest weight achieving total value val (or _INF
    when val is unreachable).  The frontier seeds dp with its own
    lightest weight per value; remaining items are then folded in with
    a descending 0/1 pass.  cur is the value already covered by the
    frontier, vrem the value still to come, so the table spans values
    0..cur+vrem; lb is a value already known to be achievable, so the
    final scan never falls below it.
    """
    top = cur + vrem
    dp = [_INF] * (top + 1)
    dp[0] = 0
    for x in lst:
        w = x >> sh
        v = x & mask
        if w < dp[v]:
            dp[v] = w
    for w, v in rest:
        if v > top:
            continue
        dp[v:] = [a if a <= d + w else d + w
                  for a, d in zip(dp[v:], dp[:top + 1 - v])]
    for val in range(top, lb - 1, -1):
        if dp[val] <= wcap:
            return val
    return lb


# ---------------------------------------------------------------------------
# sparse Pareto DP with handover to dense DP
# ---------------------------------------------------------------------------


def _pareto(items, wcap, tot, sumv, use_cap):
    """Sparse Pareto DP; hands over to dense DP when the frontier is wide.

    The frontier holds packed (weight, value) points, sorted by weight
    with strictly increasing values.  After each item, if the frontier
    has grown to more than a quarter of the dense table it would replace
    (len(lst) * 4 > width) and there are items left, it hands the rest
    over to _cap_from or _val_from -- but only when building that table
    is affordable: the full table is at most 2**23 cells, or at most
    64x the frontier window.  That affordability gate is what keeps a
    huge capacity (or a huge value sum) from ever becoming a giant
    dense table: in that case the sparse frontier simply carries on,
    which stays exact.
    """
    sh = sumv.bit_length()
    if sh < 1:
        sh = 1
    mask = (1 << sh) - 1
    lst = [0]
    n = len(items)
    vrem = sumv
    wrem = tot
    for i, (w, v) in enumerate(items):
        vrem -= v
        wrem -= w
        add = (w << sh) | v
        grown = [p + add for p in lst]
        cut = bisect_right(grown, (wcap << sh) | mask)
        if cut < len(grown):
            grown = grown[:cut]
        pts = lst + grown
        pts.sort()
        out = []
        best = -1
        total = len(pts)
        for idx, p in enumerate(pts):
            if idx + 1 < total and (pts[idx + 1] >> sh) == (p >> sh):
                continue
            val = p & mask
            if val > best:
                out.append(p)
                best = val
        lst = out
        if use_cap:
            maxw = lst[-1] >> sh
            width = wcap if wcap < maxw + wrem else maxw + wrem
            full = wcap
        else:
            width = sumv
            full = sumv
        if (len(lst) * 4 > width and i + 1 < n
                and (full <= 1 << 23 or full <= width << 6)):
            rest = items[i + 1:]
            if use_cap:
                return _cap_from(lst, sh, mask, rest, wcap, wrem)
            lb = lst[-1] & mask
            return _val_from(lst, sh, mask, rest, wcap,
                             sumv - vrem, vrem, lb)
    return lst[-1] & mask


def _solve(items, wcap):
    """Dispatch one case: all-fit, meet in the middle, or Pareto/dense."""
    tot = 0
    sumv = 0
    for w, v in items:
        tot += w
        sumv += v
    if tot <= wcap:
        return sumv
    n = len(items)
    if n <= 30:
        return _mitm(items, wcap)
    weff = wcap if wcap < tot else tot
    if n * weff <= n * sumv:
        # capacity DP is the cheaper dense table
        if weff <= 1 << 23 and n * weff <= 4_000_000:
            return _cap_from([0], 0, 0, items, wcap, tot)
        return _pareto(items, wcap, tot, sumv, True)
    if sumv <= 1 << 23 and n * sumv <= 4_000_000:
        return _val_from([0], 0, 0, items, wcap, 0, sumv, 0)
    return _pareto(items, wcap, tot, sumv, False)


# ---------------------------------------------------------------------------
# entry point: file in, file out
# ---------------------------------------------------------------------------


def main():
    """Read the batch from /input/<id>.in, write answers to /output/<id>.out."""
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    names = [nm for nm in os.listdir(in_dir) if nm.endswith(".in")]
    if not names:
        names = os.listdir(in_dir)
    name = names[0]
    with open(os.path.join(in_dir, name), "rb") as f:
        data = f.read()
    nums = list(map(int, data.split()))
    total_cases = nums[0]
    pos = 1
    out = []
    for _ in range(total_cases):
        n = nums[pos]
        wcap = nums[pos + 1]
        pos += 2
        ws = []
        vs = []
        for _ in range(n):
            ws.append(nums[pos])
            vs.append(nums[pos + 1])
            pos += 2
        if sum(ws) <= wcap:
            # every item fits: take them all
            out.append(str(sum(vs)))
            continue
        items = [(w, v) for w, v in zip(ws, vs) if w <= wcap and v]
        base = 0
        if 0 in ws:
            # weightless items are always taken, for free
            base = sum(v for w, v in items if not w)
            items = [it for it in items if it[0]]
        out.append(str(base + (_solve(items, wcap) if items else 0)))
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    os.makedirs(out_dir, exist_ok=True)
    stem = name[:-3] if name.endswith(".in") else name
    with open(os.path.join(out_dir, stem + ".out"), "w") as f:
        f.write("\n".join(out))
        if out:
            f.write("\n")


if __name__ == "__main__":
    main()
