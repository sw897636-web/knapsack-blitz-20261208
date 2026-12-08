"""0/1 Knapsack Blitz - exact solver, stdlib only.

Per case: all-fit sum; Pareto meet-in-the-middle when n <= 30 and the
tables are big; otherwise a sparse Pareto DP that hands over to a windowed
capacity or value DP if its frontier grows as wide as the dense table.
"""

import os
from bisect import bisect_left, bisect_right
from itertools import accumulate, compress

INF = 1 << 62
_buf = [0]
_add = int.__add__
_lt = int.__lt__
_iszero = (0).__eq__

def _grow(need):
    if len(_buf) < need:
        _buf.extend([0] * (need - len(_buf)))

# ---------------------------------------------------------------- MITM
def _half(keys, wk, mask):
    """Sorted list of subset keys (w << S | v) with weight <= W.
    Pareto-pruned while pruning pays; plain doubling once it does not."""
    lst = [0]
    prune = True
    for k in keys:
        if prune:
            lst = lst + [x + k for x in lst]
            lst.sort()                      # merge of two sorted runs
            if lst[-1] > wk:
                del lst[bisect_right(lst, wk):]
            n0 = len(lst)
            vals = [x & mask for x in lst]
            lst = list(compress(lst, map(_lt, accumulate(vals, max,
                                    initial=-1), vals)))
            if n0 > 4096 and len(lst) * 8 > n0 * 7:
                prune = False
        else:
            lst += [x + k for x in lst]
    if not prune:
        lst.sort()
        if lst[-1] > wk:
            del lst[bisect_right(lst, wk):]
    return lst

def _mitm(ws, vs, wcap, sumv):
    sh = sumv.bit_length()
    mask = (1 << sh) - 1
    wk = (wcap << sh) | mask
    keys = [(w << sh) | v for w, v in zip(ws, vs)]
    h = len(keys) // 2
    a = _half(keys[:h], wk, mask)
    b = _half(keys[h:], wk, mask)
    if len(a) > len(b):
        a, b = b, a
    # Each a needs the best b with weight <= W - wa. Query keys
    # (W - wa + 1) << sh sort after every b of weight <= W - wa and before
    # every heavier nonempty b (b values are >= 1), so one stable sort of
    # b + queries and a running max answers all queries at C speed.
    a.reverse()
    wq = (wcap + 1) << sh
    q = [wq - x + (x & mask) for x in a]
    m = b[1:] + q
    m.sort()
    vals = [x & mask for x in m]
    best = compress(accumulate(vals, max), map(_iszero, vals))
    return max(map(_add, best, [x & mask for x in a]))

# ------------------------------------------------- Pareto -> dense DP
def _lower_bound(items, wcap):
    """Value of a feasible greedy solution (float ratio only orders it)."""
    lb = 0
    room = wcap
    for w, v in sorted(items, key=lambda t: t[1] / t[0], reverse=True):
        if w <= room:
            room -= w
            lb += v
    return lb

def _cap_from(lst, sh, mask, rest, wcap, rem):
    """Dense dp[c] = best value at weight <= c, seeded from the frontier,
    then the remaining items with the window [W - weight to come, W]."""
    _grow(wcap + 1)
    dp = _buf
    pw = 0
    pv = 0
    for x in lst:
        w = x >> sh
        v = x & mask
        if w > pw:
            dp[pw:w] = [pv] * (w - pw)
            pw = w
        if v > pv:
            pv = v
    dp[pw:wcap + 1] = [pv] * (wcap + 1 - pw)
    hi = wcap + 1
    for w, v in rest:
        rem -= w
        lo = wcap - rem
        if lo < w:
            lo = w
        dp[lo:hi] = [a if a > (c := b + v) else c
                     for a, b in zip(dp[lo:hi], dp[lo - w:hi - w])]
    return dp[wcap]

def _val_from(lst, sh, mask, rest, wcap, cur, vrem, lb):
    """Dense dp[x] = min weight reaching value >= x, seeded from the
    frontier; only x >= LB - (value still to come) can matter."""
    _grow(cur + vrem + 1)
    dp = _buf
    pos = 0
    for x in lst:
        v = x & mask
        if v >= pos:
            dp[pos:v + 1] = [x >> sh] * (v + 1 - pos)
            pos = v + 1
    dp[pos:cur + 1] = [INF] * (cur + 1 - pos)
    for w, v in rest:
        nc = cur + v
        dp[cur + 1:nc + 1] = [INF] * v
        vrem -= v
        lo = lb - vrem
        if lo < v:
            lo = v
        if nc >= lo:
            dp[lo:nc + 1] = [a if a < (c := b + w) else c
                             for a, b in zip(dp[lo:nc + 1],
                                             dp[lo - v:nc + 1 - v])]
        cur = nc
    while dp[cur] > wcap:
        cur -= 1
    return cur

def _pareto(items, wcap, tot, sumv, use_cap):
    """Exact sparse DP over (weight, value) Pareto points, keys packed as
    w << S | v. Prunes: weight > W; dominated points; all points light
    enough to take every remaining item collapse to the best one; points
    that cannot reach the greedy bound even with every remaining item.
    Hands over to dense DP when the frontier gets too wide."""
    items.sort(reverse=True)
    lb = _lower_bound(items, wcap)
    sh = sumv.bit_length()
    mask = (1 << sh) - 1
    wk = (wcap << sh) | mask
    keyv = mask.__and__
    lst = [0]
    rem = tot
    vrem = sumv
    n = len(items)
    for i in range(n):
        w, v = items[i]
        k = (w << sh) | v
        rem -= w
        vrem -= v
        lst += [x + k for x in lst]
        lst.sort()
        if lst[-1] > wk:
            del lst[bisect_right(lst, wk):]
        vals = [x & mask for x in lst]
        lst = list(compress(lst, map(_lt, accumulate(vals, max, initial=-1),
                                     vals)))
        thr = wcap - rem
        if thr > 0:
            j = bisect_right(lst, (thr << sh) | mask)
            if j > 1:
                del lst[:j - 1]
        need = lb - vrem
        if need > 0:
            j = bisect_left(lst, need, key=keyv)
            if j:
                del lst[:j]
        # One Pareto step costs ~4x a dense cell per point; hand over
        # once the frontier is wider than a quarter of the dense window.
        if use_cap:
            p = tot - rem
            width = (wcap if p > wcap else p) - (thr if thr > 0 else 0)
        else:
            width = sumv - vrem - (need if need > 0 else 0)
        full = wcap if use_cap else sumv
        if len(lst) * 4 > width and i + 1 < n and (full <= 1 << 23 or full <= width << 6):
            rest = items[i + 1:]
            if use_cap:
                return _cap_from(lst, sh, mask, rest, wcap, rem)
            return _val_from(lst, sh, mask, rest, wcap, sumv - vrem, vrem,
                             lb)
    return lst[-1] & mask

def _top_per_weight(items, wcap):
    """At most W // w items of weight w fit; keep the most valuable."""
    items.sort(reverse=True)
    out = []
    lw = -1
    left = 0
    for it in items:
        w = it[0]
        if w != lw:
            lw = w
            left = wcap // w
        if left:
            left -= 1
            out.append(it)
    return out

def _top_per_value(items, wcap):
    """No feasible set has more than kmax items; per value keep the
    kmax lightest."""
    kmax = bisect_right(list(accumulate(sorted([w for w, _ in items]))),
                        wcap)
    items.sort(key=lambda t: (t[1], t[0]))
    out = []
    lv = -1
    left = 0
    for it in items:
        v = it[1]
        if v != lv:
            lv = v
            left = kmax
        if left:
            left -= 1
            out.append(it)
    return out

# ------------------------------------------------------------ driver
def _solve(items, wcap):
    n = len(items)
    tot = 0
    sumv = 0
    for w, v in items:
        tot += w
        sumv += v
    if tot <= wcap:
        return sumv
    cap_cells = n * wcap
    val_cells = n * sumv
    if n <= 30:
        mitm_cost = (1 << (n - n // 2)) * 6
        if mitm_cost < cap_cells and mitm_cost < val_cells:
            return _mitm([w for w, _ in items], [v for _, v in items],
                         wcap, sumv)
    use_cap = cap_cells <= val_cells
    if n > 30:
        items = (_top_per_weight if use_cap else _top_per_value)(items, wcap)
        tot = 0
        sumv = 0
        for w, v in items:
            tot += w
            sumv += v
        if tot <= wcap:
            return sumv
    if use_cap:
        if cap_cells <= 4096:
            items.sort(reverse=True)
            return _cap_from([0], 0, 0, items, wcap, tot)
    elif val_cells <= 4096:
        return _val_from([0], 0, 0, items, wcap, 0, sumv, 0)
    return _pareto(items, wcap, tot, sumv, use_cap)

def main():
    indir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    name = sorted(os.listdir(indir))[0]
    with open(os.path.join(indir, name), "rb") as f:
        nums = list(map(int, f.read().split()))
    out = []
    p = 1
    for _ in range(nums[0]):
        n0 = nums[p]
        wcap = nums[p + 1]
        p += 2
        e = p + 2 * n0
        ws = nums[p:e:2]
        vs = nums[p + 1:e:2]
        p = e
        if sum(ws) <= wcap:
            out.append(str(sum(vs)))
            continue
        items = [(w, v) for w, v in zip(ws, vs) if w <= wcap and v]
        base = 0
        if 0 in ws:
            base = sum(v for w, v in items if not w)
            items = [it for it in items if it[0]]
        out.append(str(base + (_solve(items, wcap) if items else 0)))
    outdir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    os.makedirs(outdir, exist_ok=True)
    stem = name[:-3] if name.endswith(".in") else name
    with open(os.path.join(outdir, stem + ".out"), "w") as f:
        f.write("\n".join(out) + "\n")

if __name__ == "__main__":
    main()
