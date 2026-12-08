"""0/1 Knapsack Blitz — fastest exact solver.

Per case, picks the cheapest exact method for the bound the case meets:
all-fit sum, meet-in-the-middle (n <= 30), capacity DP, or value DP.
Reads /input/<id>.in, writes <output-dir>/<id>.out. Stdlib only.
"""

import os
from bisect import bisect_right

INF = 1 << 62

# Reusable DP buffers, grown once to the largest size a file needs and
# reset by C-speed slice assignment of the touched prefix only.
_cap = []
_zero = []
_val = []
_inf = []


def _grow(buf, fill, need):
    if len(buf) < need:
        buf.extend([fill] * (need - len(buf)))


def _cap_dp(ws, vs, weff):
    """Max value with capacity weff. dp[c] = best value at weight <= c."""
    need = weff + 1
    _grow(_cap, 0, need)
    _grow(_zero, 0, need)
    dp = _cap
    dp[:need] = _zero[:need]
    for w, v in zip(ws, vs):
        # Both slices are snapshots of the pre-item state, so each item
        # is used at most once. Comprehension beats an explicit loop.
        dp[w:need] = [a if a >= b + v else b + v
                      for a, b in zip(dp[w:need], dp[:need - w])]
    return dp[weff]


def _val_dp(ws, vs, wcap, sumv):
    """Min weight for each exact value; answer is the largest value
    whose min weight fits. dp[v] = min weight reaching value v."""
    need = sumv + 1
    _grow(_val, INF, need)
    _grow(_inf, INF, need)
    dp = _val
    dp[:need] = _inf[:need]
    dp[0] = 0
    cur = 0
    for w, v in zip(ws, vs):
        dp[v:v + cur + 1] = [a if a <= b + w else b + w
                             for a, b in zip(dp[v:v + cur + 1],
                                             dp[:cur + 1])]
        cur += v
    while cur > 0 and dp[cur] > wcap:
        cur -= 1
    return cur


def _mitm(ws, vs, wcap):
    """Meet in the middle. Halves split by balanced weight sums, the
    second half Pareto-pruned (increasing weight, strictly increasing
    best value), the first half matched with bisect (<=, exact fits
    included)."""
    order = sorted(range(len(ws)), key=lambda i: -ws[i])
    h1w, h1v, h2w, h2v = [], [], [], []
    s1 = s2 = 0
    for i in order:
        if s1 <= s2:
            h1w.append(ws[i])
            h1v.append(vs[i])
            s1 += ws[i]
        else:
            h2w.append(ws[i])
            h2v.append(vs[i])
            s2 += ws[i]
    subs2 = [(0, 0)]
    for w, v in zip(h2w, h2v):
        subs2 += [(sw + w, sv + v) for sw, sv in subs2]
    subs2.sort()
    pw = []
    pv = []
    best = -1
    for w, v in subs2:
        if v > best:
            best = v
            pw.append(w)
            pv.append(v)
    subs1 = [(0, 0)]
    for w, v in zip(h1w, h1v):
        subs1 += [(sw + w, sv + v) for sw, sv in subs1]
    ans = 0
    for w, v in subs1:
        rem = wcap - w
        if rem < 0:
            continue
        j = bisect_right(pw, rem) - 1
        if j >= 0:
            tot = v + pv[j]
            if tot > ans:
                ans = tot
    return ans


def _solve(ws, vs, wcap, sumw, sumv):
    n = len(ws)
    if n == 0 or wcap == 0:
        return 0
    if sumw <= wcap:
        return sumv
    weff = wcap if wcap < sumw else sumw
    cap_cost = n * weff
    val_cost = n * sumv
    if n <= 30:
        mitm_cost = ((1 << (n // 2)) + (1 << (n - n // 2))) * 4
        if mitm_cost < cap_cost and mitm_cost < val_cost:
            return _mitm(ws, vs, wcap)
    if cap_cost <= val_cost:
        return _cap_dp(ws, vs, weff)
    return _val_dp(ws, vs, wcap, sumv)


def main():
    indir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    names = sorted(os.listdir(indir))
    name = names[0]
    with open(os.path.join(indir, name), "rb") as f:
        data = f.read()
    nums = list(map(int, data.split()))
    p = 0
    t = nums[0]
    p = 1
    out = []
    for _ in range(t):
        n0 = nums[p]
        wcap = nums[p + 1]
        p += 2
        ws = []
        vs = []
        sumw = 0
        sumv = 0
        for _ in range(n0):
            w = nums[p]
            v = nums[p + 1]
            p += 2
            if w <= wcap and v > 0:
                ws.append(w)
                vs.append(v)
                sumw += w
                sumv += v
        out.append(str(_solve(ws, vs, wcap, sumw, sumv)))
    outdir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    os.makedirs(outdir, exist_ok=True)
    stem = name[:-3] if name.endswith(".in") else name
    with open(os.path.join(outdir, stem + ".out"), "w") as f:
        f.write("\n".join(out) + "\n")


if __name__ == "__main__":
    main()
