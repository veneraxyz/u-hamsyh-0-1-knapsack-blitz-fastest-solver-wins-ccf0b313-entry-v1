import os
from bisect import bisect_right
from itertools import repeat
from math import comb
from operator import itemgetter

_first = itemgetter(0)
_second = itemgetter(1)


def _prune_by_value(items, W):
    # Exact pruning: a solution using k items of value v can swap them for
    # the k lightest items of value v without gaining weight, and k is
    # impossible once those k lightest already exceed W. So per value only
    # the lightest items whose prefix weight fits in W can ever matter.
    groups = {}
    for w, v in items:
        g = groups.get(v)
        if g is None:
            groups[v] = [w]
        else:
            g.append(w)
    kept = []
    append = kept.append
    for v, ws in groups.items():
        if len(ws) > 1:
            ws.sort()
        s = 0
        for w in ws:
            s += w
            if s > W:
                break
            append((w, v))
    return kept


def _prune_by_weight(items, W):
    # Exact pruning: at most floor(W / w) items of weight w can ever fit,
    # so per weight only the highest-value floor(W / w) items matter.
    groups = {}
    for w, v in items:
        g = groups.get(w)
        if g is None:
            groups[w] = [v]
        else:
            g.append(v)
    kept = []
    extend = kept.extend
    for w, vs in groups.items():
        k = W // w if w else len(vs)
        if len(vs) > k:
            vs.sort(reverse=True)
            vs = vs[:k]
        extend(zip(repeat(w), vs))
    return kept


def cap_dp(items, W):
    items = _prune_by_value(items, W)
    if len(items) > W:
        items = _prune_by_weight(items, W)
    dp = [0] * (W + 1)
    if W <= 256:
        # Benchmarked: explicit descending loop beats slice transitions
        # at small capacities (crossover near W=256-384).
        for w, v in items:
            for c in range(W, w - 1, -1):
                nv = dp[c - w] + v
                if nv > dp[c]:
                    dp[c] = nv
    else:
        for w, v in items:
            dp[w:] = [a if a > (t := b + v) else t for a, b in zip(dp[w:], dp)]
    return dp[W]


def value_dp(items, W, total_v):
    # dp[x] = minimum weight achieving total value x. Zero-weight items
    # are always taken (their DP transition would be a no-op), so peel
    # them off first. total_v is the pre-pruning total; the DP only needs
    # the smaller post-pruning total.
    if not items:
        return 0
    base = 0
    if min(map(_first, items)) == 0:
        rest = []
        for w, v in items:
            if w:
                rest.append((w, v))
            else:
                base += v
        items = rest
        if not items:
            return base
    items = _prune_by_value(items, W)
    tv = sum(map(_second, items))
    dp = [W + 1] * (tv + 1)
    dp[0] = 0
    if tv <= 512:
        # Benchmarked: explicit descending loop beats slice transitions
        # at small total values (crossover near tv=512-800).
        for w, v in items:
            for x in range(tv, v - 1, -1):
                nv = dp[x - v] + w
                if nv < dp[x]:
                    dp[x] = nv
    else:
        for w, v in items:
            dp[v:] = [a if a < (t := b + w) else t for a, b in zip(dp[v:], dp)]
    return base + next(x for x in range(tv, -1, -1) if dp[x] <= W)


def mitm(items, W):
    # Subsets are encoded as single ints (weight << K) | value, where
    # K = bit length of the total value, so value sums never carry into
    # the weight field: adding codes adds both fields, comparing a code
    # against ((W + 1) << K) - 1 tests weight <= W, and sorting codes
    # sorts by weight then value. Benchmarked ~2.5x faster than tuples.
    if not items:
        return 0
    # Heaviest first, dealt alternately so both halves prune similarly.
    items = sorted(items, reverse=True)
    K = max(1, sum(map(_second, items)).bit_length())
    mask = (1 << K) - 1
    limit = ((W + 1) << K) - 1

    def subsets(half):
        subs = [0]
        for w, v in half:
            code = (w << K) | v
            subs += [t for x in subs if (t := x + code) <= limit]
        return subs

    def pareto(subs):
        # Keep only non-dominated subsets: increasing weight, and value
        # strictly greater than every lighter subset's value.
        subs.sort()
        ws = []
        vs = []
        best = -1
        for x in subs:
            v = x & mask
            if v > best:
                best = v
                ws.append(x >> K)
                vs.append(v)
        return ws, vs

    a = subsets(items[0::2])
    b = subsets(items[1::2])
    br = bisect_right
    if max(len(a), len(b)) > 16384:
        # Large halves: sorting/Pareto-scanning both costs more than
        # bisecting every raw subset of the larger half against the
        # Pareto frontier of the smaller half. Still exact: every subset
        # of the raw half is considered, and for the other half the
        # frontier holds, per weight limit, the best achievable value.
        if len(b) < len(a):
            a, b = b, a
        aws, avs = pareto(a)
        return max((x & mask) + avs[br(aws, W - (x >> K)) - 1] for x in b)
    aws, avs = pareto(a)
    bws, bvs = pareto(b)
    if len(bws) < len(aws):
        aws, avs, bws, bvs = bws, bvs, aws, avs
    return max(v + avs[br(aws, W - w) - 1] for w, v in zip(bws, bvs))


def solve_case(items, W):
    if not items:
        return 0
    total_w = sum(map(_first, items))
    total_v = sum(map(_second, items))
    if total_w <= W:
        return total_v
    n = len(items)
    # Cost estimates in rough per-element units. Capacity DP benefits from
    # the per-weight top-k pruning, so its effective item count is capped
    # near W * H(W); meet-in-the-middle subsets cost far more per element
    # than a DP transition element, hence the large factor.
    INF = 1 << 62
    cap_cost = (W + 1) * min(n, W * (W.bit_length() + 1)) if W <= 2000000 else INF
    val_cost = (total_v + 1) * n if total_v <= 2000000 else INF
    mitm_cost = INF
    if n <= 128:
        # Cardinality bound: no feasible subset holds more than k items,
        # where k is the largest count whose k lightest weights fit in W.
        # That bounds each half's subset count by sum_{i<=k} C(half, i),
        # which is tiny when items are heavy even if n is large.
        s = 0
        k = 0
        for w in sorted(map(_first, items)):
            s += w
            if s > W:
                break
            k += 1
        per_subset = 8 + n // 8
        # Only need the bound up to where MITM stops being cheapest (or a
        # subset-count cap, unless MITM is the only feasible method).
        cap_s = 2000000
        best_other = min(cap_cost, val_cost)
        if best_other < INF:
            cap_s = min(cap_s, best_other // per_subset + 1)
        elif n <= 64:
            cap_s = INF
        subsets = 0
        for m in ((n + 1) // 2, n // 2):
            for i in range(min(k, m) + 1):
                subsets += comb(m, i)
                if subsets > cap_s:
                    break
            if subsets > cap_s:
                break
        if subsets <= cap_s:
            mitm_cost = subsets * per_subset
    if cap_cost <= val_cost and cap_cost <= mitm_cost:
        return cap_dp(items, W)
    if val_cost <= mitm_cost:
        return value_dp(items, W, total_v)
    return mitm(items, W)


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = None
    for entry in os.listdir(in_dir):
        if entry.endswith(".in"):
            name = entry
            break
    if name is None:
        return
    with open(os.path.join(in_dir, name), "rb") as f:
        data = f.read()
    nums = list(map(int, data.split()))
    out = []
    if nums:
        i = 1
        for _ in range(nums[0]):
            N = nums[i]
            W = nums[i + 1]
            i += 2
            ws = nums[i:i + 2 * N:2]
            vs = nums[i + 1:i + 2 * N:2]
            i += 2 * N
            items = [(w, v) for w, v in zip(ws, vs) if w <= W and v > 0]
            out.append(str(solve_case(items, W)))
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, name[:-3] + ".out"), "w") as f:
        if out:
            f.write("\n".join(out) + "\n")


if __name__ == "__main__":
    main()
