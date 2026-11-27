"""Exact minimum circuit size of every n-input Boolean function (full binary basis B2).

Purpose: make the core gap of P vs NP concrete.
- Counting (Shannon 1949): almost every function needs ~2^n/n gates.
- Yet no *explicit* function is proven to need more than ~3.1n gates over B2
  (Li & Yang, STOC 2022; ~5n over the De Morgan basis U2).

Method: breadth-first search over sets of computed truth tables. A state is the
frozenset of node functions; each step adds one gate g(a, b) for a pair of existing
nodes and one of the 16 binary operations, minus the 4 that are constant or a bare
projection (they never shorten a minimal circuit). NOT a / NOT b are kept.
"""
import math
import sys
from itertools import combinations


def inputs(n):
    size = 1 << n
    return [sum(1 << r for r in range(size) if (r >> i) & 1) for i in range(n)]


def ops(mask):
    return [
        lambda a, b: a & b, lambda a, b: a & ~b & mask, lambda a, b: ~a & b & mask,
        lambda a, b: ~(a | b) & mask, lambda a, b: a | b, lambda a, b: (a | ~b) & mask,
        lambda a, b: (~a | b) & mask, lambda a, b: ~(a & b) & mask,
        lambda a, b: a ^ b, lambda a, b: ~(a ^ b) & mask,
        lambda a, b: ~a & mask, lambda a, b: ~b & mask,
    ]


def min_sizes(n, max_gates):
    mask = (1 << (1 << n)) - 1
    fs = ops(mask)
    start = frozenset(inputs(n))
    # Size 0: inputs and constants (constants are free in the usual convention).
    cost = {f: 0 for f in start}
    cost[0] = cost[mask] = 0
    frontier = {start}
    for k in range(1, max_gates + 1):
        nxt = set()
        for state in frontier:
            for a, b in combinations(state, 2):
                for op in fs:
                    g = op(a, b)
                    if g in state:
                        continue
                    cost.setdefault(g, k)
                    nxt.add(state | {g})
        frontier = nxt
        if len(cost) == 1 << (1 << n):
            break
    return cost


def main():
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 3
    cost = min_sizes(n, max_gates=8)
    total = 1 << (1 << n)
    dist = {}
    for c in cost.values():
        dist[c] = dist.get(c, 0) + 1
    print(f"n={n}: {len(cost)}/{total} functions reached")
    for c in sorted(dist):
        print(f"  size {c}: {dist[c]}")
    maj = sum(1 << r for r in range(1 << n) if bin(r).count("1") * 2 > n)
    par = sum(1 << r for r in range(1 << n) if bin(r).count("1") % 2)
    print(f"  MAJ_{n} size = {cost.get(maj)}, PARITY_{n} size = {cost.get(par)}")
    # Shannon: #circuits with s gates <= (16 (s+N)^2)^s ; must reach 2^(2^N) to cover all.
    print("  Shannon (most functions need) vs best explicit B2 lower bound known (~3.1N):")
    for N in (16, 32, 64, 128):
        s = 1
        while s * math.log2(16 * (s + N) ** 2) < 2 ** N:
            s *= 2
        lo, hi = s // 2, s
        while hi - lo > 1:
            mid = (lo + hi) // 2
            if mid * math.log2(16 * (mid + N) ** 2) < 2 ** N:
                lo = mid
            else:
                hi = mid
        print(f"    N={N:>3}: >= {hi:.3e} gates   vs   explicit ~{3.1 * N:.0f}")


if __name__ == "__main__":
    main()
