"""Step 2: monotone vs general circuit size for all monotone functions of n inputs.

Razborov (1985) proved exponential lower bounds for monotone circuits (CLIQUE),
but Razborov (1987) / Tardos (1988) showed monotone and general size can be
exponentially apart, so monotone bounds do not transfer. This script measures
where the gap already appears at tiny n.
"""
import sys
from itertools import combinations
import circuit_min as cm


def monotone_sizes(n, max_gates):
    mask = (1 << (1 << n)) - 1
    start = frozenset(cm.inputs(n))
    cost = {f: 0 for f in start}
    cost[0] = cost[mask] = 0
    frontier = {start}
    for k in range(1, max_gates + 1):
        nxt = set()
        for state in frontier:
            for a, b in combinations(state, 2):
                for g in (a & b, a | b):
                    if g not in state:
                        cost.setdefault(g, k)
                        nxt.add(state | {g})
        frontier = nxt
    return cost


n = int(sys.argv[1]) if len(sys.argv) > 1 else 3
gen = cm.min_sizes(n, 8)
mon = monotone_sizes(n, 8)
print(f"n={n}: {len(mon)} monotone functions")
gaps = [(f, mon[f], gen[f]) for f in mon if mon[f] > gen[f]]
print(f"  functions with monotone size > general size: {len(gaps)}")
for f, m, g in sorted(gaps, key=lambda t: t[1] - t[2], reverse=True):
    print(f"    truth table {f:0{1 << n}b}: monotone {m}, general {g}")
