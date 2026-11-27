"""Step 3: SAT-based exact synthesis of minimum B2 circuits for all 4-input functions.

Encoding (single-output, after Kojevnikov-Kulikov-Yaroslavtsev 2009 / Knuth 7.2.2.2):
  gate i in [n, n+s): x[i][t] = value on row t, op[i][bc] = truth table of its operator,
  sel[i][(j,k)] = gate i reads nodes j < k < i. The last gate is the output.
Symmetry breaking: every gate except the last feeds a later gate; no gate is constant
or a (negated) projection; gate input pairs are non-decreasing in colex order.
Size is NPN-invariant in B2 for sizes >= 1, so only one function per NPN class is solved.
"""
import itertools
import sys
import time
from pysat.card import CardEnc
from pysat.formula import IDPool
from pysat.solvers import Cadical153

N = int(sys.argv[1]) if len(sys.argv) > 1 else 4
ROWS = 1 << N


def bit(f, t):
    return (f >> t) & 1


def solvable(f, s):
    pool = IDPool()
    cl = []
    gates = range(N, N + s)
    x = {(i, t): pool.id(("x", i, t)) for i in gates for t in range(ROWS)}
    op = {(i, bc): pool.id(("op", i, bc)) for i in gates for bc in range(4)}
    sel = {}
    for i in gates:
        pairs = list(itertools.combinations(range(i), 2))
        for p in pairs:
            sel[i, p] = pool.id(("sel", i, p))
        lits = [sel[i, p] for p in pairs]
        cl += CardEnc.equals(lits=lits, bound=1, vpool=pool).clauses

    def val(node, t):  # (literal or None, constant or None)
        return (None, (t >> node) & 1) if node < N else (x[node, t], None)

    for (i, (j, k)), sv in sel.items():
        for t in range(ROWS):
            (lj, cj), (lk, ck) = val(j, t), val(k, t)
            for b in ((cj,) if lj is None else (0, 1)):
                for c in ((ck,) if lk is None else (0, 1)):
                    pre = [-sv]
                    if lj is not None:
                        pre.append(-lj if b else lj)
                    if lk is not None:
                        pre.append(-lk if c else lk)
                    o = op[i, 2 * b + c]
                    cl.append(pre + [-x[i, t], o])   # x=1 -> op(b,c)=1
                    cl.append(pre + [x[i, t], -o])   # x=0 -> op(b,c)=0
    last = N + s - 1
    for t in range(ROWS):
        cl.append([x[last, t] if bit(f, t) else -x[last, t]])
    trivial = [(0, 0, 0, 0), (1, 1, 1, 1), (0, 0, 1, 1), (1, 1, 0, 0), (0, 1, 0, 1), (1, 0, 1, 0)]
    for i in gates:
        for pat in trivial:
            cl.append([-op[i, bc] if v else op[i, bc] for bc, v in enumerate(pat)])
    colex = lambda p: (p[1], p[0])
    for i in gates:
        if i + 1 < N + s:
            for p in itertools.combinations(range(i), 2):
                for q in itertools.combinations(range(i + 1), 2):
                    if colex(q) < colex(p):
                        cl.append([-sel[i, p], -sel[i + 1, q]])
    for i in gates:
        if i != last:
            cl.append([sv for (g, p), sv in sel.items() if g > i and i in p])
    with Cadical153(bootstrap_with=cl) as solver:
        return solver.solve()


def npn_orbit(f):
    orbit = set()
    for perm in itertools.permutations(range(N)):
        for neg in range(ROWS):
            g = 0
            for t in range(ROWS):
                src = 0
                for i in range(N):
                    if ((t >> perm[i]) & 1) ^ ((neg >> i) & 1):
                        src |= 1 << i
                g |= bit(f, src) << t
            orbit.add(g)
            orbit.add(g ^ ((1 << ROWS) - 1))
    return orbit


def main():
    t0 = time.time()
    proj = {sum(1 << t for t in range(ROWS) if (t >> i) & 1) for i in range(N)}
    full = (1 << ROWS) - 1
    seen, dist, classes = set(), {}, 0
    for f in range(1 << ROWS):
        if f in seen:
            continue
        orb = npn_orbit(f)
        seen |= orb
        classes += 1
        if f in (0, full):
            sizes = {g: 0 for g in orb}
        elif f in proj or (full ^ f) in proj:
            sizes = {g: (0 if g in proj else 1) for g in orb}
        else:
            s = 1
            while not solvable(f, s):
                s += 1
            sizes = {g: s for g in orb}
            print(f"  class {classes}: size {s} x{len(orb)} ({time.time() - t0:.0f}s)", flush=True)
        for c in sizes.values():
            dist[c] = dist.get(c, 0) + 1
    print(f"n={N}: {classes} NPN classes, {len(seen)} functions, {time.time() - t0:.1f}s")
    for c in sorted(dist):
        print(f"  size {c}: {dist[c]}")


if __name__ == "__main__":
    sys.exit(main())
