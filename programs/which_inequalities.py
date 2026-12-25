"""What do the brackets (3) of Theorem 2 imply?  (Section 7 of the paper.)  Entropies of five wedges A, B, C, D, E of a disc, O the outside,
the state of all six is pure; units of 180 degrees.  Known laws: strong subadditivity (SSA), monogamy (MMI), and the brackets
    S(X) - S(rest of the disc) >= (angle(X)/180 - 1) S(ABCDE)     for neighbouring wedges X with a total angle >= 180 degrees.
Tests, in exact rational arithmetic:
 (1) the cyclic inequality C5 is the sum of five brackets, if no two neighbours have more than 180 degrees together;
 (2) otherwise, in the examples, C5 does not follow from the known laws;
 (3) Q_E and Q_7, which are violated by regions near a null plane, do not follow: 12 choices of the angles, all 12 cyclic orders.
"Does not follow" is shown by an explicit list of 31 rational numbers S(.) which obeys all the laws and violates the inequality; a linear
program (floating point) proposes the list, and it is then checked with fractions.  Controls at the end must fail."""
import sys
from fractions import Fraction as Fr
from itertools import combinations, permutations
import numpy as np
from scipy.optimize import linprog

ALL, N = 63, 31
def vec(terms):
    z = [Fr(0)] * 32
    for S, c in terms:
        S &= ALL
        if S in (0, ALL): continue
        z[S if not S & 32 else ALL ^ S] += Fr(c)
    return tuple(z[1:])

laws = set()
for i, j in combinations(range(6), 2):
    for K in range(64):
        if not (K >> i & 1 or K >> j & 1): laws.add(vec([(K | 1 << i, 1), (K | 1 << j, 1), (K, -1), (K | 1 << i | 1 << j, -1)]))
for A in range(1, 64):
    for B in range(A + 1, 64):
        if A & B: continue
        for C in range(B + 1, 64):
            if C & (A | B) or A | B | C == ALL: continue
            laws.add(vec([(A | B, 1), (A | C, 1), (B | C, 1), (A, -1), (B, -1), (C, -1), (A | B | C, -1)]))
laws = sorted(laws)

S = lambda s: sum(1 << "ABCDE".index(c) for c in s)
QE = vec([(S(s), 1) for s in "ABE ACE ADE BDE CDE".split()] + [(S(s), -1) for s in "ABDE ACDE BCE AE DE".split()])
Q7 = tuple(a + b for a, b in zip(QE, vec([(S(s), 1) for s in ("AD", "BC")] + [(S(s), -1) for s in "A B C D".split()])))
arc = lambda j, l: sum(1 << (j + k) % 5 for k in range(l))
C5 = vec([(arc(j, 3), 1) for j in range(5)] + [(arc(j, 2), -1) for j in range(5)] + [(31, -1)])

def brackets(order, ang, factor=1):
    out = []
    for j in range(5):
        for l in range(1, 5):
            X = [order[(j + k) % 5] for k in range(l)]; x = sum(ang[(j + k) % 5] for k in range(l)) - 180
            if 0 <= x < 180:
                M = sum(1 << q for q in X); out.append(vec([(M, 1), (31 ^ M, -1), (31, -Fr(factor * x, 180))]))
    return out

def counterexample(q, rows):
    """31 fractions that obey all rows and violate q, or None if the linear program finds none.  Slack t keeps the rounding harmless."""
    G = np.array([[float(c) for c in r] for r in rows]); f = np.array([float(c) for c in q])
    A = np.hstack([-G, np.ones((len(G), 1))]); A = np.vstack([A, np.append(f, 1.0)])          # G s >= t, q.s <= -t
    r = linprog(np.append(np.zeros(N), -1.0), A_ub=A, b_ub=np.zeros(len(A)), bounds=[(-1, 1)] * N + [(0, 1)], method="highs")
    if r.status != 0 or r.x[-1] < 1e-7: return None
    s = [Fr(round(x * 10 ** 12), 10 ** 12) for x in r.x[:N]]
    dot = lambda a: sum(x * y for x, y in zip(a, s) if x)
    return s if all(dot(r) >= 0 for r in rows) and dot(q) < 0 else None

ok = True
def check(name, value):
    global ok
    ok = ok and bool(value); print(("ok      " if value else "FAILED  ") + name)

good = [(72, 72, 72, 72, 72), (100, 70, 60, 70, 60), (91, 82, 73, 64, 50), (40, 80, 90, 71, 79), (99, 80, 31, 70, 80), (61, 118, 60, 59, 62)]
bad = [(100, 95, 50, 60, 55), (170, 20, 60, 50, 60), (120, 90, 47, 53, 50), (200, 40, 41, 42, 37), (31, 101, 97, 70, 61), (10, 20, 30, 50, 250)]
assert all(sum(a) == 360 for a in good + bad)
wide = lambda a: max(a[j] + a[(j + 1) % 5] for j in range(5)) > 180
assert not any(map(wide, good)) and all(map(wide, bad))
o0 = (0, 1, 2, 3, 4)
three = lambda a: [b for b in (vec([(arc(j, 3), 1), (31 ^ arc(j, 3), -1), (31, -Fr(sum(a[(j + k) % 5] for k in range(3)) - 180, 180))]) for j in range(5))]
check("C5 is the sum of the five brackets, exactly, for %d angle vectors" % len(good + bad), all(tuple(map(sum, zip(*three(a)))) == C5 for a in good + bad))
check("no neighbours above 180 degrees: all five brackets are among the laws (%d of %d vectors)" % (len(good), len(good)), all(set(three(a)) <= set(brackets(o0, a)) for a in good))
check("C5 does not follow from SSA and MMI alone", counterexample(C5, laws))
n = sum(counterexample(C5, laws + brackets(o0, a)) is not None for a in bad); check("neighbours above 180 degrees: C5 does not follow (%d of %d vectors)" % (n, len(bad)), n == len(bad))
orders = [(0,) + p for p in permutations((1, 2, 3, 4)) if p[0] < p[-1]]
for name, q in (("Q_E", QE), ("Q_7", Q7)):
    n = sum(counterexample(q, laws + brackets(o, a)) is not None for o in orders for a in good + bad)
    check("%s does not follow (%d of %d: %d cyclic orders, %d angle vectors)" % (name, n, len(orders) * len(good + bad), len(orders), len(good + bad)), n == len(orders) * len(good + bad))
check("control: no list is found for C5 at allowed angles", all(counterexample(C5, laws + brackets(o0, a)) is None for a in good))
check("control: with only half of x/pi in the brackets C5 does not follow at allowed angles", all(counterexample(C5, laws + brackets(o0, a, Fr(1, 2))) is not None for a in good))
print("RESULT ALL CHECKS PASSED" if ok else "RESULT SOME CHECKS FAILED"); sys.exit(0 if ok else 1)
