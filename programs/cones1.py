"""The formula U^2 = 1/2 + A cosh 2l for all cones, the function J, the laws (C4), and the positions of the cones to each other (Section 2).
Solves (U y')' = 2 U y numerically; compared with the quadratures of cone12.py, with which it shares no formula.  Floating point, no error bounds."""
import numpy as np, sys
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline
import cone12
rng = np.random.default_rng(5); ok = True
def check(text, value):
    global ok; ok = ok and bool(value); print(("ok      " if value else "FAILED  ") + text)
def curve(A, ls=None):                          # y1, y2 and R = lim y2/y1
    U2 = lambda l: .5 + A * np.cosh(2 * l)
    def f(l, y): k = A * np.sinh(2 * l) / U2(l); return [y[1], 2 * y[0] - k * y[1], y[3], 2 * y[2] - k * y[3]]
    s = solve_ivp(f, (0, 12 + .5 * max(0, np.log(1 / A))), [1, 0, 0, 1], method="DOP853", rtol=1e-11, atol=1e-13, t_eval=ls)
    return (s.y[0], s.y[2]) if ls is not None else s.y[2, -1] / s.y[0, -1]
J = lambda A: np.sqrt(.5 + A) / curve(A)
def c_of(A, j): q = (A - .5) * j * j / (A + .5); return (q - 1) / (q + 1)
# 1. J and the laws
As = np.concatenate([np.geomspace(1e-5, .4, 40), np.linspace(.42, .58, 33), np.geomspace(.6, 300, 60)]); Js = np.array([J(A) for A in As])
sl = np.diff(Js) / np.diff(As); cs = c_of(As, Js); print("J(0+) = %.6f, slope there %.4f; c from %.3g to %.6f" % (Js[0], (Js[0] - 1) / As[0], cs[0], cs[-1]))
check("(C2): J increases, is concave, J < 1 + 2A", (sl > 0).all() and (np.diff(sl) < 1e-7).all() and (Js < 1 + 2 * As).all())
g1 = (As + .5) / Js; g2 = (As - .5) * Js; check("c increases with A, and so do both right-hand sides of (C3)", all((np.diff(g) > 0).all() for g in (cs, g1, g2)))
wrong = 1 + 2.4 * As; check("control: 1 + 2.4 A in the place of J breaks the law on the left near A = 0", not (np.diff((As + .5) / wrong) > 0).all())
h = 1e-3; d1 = -((.5 + h + .5) / J(.5 + h) - (.5 - h + .5) / J(.5 - h)) / (2 * h) * 2 / np.pi**2
print("derivative of (1-c)W' at c = -1: %.6f, exact value (1/3 - 5/pi^2)/pi = %.6f" % (d1, (1 / 3 - 5 / np.pi**2) / np.pi)); check("the law on the left is strict at c = -1", abs(d1 - (1 / 3 - 5 / np.pi**2) / np.pi) < 1e-5)
# 2. against the quadratures
d = max(abs(np.cos(cone12.theta(np.sqrt(A * A - .25))) - c_of(A, J(A))) for A in (.6, 1., 3., 20.))
d2 = max(abs(np.cosh(cone12.zeta(np.sqrt(.25 - A * A))) / -c_of(A, J(A)) - 1) for A in (.05, .2, .4, .49)); print("c from both programs: differences %.1e (|c| < 1), relative %.1e (c < -1)" % (d, d2)); check("both programs give the same c", max(d, d2) < 1e-8)
x, wt = np.polynomial.legendre.leggauss(60)
def W(A, L=14.):
    ed = np.linspace(0, L, 57); m = (ed[1:] + ed[:-1]) / 2; hh = (ed[1] - ed[0]) / 2; l = (m[:, None] + hh * x).ravel(); U = np.sqrt(.5 + A * np.cosh(2 * l))
    return 2 * (((U - A * np.sinh(2 * l) / U).reshape(56, 60) * wt).sum() * hh - np.sqrt(.5 + A))
r = 0
for A in (.1, .3, .5, .8, 2., 10.):
    h = 1e-3 * A; r = max(r, abs((W(A + h) - W(A - h)) / (c_of(A + h, J(A + h)) - c_of(A - h, J(A - h))) / (-(A + .5) / (J(A) * (1 - c_of(A, J(A))))) - 1))
print("(C3) against differences of the area: relative %.1e; W(-1) = %.1e" % (r, W(.5))); check("(C3)", r < 1e-4 and abs(W(.5)) < 1e-4)
# 3. positions: P.Q in the embedding space; the points of two cones are spacelike to each other at all scales exactly if -P.Q > 1
eta = np.array([-1., 1, 1]); dot = lambda a, b: (a * b * eta).sum(-1)
lA = np.linspace(-14, 9, 700); tab = np.array([c_of(A, J(A)) for A in np.exp(lA)]); inv = CubicSpline(-np.log(1 - tab), lA); Lg = np.linspace(0, 7, 141)
def cone(n, m):                                 # (C1)
    c = dot(n, m); A = np.exp(inv(-np.log(1 - c))); y1, y2 = curve(A, np.append(Lg, 12 + .5 * max(0, np.log(1 / A)))); R = y2[-1] / y1[-1]; y1, y2 = y1[:-1], y2[:-1]
    y1 = np.concatenate([y1[:0:-1], y1]); y2 = np.concatenate([-y2[:0:-1], y2]); s = np.sqrt(2 * (1 - c))
    X = ((R * y1 - y2)[:, None] * n + (R * y1 + y2)[:, None] * m) / s; return X, np.sqrt(1 + dot(X, X)), c
def rays():
    while 1:
        ph = np.sort(rng.uniform(0, 2 * np.pi, 4)); gap = np.diff(np.append(ph, ph[0] + 2 * np.pi)); ta = np.concatenate([[0], np.cumsum(rng.uniform(-1, 1, 3) * gap[:-1])]); ta -= ta.mean() - rng.uniform(-.6, .6)
        dd = abs(ph[:, None] - ph); dd = np.minimum(dd, 2 * np.pi - dd) + np.eye(4)
        if (abs(ta[:, None] - ta) < .97 * dd).all() and abs(ta).max() < 1.35 and gap.min() > .1: return [np.array([np.tan(t), np.cos(p) / np.cos(t), np.sin(p) / np.cos(t)]) for p, t in zip(ph, ta)]
sep = lambda P, Q: (P[1][:, None] * Q[1] - (P[0][:, None] * Q[0] * eta).sum(-1)).min()
mn, crossing, neg = 9e9, [], 0
for _ in range(150):
    r4 = rays(); C = {k: cone(r4[k[0]], r4[k[1]]) for k in ((0, 1), (2, 3), (1, 2), (0, 3), (0, 2), (1, 3))}
    mn = min(mn, sep(C[0, 1], C[2, 3]), sep(C[1, 2], C[0, 3])); crossing.append(sep(C[0, 2], C[1, 3])); neg += min(v[2] for v in C.values()) < -1
print("150 random sets of four rays, %d of them with some c < -1; least -P.Q for pairs that do not cross: %.6f" % (neg, mn)); check("cones over pairs that do not cross are spacelike to each other (Lemma C)", mn > 1)
check("control: for pairs that cross this fails, -P.Q <= 1.001 in all sets (least %.3f)" % min(crossing), max(crossing) <= 1.001)
print("RESULT ALL CHECKS PASSED" if ok else "RESULT SOME CHECKS FAILED"); sys.exit(0 if ok else 1)
