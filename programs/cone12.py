"""Cones over two rays that are spacelike to each other, n.n' = c < 1 (Section 2).
Two quadratures: the angle theta(E) for |c| < 1 and the boost zeta(e) for c < -1, where E^2 = A^2 - 1/4 and e^2 = 1/4 - A^2.
From them the coefficient W(c) of the logarithm and the two laws (C4).  Writes cone12_table.npz, which q12.py reads.
Floating point, no error bounds."""
import numpy as np, sys
ok = True
def check(text, value):
    global ok; ok = ok and bool(value); print(("ok      " if value else "FAILED  ") + text)
x, w = np.polynomial.legendre.leggauss(200)
def gl(f, a, b): t = (a + b) / 2 + (b - a) / 2 * x; return (f(t) * w).sum() * (b - a) / 2
F = lambda q: np.sqrt((1 + np.sqrt(1 + q * q)) / 2) / np.sqrt(1 + q * q)
def theta(E):                                   # angle between the rays, cos(theta) = c
    return 2 * gl(lambda v: F(2 * E / np.sin(v * v)) * 2 * v, 0, np.sqrt(np.pi / 2))
def zeta(e):
    d = np.sqrt(1 - 4 * e * e); y0 = (1 + d) / 2; y1 = (1 - d) / 2; a1 = 2 * e * e / (1 + d)      # 1-y0 = a1
    def f(v): y = y0 + v * v; return (2 * v - 2 * e / np.sqrt(y * (y - y1))) / (v * v - a1)
    V = np.sqrt(2 - y0); s = np.sqrt(a1)
    # removable point at v = s : 200 nodes per piece, never exactly at s
    A = gl(f, 0, s) + gl(f, s, 2 * s if 2 * s < V else (s + V) / 2) + gl(f, 2 * s if 2 * s < V else (s + V) / 2, V)
    B = gl(lambda p: e / ((1 / p**2 - 1) * np.sqrt(1 / p**2) * np.sqrt(1 / p**4 - 1 / p**2 + e * e)) * 2 / p**3, 0, np.sqrt(.5))
    return np.log(a1) + A - B
# direct coefficient W_ren = 2[int cosh u (1/sqrt(1-E^2/(ch sh)^2) - 1) du - sinh u0], u>=u0
def Wdir(E):                                    # W by direct integration of the area, |c| < 1
    u0 = np.arcsinh(2 * E) / 2; h = lambda u: np.cosh(u) * (1 / np.sqrt(1 - (2 * E / np.sinh(2 * u))**2) - 1)
    return 2 * (gl(lambda v: h(u0 + v * v) * 2 * v, 0, 1.0) + gl(lambda u: h(u), u0 + 1, u0 + 12) - np.sinh(u0))
if __name__ == "__main__":
    lo, hi = .1, 3.
    for _ in range(60): m = (lo + hi) / 2; lo, hi = (m, hi) if theta(m) > np.pi / 2 else (lo, m)
    print("right angle: E = %.5f" % lo); check("E at the right angle is 0.73629, the constant E_0 of Section 6", abs(lo - .73629) < 1e-5)
    Es = np.concatenate([np.linspace(1e-4, .02, 60), np.geomspace(.021, 400, 700)]); th = np.array([theta(E) for E in Es]); ph = np.pi - th
    es = np.concatenate([np.linspace(1e-3, .45, 200), .5 - np.geomspace(.05, 1e-7, 80)[1:]]); ze = np.array([zeta(e) for e in es])
    check("theta decreases in E, zeta increases in e: one cone for each c", (np.diff(th) < 0).all() and (np.diff(ze) > 0).all())
    print("range of c: from %.3g to %.6f" % (-np.cosh(ze[-1]), np.cos(th[-1])))
    check("both branches meet at c = -1 with the slope 1/pi", abs(Es[0] / ph[0] - 1 / np.pi) < 1e-5 and abs(es[0] / ze[0] - 1 / np.pi) < 1e-5)
    # (C4) in these variables: tan(theta/2) E and cot(theta/2) E decrease in theta; coth(zeta/2) e decreases, tanh(zeta/2) e increases in zeta
    first = lambda E: (np.diff(E / np.tan(ph / 2)) > 0).all(); second = lambda E: (np.diff(E * np.tan(ph / 2)) > 0).all()
    check("(C4) for |c| < 1, both laws, strict on the grid", first(Es) and second(Es))
    check("(C4) for c < -1, both laws, strict on the grid", (np.diff(es / np.tanh(ze / 2)) < 0).all() and (np.diff(es * np.tanh(ze / 2)) > 0).all())
    check("control: E replaced by (pi - theta)/pi, right to leading order at c = -1, breaks the law on the left", not first(ph / np.pi))
    check("control: e replaced by zeta/pi breaks the law on the left for c < -1", not (np.diff(ze / np.pi / np.tanh(ze / 2)) < 0).all())
    C1 = np.cos(th); g1 = -np.concatenate([[0], np.cumsum((Es[1:] + Es[:-1]) / 2 * -np.diff(th))]) - Es[0] * ph[0] / 2
    g2 = es[0] * ze[0] / 2 + np.concatenate([[0], np.cumsum((es[1:] + es[:-1]) / 2 * np.diff(ze))]); C2 = -np.cosh(ze)
    i = np.argmin(abs(th - np.pi / 2)); print("W next to the right angle: from W' %.5f, directly %.5f" % (g1[i], Wdir(Es[i])))
    check("both ways to W agree", abs(g1[i] - Wdir(Es[i])) < 2e-4)
    np.savez("cone12_table.npz", c=np.concatenate([C2[::-1], [-1.], C1]), W=np.concatenate([g2[::-1], [0.], g1]))
    print("RESULT ALL CHECKS PASSED" if ok else "RESULT SOME CHECKS FAILED"); sys.exit(0 if ok else 1)
