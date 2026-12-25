"""Section 6 of the paper "The cyclic entropy inequality for five wedges of a disc at different times", the table for the disc in AdS4 (s = 1).

X = sector |phi| < pi - th/2 of the unit disc, th the angle of the wedge Y, circle at t = 0, times Ta and Tb on the two radii.  The module
extremal_disc_solver.py computes the extremal surfaces of X and of Y as graphs over a half-sphere around a boundary point (time included).
Printed for each case: the bracket B = S(X) - S(Y) + 2x (finite parts, 4G = 1, x = pi - th) for four cut-offs, the number of crossings of
the axis, the height of the first crossing, and Lambda(arc) - Lambda(crossing) on two different paths on the surface.
Cut-off: near each corner the area element is multiplied by a function of the Lorentzian distance from the corner that grows from 0 to 1
between delta and 6 delta.  Along a radius of slope 0.93 this distance is 0.37 times the Euclidean one, so delta must be small.
Table of the paper: B for delta = 0.0125 on the mesh FINE, three decimals; the error 0.001 named there covers the change to the
neighbouring cut-offs and to the mesh MID.  Version 2.0 had delta = 0.05 and the mesh COARSE for five of the six lines.
The slope 2(1-E0) = 0.5274 of B at x = 0 is known exactly.  Floating point, no error bounds.
Controls: an area without the term 2x, a wrong slope at x = 0, the old mesh and the old cut-off must be noticed."""
import sys, time, numpy as np
from extremal_disc_solver import solve, region, area, lag, gll
t0 = time.time()
P = {"0": lambda r: 0 * r, "T1": lambda r: r * r * (1 - r), "T2": lambda r: r * (1 - r) ** 2, "T3": lambda r: r * (1 - r), "W": lambda r: r * (1 - r) * np.sin(7 * r)}
def prof(s): return (lambda r: -P[s[1:]](r)) if s[0] == "-" else P[s]
def segs(be, Ta, Tb):
    """sector |phi|<be, counterclockwise: radius -be outward (Tb), arc, radius +be inward (Ta)"""
    R = lambda l: (l * np.cos(be), -l * np.sin(be), Tb(l)); D = lambda l: ((1 - l) * np.cos(be), (1 - l) * np.sin(be), Ta(1 - l))
    A = lambda u, v: (lambda l: (np.cos(u + (v - u) * l), np.sin(u + (v - u) * l), 0 * l)); c = be / 3
    return [(R, (True, True)), (A(-be, -c), (True, False)), (A(-c, c), (False, False)), (A(c, be), (False, True)), (D, (True, True))]
def mxs(th, Ta, Tb):
    r = np.linspace(0, 1, 161); I = np.eye(161); d = abs(r[:, None] - r) + I; m = 1e-12
    for T in (Ta, Tb): m = max(m, (abs(T(r)[:, None] - T(r)) / d).max(), (abs(T(r[:-1])) / (1 - r[:-1])).max())
    d = np.sqrt(r[:, None] ** 2 + r ** 2 - 2 * np.cos(th) * r[:, None] * r); d[0, 0] = 1; return max(m, (abs(Ta(r)[:, None] - Tb(r)) / d).max())
def field(m, U, th, psi):
    nod, nod1, pw, pw1 = gll(m.k), gll(m.k - 1), np.arange(m.k + 1.0), np.concatenate([[0.0], np.arange(2.0, m.k + 1)]); B = np.zeros((len(psi), m.M + 1)); e = np.clip(np.searchsorted(m.psb, psi) - 1, 0, len(m.ps) - 1)
    for j in np.unique(e): i = np.where(e == j)[0]; a, b = m.psb[j], m.psb[j + 1]; B[np.ix_(i, m.ps[j]["dof"])] = lag(nod1 if j == 0 else nod, (psi[i] - a) / (b - a), pw1 if j == 0 else pw)[0]
    t = m.thb[0] + np.mod(th - m.thb[0], 2 * np.pi); E = np.clip(np.searchsorted(m.thb, t) - 1, 0, m.ne - 1); Lt = lag(nod, (t - m.thb[E]) / m.J[E], pw)[0]
    return [np.einsum("pi,pij,pj->p", Lt, U[c][m.line[E]], B) for c in (0, 1)]
def pos(m, U, p, th, psi): s, tau = field(m, U, th, psi); R = np.exp(s); return np.stack([p[0] + R * np.cos(psi) * np.cos(th), p[1] + R * np.cos(psi) * np.sin(th), R * np.sin(psi), p[2] + R * tau])
et = np.array([1., 1, 1, -1])[:, None]; ip = lambda u, v: (et * u * v).sum(0)
def geom(m, U, p, th, psi):
    h = 2e-5; X = pos(m, U, p, th, psi); A = (pos(m, U, p, th + h, psi) - pos(m, U, p, th - h, psi)) / (2 * h); B = (pos(m, U, p, th, psi + h) - pos(m, U, p, th, psi - h)) / (2 * h)
    xi = np.stack([-X[1], X[0], 0 * X[0], 0 * X[0]]); a, b, c = ip(A, A), ip(A, B), ip(B, B); sd = np.sqrt(a * c - b * b); z2 = X[2] ** 2; rho = np.sqrt(X[0] ** 2 + X[1] ** 2 + z2)
    jA, jB = (a * ip(xi, B) - b * ip(xi, A)) / (z2 * sd), (b * ip(xi, B) - c * ip(xi, A)) / (z2 * sd)
    dr = lambda V: (X[0] * V[0] + X[1] * V[1] + X[2] * V[2]) / rho; dU = lambda V: dr(V) / X[2] - rho * V[2] / z2
    hA, hB, hC = dr(A) ** 2 - A[3] ** 2, dr(A) * dr(B) - A[3] * B[3], dr(B) ** 2 - B[3] ** 2; tr = (c * hA - 2 * b * hB + a * hC) / sd ** 2; de = (hA * hC - hB ** 2) / sd ** 2
    # orientation (theta, psi) taken so that j ~ dU at the arc
    return X, jA - dU(A), jB - dU(B), tr / 2 + np.sqrt(np.maximum(tr ** 2 / 4 - de, 0)), rho
gx, gw = np.polynomial.legendre.leggauss(8)
def quad(f, a, b, N): e = np.linspace(a, b, N + 1); x = (e[:-1, None] + e[1:, None]) / 2 + np.diff(e)[:, None] / 2 * gx; return (f(x.ravel()).reshape(x.shape) * gw * np.diff(e)[:, None] / 2).sum()
def test(m, U, p):
    g = lambda ps: pos(m, U, p, 0 * ps + np.pi, ps)[0]; s = np.linspace(.02, 1.5707, 400); v = g(s); ch = np.where(v[:-1] * v[1:] < 0)[0]; ro = []
    for i in ch:
        a, b = s[i], s[i + 1]
        for _ in range(50): c = (a + b) / 2; (a, b) = (c, b) if g(np.array([c]))[0] * g(np.array([a]))[0] > 0 else (a, c)
        ro.append(a)
    ps0 = ro[0]; lo = .012; o = np.ones_like
    # path 1: theta=pi up to the pole, down theta=0;  path 2: along psi=ps0 from theta=pi to 0.8, then down
    I1 = quad(lambda x: geom(m, U, p, np.pi * o(x), x)[2], ps0, np.pi / 2 - 1e-4, 24) - quad(lambda x: geom(m, U, p, 0 * x, x)[2], lo, np.pi / 2 - 1e-4, 40)
    I2 = -quad(lambda x: geom(m, U, p, x, ps0 * o(x))[1], .8, np.pi, 30) - quad(lambda x: geom(m, U, p, .8 * o(x), x)[2], lo, ps0, 40)
    A, B = [w.ravel() for w in np.meshgrid(np.linspace(0, 2 * np.pi, 145)[:-1] + .01, np.concatenate([np.geomspace(.02, .3, 14), np.linspace(.35, 1.55, 26)]), indexing="ij")]
    X, dA, dB, ev, rho = geom(m, U, p, A, B); far = np.hypot(X[0], X[1]) > .02; return len(ro), I1, I2, (ev[far] * (rho[far] / X[2][far]) ** 0).min(), pos(m, U, p, np.array([np.pi]), np.array([ps0]))[2:, 0]
def run(deg, a, b, e, mesh):
    """brackets for the cut-offs CUT, crossings, the two values of Lambda(arc) - Lambda(p1), height of the crossing, x; e = largest slope"""
    L, k, q, n = mesh
    th = deg * np.pi / 180; x = np.pi - th; Ta, Tb = prof(a), prof(b); zero = (a, b) == ("0", "0"); mm = 1.0 if zero else mxs(th, Ta, Tb)
    UX = UY = None
    for g in ([e] if zero else [v for v in (0.5, 0.8) if v < e] + [e]):          # small slopes first, each surface starts from the last one
        Fa, Fb = (lambda r: g / mm * Ta(r)), (lambda r: g / mm * Tb(r)); av = (Fa(np.array([.5]))[0] + Fb(np.array([.5]))[0]) / 2
        p = np.array([.45, 0, av]); be = np.pi - th / 2
        mX, s, t = region(segs(be, Fa, Fb), p, L, q, k, n=n); UX, iX = solve(mX, s, t, U=UX)
        mY, s, t = region(segs(th / 2, Fb, Fa), p, L, q, k, n=n); UY, iY = solve(mY, s, t, U=UY)      # mirror image of Y
        if not (iX["ok"] and iY["ok"]): return None
    cX = [(0, 0, 0), (np.cos(be), np.sin(be), 0), (np.cos(be), -np.sin(be), 0)]; cY = [(0, 0, 0), (np.cos(th / 2), np.sin(th / 2), 0), (np.cos(th / 2), -np.sin(th / 2), 0)]
    B = area(mX, UX, p, cX, CUT) - area(mY, UY, p, cY, CUT) + 2 * x
    N, I1, I2, ev, zt = test(mX, UX, p)
    return B, N, I1, I2, zt[0], x
ok = True
def check(text, c):
    global ok; ok = ok and bool(c); print(("ok      " if c else "FAILED  ") + text, flush=True)
COARSE, MID, FINE = (5, 3, 0.4, 1), (5, 4, 0.4, 2), (6, 5, 0.4, 2)          # layers at the corners, degree, factor, division in the middle
CUT = [0.05, 0.025, 0.0125, 0.00625]; C = 2                                 # C: the cut-off of the table
def show(r): return "no solution" if r is None else "B = %.5f %.5f %.5f %.5f" % tuple(r[0]) + "  crossings %d  Lambda(arc)-Lambda(p1) = %.4f and %.4f  height %.4f" % r[1:5]
TABLE = [(144, "0", "0", 0.0, .333, .093), (144, "T1", "T1", .93, .337, .094), (144, "T3", "-T3", .93, .407, .095),
         (144, "T3", "-T2", .93, .383, .093), (170, "T1", "-T2", .93, .097, .188), (60, "T1", "-T2", .93, 1.339, .006)]
if __name__ == "__main__":
    print("B for the cut-offs " + ", ".join(str(v) for v in CUT)); R = []
    for deg, a, b, e, B, lam in TABLE:
        r, m = run(deg, a, b, e, FINE), run(deg, a, b, e, MID); R.append(r)
        for name, v in (("fine", r), ("mid ", m)): print("%3d degrees, times %3s, %3s, slope %.2f, %s:  %s   t = %.0f s" % (deg, a, b, e, name, show(v), time.time() - t0), flush=True)
        check("the line of the table: B = %.3f, difference %.3f, one crossing" % (B, lam), r and abs(r[0][C] - B) < 6e-4 and abs(r[2] - lam) < 1.5e-3 and abs(r[3] - lam) < 1.5e-3 and r[1] == 1)
        check("the neighbouring cut-offs change B by less than 0.001, the other mesh by less than 0.0003", r and m and max(abs(r[0][C] - r[0][C - 1]), abs(r[0][C] - r[0][C + 1])) < 1e-3 and abs(r[0][C] - m[0][C]) < 3e-4)
    S = [run(d, "0", "0", 0.0, MID) for d in (60, 100, 144)]                         # B is odd in x: B/x = b0 + b2 x^2 + b4 x^4
    b0 = np.linalg.solve(np.array([[1, r[5] ** 2, r[5] ** 4] for r in S]), np.array([r[0][C] / r[5] for r in S]))[0]
    check("times zero: the values at 60, 100, 144 degrees extrapolate to the slope %.4f at x = 0, exact 0.5274" % b0, abs(b0 - .52742) < .003)
    f = R[0]; check("times zero, 144 degrees: the difference is 0.0932 on both paths, and the height 0.445", f and abs(f[2] - .0932) < 2e-4 and abs(f[3] - .0932) < 2e-4 and abs(f[4] - .445) < 1e-3)
    for name, mesh in (("coarse", COARSE), ("fine", FINE)):                          # for information, no check: an oscillating time needs the finer mesh
        print("144 degrees, oscillating time, slope 0.8, %s mesh:  %s" % (name, show(run(144, "W", "-W", .8, mesh))), flush=True)
    o = run(60, "T1", "-T2", .93, COARSE); print(" 60 degrees, times T1, -T2, coarse mesh:  " + show(o))
    check("control: the coarse mesh, which gave 1.3370 in version 2.0, is noticed", o and R[5] and abs(o[0][0] - R[5][0][0]) > 3e-4)
    check("control: the cut-off 0.05, which gave 0.4021 in version 2.0, is noticed", R[2] and abs(R[2][0][0] - R[2][0][C]) > 1e-3)
    check("control: without the term 2x the bracket has the wrong sign", R[0] and R[0][0][C] - 2 * R[0][5] < 0)
    check("control: an exact slope that is wrong by two per cent would be noticed", abs(b0 - 1.02 * .52742) > .003)
    print("RESULT ALL CHECKS PASSED" if ok else "RESULT SOME CHECKS FAILED"); sys.exit(0 if ok else 1)
