"""Six rays at one point (Theorem 1): the coefficient q of ln(L/eps) in C_5, from the table that cone12.py writes (run it before this one).
For each region with four edges the smaller one of the two pairings is taken, as in the theorem; hypothesis (T) is not tested.
Floating point, no error bounds."""
import numpy as np, sys
from scipy.interpolate import CubicSpline
ok = True
def check(text, value):
    global ok; ok = ok and bool(value); print(("ok      " if value else "FAILED  ") + text)
T = np.load("cone12_table.npz"); k = -np.log(1 - T["c"]); spline = CubicSpline(k, T["W"]); W = lambda c: spline(-np.log(1 - c)); rng = np.random.default_rng(1)
line = lambda c: np.interp(-np.log(1 - c), k, T["W"])                                                     # a second interpolation
def cmat(ph, ta): return (np.cos(ph[:, None] - ph) - np.sin(ta)[:, None] * np.sin(ta)) / (np.cos(ta)[:, None] * np.cos(ta))   # n_i.n_j
def pairs(ph, ta, W=W): return W(np.where(np.eye(len(ph)) > 0, -1, cmat(ph, ta)))
def q(g): return (g[0,3]+g[1,4]+g[2,5]+min(g[3,5]+g[0,1],g[0,5]+g[1,3])+min(g[4,5]+g[0,2],g[0,5]+g[2,4])
                  -g[0,2]-g[1,3]-g[2,4]-g[3,5]-g[0,5]-min(g[4,5]+g[0,1],g[0,5]+g[1,4]))
eq = np.arange(6) * np.pi / 3; z = (-1.) ** np.arange(6)
print("six rays at equal angles, unit vectors (tan tau, e^(i phi)/cos tau) with tau = +d, -d, ...; neighbours become light-like at d = 30 degrees")
val = [q(pairs(eq, z * np.radians(d))) for d in (0, 5, 10, 15, 20, 25, 28, 29.5)]
for d, v in zip((0, 5, 10, 15, 20, 25, 28, 29.5), val): print("  d = %4.1f   q = %.4f" % (d, v))
check("at one time q = -W(60 degrees) - 2 W(120 degrees)", abs(val[0] + W(.5) + 2 * W(-.5)) < 1e-9)
check("q > 0 in all eight cases", min(val) > 0)
least, ssa, diff, false = [], 1e9, 0, 0
for _ in range(20000):
    ph = np.sort(rng.uniform(0, 2 * np.pi, 6)); gap = np.diff(np.append(ph, ph[0] + 2 * np.pi))
    ta = np.cumsum(rng.uniform(-1, 1, 6) * gap); ta = ta - np.linspace(0, ta[-1], 7)[1:]; ta = ta - ta.mean()
    d = abs(ph[:, None] - ph); d = np.minimum(d, 2 * np.pi - d)
    if not ((abs(ta[:, None] - ta) < .98 * d + np.eye(6)).all() and abs(ta).max() < 1.45 and gap.min() > .15): continue
    g = pairs(ph, ta); v = q(g); least.append(v); diff = max(diff, abs(v - q(pairs(ph, ta, line))))
    ssa = min(ssa, g[0,2]+g[1,3]-g[0,1]-g[2,3], g[0,2]+g[1,3]-g[1,2]-g[0,3]); false += q(pairs(ph, ta, lambda c: -np.abs(1 + c))) < -1e-9
least = np.array(least); print("random arrangements: %d; least q %.4f; least difference in (2) for the rays 0,1,2,3: %.4f; two interpolations differ in q by at most %.1e" % (len(least), least.min(), ssa, diff))
check("q > 0 in all random arrangements", least.min() > 0); check("strong subadditivity is strict for the four rays tested", ssa > 0)
check("the interpolation error is smaller than the least q", diff < least.min())
check("control: the pair function -|1 + c|, which violates (C4), gives q < 0 in some arrangements (%d)" % false, false > 0)
print("RESULT ALL CHECKS PASSED" if ok else "RESULT SOME CHECKS FAILED"); sys.exit(0 if ok else 1)
