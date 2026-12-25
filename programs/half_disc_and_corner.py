"""An exact example for the paper "The cyclic entropy inequality for five wedges of a disc at different times" (Section 6), and Lemma 6.

The least surface over a sector of angle Om at one time is a cone.  In the hyperbolic plane with polar coordinates (u, theta) it is
a curve with the first integral  cosh(u) sinh(u)^2 theta' = E0,  E0^2 = w0^2 - w0,  w = cosh(u)^2, turning point w0.
With w = w0 + y^2 the angle from the turning point is
    a(y) = int_0^y E0 / ( sqrt(w) (w-1) sqrt(w+w0-1) ) dy,     a(infinity) = Om/2.
(1) A half-disc is, by an isometry, the sector of 90 degrees.  The flux of the rotation field through the middle of its surface is
    1/eps - E0 + o(1), so the bracket S(X)-S(Y)-(x/pi)S(D) has the slope 2(1-E0) at x = 0, all times zero (4G = 1).
(2) Lemma 6: near a corner on the circle Lambda = lam/delta with lam = f - cosh(u), f = cosh(u) u' sin(theta) + E0 coth(u) cos(theta);
    lam increases from -infinity at the radius to 0 at the arc.
Floating point.  Controls: a wrong constant, a wrong angle and a wrong sign must be noticed."""
import sys
import numpy as np

N, V = 40000, 14.0                                   # y = sinh(v), 0 <= v <= V, N steps of Simpson's rule
v = np.linspace(0.0, V, 2 * N + 1); y = np.sinh(v); dy = np.cosh(v); h = v[1] - v[0]

def cumulative(g):
    """integral of g dv from 0 to the even nodes (Simpson)"""
    return np.concatenate([[0.0], np.cumsum((g[:-2:2] + 4 * g[1:-1:2] + g[2::2]) * h / 3)])

def angle(w0):
    w = w0 + y * y
    return cumulative(np.sqrt(w0 * w0 - w0) / (np.sqrt(w) * (w - 1) * np.sqrt(w + w0 - 1)) * dy)

def turning_point(Om):
    lo, hi = 1 + 1e-9, 1e4
    for _ in range(70):
        mid = (lo * hi) ** 0.5
        lo, hi = (mid, hi) if angle(mid)[-1] > Om / 2 else (lo, mid)
    return (lo * hi) ** 0.5

ok = True
def check(name, value):
    global ok
    ok = ok and bool(value); print(("ok      " if value else "FAILED  ") + name)

# (1) the half-disc
w0 = turning_point(np.pi / 2); E0 = np.sqrt(w0 * w0 - w0); slope = 2 * (1 - E0)
print("half-disc: w0 = %.6f, E0 = %.6f, slope of the bracket at x = 0: %.7f" % (w0, E0, slope))

def excess(w0, Om):
    """flux of the rotation field through the middle curve, minus 1/eps, by direct quadrature"""
    a = angle(w0); w = w0 + y[::2] ** 2                # values at the even nodes; the integrand is summed on these nodes only
    g = 2 * np.sin(Om / 2) * np.cos(a) * np.sqrt(w - 1) / np.sqrt(w + w0 - 1) * dy[::2]
    n = 24000                                          # y about 2200; the remainder is proportional to 1/y and is extrapolated
    out = []
    for m in (n, n + 1000):
        k = 2 * h
        out.append((np.sum(g[0:m - 1:2] + 4 * g[1:m:2] + g[2:m + 1:2]) * k / 3 - np.sqrt(w[m]), y[::2][m]))
    (e1, y1), (e2, y2) = out
    return (e2 * y2 - e1 * y1) / (y2 - y1)

e = excess(w0, np.pi / 2)
print("flux - 1/eps by quadrature: %.6f, closed form -E0: %.6f" % (e, -E0))
check("closed form and quadrature agree", abs(e + E0) < 1e-6)
check("the slope is 0.5274 to four digits", abs(slope - 0.5274) < 5e-5)
check("the flux is larger than that of the hemisphere, 1/eps - 1", -E0 > -1)
check("control: a constant that is wrong by one per cent is noticed", abs(e + 1.01 * E0) > 2e-3)
w60 = turning_point(np.pi / 3)
check("control: the angle 60 in place of 90 degrees gives another slope", abs(2 * (1 - np.sqrt(w60 * w60 - w60)) - 0.5274) > 0.1)

# (2) the corners on the circle
def lam(Om, sign=1.0):
    w0 = turning_point(Om); E0 = np.sqrt(w0 * w0 - w0); a = angle(w0)[:5000:20]; Y = y[::2][:5000:20]; w = w0 + Y * Y
    ch, sh = np.sqrt(w), np.sqrt(w - 1); du = Y * np.sqrt(w + w0 - 1) / (ch * sh)                # |u'|
    f = lambda th, s: ch * s * du * np.sin(th) + E0 * ch / sh * np.cos(th)
    left = sign * f(np.pi / 2 - Om / 2 - a, -1) - ch; right = sign * f(np.pi / 2 - Om / 2 + a, 1) - ch
    return np.concatenate([left[::-1], right[1:]])

for deg in (20, 45, 70, 90, 110, 135, 160, 170):
    L = lam(np.radians(deg)); check("corner of %3d degrees: lam < 0 and increasing; first %.2f, at the turning point %.4f, last %.1e"
                                    % (deg, L[0], L[len(L) // 2], L[-1]), (L < 0).all() and (np.diff(L) > 0).all())
L = lam(np.pi / 2, -1.0); check("control: with the wrong sign of the flux lam is not increasing", not (np.diff(L) > 0).all())
print("RESULT ALL CHECKS PASSED" if ok else "RESULT SOME CHECKS FAILED"); sys.exit(0 if ok else 1)
