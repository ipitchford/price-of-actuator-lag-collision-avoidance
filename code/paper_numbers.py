# SPDX-License-Identifier: MIT
"""Every number, example and table row of the paper that is not an interval certificate.

Exact inequalities use rational arithmetic with rational bounds for the logarithms involved.
Numerical comparisons have declared tolerances.  A failure gives exit status 1."""
import random
import sys
from fractions import Fraction as F
from pathlib import Path

import numpy as np
from mpmath import mp, mpf
from scipy.integrate import quad, solve_ivp

sys.path.insert(0, str(Path(__file__).resolve().parent))
from encounters import encounter, grazing_cap
from threshold_orbit import kc

HERE = Path(__file__).resolve().parent
TEX = HERE.parent/"manuscript.tex"
bad = 0


def check(name, ok, info=""):
    global bad
    bad += not ok
    print(("PASS " if ok else "FAIL ") + name, info, flush=True)


def log_bounds(x, terms=60):
    """Rational lower and upper bounds for log(x), x > 1, from the atanh series."""
    y = F(x - 1)/(x + 1)
    s = sum(2*y**(2*j + 1)/(2*j + 1) for j in range(terms))
    return s, s + 2*y**(2*terms + 1)/((2*terms + 1)*(1 - y*y))


# --- Example 3.4: cap 900 -------------------------------------------------------------------
lo, hi = log_bounds(F(10))
nu = F(5, 2)
check("Example: one stage safe (exact)", F(27, 2) - hi > nu**3/2 + nu**2/2)
hit4 = nu**4 - 20*(hi - F(3, 5))
check("Example: two stages, contact speed^4 > 5 and fraction > 0.59 (exact)",
      hit4 > 5 and F(5)/nu**4 > F(59, 100)**4, f"speed^4 >= {float(hit4):.4f}")
a, b = encounter(2.5, 900, [1], 1), encounter(2.5, 900, [1, .1], 1)
check("Example: direct integration, turn / contact at 0.811", a[0] == "turn" and b[0] == "contact"
      and abs(b[1] - .811) < 5e-4, f"{a} {b}")

# --- Proposition 7.3: the family -------------------------------------------------------------
check("Family: 2^(2/3) < 8/5 and polynomial identity (exact)", F(8, 5)**3 > 4 and all(
    F(7, 16)*n**3 - F(1, 2)*n**2 - 1 == F(7, 16)*w**3 + F(17, 8)*w**2 + F(13, 4)*w + F(1, 2)
    for w in map(F, range(5)) for n in (w + 2,)))
l100 = log_bounds(F(100), 1200)[1]
check("Family: contact speed above 0.966 for nu >= 100 (exact)",
      l100 < F(461, 100) and 1 - (F(11, 3) + F(922, 100))/100 > F(8711, 10000) > F(966, 1000)**4)
for n in (2, 4, 10, 100):
    r1, r2 = encounter(n, n**9, [1], 1), encounter(n, n**9, [1, n**-3], 1)
    check(f"Family: direct integration at nu = {n}", r1[0] == "turn" and r2[0] == "contact", f"{r1} {r2}")

# --- Theorem 5.1: closed form, and the bound against integration ------------------------------
worst = 0
for S, k in ((2, 1), (5, .3), (20, 40), (100, 1)):
    f = lambda z: min(k, z**-3)*(z*z/(2*S) if z <= S else z - S/2)
    c = k**(-1/3)
    I = quad(f, 0, c)[0] + quad(f, c, S, epsabs=0, epsrel=1e-11, limit=400)[0] + quad(f, S, np.inf)[0]
    worst = max(worst, abs(I*S/(11/12 + .5*np.log(S*k**(1/3))) - 1))
check("Contact bound: closed form of I_3 against quadrature, tolerance 1e-8", worst < 1e-8, f"{worst:.1e}")
random.seed(5)
ok, tested = True, 0
while tested < 40:
    nu_, t2, c = random.uniform(1.5, 8), 10**random.uniform(-2.5, 0), 1.0
    b_ = 10**random.uniform(1, 5)
    k, S = b_/nu_**9, t2*nu_**4
    if S*k**(1/3) < 1:
        continue
    low = 1 - (11/3 + 2*np.log(S*k**(1/3)))/S
    if low <= 0:
        continue
    r = encounter(nu_, b_, [1, t2], c)
    ok = ok and r[0] == "contact" and r[1]**4 >= low
    tested += 1
check("Contact bound: 40 random finite encounters respect it", ok)

# --- Proposition 5.3: dead time (limiting encounter, no cap until far inside) -----------------------
def dead_time_hit(tau, k):
    """Limiting encounter with delay tau, started at x = 400 with v = 1, by fixed-step RK4/interpolation."""
    x, v, Z = 400.0, 1.0, 1/(2*400.0**2)
    ts, Zs, t = [0.0], [Z], 0.0
    while x > 0 and v > 0:
        h = min(tau/4, .01*max(x, .02*k**(-1/3))/v)
        fz = lambda y: k if y <= k**(-1/3) else y**-3
        zd = lambda q: np.interp(q, ts, Zs) if q >= 0 else 0.5/(400.0 - q)**2
        A0, A1, A2 = zd(t - tau), zd(t + h/2 - tau), zd(t + h - tau)
        xm = x - v*h/2 + A0*h*h/8
        xn = x - v*h + (A0 + 2*A1)*h*h/6
        Z += h*(fz(x) + 4*fz(xm) + fz(xn))/6
        v -= h*(A0 + 4*A1 + A2)/6
        x, t = xn, t + h
        ts.append(t); Zs.append(Z)
    return v
res = [dead_time_hit(3.2, k) for k in (1, 1e3, 1e6)]
check("Dead time 3.2 > 2^(5/3): contact speed above 0.6299 at caps 1, 1e3, 1e6", min(res) > .6299,
      " ".join(f"{r:.4f}" for r in res))

# --- Appendix B: moment identity for two stages at grazing --------------------------------------
def moment_identity(nu_, t1, t2):
    b_ = grazing_cap(nu_, [t1, t2], 1.0)
    s = solve_ivp(lambda t, y: [-y[1], -y[3], (min(b_, (1 - y[0])/y[0]**3) if 0 < y[0] < 1 else (b_ if y[0] <= 0 else 0) ) / t1 - y[2]/t1,
                                (y[2] - y[3])/t2,
                                # integrals over the gap, dD = u dt
                                y[0]**2*min(b_, max(1 - y[0], 0)/max(y[0], 1e-9)**3)*y[1], y[0]*y[3]**2*y[1],
                                y[0]*y[1]**2*y[3], y[0]**2*y[3]**2, y[0]**2*y[3]*y[1]],
                  (0, 100), [1, nu_, 0, 0, 0, 0, 0, 0, 0], method="DOP853", rtol=1e-11, atol=1e-13,
                  max_step=1e-3/nu_, events=[type("E", (), {"__call__": lambda self, t, y: y[1], "terminal": True, "direction": -1})()])
    m, i1, i2, i3, i4 = s.y[4:, -1]
    rhs = t1*t2*(nu_**4/2 + 5*i1) + (t1 + t2)*(2*i2 + i3) + i4
    up = 9/8*t1*t2*nu_**4 + 5/6*(t1 + t2)*nu_**3 + nu_**2/2
    return abs(m/rhs - 1), t1*t2*nu_**4/2 <= m <= up
r = [moment_identity(*q) for q in ((1.5, 1, .3), (2, .5, .5), (1, 2, 1))]
check("Two-stage moment identity and bounds at grazing, tolerance 1e-5", all(e < 1e-5 and o for e, o in r),
      " ".join(f"{e:.1e}" for e, _ in r))

# --- Table 3: finite-speed ratios ------------------------------------------------------------------
tex = TEX.read_text() if TEX.exists() else ""
def row_check(name, row):
    print("   ", row)
    if tex:
        check(name + " row agrees with manuscript.tex", row in tex)
nus = (3, 5, 10, 30)
above = True
for S in (0, 1, 2, 4, 8):
    k0 = kc(S)
    q = [kc(S, mpf(1)/n**3, mpf(1)/n**4)/k0 for n in nus]
    above = above and all(v > 1 for v in q)
    row_check("Finite-speed table", f"${S}$ & " + " & ".join(f"${float(v):.{3 if v < 2 else 2}f}$" for v in q) + r"\\")
check("Finite thresholds lie above the limiting ones", above)

# --- Table 4: worked example -------------------------------------------------------------------------
T1, T2, kap = .1, .01, .05
worst = 0
def fmt(v):
    return f"${v:.1f}$" if v < 100 else f"${v:.0f}$"
for V in (1.5, 2.0, 2.5, 3.0):
    S, d, e, unit = T1*T2*V**4/kap, kap/(T1*V**3), kap/(T1**2*V**4), T1**3*V**9/kap**2
    c1, c2 = grazing_cap(V, [T1], kap), grazing_cap(V, [T1, T2], kap)
    worst = max(worst, abs(c1/(float(kc(0, d, e))*unit) - 1), abs(c2/(float(kc(S, d, e))*unit) - 1))
    r1, r2 = grazing_cap(V, [T1], profile="ramp"), grazing_cap(V, [T1, T2], profile="ramp")
    suff = 6*V*V + 10*(T1 + T2)*V**3 + 13.5*T1*T2*V**4
    need = max(2*T1*V**3, 6*T1*T2*V**4)
    check(f"Ramp at V = {V}: computed limit between the proved bounds", need <= r2 <= suff, f"{need:.2f} {r2:.2f} {suff:.2f}")
    row_check("Worked example", f"${V}$ & ${S:.2f}$ & {fmt(c1)} & {fmt(c2)} & {fmt(r1)} & {fmt(r2)} & ${np.ceil(suff):.0f}$" + r"\\")
check("Worked example: two independent integrators, tolerance 1e-6", worst < 1e-6, f"{worst:.1e}")

unit = T1**3*3.0**9/kap**2
quoted = [(float(kc(0))*unit, 170), (float(kc(T1*T2*81/kap))*unit, 738), (grazing_cap(3.0, [T1, T2], kap, 2.0), 2476),
          (grazing_cap(3.0, [T1, T2], kap, 20.0), 1985)]
check("Worked example: limiting thresholds and longer ranges as quoted, to rounding", all(abs(a - q) <= .5 for a, q in quoted),
      " ".join(f"{a:.1f}" for a, _ in quoted))

print("ALL PASSED" if not bad else f"{bad} FAILED")
sys.exit(1 if bad else 0)
