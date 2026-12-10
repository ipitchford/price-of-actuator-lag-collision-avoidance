# SPDX-License-Identifier: MIT
"""Direct floating-point integration of the physical encounter (eqs. (2.1)-(2.2)).

Illustration and cross-checks only; nothing here is used in a proof."""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq


def encounter(V, B, T, kappa=None, ell=1.0, profile="cubic", rtol=1e-11):
    """Integrate one encounter.  T is the list of response times (zeros are dropped).

    Returns ('turn', clearance) or ('contact', contact speed / V)."""
    T = [t for t in T if t > 0]
    m = len(T)
    if profile == "cubic":
        def raw(d): return kappa*(1/d**3 - 1/(ell*d*d))
    elif profile == "ramp":
        def raw(d): return B*(1 - d/ell)
    else:
        raise ValueError(profile)

    def cmd(d):
        if d <= 0:
            return B
        return 0.0 if d >= ell else min(B, raw(d))

    def rhs(_t, y):
        a = y[2:]
        prev = cmd(y[0])
        out = [-y[1], -(a[-1] if m else prev)]
        for j in range(m):
            out.append((prev - a[j])/T[j])
            prev = a[j]
        return out

    def event(i, offset):
        def g(_t, y): return y[i] - offset
        g.terminal, g.direction = True, -1
        return g

    opts = dict(method="DOP853", rtol=rtol, atol=1e-13*max(1, V))
    y = np.array([ell, V] + [0.0]*m)
    horizon = 1e3*ell/V
    gap = ell
    if profile == "cubic":            # put the kink at the clip point on a step boundary
        gap = brentq(lambda d: raw(d) - B, 1e-12*ell, ell)
        s = solve_ivp(rhs, (0, horizon), y, events=[event(0, gap), event(1, 0.0)], **opts)
        if s.t_events[1].size:
            return "turn", float(s.y[0, -1])
        y = s.y[:, -1]
    # Concavity of the speed bounds the remaining time by 2*gap/u.  Steps must be short on that
    # scale: a long step could cross the wall, turn and come back without an event being seen.
    s = solve_ivp(rhs, (0, horizon), y, events=[event(0, 0.0), event(1, 0.0)],
                  max_step=gap/y[1]/50, **opts)
    if s.t_events[0].size:
        return "contact", float(s.y[1, -1]/V)
    if not s.t_events[1].size:
        raise RuntimeError("no event found")
    if s.y[0, -1] < 0:                # wall crossing hidden inside the last step: near-grazing
        return "contact", 0.0
    return "turn", float(s.y[0, -1])


def grazing_cap(V, T, kappa=None, ell=1.0, profile="cubic"):
    """Acceleration limit at which the encounter grazes, by bisection."""
    lo, hi = 1e-6*V*V/ell, V*V/ell
    while encounter(V, hi, T, kappa, ell, profile)[0] == "contact":
        lo, hi = hi, 4*hi
    while hi/lo > 1 + 1e-7:
        mid = (lo*hi)**.5
        if encounter(V, mid, T, kappa, ell, profile)[0] == "contact":
            lo = mid
        else:
            hi = mid
    return (lo*hi)**.5
