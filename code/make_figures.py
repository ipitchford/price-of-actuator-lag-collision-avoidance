# SPDX-License-Identifier: MIT
"""Figures 1 and 2, written as vector PDFs to the parent folder."""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from certificates import ROWS
from encounters import grazing_cap
from threshold_orbit import kc

OUT = Path(__file__).resolve().parent.parent
META = {"CreationDate": None, "ModDate": None, "Author": "Anonymous"}
plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False, "pdf.fonttype": 42})
BLUE, ORANGE, GREY = "#1f5fa8", "#c8501e", "#666666"

# Figure 1: threshold curve
S = np.concatenate([np.linspace(0, 2, 13), np.linspace(2.5, 12, 20)])
k = np.array([float(kc(str(round(s, 6)))) for s in S])
fig, ax = plt.subplots(figsize=(6.2, 3.9))
ax.semilogy(S, k, color=BLUE, lw=2, label="computed $k_c(S)$")
s = np.linspace(1.2, 12, 200)
ax.semilogy(s, .02954*s**-1.125*np.exp(1.5*s), "--", color=ORANGE, lw=1.5, label="law for large $S$")
s = np.linspace(3.7, 12, 200)
ax.semilogy(s, np.exp(1.5*s - 3*np.log(s) - 5.5), ":", color=GREY, lw=1.8, label="proved lower bound")
for j, (Sv, lo, hi, _, _) in enumerate(ROWS):
    lo, hi, Sv = float(lo), float(hi), float(Sv)
    m = (lo*hi)**.5
    ax.errorbar(Sv, m, yerr=[[m - lo], [hi - m]], fmt="o", ms=4.5, color="black", capsize=3,
                label="certified bounds" if j == 0 else None)
ax.set_xlabel("scaled response time of the omitted stage, $S=T_1T_2V^4/\\kappa$")
ax.set_ylabel("scaled force limit $k$")
ax.text(0.3, 60, "safe in the high-speed limit", color=GREY)
ax.text(9.0, .1, "contact", color=GREY)
ax.set_xlim(-.2, 12); ax.set_ylim(5e-3, 2e5)
ax.legend(frameon=False, loc="upper left")
fig.tight_layout(); fig.savefig(OUT/"figure1.pdf", metadata=META); plt.close(fig)

# Figure 2: worked example
V = np.linspace(1, 3.25, 19)
T1, T2, kap = .1, .01, .05
curves = [([T1, T2], "cubic", BLUE, "-", "Khatib force, both stages"), ([T1], "cubic", BLUE, "--", "Khatib force, one stage"),
          ([T1, T2], "ramp", ORANGE, "-", "ramp, both stages"), ([T1], "ramp", ORANGE, "--", "ramp, one stage")]
fig, ax = plt.subplots(figsize=(6.2, 3.7))
for T, prof, col, ls, lab in curves:
    ax.semilogy(V, [grazing_cap(v, T, kap, 1.0, prof) for v in V], color=col, ls=ls, lw=1.8, label=lab)
ax.set_xlabel("approach speed $V$ (m/s)")
ax.set_ylabel("limit needed (m/s$^2$)")
ax.set_xlim(1, 3.25)
ax.legend(frameon=False, loc="upper left")
fig.tight_layout(); fig.savefig(OUT/"figure2.pdf", metadata=META); plt.close(fig)
print("wrote figure1.pdf and figure2.pdf")
