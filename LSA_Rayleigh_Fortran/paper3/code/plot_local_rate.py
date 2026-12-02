"""Local growth rate of the interface amplitude against the amplitude, for the runs of the cut-off table (Paper 3, Fig. 2).

The local rate is the slope of ln a against t over a sliding window of 0.8 t_sigma (the width of the settling rule), plotted at the amplitude at the window center as the departure (%) from the confined two-fluid relation with the wall at R_w = 4 R_0. Runs from a displaced interface at rest and from the leading mode are compared at x = 0.7 (Oh = 0.002), 0.9 and 0.95 (Oh = 0.02).
Usage: python code/plot_local_rate.py [OUTDIR]  (writes local_rate.{pdf,png,svg}; default OUTDIR is ../figures).
"""
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from pub_style import apply_style, cm_y, savefig_all, subcaption, PALETTE  # noqa: E402
import confined_dispersion as cd  # noqa: E402

apply_style()

REC = os.path.join(HERE, "..", "data", "2026-11-25_sets34", "records")
OUT = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "..", "figures")
RHO2, RW = 1.225e-3, 4.0
GREY = "0.35"
WIDTH = 0.8
CASES = [
    (r"(a) $x = 0.7$, $\mathrm{Oh} = 0.002$", "oh002_16", "lm070oh002_16", 0.7, 0.002),
    (r"(b) $x = 0.9$, $\mathrm{Oh} = 0.02$", "sw090_16", "lm090_16", 0.9, 0.02),
    (r"(c) $x = 0.95$, $\mathrm{Oh} = 0.02$", "sw095e1_16", "lm095_16", 0.95, 0.02),
]


def local_rate(label, rec=None):
    """Sliding least-squares slope of ln a over WIDTH, up to a = 0.1 R0; returns (a at center, rate)."""
    d = np.loadtxt(os.path.join(rec or REC, label + ".dat"))
    t, a = d[:, 0], d[:, 1]
    keep = a <= 0.1
    t, a = t[keep], a[keep]
    ac, s = [], []
    for i in range(len(t)):
        m = (t >= t[i]) & (t <= t[i] + WIDTH)
        if m.sum() >= 4 and t[m][-1] - t[m][0] > 0.9 * WIDTH:
            s.append(np.polyfit(t[m], np.log(a[m]), 1)[0])
            ac.append(np.exp(np.interp(t[i] + WIDTH / 2.0, t, np.log(a))))
    return np.array(ac), np.array(s)


def self_check():
    """The local rate of an exact exponential is its rate."""
    import tempfile
    tmp = tempfile.mkdtemp()
    t = np.linspace(0, 10, 200)
    np.savetxt(os.path.join(tmp, "x.dat"), np.c_[t, 1e-3 * np.exp(0.3 * t)])
    ac, s = local_rate("x", rec=tmp)
    assert np.allclose(s, 0.3, rtol=1e-10) and ac.min() > 1e-3


def main():
    self_check()
    fig, axes = plt.subplots(1, 3, figsize=(7.4, 2.8), sharey=True)
    summary = []
    for ax, (title, rest, lead, xw, oh_val) in zip(axes, CASES):
        s_conf = cd.growth_rate(xw, oh_val, RHO2, 0.013 * oh_val, RW)

        ax.axhspan(-0.5, 0.5, color="0.93", zorder=0)
        ax.axhline(0.0, color="k", lw=0.7, zorder=1)
        ax.axvline(0.05, color=GREY, lw=0.8, ls=":", zorder=1)

        for lab, mk, col, name in ((rest, "o", PALETTE[0], "from rest"), (lead, "s", PALETTE[1], "from leading mode")):
            ac, s = local_rate(lab)
            ax.semilogx(ac, 100.0 * (s / s_conf - 1.0), mk, color=col, ms=2.4, mfc="none", mew=0.65, label=name, zorder=3)
            summary.append(f"{lab}: {len(s)} windows, a {ac.min():.4f}-{ac.max():.4f}, departure {100*(s.min()/s_conf-1):+.2f}% to {100*(s.max()/s_conf-1):+.2f}%")

        ax.text(0.044, -5.4, r"$0.05 R_0$", color=GREY, ha="right", va="bottom", fontsize=7.2)
        ax.set_xlim(1.0e-3, 0.1)
        ax.set_ylim(-6.0, 4.0)
        ax.set_xlabel(r"amplitude $a / R_0$")
        cm_y(ax)
        subcaption(ax, title, loc="left")

    axes[0].set_ylabel(r"local rate departure (%)")
    axes[0].legend(frameon=False, loc="upper left", bbox_to_anchor=(0.0, 0.99))
    fig.tight_layout()
    savefig_all(fig, "local_rate", outdir=OUT, close=True)
    print("\n".join(summary))


if __name__ == "__main__":
    main()
