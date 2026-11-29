"""Local growth rate of the interface amplitude against the amplitude, for the runs of the cut-off table (Paper 3).

The local rate is the slope of ln a against t over a sliding window of 0.8 t_sigma (the width of the settling rule),
plotted at the amplitude at the window center as the departure (%) from the unbounded two-fluid relation. Runs from a
displaced interface at rest and from the leading mode are compared at x = 0.7 (Oh = 0.002), 0.9 and 0.95.
Usage: python code/plot_local_rate.py [OUTDIR]  (writes local_rate.{pdf,png,svg}; default OUTDIR is ../figures).
"""
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

from pub_style import apply_style, savefig_all  # noqa: E402

REC = os.path.join(HERE, "..", "data", "2026-11-25_sets34", "records")
OUT = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "..", "figures")
WIDTH = 0.8
CASES = [("$x = 0.7$, $\\mathrm{Oh} = 0.002$", "oh002_16", "lm070oh002_16", 0.341648),
         ("$x = 0.9$", "sw090_16", "lm090_16", 0.242064),
         ("$x = 0.95$", "sw095e1_16", "lm095_16", 0.174896)]


def local_rate(label):
    """Sliding least-squares slope of ln a over WIDTH, up to a = 0.1 R0; returns (a at center, rate)."""
    d = np.loadtxt(os.path.join(REC, label + ".dat"))
    t, a = d[:, 0], d[:, 1]
    keep = a <= 0.1
    t, a = t[keep], a[keep]
    ac, s = [], []
    for i in range(len(t)):
        m = (t >= t[i]) & (t <= t[i] + WIDTH)
        if m.sum() >= 4 and t[m][-1] - t[m][0] > 0.9 * WIDTH:
            s.append(np.polyfit(t[m], np.log(a[m]), 1)[0])
            ac.append(np.exp(np.interp(t[i] + WIDTH / 2, t, np.log(a))))
    return np.array(ac), np.array(s)


def self_check():
    """The local rate of an exact exponential is its rate."""
    global REC
    import tempfile
    tmp = tempfile.mkdtemp()
    t = np.linspace(0, 10, 200)
    np.savetxt(os.path.join(tmp, "x.dat"), np.c_[t, 1e-3 * np.exp(0.3 * t)])
    old, REC = REC, tmp
    ac, s = local_rate("x")
    REC = old
    assert np.allclose(s, 0.3, rtol=1e-10) and ac.min() > 1e-3


def main():
    self_check()
    apply_style()
    fig, axes = plt.subplots(1, 3, figsize=(7.2, 2.6), sharey=True)
    for ax, (title, rest, lead, s0) in zip(axes, CASES):
        for lab, mk, name in ((rest, "o", "from rest"), (lead, "s", "from the leading mode")):
            ac, s = local_rate(lab)
            ax.semilogx(ac, 100 * (s / s0 - 1), mk, ms=2.2, mfc="none", mew=0.6, label=name)
        ax.axhline(0, color="k", lw=0.6)
        ax.axvline(0.05, color="0.4", lw=0.6, ls=":")
        ax.set_xlim(1e-3, 0.1)
        ax.set_ylim(-6, 4)
        ax.set_xlabel(r"amplitude $a / R_0$")
        ax.set_title(title, fontsize=9)
    axes[0].set_ylabel(r"local rate, departure (%)")
    axes[0].legend(frameon=False, loc="upper right")
    for ax in axes:
        ax.yaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, p: f"${v:g}$"))
    fig.tight_layout()
    savefig_all(fig, "local_rate", outdir=OUT, close=True)
    for _, rest, lead, s0 in CASES:
        for lab in (rest, lead):
            ac, s = local_rate(lab)
            print(f"{lab}: {len(s)} windows, a {ac.min():.4f}-{ac.max():.4f}, departure {100*(s.min()/s0-1):+.2f}% to {100*(s.max()/s0-1):+.2f}%")


if __name__ == "__main__":
    main()
