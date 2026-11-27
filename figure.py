"""Generate rates.pdf with Python, NumPy, SciPy and Matplotlib."""
from math import e, exp, log, log1p
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import minimize_scalar


def averaged_log(a, b):
    mean = (a + b) / 2
    if mean == 0:
        return -np.inf
    t = abs(a - b) / (a + b)
    if t == 1:
        return log(2 * mean) - 1
    if t < 0.02:
        correction = -sum(t ** (2*j) / ((2*j)*(2*j+1)) for j in range(1, 6))
    else:
        correction = ((1+t)*log1p(t) - (1-t)*log1p(-t)) / (2*t) - 1
    return log(mean) + correction


def matched_base(v):
    if v == 0:
        return 1.0
    if v == 1:
        return e/2
    a, b = (1 + v)/2, (1-v)/2
    optimum = minimize_scalar(lambda s: -averaged_log(a*s, b*(1-s)),
                              bounds=(0, 1), method="bounded",
                              options={"xatol": 1e-14})
    best = max(-optimum.fun, averaged_log(a, 0), averaged_log(0, b))
    return a / (2 * exp(best))


def main():
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8.5,
                         "axes.spines.right": False, "axes.spines.top": False,
                         "pdf.fonttype": 42})
    fig, (a, b) = plt.subplots(1, 2, figsize=(6.6, 2.22))
    fig.subplots_adjust(left=0.075, right=0.972, bottom=0.24, top=0.88, wspace=0.43)
    c = np.linspace(0, 4, 301)
    cross = np.ones_like(c)
    cross[1:] = np.sinh(c[1:]) / c[1:]
    a.plot(c, cross, color="#205b70", lw=2)
    a.scatter([1, 2], [np.sinh(1), np.sinh(2)/2], s=14, color="#205b70")
    a.set(xlabel=r"Scaled polarization $c=nv$", ylabel="Limiting probability ratio",
          xlim=(0, 4), ylim=(0.85, 7.2), xticks=range(5), yticks=[1, 3, 5, 7])
    a.set_title("A   Critical scaling", loc="left", fontsize=9, fontweight="bold")
    v = np.linspace(0, 1, 241)
    b.axhline(1, color="#888888", lw=0.7)
    b.plot(v, [matched_base(x) for x in v], label="Equal purity", color="#205b70", lw=2)
    b.plot(v, e*(1+v)/4, "--", label="Pure reference", color="#a7522b", lw=1.6)
    b.scatter([4/e-1], [1], s=13, color="#a7522b", zorder=4)
    b.set(xlabel=r"Polarization $v$", ylabel="Per-photon base",
          xlim=(0, 1), ylim=(0.65, 1.43), yticks=[0.7, 1, 1.35])
    b.set_title("B   Fixed polarization", loc="left", fontsize=9, fontweight="bold")
    b.legend(frameon=False, loc="lower right", fontsize=7.1, handlelength=2)
    for ax in (a, b):
        ax.grid(axis="y", alpha=0.16)
        ax.tick_params(width=0.65, length=3, labelsize=7.5)
    fig.savefig(Path(__file__).with_name("rates.pdf"))


if __name__ == "__main__":
    main()
