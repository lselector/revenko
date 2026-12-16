"""
Figures for the five vessel_5 cases (plotting only; all
numbers come from run_cases.py).

Usage:
  import figures
  figures.case2(runs, gs, ratio, phase)  # from run_cases.py

Created: 2026-12-15
Last updated: 2026-12-15
"""
from dataclasses import replace
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from ring_model import Params, z_long

OUT = Path(__file__).parent
P0 = Params()
MODE = {"passive": "#257de0", "intermediate": "#00b894",
        "active": "#f47230"}
BLUES = ("#84b9f3", "#338ced", "#1b64be", "#0e3d7e")
GREY = "#777777"
PHASE_TICKS = (0, 45, 90, 135, 180)


# --------------------------------------------------------------
def finish(ax, ylabel, title=None, xlabel=None):
    """Labels, light grid and legend for one panel."""
    ax.set_ylabel(ylabel)
    if title:
        ax.set_title(title, fontsize=11)
    if xlabel:
        ax.set_xlabel(xlabel)
    ax.grid(alpha=.25)
    ax.spines[["top", "right"]].set_visible(False)
    if ax.get_legend_handles_labels()[0]:
        ax.legend(fontsize=8, frameon=False)


# --------------------------------------------------------------
def save(fig, name):
    """Lay out, save next to the script and close."""
    fig.tight_layout()
    fig.savefig(OUT / name, dpi=130, bbox_inches="tight")
    plt.close(fig)


# --------------------------------------------------------------
def tail(r, beats):
    """Slice and time (ms) of the last beats of a run."""
    n = int(round(beats / P0.f0 / r["t"][1]))
    return slice(-n, None), 1e3 * np.arange(n) * r["t"][1]


# --------------------------------------------------------------
def phase_axis(ax, title, xlabel):
    """Axis from 0 (active) to 180 (passive) degrees."""
    ax.set_yticks(PHASE_TICKS)
    ax.set_ylim(-8, 188)
    finish(ax, "phase, deg (0 = active)", title, xlabel)


# --------------------------------------------------------------
def case1(shapes, sizes, curves, gaps, second):
    """Monostable alone: shape, threshold, recovery."""
    fig, ax = plt.subplots(1, 3, figsize=(13, 3.9))
    for (a, (t, y)), c in zip(shapes.items(), BLUES):
        m = t < .12
        ax[0].plot(1e3 * t[m] - 10, y[3][m], color=c, lw=2,
                   label=f"jump {a} Q0")
    finish(ax[0], "contraction e", "Same squeeze for any jump"
           " above threshold", "time after the jump, ms")
    for (g, top), c in zip(curves.items(), BLUES[::-1]):
        ax[1].plot(sizes, top, color=c, lw=2, label=f"g = {g}")
    finish(ax[1], "peak contraction", "Threshold and"
           " involvement g", "size of the flow jump, Q0")
    ax[2].plot(1e3 * gaps, second, color=BLUES[2], lw=2)
    ax[2].axvline(141, color=GREY, ls=":")
    ax[2].text(139, .45, "rat heart\nperiod", ha="right",
               color=GREY, fontsize=9)
    ax[2].set_ylim(0, 1.05)
    finish(ax[2], "second squeeze / first", "Recovery after a"
           " squeeze", "delay of the second jump, ms")
    save(fig, "case1_monostable.png")


# --------------------------------------------------------------
def case2(runs, gs, ratio, phase):
    """One ring: traces per mode, then the sweep over g."""
    fig, ax = plt.subplots(4, 3, figsize=(13, 10), height_ratios=
                           (1, 1, 1, 1.5))
    for j, (mode, r) in enumerate(runs.items()):
        s, t = tail(r, 2)
        rows = ((r["P"], "BP, mmHg"), (-r["area"], "-area, %"),
                (P0.Emax * r["e"], "muscle E, mmHg"))
        for i, (y, lab) in enumerate(rows):
            ax[i, j].plot(t, y[s, 0], color=MODE[mode], lw=2)
            ax[i, j].set_ylim(((-2, 38), (-5, 8), (-5, 95))[i])
            finish(ax[i, j], lab, mode if i == 0 else None,
                   "time, ms" if i == 2 else None)
        s, _ = tail(r, 1)
        ax[3, 0].plot(r["P"][s, 0], -r["area"][s, 0], lw=2,
                      color=MODE[mode], label=mode)
    finish(ax[3, 0], "-area, % (up = constriction)",
           "Pressure-impedance loops", "pulse pressure, mmHg")
    sweep(ax[3, 1], gs, ratio)
    finish(ax[3, 1], "area swing / passive swing", "Size of the"
           " pulsation", "involvement g")
    sweep(ax[3, 2], gs, phase, ref=None)
    phase_axis(ax[3, 2], "Phase against blood pressure",
               "involvement g")
    save(fig, "case2_ring.png")


# --------------------------------------------------------------
def sweep(ax, gs, y, ref=1):
    """Curve over g, the three modes marked on it."""
    ax.plot(gs, y, color=GREY, lw=2)
    if ref is not None:
        ax.axhline(ref, color=GREY, ls=":")
    for (mode, c), g in zip(MODE.items(), (0, .4, 1)):
        ax.plot(g, np.interp(g, gs, y), "o", ms=9, color=c,
                label=mode, clip_on=False, zorder=3)


# --------------------------------------------------------------
def case3(runs, size, phase, gs, gain):
    """Travelling wave: pressure, lumen, size along the way."""
    fig, ax = plt.subplots(3, 3, figsize=(13, 10.5))
    sites = (0, 50, 100, 150)
    for j, (mode, r) in enumerate(runs.items()):
        s, t = tail(r, 1)
        for k, c in zip(sites, BLUES):
            lab = f"{k // 10} cm"
            ax[0, j].plot(t, r["P"][s, k], color=c, lw=2,
                          label=lab)
            ax[1, j].plot(t, -r["area"][s, k], color=c, lw=2,
                          label=lab)
        ax[0, j].set_ylim(-20, 90)
        ax[1, j].set_ylim(-6, 8)
        finish(ax[0, j], "BP, mmHg", mode)
        finish(ax[1, j], "-area, % (up = constriction)", None,
               "time, ms")
    x = np.arange(200) / 10
    for mode, y in size.items():
        for a, z in ((ax[2, 0], y), (ax[2, 2], phase[mode])):
            a.plot(x, z, color=MODE[mode], lw=2, label=mode)
    finish(ax[2, 0], "pulse height, mmHg", "Pulse along the"
           " artery", "distance, cm")
    sweep(ax[2, 1], gs, gain)
    finish(ax[2, 1], "pulse at 10 cm / at inlet", "Fading,"
           " sustained, growing", "involvement g")
    phase_axis(ax[2, 2], "Phase along the artery",
               "distance, cm")
    save(fig, "case3_wave.png")


# --------------------------------------------------------------
def case4(short, mid, lengths, out):
    """Short active segment, then the effect of its length."""
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
    s, t = tail(short, 1)
    for k, mode, lab in ((mid, "active", "inside the segment"),
                         (30, "passive", "2 cm upstream")):
        ax[0].plot(t, -short["area"][s, k], color=MODE[mode],
                   lw=2, label=lab)
    finish(ax[0], "-area, % (up = constriction)", "4 mm active"
           " segment in a passive artery", "time, ms")
    ax[1].plot(np.array(lengths) / 10, [o[0] for o in out],
               "o-", color=MODE["active"], lw=2, ms=8)
    phase_axis(ax[1], "Middle of the active segment",
               "length of the segment, cm")
    save(fig, "case4_segment.png")


# --------------------------------------------------------------
def case5(rat, human):
    """Longitudinal impedance, parallel and series."""
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
    names = ("rat femoral, 0.5 mm", "human femoral, 8 mm")
    for a, p, name in zip(ax, (rat, human), names):
        f = np.linspace(0, 8, 200)[1:] * p.f0
        ref = abs(z_long(p.f0, p))
        for ser, c in ((False, "#257de0"), (True, "#f47230")):
            z = abs(z_long(f, replace(p, series=ser))) / ref
            a.plot(f / p.f0, z, color=c, lw=2, label="R, L in "
                   + ("series" if ser else "parallel"))
        a.axvline(1, color=GREY, ls=":")
        a.set_ylim(0)
        finish(a, "|impedance| / value at heart rate", name,
               "frequency / heart rate")
    save(fig, "case5_parallel_series.png")
