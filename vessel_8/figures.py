"""
Figures for the five vessel_8 cases (plotting only; all
numbers come from run_cases.py).

Usage:
  import figures
  figures.case3(runs, dP, out)       # from run_cases.py

Created: 2026-12-19
Last updated: 2026-12-19
"""
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from ring_model import Params, h_inf

OUT = Path(__file__).parent
P0 = Params()
MODE = {"passive": "#257de0", "intermediate": "#00b894",
        "active": "#f47230"}
BLUES = ("#84b9f3", "#338ced", "#1b64be", "#0e3d7e")
GREY = "#777777"
STATES = {"passive": ("dissected", 13.5),
          "intermediate": ("moderate probe current", 77),
          "active": ("probe current 2 mA", 130)}


# --------------------------------------------------------------
def finish(ax, ylabel, title=None, xlabel=None, loc="best"):
    """Labels, light grid and legend for one panel."""
    ax.set_ylabel(ylabel)
    if title:
        ax.set_title(title, fontsize=11)
    if xlabel:
        ax.set_xlabel(xlabel)
    ax.grid(alpha=.25)
    ax.spines[["top", "right"]].set_visible(False)
    if ax.get_legend_handles_labels()[0]:
        ax.legend(fontsize=8, frameon=False, loc=loc)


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
    ax.set_yticks((0, 45, 90, 135, 180))
    ax.set_ylim(-8, 188)
    finish(ax, "phase, deg (0 = active)", title, xlabel)


# --------------------------------------------------------------
def mode_dots(ax, x, y):
    """Mark the three modes on a curve over P_dia - P_half."""
    for mode, (_, half) in STATES.items():
        d = P0.P_dia - half
        ax.plot(d, np.interp(d, x, y), "o", ms=9, zorder=3,
                color=MODE[mode], label=mode)


# --------------------------------------------------------------
def case1(traces, ns, size, Gs, speed):
    """Constant NC: volume, swing and wave speed against NC."""
    fig, ax = plt.subplots(1, 3, figsize=(15, 4))
    for (n, (t, x)), c in zip(traces.items(), BLUES):
        ax[0].plot(t, x, color=c, lw=2, label=f"|NC| = {n} C")
    finish(ax[0], "extra volume / C, mmHg", "A constant NC"
           " under the rat pulse", "time, ms")
    ax[1].plot(ns, size, color=BLUES[2], lw=2, label="NC with"
               f" a {1e3 * P0.tau_w:.0f} ms lag")
    ax[1].plot(ns, np.abs(1 - ns), color=GREY, ls=":",
               label="instant NC: |1 - |NC|/C|")
    finish(ax[1], "volume swing / passive swing", "Stiffest"
           " when NC cancels C", "|NC| / C")
    low = Gs < .97
    for k, (c, lab) in enumerate(((BLUES[1], "7 Hz"),
                                  (BLUES[3], "28 Hz"))):
        ax[2].plot(Gs, speed[:, k], color=c, lw=2, label=lab)
    ax[2].plot(Gs[low], P0.c0 / np.sqrt(1 - Gs[low]), color=GREY,
               ls=":", label="no friction, no lag")
    ax[2].set_ylim(0, 50)
    finish(ax[2], "wave speed, m/s", "Speed of the pulse wave",
           "G = |NC| / C", "upper left")
    save(fig, "case1_negative_capacitance.png")


# --------------------------------------------------------------
def case2(shapes, sizes, curves, gaps, back):
    """One ring fed by flow: switch, shape, recovery."""
    fig, axes = plt.subplots(2, 2, figsize=(11, 7.6))
    ax = axes.ravel()
    P = np.linspace(0, 170, 300)
    for mode, (name, half) in STATES.items():
        ax[0].plot(P, h_inf(P, half, P0), color=MODE[mode],
                   lw=2, label=f"{name}, P_half = {half}")
    ax[0].axvspan(90, 124, color=GREY, alpha=.15, lw=0)
    ax[0].text(107, .5, "normal\npulse", ha="center",
               fontsize=9, color="#444444")
    finish(ax[0], "h_inf: NC available", "h, the switch, reads"
           " only pressure", "steady pressure, mmHg",
           "upper right")
    ax[0].set_ylim(-.05, 1.45)
    for (a, (t, G, _, h)), c in zip(shapes.items(), BLUES[1:]):
        m = t < 250
        ax[1].plot(t[m], G[m], color=c, lw=2,
                   label=f"step {a} Q0")
        ax[1].plot(t[m], P0.G_max * h[m], color=c, lw=1,
                   ls=":")
    ax[1].axvspan(0, 100, color=GREY, alpha=.12, lw=0)
    finish(ax[1], "|NC| / C   (dotted: G_max h)", "NC follows"
           " the flow; h hardly moves",
           "time after the start of a 100 ms step, ms")
    for (half, top), c in zip(curves.items(), MODE.values()):
        ax[2].plot(sizes, top, color=c, lw=2,
                   label=f"P_half = {half:g} mmHg")
    finish(ax[2], "peak |NC| / C", "h switches the active mode"
           " on and off", "size of the flow step, Q0",
           "center right")
    ax[3].plot(gaps, back, color=BLUES[2], lw=2)
    ax[3].axvline(141, color=GREY, ls=":")
    ax[3].text(139, .3, "rat heart\nperiod", ha="right",
               color=GREY, fontsize=9)
    ax[3].set_ylim(0, 1.05)
    finish(ax[3], "second opening / first", "Recovery",
           "delay of the second step, ms")
    save(fig, "case2_gates.png")


# --------------------------------------------------------------
def case3(runs, dP, out):
    """One ring: traces per mode, then the pressure sweep."""
    fig, ax = plt.subplots(4, 3, figsize=(13, 10), height_ratios=
                           (1, 1, 1, 1.5))
    for j, (mode, r) in enumerate(runs.items()):
        s, t = tail(r, 2)
        rows = ((r["P"], "pulse, mmHg"),
                (-r["area"], "-area, %"), (r["NC"], "|NC| / C"))
        for i, (y, lab) in enumerate(rows):
            ax[i, j].plot(t, y[s, 0], color=MODE[mode], lw=2)
            if i == 0:
                ax[i, j].set_ylim(-2, 38)
            finish(ax[i, j], lab, mode if i == 0 else None,
                   "time, ms" if i == 2 else None)
        ax[2, j].axhline(1, color=GREY, ls=":")
        s, _ = tail(r, 1)
        ax[3, 0].plot(r["P"][s, 0], -r["area"][s, 0], lw=2,
                      color=MODE[mode], label=mode)
    finish(ax[3, 0], "-area, % (up = constriction)",
           "Pressure-impedance loops", "pulse pressure, mmHg")
    for k, col in ((1, 0), (2, 1)):
        ax[3, k].plot(dP, out[:, col], color=GREY, lw=2)
        mode_dots(ax[3, k], dP, out[:, col])
    x = "diastolic pressure - P_half, mmHg"
    finish(ax[3, 1], "area swing / passive swing", "Size of the"
           " pulsation", x)
    phase_axis(ax[3, 2], "Phase against blood pressure", x)
    save(fig, "case3_ring.png")


# --------------------------------------------------------------
def case4(runs, size, phase, dP, gain):
    """Travelling wave: pressure, lumen, size along the way."""
    fig, ax = plt.subplots(3, 3, figsize=(13, 10.5))
    for j, (mode, r) in enumerate(runs.items()):
        s, t = tail(r, 1)
        for k, c in zip((0, 50, 100, 150), BLUES):
            lab = f"{k // 10} cm"
            ax[0, j].plot(t, r["P"][s, k], color=c, lw=2,
                          label=lab)
            ax[1, j].plot(t, -r["area"][s, k], color=c, lw=2,
                          label=lab)
        finish(ax[0, j], "pulse, mmHg", mode)
        finish(ax[1, j], "-area, % (up = constriction)", None,
               "time, ms")
    x = np.arange(200) / 10
    for mode in size:
        for a, z in ((ax[2, 0], size), (ax[2, 2], phase)):
            a.plot(x, z[mode], color=MODE[mode], lw=2,
                   label=mode)
    finish(ax[2, 0], "pulse height, mmHg", "Pulse along the"
           " artery", "distance, cm")
    ax[2, 1].plot(dP, gain, color=GREY, lw=2)
    ax[2, 1].axhline(1, color=GREY, ls=":")
    mode_dots(ax[2, 1], dP[::-1], gain[::-1])
    finish(ax[2, 1], "pulse at 10 cm / at inlet", "Fading,"
           " sustained, growing", "diastolic pressure - P_half,"
           " mmHg")
    phase_axis(ax[2, 2], "Phase along the artery",
               "distance, cm")
    save(fig, "case4_wave.png")


# --------------------------------------------------------------
def case5(short, mid, lengths, out):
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
    save(fig, "case5_segment.png")
