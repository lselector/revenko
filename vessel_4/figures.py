"""
Figures for the five vessel_4 cases (plotting only; all
numbers come from run_cases.py).

Usage:
  import figures
  figures.case1(t, x, r, Zq)        # called by run_cases.py

Created: 2026-12-03
Last updated: 2026-12-04
"""
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from electroangiograph import KEYS, MAYER, RADAR4, TRAUBE
from electroangiograph import normalise, spectrum
from recording import FS

OUT = Path(__file__).parent
C = ("#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac")
GREY = "#777777"
UNITS = dict(MR="mOhm", THR="mOhm", TPM="mOhm", MV="uV",
             THV="uV", SPBR="", SPBV="")


# --------------------------------------------------------------
def finish(ax, ylabel, title=None, xlabel=None):
    """Labels, light grid and legend for one panel."""
    ax.set_ylabel(ylabel)
    if title:
        ax.set_title(title, fontsize=11)
    if xlabel:
        ax.set_xlabel(xlabel)
    ax.grid(alpha=.3)
    if ax.get_legend_handles_labels()[0]:
        ax.legend(fontsize=8)


# --------------------------------------------------------------
def save(fig, name):
    """Lay out, save next to the script and close."""
    fig.tight_layout()
    fig.savefig(OUT / name, dpi=130, bbox_inches="tight")
    plt.close(fig)


# --------------------------------------------------------------
def bands(ax, hr=None):
    """Shade the Mayer, Traube-Hering and heart bands."""
    ax.axvspan(*MAYER, color=C[2], alpha=.12, label="Mayer")
    ax.axvspan(*TRAUBE, color=C[4], alpha=.15,
               label="Traube-Hering")
    for k in range(1, 5) if hr else ():
        ax.axvspan(k * hr - .15, k * hr + .15, color=C[3],
                   alpha=.15, label="heart" if k == 1 else None)


# --------------------------------------------------------------
def plot_spectrum(ax, x, col, label):
    """Rms per frequency bin, log scale, 0-5.5 Hz."""
    f, p = spectrum(x, FS)
    ax.semilogy(f, np.sqrt(p), color=col, lw=1, label=label)
    ax.set_xlim(0, 5.5)


# --------------------------------------------------------------
def case1(t, x, r, Zq):
    """Instrument check: synthetic spectrum, passive Z."""
    fig, ax = plt.subplots(1, 2, figsize=(14, 4.6))
    bands(ax[0], 1.2)
    plot_spectrum(ax[0], x, C[0], "test signal")
    ax[0].set_ylim(1e-4, 2)
    finish(ax[0], "rms per bin", "Harmonic analyser on a "
           "signal with known parts", "frequency (Hz)")
    m = r["t"] < r["t"][0] + 3.0
    ax[1].plot(r["t"][m], r["Z"][m], color=C[0],
               label="simulated passive vessel")
    ax[1].plot(r["t"][m], Zq[m], "--", color=GREY,
               label="quasi-static Z(P_in)")
    finish(ax[1], "Z (ohm)", "Bioimpedance of a passive "
           "vessel, three heart beats", "t (s)")
    save(fig, "case1_instrument.png")


# --------------------------------------------------------------
def traces(ax, sup, std, key, scale, ylabel, title):
    """30 s of a signal, supine vs standing, mean removed."""
    for r, col, lab in ((sup, C[0], "supine"),
                        (std, C[1], "standing")):
        m = r["t"] < r["t"][0] + 30.0
        y = (r[key] - r[key].mean()) * scale
        ax.plot(r["t"][m] - r["t"][0], y[m], color=col,
                lw=1, label=lab)
    finish(ax, ylabel, title, "t (s)")


# --------------------------------------------------------------
def index_dots(ax, qs, qt, ds, dt):
    """Model median + IQR vs data median, all seven."""
    xs = np.arange(len(KEYS))
    for q, d, col, lab, dx in ((qs, ds, C[0], "supine", -.15),
                               (qt, dt, C[1], "standing", .15)):
        med = np.array([q[k][1] for k in KEYS])
        err = np.array([[q[k][1] - q[k][0], q[k][2] - q[k][1]]
                        for k in KEYS]).T
        ax.errorbar(xs + dx, med, yerr=err, fmt="o", ms=8,
                    color=col, label=f"model, {lab}")
        ax.plot(xs + dx, [d[k] for k in KEYS], "s", ms=9,
                mfc="none", mec=col, mew=2,
                label=f"data, {lab}")
    ax.set_yscale("log")
    ax.set_xticks(xs, [f"{k}\n{UNITS[k]}" for k in KEYS])
    finish(ax, "value", "Indices: model (median, IQR) vs "
           "Makarov et al. 2025b, pelvic (median)")


# --------------------------------------------------------------
def case2(sup, std, qs, qt, ds, dt):
    """Healthy men supine and standing vs data."""
    fig, ax = plt.subplots(2, 2, figsize=(14, 9))
    traces(ax[0, 0], sup, std, "Z", 1e3, "Z - mean (mOhm)",
           "Bioimpedance, one virtual subject")
    traces(ax[0, 1], sup, std, "U", 1.0, "U - mean (uV)",
           "Biopotential, same subject")
    bands(ax[1, 0], 1.2)
    plot_spectrum(ax[1, 0], sup["Z"] * 1e3, C[0], "supine")
    plot_spectrum(ax[1, 0], std["Z"] * 1e3, C[1], "standing")
    ax[1, 0].set_ylim(1e-3, 300)
    finish(ax[1, 0], "rms per bin (mOhm)", "Spectrum of Z",
           "frequency (Hz)")
    index_dots(ax[1, 1], qs, qt, ds, dt)
    fig.suptitle("Case 2: healthy virtual men, supine and "
                 "standing (orthostatic test)")
    save(fig, "case2_orthostasis.png")


# --------------------------------------------------------------
def case3(S_vals, Pa_vals, runs):
    """Indices against S (lines per Pa) and Pa (per S)."""
    nS = len(S_vals)
    val = {k: np.array([r["ind"][k] for r in runs])
           .reshape(len(Pa_vals), nS) for k in KEYS}
    fig, ax = plt.subplots(2, 2, figsize=(13, 9))
    for j, k in enumerate(("MR", "MV")):
        for i, Pa in enumerate(Pa_vals):
            ax[0, j].plot(S_vals, val[k][i], "o-", color=C[i],
                          label=f"Pa = {Pa}")
        finish(ax[0, j], f"{k} ({UNITS[k]})",
               f"{k} against sympathetic level",
               "sympathetic level S")
    for j, k in enumerate(("THR", "THV")):
        for i, S in enumerate(S_vals):
            ax[1, j].plot(Pa_vals, val[k][:, i], "o-",
                          color=C[i], label=f"S = {S}")
        finish(ax[1, j], f"{k} ({UNITS[k]})",
               f"{k} against parasympathetic level",
               "parasympathetic level Pa")
    fig.suptitle("Case 3: does each marker follow its own "
                 "branch of the autonomic system?")
    save(fig, "case3_specificity.png")


# --------------------------------------------------------------
def split_bars(ax, rows):
    """Total, frozen-tone and tone-dependent rms."""
    keys, w = ("MR", "THR", "TPM"), 0.13
    xs = np.arange(len(keys))
    j = 0
    for lab, tot, pas, act in rows:
        for part, vals, hatch in (("total", tot, None),
                                  ("frozen tone", pas, "//"),
                                  ("tone-dependent", act, "..")):
            col = C[0] if lab == "intact" else C[1]
            ax.bar(xs + (j - 2.5) * w, [vals[k] for k in keys],
                   w * .9, color=col, hatch=hatch,
                   alpha=1 if part == "total" else .55,
                   label=f"{lab}, {part}")
            j += 1
    ax.set_xticks(xs, keys)
    finish(ax, "rms (mOhm)",
           "Frozen-tone and tone-dependent parts of Z")


# --------------------------------------------------------------
def case4(rows):
    """Tone-dependent pulsation; denervation."""
    fig, ax = plt.subplots(1, 3, figsize=(16, 4.8))
    r, rp = rows[0][4], rows[0][5]
    for a_, span in ((ax[0], 60.0), (ax[1], 3.0)):
        m = r["t"] < r["t"][0] + span
        t = r["t"][m] - r["t"][0]
        for z, col, lab in ((r["Z"], C[0], "normal"),
                            (rp["Z"], GREY, "tone frozen")):
            a_.plot(t, (z[m] - r["Z"].mean()) * 1e3, color=col,
                    lw=1, label=lab)
        finish(a_, "Z - mean (mOhm)",
               f"Intact vessel, first {span:g} s", "t (s)")
    split_bars(ax[2], [row[:4] for row in rows])
    fig.suptitle("Case 4: tone-dependent part of the pulsation, "
                 "intact and acutely denervated vessel")
    save(fig, "case4_active_passive.png")


# --------------------------------------------------------------
def case5(pts, runs, qs):
    """4-axis radar of patients against the healthy IQR."""
    keys = RADAR4
    ref = {k: qs[k][1] for k in keys}
    ang = np.linspace(0, 2 * np.pi, len(keys), endpoint=False)
    ring = np.r_[ang, ang[0]]
    lo = normalise({k: qs[k][0] for k in keys}, ref, keys)
    hi = normalise({k: qs[k][2] for k in keys}, ref, keys)
    fig = plt.figure(figsize=(9, 9.5))
    ax = fig.add_subplot(projection="polar")
    ax.fill_between(ring, np.r_[lo, lo[0]], np.r_[hi, hi[0]],
                    color=GREY, alpha=.3, label="healthy IQR")
    ax.plot(ring, np.ones_like(ring), color=GREY, lw=1)
    for i, ((lab, _, _), r) in enumerate(zip(pts, runs)):
        v = normalise(r["ind"], ref, keys)
        ax.plot(ring, np.r_[v, v[0]], "o-", color=C[i],
                lw=2, label=lab)
    ax.set_xticks(ang, ["THR", "MR", "1/TPM", "MV"])
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.06),
              ncol=2, fontsize=9)
    ax.set_title("Case 5: virtual patients on the 4-axis chart "
                 "of Makarov et al. 2026\n(each index divided "
                 "by the healthy supine median)", pad=24)
    save(fig, "case5_radar.png")
