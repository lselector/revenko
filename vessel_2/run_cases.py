"""
Run the four vessel_2 cases and save their figures.

Cases:
  1. Blood inertia: pulsatile inlet pressure, three values
     of inertance, passive (quiet) vessel.
  2. Stretch receptor: inlet pressure steps, receptor on
     vs off (myogenic constriction, vasomotion).
  3. Flow receptor: downstream resistance steps raise flow,
     receptor on vs off (flow-mediated dilation).
  4. Conducted constriction with blood flow: local stimulus,
     maps of voltage, diameter, pressure and shear.

Prints summary numbers and saves case1..case4 PNGs next
to this script.

Usage:
  python run_cases.py
  python run_cases.py > run.log

Created: 2026-12-02
Last updated: 2026-12-02
"""
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from vessel_model import DT, PRM, simulate, upcross

OUT = Path(__file__).parent
L = 20.0
MID = 100
HEART_HZ = 1.2


# --------------------------------------------------------------
def const(v):
    """Function of t that returns the constant v."""
    return lambda t: v


# --------------------------------------------------------------
def harmonic(y, t, hz):
    """Complex amplitude of y at frequency hz."""
    e = np.exp(-2j * np.pi * hz * t)
    return 2 * np.mean((y - y.mean()) * e)


# --------------------------------------------------------------
def run_segments(segs, drive, base, warm=40.0):
    """Run consecutive segments that change pressure/params.

    segs: list of (duration, inlet pressure, overrides).
    Warms up on the first segment, then joins the records.
    """
    T0, P0, kw0 = segs[0]
    _, _, st = simulate(L, warm, drive, const(P0),
                        dict(base, **kw0), every=10**9)
    parts, t0 = [], 0.0
    for T, Pin, kw in segs:
        x, rec, st = simulate(L, T, drive, const(Pin),
                              dict(base, **kw), state=st)
        rec["t"] = rec["t"] + t0
        rec["Pin"] = np.full(rec["t"].size, Pin)
        parts.append(rec)
        t0 += T
    joined = {k: np.concatenate([r[k] for r in parts])
              for k in parts[0]}
    return x, joined


# --------------------------------------------------------------
def seg_means(rec, segs, key, node=MID, skip=20.0):
    """Mean of rec[key] at node over each segment."""
    out, t0 = [], 0.0
    for T, _, _ in segs:
        sel = (rec["t"] >= t0 + skip) & (rec["t"] < t0 + T)
        out.append(rec[key][sel, node].mean())
        t0 += T
    return out


# --------------------------------------------------------------
def seg_rates(rec, segs, node=MID, skip=20.0):
    """Spike rate (per min) at node over each segment."""
    sp = upcross(rec["V"][:, node], rec["t"])
    out, t0 = [], 0.0
    for T, _, _ in segs:
        n = ((sp >= t0 + skip) & (sp < t0 + T)).sum()
        out.append(60.0 * n / (T - skip))
        t0 += T
    return out


# --------------------------------------------------------------
def draw_map(ax, Z, ext, cmap, title):
    """Space-time map of Z (time x space) with colorbar."""
    im = ax.imshow(Z.T, origin="lower", aspect="auto",
                   extent=ext, cmap=cmap)
    plt.colorbar(im, ax=ax)
    ax.set_title(title)
    ax.set_xlabel("t (s)")
    ax.set_ylabel("x (mm)")


# --------------------------------------------------------------
def finish(ax, ylabel, title=None):
    """Label, grid and legend for a trace panel."""
    ax.set_ylabel(ylabel)
    if title:
        ax.set_title(title)
    ax.grid(alpha=.3)
    if ax.get_legend_handles_labels()[0]:
        ax.legend(fontsize=8)


# --------------------------------------------------------------
def save(fig, name):
    """Lay out, save next to the script and close."""
    fig.tight_layout()
    fig.savefig(OUT / name, dpi=130)
    plt.close(fig)


# --------------------------------------------------------------
def case1_run(l0, p_in, drive):
    """Pulsatile run for one inertance; returns record."""
    p = dict(PRM, l0=l0)
    _, _, st = simulate(L, 24 / HEART_HZ, drive, p_in, p,
                        every=10**9)
    _, rec, _ = simulate(L, 5 / HEART_HZ, drive, p_in, p,
                         every=1, state=st)
    return rec


# --------------------------------------------------------------
def case1():
    """Case 1: blood inertia under pulsatile pressure."""
    p_in = (lambda t:
            80.0 + 20.0 * np.sin(2 * np.pi * HEART_HZ * t))
    drive = const(30.0)
    res = {}
    for l0 in (0.0, 0.05, 0.5):
        rec = case1_run(l0, p_in, drive)
        t = rec["t"]
        hp = harmonic(rec["P"][:, 0], t, HEART_HZ)
        hq = harmonic(rec["Q"][:, MID], t, HEART_HZ)
        lag = np.degrees(np.angle(hp / hq))
        hd = abs(harmonic(rec["d"][:, MID], t, HEART_HZ))
        q_mean = rec["Q"][:, MID].mean()
        print(f"CASE1 l0={l0:.2f}: mean Q={q_mean:.2f}, "
              f"pulse Q amp={abs(hq):.2f}, "
              f"Q lags P by {lag:.0f} deg, "
              f"d pulse amp={hd:.4f}")
        res[l0] = rec
    plot_case1(res)


# --------------------------------------------------------------
def plot_case1(res):
    """Figure for Case 1."""
    fig, ax = plt.subplots(4, 1, figsize=(11, 11), sharex=True)
    rec = res[0.05]
    t = rec["t"]
    ax[0].plot(t, rec["P"][:, 0], "k", label="inlet")
    ax[0].plot(t, rec["P"][:, MID], "b", label="x = 10 mm")
    ax[0].plot(t, rec["P"][:, -1], "c", label="outlet")
    finish(ax[0], "P (mmHg)", "Case 1: pulsatile pressure"
           " and blood inertia (l0 = 0.05 shown in P, s, f)")
    for l0, r in res.items():
        ax[1].plot(r["t"], r["Q"][:, MID], label=f"l0 = {l0}")
        ax[2].plot(r["t"], r["d"][:, MID], label=f"l0 = {l0}")
    finish(ax[1], "flow Q at 10 mm")
    finish(ax[2], "diameter / d0")
    ax[3].plot(t, rec["s"][:, MID], "m", label="stretch s")
    ax[3].plot(t, rec["f"][:, MID], "g", label="flow f")
    finish(ax[3], "receptor activation")
    ax[3].set_xlabel("t (s)")
    save(fig, "case1_inertia.png")


# --------------------------------------------------------------
def case2():
    """Case 2: stretch receptor and pressure steps."""
    pins = (60.0, 100.0, 140.0, 60.0)
    base = dict(PRM, gf=0.0)
    res = {}
    for gs in (PRM["gs"], 0.0):
        segs = [(60.0, P, dict(gs=gs)) for P in pins]
        _, rec = run_segments(segs, const(45.0), base)
        d = seg_means(rec, segs, "d")
        rates = seg_rates(rec, segs)
        for P, di, ri in zip(pins, d, rates):
            print(f"CASE2 gs={gs}: Pin={P:.0f} mean d="
                  f"{di:.3f} rate={ri:.1f}/min")
        res[gs] = rec
    plot_case2(res)


# --------------------------------------------------------------
def plot_case2(res):
    """Figure for Case 2."""
    fig, ax = plt.subplots(4, 1, figsize=(12, 11), sharex=True)
    on, off = res[PRM["gs"]], res[0.0]
    t = on["t"]
    ax[0].plot(t, on["Pin"], "k")
    finish(ax[0], "inlet P (mmHg)", "Case 2: stretch "
           "receptor, inlet pressure steps (flow receptor off)")
    ax[1].plot(t, on["V"][:, MID], "b")
    finish(ax[1], "V (mV), receptor on")
    ax[2].plot(t, on["d"][:, MID], "r", label="receptor on")
    ax[2].plot(t, off["d"][:, MID], "gray",
               label="receptor off (passive)")
    finish(ax[2], "diameter / d0 at 10 mm")
    ax[3].plot(t, on["s"][:, MID], "m")
    finish(ax[3], "stretch receptor s")
    ax[3].set_xlabel("t (s)")
    save(fig, "case2_stretch.png")


# --------------------------------------------------------------
def case3():
    """Case 3: flow receptor and downstream resistance."""
    routs = (40.0, 15.0, 40.0)
    durs = (60.0, 90.0, 90.0)
    res = {}
    for gf in (PRM["gf"], 0.0):
        segs = [(T, 100.0, dict(gf=gf, Rout=R))
                for T, R in zip(durs, routs)]
        _, rec = run_segments(segs, const(45.0), PRM)
        rec["Rout"] = np.concatenate(
            [np.full(int(round(T / DT / 10)), R)
             for T, R in zip(durs, routs)])
        out = zip(routs, seg_means(rec, segs, "Q"),
                  seg_means(rec, segs, "d"),
                  seg_rates(rec, segs))
        for R, q, d, r in out:
            print(f"CASE3 gf={gf}: Rout={R:.0f} mean Q={q:.2f} "
                  f"mean d={d:.3f} rate={r:.1f}/min")
        res[gf] = rec
    plot_case3(res)


# --------------------------------------------------------------
def plot_case3(res):
    """Figure for Case 3."""
    fig, ax = plt.subplots(5, 1, figsize=(12, 12), sharex=True)
    on, off = res[PRM["gf"]], res[0.0]
    t = on["t"]
    ax[0].plot(t, on["Rout"], "k")
    finish(ax[0], "R_out", "Case 3: flow receptor, "
           "downstream resistance steps (inlet P = 100)")
    for r, lab, col in ((on, "receptor on", "g"),
                        (off, "receptor off", "gray")):
        ax[1].plot(t, r["Q"][:, MID], col, label=lab)
        ax[2].plot(t, r["tau"][:, MID], col, label=lab)
        ax[3].plot(t, r["V"][:, MID], col, label=lab)
        ax[4].plot(t, r["d"][:, MID], col, label=lab)
    finish(ax[1], "flow Q")
    finish(ax[2], "shear Q/d^3")
    finish(ax[3], "V (mV)")
    finish(ax[4], "diameter / d0")
    ax[4].set_xlabel("t (s)")
    save(fig, "case3_flow.png")


# --------------------------------------------------------------
def case4():
    """Case 4: conducted constriction and blood flow."""
    T, I0 = 60.0, 55.0
    x = np.linspace(0, L, int(round(L / 0.1)) + 1)
    mask = np.abs(x - L / 2) <= 1.0

    # --------------------------------------
    def drive(t):
        """Tone plus a 0.5 s stimulus at the centre."""
        return I0 + (300.0 * mask if t < 0.5 else 0.0)

    p = dict(PRM)
    _, _, st = simulate(L, 40.0, const(I0), const(100.0), p,
                        every=10**9)
    x, rec, _ = simulate(L, T, drive, const(100.0), p, state=st)
    sp_a = upcross(rec["V"][:, 130], rec["t"])
    sp_b = upcross(rec["V"][:, 170], rec["t"])
    if sp_a.size and sp_b.size:
        print(f"CASE4 conduction velocity = "
              f"{4.0 / (sp_b[0] - sp_a[0]):.2f} mm/s")
    else:
        print("CASE4 no conducted spike")
    print(f"CASE4 min d={rec['d'].min():.3f}; "
          f"flow {rec['Q'][0, MID]:.2f} -> min "
          f"{rec['Q'][:, MID].min():.2f}; max shear "
          f"{rec['tau'].max():.2f}; outlet P "
          f"{rec['P'][0, -1]:.1f} -> min "
          f"{rec['P'][:, -1].min():.1f}")
    plot_case4(x, rec, T)


# --------------------------------------------------------------
def plot_case4(x, rec, T):
    """Figure for Case 4: maps and traces."""
    fig, ax = plt.subplots(3, 2, figsize=(13, 12))
    ext = [0, T, 0, L]
    draw_map(ax[0, 0], rec["V"], ext, "inferno", "V (mV)")
    draw_map(ax[0, 1], rec["d"], ext, "viridis_r",
             "diameter / d0")
    draw_map(ax[1, 0], rec["P"], ext, "cividis",
             "pressure P (mmHg)")
    draw_map(ax[1, 1], rec["tau"], ext, "magma",
             "wall shear Q/d^3")
    t = rec["t"]
    ax[2, 0].plot(t, rec["Q"][:, MID], "b")
    finish(ax[2, 0], "flow Q", "Flow through the vessel")
    for key, col in (("s", "m"), ("f", "g")):
        ax[2, 1].plot(t, rec[key][:, MID], col,
                      label=f"{key} at 10 mm")
    finish(ax[2, 1], "receptor activation",
           "Mechanoreceptors at 10 mm")
    for a_ in ax[2]:
        a_.set_xlabel("t (s)")
    fig.suptitle("Case 4: conducted constriction with blood "
                 "flow (stimulus at centre, t < 0.5 s)")
    save(fig, "case4_conduction.png")


# --------------------------------------------------------------
def main():
    """Run all four cases."""
    case1()
    case2()
    case3()
    case4()


# --------------------------------------------------------------
if __name__ == "__main__":
    main()
