"""
Run the four vessel_3 cases and save their figures.

Cases:
  1. Blood inertia check: passive vessel with fixed pressure
     at both ends. Flow amplitude and phase versus frequency
     are compared with the exact RL result; plus a step
     response and a backward-Euler vs theta = 0.55 check.
  2. Stretch receptor: inlet pressure steps, receptor on
     vs off (myogenic constriction, vasomotion).
  3. Flow receptor: downstream resistance steps raise flow,
     receptor on vs off (flow-mediated dilation).
  4. Conducted constriction with blood flow: local stimulus,
     maps of voltage, diameter, pressure and shear.

Prints summary numbers (including the blood-volume error of
each run) and saves case1..case4 PNGs next to this script.

Usage:
  python run_cases.py
  python run_cases.py > run.log

Created: 2026-12-03
Last updated: 2026-12-03
"""
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from vessel_model import MMHG, PRM, simulate, upcross

OUT = Path(__file__).parent
L = 20.0
MID = 100
P0 = 100 * MMHG
FREQS = (0.25, 0.5, 1.0, 2.0, 4.0, 8.0)
PASSIVE = dict(PRM, Rout=0.0, Pv=P0 - 10.0, gs=0.0, gf=0.0)


# --------------------------------------------------------------
def const(v):
    """Function of t that returns the constant v."""
    return lambda t: v


# --------------------------------------------------------------
def fit_sine(t, y, hz, periods=2):
    """Amplitude and phase (deg) of y at hz, last periods."""
    m = t > t[-1] - periods / hz
    w = 2 * np.pi * hz * t[m]
    M = np.c_[np.sin(w), np.cos(w), np.ones(m.sum())]
    s, c, _ = np.linalg.lstsq(M, y[m], rcond=None)[0]
    return np.hypot(s, c), np.degrees(np.arctan2(c, s))


# --------------------------------------------------------------
def rl_tau(rec, p):
    """Inertial time constant rho*A/(8*pi*mu) at mean area."""
    A = np.pi * (rec["d"][-1].mean() * 1e-3)**2 / 4
    return p["rho"] * A / (8 * np.pi * p["mu"])


# --------------------------------------------------------------
def sine_run(hz, dt, **kw):
    """Passive run with a sinusoidal pressure difference."""
    p = dict(PASSIVE, **kw)
    p_in = (lambda t:
            P0 + 10.0 + 10.0 * np.sin(2 * np.pi * hz * t))
    _, rec, _ = simulate(L, 1.0 + 3.0 / hz, const(30.0), p_in,
                         p, every=1, dt=dt)
    amp, ph = fit_sine(rec["t"], rec["Q"][:, MID], hz)
    return amp, ph, rec


# --------------------------------------------------------------
def inertia_row(hz, dt=0.002, theta=PRM["theta"]):
    """Simulated and exact amplitude ratio and phase lag."""
    a1, p1, rec = sine_run(hz, dt, theta=theta)
    a0, p0, _ = sine_run(hz, dt, theta=theta, rho=0.0)
    wt = 2 * np.pi * hz * rl_tau(rec, PASSIVE)
    return (hz, a1 / a0, 1 / np.sqrt(1 + wt**2), p1 - p0,
            -np.degrees(np.arctan(wt)), rec["mass_err"])


# --------------------------------------------------------------
def step_runs():
    """Flow after a 0 -> 20 Pa pressure-difference step."""
    p_in = (lambda t: P0 + (10.0 if t >= 0.2 else -10.0))
    out = {}
    for rho in (PRM["rho"], 0.0):
        p = dict(PASSIVE, rho=rho)
        _, rec, _ = simulate(L, 1.5, const(30.0), p_in, p,
                             every=1, dt=0.002)
        out[rho] = rec
    return out


# --------------------------------------------------------------
def case1():
    """Case 1: blood inertia against the exact RL result."""
    rows = [inertia_row(hz) for hz in FREQS]
    for hz, r, re, ph, phe, me in rows:
        print(f"CASE1 f={hz:5.2f} Hz: amp ratio {r:.3f} "
              f"(exact {re:.3f}), lag {ph:6.1f} deg "
              f"(exact {phe:6.1f}), mass err {me:.1e}")
    for th in (PRM["theta"], 1.0):
        _, r, re, ph, phe, _ = inertia_row(1.2, 0.02, th)
        print(f"CASE1 dt=0.02 s, theta={th}: 1.2 Hz amp ratio "
              f"{r:.3f} (exact {re:.3f}), lag {ph:.1f} deg "
              f"(exact {phe:.1f})")
    plot_case1(np.array(rows), step_runs())


# --------------------------------------------------------------
def plot_case1(rows, steps):
    """Figure for Case 1."""
    fig, ax = plt.subplots(1, 3, figsize=(16, 4.8))
    for rho, lab, st in ((PRM["rho"], "with inertia", "b"),
                         (0.0, "no inertia (rho = 0)", "r--")):
        r = steps[rho]
        ax[0].plot(r["t"], r["Q"][:, MID], st, label=lab)
    finish(ax[0], "Q (mL/s)", "Flow after a 20 Pa step")
    ax[0].set_xlabel("t (s)")
    panels = ((1, 1, 2, "amplitude ratio (inertia / none)",
               "Amplitude"),
              (2, 3, 4, "flow lag (deg)", "Phase"))
    for j, sim, exact, ylab, title in panels:
        ax[j].semilogx(rows[:, 0], rows[:, sim], "bo",
                       label="simulation")
        ax[j].semilogx(rows[:, 0], rows[:, exact], "k--",
                       label="exact RL")
        ax[j].set_xticks(FREQS, [f"{f:g}" for f in FREQS])
        ax[j].minorticks_off()
        ax[j].set_xlabel("frequency (Hz)")
        finish(ax[j], ylab, title)
    fig.suptitle("Case 1: blood inertia in a passive 20 mm "
                 "vessel, d0 = 3 mm, simulation vs exact")
    save(fig, "case1_inertia.png")


# --------------------------------------------------------------
def run_segments(segs, drive, base, warm=40.0):
    """Run consecutive segments that change pressure/params.

    segs: list of (duration, inlet pressure Pa, overrides).
    Warms up on the first segment, then joins the records.
    Prints the largest blood-volume error.
    """
    _, P_first, kw0 = segs[0]
    _, _, st = simulate(L, warm, drive, const(P_first),
                        dict(base, **kw0), every=10**9)
    parts, t0 = [], 0.0
    for T, Pin, kw in segs:
        _, rec, st = simulate(L, T, drive, const(Pin),
                              dict(base, **kw), state=st)
        rec["t"] = rec["t"] + t0
        rec["Pin"] = np.full(rec["t"].size, Pin / MMHG)
        parts.append(rec)
        t0 += T
    err = max(r.pop("mass_err") for r in parts)
    print(f"      (max blood-volume error {err:.1e})")
    return {k: np.concatenate([r[k] for r in parts])
            for k in parts[0]}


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
def case2():
    """Case 2: stretch receptor and pressure steps."""
    pins = (60, 100, 140, 60)
    base = dict(PRM, gf=0.0)
    res = {}
    for gs in (PRM["gs"], 0.0):
        segs = [(60.0, P * MMHG, dict(gs=gs)) for P in pins]
        rec = run_segments(segs, const(50.0), base)
        d = seg_means(rec, segs, "d")
        rates = seg_rates(rec, segs)
        for P, di, ri in zip(pins, d, rates):
            print(f"CASE2 gs={gs}: Pin={P} mmHg mean d="
                  f"{di:.3f} mm rate={ri:.1f}/min")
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
    finish(ax[2], "diameter (mm) at 10 mm")
    ax[3].plot(t, on["s"][:, MID], "m")
    finish(ax[3], "stretch receptor s")
    ax[3].set_xlabel("t (s)")
    save(fig, "case2_stretch.png")


# --------------------------------------------------------------
def case3():
    """Case 3: flow receptor and downstream resistance."""
    routs = (1.0e10, 0.375e10, 1.0e10)
    durs = (60.0, 90.0, 90.0)
    res = {}
    for gf in (PRM["gf"], 0.0):
        segs = [(T, P0, dict(gf=gf, Rout=R))
                for T, R in zip(durs, routs)]
        rec = run_segments(segs, const(50.0), PRM)
        rec["Rout"] = np.concatenate(
            [np.full(int(round(T / 0.2)), R)
             for T, R in zip(durs, routs)])
        out = zip(routs, seg_means(rec, segs, "Q"),
                  seg_means(rec, segs, "d"),
                  seg_rates(rec, segs))
        for R, q, d, r in out:
            print(f"CASE3 gf={gf}: Rout={R:.2e} mean Q={q:.2f} "
                  f"mL/s mean d={d:.3f} mm rate={r:.1f}/min")
        res[gf] = rec
    plot_case3(res)


# --------------------------------------------------------------
def plot_case3(res):
    """Figure for Case 3."""
    fig, ax = plt.subplots(5, 1, figsize=(12, 12), sharex=True)
    on, off = res[PRM["gf"]], res[0.0]
    t = on["t"]
    ax[0].plot(t, on["Rout"], "k")
    finish(ax[0], "R_out (Pa s/m³)", "Case 3: flow receptor, "
           "downstream resistance steps (inlet P = 100 mmHg)")
    for r, lab, col in ((on, "receptor on", "g"),
                        (off, "receptor off", "gray")):
        ax[1].plot(t, r["Q"][:, MID], col, label=lab)
        ax[2].plot(t, r["tau"][:, MID], col, label=lab)
        ax[3].plot(t, r["V"][:, MID], col, label=lab)
        ax[4].plot(t, r["d"][:, MID], col, label=lab)
    finish(ax[1], "flow Q (mL/s)")
    finish(ax[2], "wall shear (Pa)")
    finish(ax[3], "V (mV)")
    finish(ax[4], "diameter (mm)")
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

    _, _, st = simulate(L, 40.0, const(I0), const(P0), PRM,
                        every=10**9)
    x, rec, _ = simulate(L, T, drive, const(P0), PRM, state=st)
    sp_a = upcross(rec["V"][:, 130], rec["t"])
    sp_b = upcross(rec["V"][:, 170], rec["t"])
    if sp_a.size and sp_b.size:
        print(f"CASE4 conduction velocity = "
              f"{4.0 / (sp_b[0] - sp_a[0]):.2f} mm/s")
    else:
        print("CASE4 no conducted spike")
    print(f"CASE4 d {rec['d'][0, MID]:.3f} -> min "
          f"{rec['d'].min():.3f} mm; flow "
          f"{rec['Q'][0, MID]:.3f} -> min "
          f"{rec['Q'][:, MID].min():.3f} mL/s; shear "
          f"{rec['tau'][0, MID]:.2f} -> max "
          f"{rec['tau'].max():.2f} Pa; "
          f"mass err {rec['mass_err']:.1e}")
    plot_case4(rec, T)


# --------------------------------------------------------------
def plot_case4(rec, T):
    """Figure for Case 4: maps and traces."""
    fig, ax = plt.subplots(3, 2, figsize=(13, 12))
    ext = [0, T, 0, L]
    draw_map(ax[0, 0], rec["V"], ext, "inferno", "V (mV)")
    draw_map(ax[0, 1], rec["d"], ext, "viridis_r",
             "diameter (mm)")
    draw_map(ax[1, 0], rec["P"], ext, "cividis",
             "pressure P (mmHg)")
    draw_map(ax[1, 1], rec["tau"], ext, "magma",
             "wall shear stress (Pa)")
    t = rec["t"]
    ax[2, 0].plot(t, rec["Q"][:, MID], "b")
    finish(ax[2, 0], "flow Q (mL/s)", "Flow through the vessel")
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
