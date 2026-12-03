# Vessel 4, Part 3: Python code

Version 4 of the vessel model, December 2026. Part 1 covers the research, Part 2 the model and its results.

## How to run

Requirements: Python 3.10 or newer with numpy (2.x), scipy and matplotlib.

```
cd vessel_4
python run_cases.py > run.log
```

The run takes about 75 seconds on 8 cores and writes `run.log` and the five figures `case1_instrument.png` to `case5_radar.png`.

## How the files depend on each other

```
run_cases.py --> figures.py
     |              |
     v              v
recording.py --> electroangiograph.py
     |
     +--> autonomic.py --> vessel_model.py (MMHG only)
     +--> vessel_model.py (simulate)
```

The artery model knows nothing about nerves or instruments. It takes two time functions, the autonomic current and the inlet pressure, and returns its state. `autonomic.py` builds those functions for a virtual subject. `electroangiograph.py` turns the recorded state into signals and indices. `recording.py` joins them into one session.

## autonomic.py

The virtual subject: nerve currents, heart and breathing, and the inlet pressure.

```python
"""
Autonomic and cardiorespiratory inputs to the vessel model.

A virtual subject is a dict of a few numbers (SUBJECT). From
it this module builds the two time functions the vessel model
needs:

  inlet_pressure(subj)(t)  arterial pressure at the inlet, Pa
  drive(subj)(t)           autonomic current to the muscle

Rhythms (all sinusoidal, phases fixed):
  heart        hr (Hz), pulse wave with dicrotic notch
  respiration  fr (Hz), controlled breathing, Traube-Hering
  Mayer        fm (Hz), sympathetic vasomotor rhythm

Sympathetic level S scales the Mayer wave in systemic
pressure and, times the local innervation innerv, a
depolarising current that waxes and wanes at fm.
Parasympathetic level Pa scales a hyperpolarising
(vasodilator) current that waxes and wanes at fr, and the
respiratory wave in pressure (sinus arrhythmia and pulse
pressure modulation).

Usage:
  from autonomic import SUBJECT, inlet_pressure, drive
  subj = dict(SUBJECT, S=2.0)          # strong sympathetic
  p_in, I_aut = inlet_pressure(subj), drive(subj)
  p_in(0.0) / 133.322, I_aut(0.0)      # mmHg, uA/cm^2

Created: 2026-12-03
Last updated: 2026-12-03
"""
import numpy as np

from vessel_model import MMHG

SUBJECT = dict(
    # autonomic levels (1 = typical healthy)
    S=1.0, Pa=1.0,
    innerv=1.0,   # local sympathetic innervation (0 = cut)
    # rhythms (Hz)
    hr=1.2, fr=0.35, fm=0.1,
    # systemic pressure (mmHg)
    P_mean=95.0, pulse=40.0,
    kM=3.0,       # Mayer wave amplitude per unit S
    kT=2.0,       # respiratory wave amplitude per unit Pa
    kPP=0.10,     # respiratory pulse modulation per unit Pa
    # autonomic current (uA/cm^2)
    I_base=40.0,
    gS=10.0, mM=0.5,   # sympathetic: gain, Mayer depth
    gP=5.0, mR=1.0,    # parasympathetic: gain, resp. depth
)


# --------------------------------------------------------------
def _wave_shape(n=2000):
    """Pulse shape on one beat: zero mean, peak-to-peak 1."""
    ph = np.arange(n) / n
    g = (np.exp(-((ph - 0.15) / 0.08)**2)
         + 0.3 * np.exp(-((ph - 0.42) / 0.07)**2))
    g -= g.mean()
    return g / np.ptp(g)


PULSE_SHAPE = _wave_shape()


# --------------------------------------------------------------
def pulse(phase):
    """Unit pulse wave at beat phase (0..1), by lookup."""
    i = (np.asarray(phase) % 1.0) * PULSE_SHAPE.size
    return PULSE_SHAPE[i.astype(int)]


# --------------------------------------------------------------
def inlet_pressure(subj):
    """Function t -> inlet pressure (Pa) for a subject."""
    s = subj

    # --------------------------------------
    def p_in(t):
        """Mean + Mayer + respiratory + modulated pulse."""
        resp = np.sin(2 * np.pi * s["fr"] * t)
        mayer = np.sin(2 * np.pi * s["fm"] * t)
        pp = s["pulse"] * (1 + s["kPP"] * s["Pa"] * resp)
        P = (s["P_mean"] + s["kM"] * s["S"] * mayer
             + s["kT"] * s["Pa"] * resp
             + pp * pulse(s["hr"] * t))
        return P * MMHG

    return p_in


# --------------------------------------------------------------
def drive(subj):
    """Function t -> autonomic current (uA/cm^2)."""
    s = subj

    # --------------------------------------
    def i_aut(t):
        """Sympathetic minus parasympathetic current."""
        mayer = np.sin(2 * np.pi * s["fm"] * t)
        resp = np.sin(2 * np.pi * s["fr"] * t)
        sym = (s["gS"] * s["S"] * s["innerv"]
               * (1 + s["mM"] * mayer))
        par = s["gP"] * s["Pa"] * (1 + s["mR"] * resp)
        return s["I_base"] + sym - par

    return i_aut
```

## electroangiograph.py

The virtual instrument: bioimpedance, biopotential and the harmonic analysis with the seven indices.

```python
"""
Virtual electroangiograph: the two signals Revenko's group
records, computed from the simulated vessel, and their
harmonic analysis.

Signals:
  bioimpedance  Z(t), ohm. The electrodes see the vessel's
                blood column (resistivity RHO_E) in parallel
                with the surrounding tissue (Z_TISSUE).
  biopotential  U(t), uV. Mean membrane potential of the
                smooth muscle, attenuated by KAPPA on its way
                to the skin.

Harmonic analysis, as in Makarov et al. 2025 (Hann window,
effective (rms) values of spectral peaks):
  MR, MV    rms of Z, U in the Mayer band 0.03-0.2 Hz
  THR, THV  rms of Z, U in the Traube-Hering band 0.3-0.4 Hz
  TPM       total pulse magnitude, rms of the first four
            heart harmonics of Z
  SPBR = MR/THR, SPBV = MV/THV (sympathetic-parasympathetic
  balance), and S_area, the area of the 7-petal radar chart.

Usage:
  from electroangiograph import bioimpedance, biopotential
  from electroangiograph import indices
  Z = bioimpedance(rec["d"], L)       # ohm, per frame
  U = biopotential(rec["V"])          # uV, per frame
  ind = indices(Z, U, fs=20.0, hr=1.2)
  ind["MR"], ind["SPBR"]              # mOhm, ratio

Created: 2026-12-03
Last updated: 2026-12-03
"""
import numpy as np

RHO_E = 1.5          # blood resistivity, ohm*m
# The two instrument gains below are the only constants fitted
# to data: healthy supine medians TPM = 22 mOhm, MV = 18 uV
# (Makarov et al. 2025). All other indices are predictions.
Z_TISSUE = 40.0      # tissue between electrodes, ohm
KAPPA = 3.4          # uV at the skin per mV of membrane V
MAYER = (0.03, 0.2)  # Hz
TRAUBE = (0.3, 0.4)  # Hz
HARM_HW = 0.15       # half-width of each heart harmonic, Hz
KEYS = ("MR", "THR", "TPM", "MV", "THV", "SPBR", "SPBV")


# --------------------------------------------------------------
def bioimpedance(d_mm, L_mm):
    """Z(t) in ohm from diameters (time x space, mm)."""
    A = np.pi * (d_mm * 1e-3)**2 / 4
    dx = L_mm * 1e-3 / (d_mm.shape[1] - 1)
    R_blood = RHO_E * np.trapezoid(1 / A, dx=dx, axis=1)
    return R_blood * Z_TISSUE / (R_blood + Z_TISSUE)


# --------------------------------------------------------------
def biopotential(V_mv):
    """U(t) in uV from membrane potentials (time x space)."""
    return KAPPA * V_mv.mean(axis=1)


# --------------------------------------------------------------
def spectrum(x, fs):
    """One-sided power per bin (Hann window), freqs in Hz.

    Summing power over the bins of a band gives the squared
    rms of the signal in that band.
    """
    w = np.hanning(x.size)
    X = np.fft.rfft((x - x.mean()) * w)
    power = 2 * np.abs(X)**2 / (x.size * np.sum(w**2))
    return np.fft.rfftfreq(x.size, 1 / fs), power


# --------------------------------------------------------------
def band_rms(f, power, lo, hi):
    """Rms of the signal between lo and hi Hz."""
    sel = (f >= lo) & (f <= hi)
    return np.sqrt(power[sel].sum())


# --------------------------------------------------------------
def pulse_rms(f, power, hr, n=4):
    """Rms of the first n heart harmonics (TPM)."""
    tot = sum(band_rms(f, power, k * hr - HARM_HW,
                       k * hr + HARM_HW) ** 2
              for k in range(1, n + 1))
    return np.sqrt(tot)


# --------------------------------------------------------------
def indices(Z, U, fs, hr):
    """Electroangiology indices; Z-based ones in mOhm."""
    fz, pz = spectrum(Z * 1e3, fs)
    fu, pu = spectrum(U, fs)
    out = dict(MR=band_rms(fz, pz, *MAYER),
               THR=band_rms(fz, pz, *TRAUBE),
               TPM=pulse_rms(fz, pz, hr),
               MV=band_rms(fu, pu, *MAYER),
               THV=band_rms(fu, pu, *TRAUBE))
    out["SPBR"] = out["MR"] / out["THR"]
    out["SPBV"] = out["MV"] / out["THV"]
    return out


# --------------------------------------------------------------
def normalise(ind, ref):
    """Indices divided by reference (healthy median) ones."""
    return np.array([ind[k] / ref[k] for k in KEYS])


# --------------------------------------------------------------
def radar_area(r):
    """Area of the polygon with radii r on equal angles."""
    ang = 2 * np.pi / r.size
    return 0.5 * np.sin(ang) * np.sum(r * np.roll(r, -1))
```

## recording.py

One virtual recording session (settling, recording, analysis) and a helper that runs many sessions in parallel.

```python
"""
One virtual electroangiography session: simulate a vessel
segment in a virtual subject, record bioimpedance and
biopotential as the instrument would, and compute the
harmonic indices.

A session is a 60 s warm-up (not recorded) followed by a
120 s recording sampled at 20 Hz. The 120 s window holds a
whole number of Mayer (0.1 Hz), breathing (0.35 Hz) and
heart (1.2 Hz) cycles.

Passive pulsing: session(..., a_fix=a) repeats the
recording with the muscle tone frozen at the given
activation per node (tau_a = inf). The wall then moves only
because pressure stretches it. Active pulsing is the
difference between the normal and the frozen recording.

Usage:
  from recording import session, run_many
  from autonomic import SUBJECT
  r = session(SUBJECT)                 # dict, see session()
  r["ind"]["MR"], r["Z"].mean()        # mOhm, ohm
  rs = run_many([SUBJECT, dict(SUBJECT, S=2.0)])

Created: 2026-12-03
Last updated: 2026-12-03
"""
from concurrent.futures import ProcessPoolExecutor

import numpy as np

from vessel_model import MMHG, PRM, simulate, upcross
from autonomic import inlet_pressure, drive
from electroangiograph import bioimpedance, biopotential
from electroangiograph import indices

L = 10.0                 # segment length, mm
DT, EVERY = 0.01, 5      # time step (s), record every 5th
FS = 1 / (DT * EVERY)    # sampling rate, Hz
WARM, T_REC = 60.0, 120.0
MID = 50                 # middle node of the 10 mm segment


# --------------------------------------------------------------
def session(subj, p=PRM, a_fix=None):
    """Warm up, record and analyse one virtual session.

    Returns dict: t (s), Z (ohm), U (uV), d and V at the
    middle node, Pin (mmHg), a_mean per node, spikes/min,
    mass_err and ind (indices).
    """
    p_in, i_aut = inlet_pressure(subj), drive(subj)
    _, _, st = simulate(L, WARM, i_aut, p_in, p,
                        every=10**9, dt=DT)
    if a_fix is not None:
        st[0][3] = a_fix
        p = dict(p, tau_a=np.inf)
    _, rec, _ = simulate(L, T_REC, i_aut, p_in, p,
                         every=EVERY, dt=DT, state=st)
    t = rec["t"] + WARM
    Z, U = bioimpedance(rec["d"], L), biopotential(rec["V"])
    spikes = upcross(rec["V"][:, MID], t)
    return dict(t=t, Z=Z, U=U, d=rec["d"][:, MID],
                V=rec["V"][:, MID], Pin=p_in(rec["t"]) / MMHG,
                a_mean=rec["a"].mean(axis=0),
                rate=60.0 * spikes.size / T_REC,
                mass_err=rec["mass_err"],
                ind=indices(Z, U, FS, subj["hr"]))


# --------------------------------------------------------------
def _session_args(args):
    """Unpack (subj, p, a_fix) for the process pool."""
    return session(*args)


# --------------------------------------------------------------
def run_many(subjects, params=None, a_fixes=None):
    """Run sessions in parallel; one per subject."""
    n = len(subjects)
    params = params or [PRM] * n
    a_fixes = a_fixes or [None] * n
    with ProcessPoolExecutor() as ex:
        return list(ex.map(_session_args,
                           zip(subjects, params, a_fixes)))
```

## run_cases.py

The five cases and their printed numbers.

```python
"""
Run the five vessel_4 cases: the vessel_3 model inside a
virtual subject, recorded by a virtual electroangiograph.

Cases:
  1. Instrument check: the harmonic analyser on a signal
     with known components, and the bioimpedance of a
     passive vessel against its quasi-static prediction.
  2. Healthy men, supine and standing (orthostatic test),
     against the medians of Makarov et al. 2025.
  3. Marker specificity: sweep sympathetic S and
     parasympathetic Pa levels, see which index follows
     which.
  4. Active and passive pulsing, and denervation (the rat
     femoral artery study, Tikhomirova et al. 2022).
  5. Virtual patients and radar charts against the healthy
     range.

Prints the numbers and saves case1..case5 PNGs next to this
script. Takes about 2 minutes on 8 cores.

Usage:
  python run_cases.py
  python run_cases.py > run.log

Created: 2026-12-03
Last updated: 2026-12-03
"""
import numpy as np

import figures
from vessel_model import MMHG, PRM
from autonomic import SUBJECT
from electroangiograph import KEYS, bioimpedance, indices
from electroangiograph import normalise, radar_area
from recording import FS, L, run_many, session

# Medians (Q1; Q3) of healthy men, n = 19, Makarov et al.
# 2025, Russian Cardiology Bulletin 20(4-2):117-125.
DATA_SUPINE = dict(MR=26, THR=19, TPM=22, MV=18, THV=5,
                   SPBR=1.1, SPBV=3.2)
DATA_STAND = dict(MR=100, THR=39, TPM=9, MV=18, THV=8,
                  SPBR=2.5, SPBV=2.9)
DATA_AREA = (2.74, 9.28)
N_POP = 12


# --------------------------------------------------------------
def show(label, ind):
    """Print one line of indices."""
    txt = " ".join(f"{k}={ind[k]:.2f}" for k in KEYS)
    print(f"{label}: {txt}")


# --------------------------------------------------------------
def synthetic_check():
    """Analyser on a signal with known band rms values."""
    t = np.arange(0, 120.0, 1 / FS)
    harm = (0.8, 0.4, 0.2, 0.1)
    x = (1.0 * np.sin(2 * np.pi * 0.1 * t)
         + 0.5 * np.sin(2 * np.pi * 0.13 * t + 1.0)
         + 0.6 * np.sin(2 * np.pi * 0.35 * t)
         + sum(a * np.sin(2 * np.pi * 1.2 * (k + 1) * t + k)
               for k, a in enumerate(harm)))
    exact = dict(MR=np.sqrt((1.0**2 + 0.5**2) / 2),
                 THR=0.6 / np.sqrt(2),
                 TPM=np.sqrt(sum(a * a for a in harm) / 2))
    got = indices(x * 1e-3, x, FS, 1.2)
    for k, v in exact.items():
        print(f"CASE1 analyser {k}: {got[k]:.4f} "
              f"(exact {v:.4f})")
    return t, x


# --------------------------------------------------------------
def passive_check():
    """Passive vessel: Z against the quasi-static Z(P_in)."""
    subj = dict(SUBJECT, S=0.0, Pa=0.0)
    p = dict(PRM, amax=0.0, gs=0.0, gf=0.0)
    r = session(subj, p)
    A0 = np.pi * PRM["d0"]**2 / 4
    P = r["Pin"] * MMHG
    d = np.sqrt(A0 * (1 + P / PRM["K"]) * 4 / np.pi) * 1e3
    Zq = bioimpedance(np.repeat(d[:, None], 2, axis=1), L)
    tpm = indices(r["Z"], r["U"], FS, 1.2)["TPM"]
    tpm_q = indices(Zq, r["U"], FS, 1.2)["TPM"]
    print(f"CASE1 passive vessel: TPM {tpm:.2f} mOhm, "
          f"quasi-static {tpm_q:.2f} mOhm "
          f"({100 * (tpm / tpm_q - 1):+.1f}%), "
          f"mass err {r['mass_err']:.1e}")
    return r, Zq


# --------------------------------------------------------------
def case1():
    """Case 1: instrument check."""
    t, x = synthetic_check()
    r, Zq = passive_check()
    figures.case1(t, x, r, Zq)


# --------------------------------------------------------------
def population():
    """Healthy virtual men: spread of autonomic levels."""
    rng = np.random.default_rng(1)
    return [dict(SUBJECT, S=rng.uniform(0.7, 1.3),
                 Pa=rng.uniform(0.7, 1.3),
                 pulse=rng.uniform(32, 48),
                 P_mean=rng.uniform(85, 105))
            for _ in range(N_POP)]


# --------------------------------------------------------------
def stand_up(s):
    """Active orthostasis: the same subject standing."""
    return dict(s, S=1.8 * s["S"], Pa=0.6 * s["Pa"],
                hr=1.45, pulse=0.75 * s["pulse"],
                P_mean=s["P_mean"] + 30.0)


# --------------------------------------------------------------
def quartiles(runs):
    """Q1, median, Q3 of each index over runs."""
    return {k: np.percentile([r["ind"][k] for r in runs],
                             [25, 50, 75]) for k in KEYS}


# --------------------------------------------------------------
def case2():
    """Case 2: supine vs standing against the 2025 data."""
    pop = population()
    runs = run_many(pop + [stand_up(s) for s in pop])
    sup, std = runs[:N_POP], runs[N_POP:]
    qs, qt = quartiles(sup), quartiles(std)
    for k in KEYS:
        print(f"CASE2 {k:4s} supine {qs[k][1]:7.2f} "
              f"({qs[k][0]:.2f}; {qs[k][2]:.2f}) "
              f"data {DATA_SUPINE[k]:5.1f} | standing "
              f"{qt[k][1]:7.2f} ({qt[k][0]:.2f}; "
              f"{qt[k][2]:.2f}) data {DATA_STAND[k]:5.1f}")
    ref = {k: qs[k][1] for k in KEYS}
    areas = [np.median([radar_area(normalise(r["ind"], ref))
                        for r in rs]) for rs in (sup, std)]
    print(f"CASE2 radar area supine {areas[0]:.2f}, standing "
          f"{areas[1]:.2f} (data {DATA_AREA[0]}, "
          f"{DATA_AREA[1]})")
    print(f"CASE2 vasomotion: supine "
          f"{np.mean([r['rate'] for r in sup]):.1f}/min, "
          f"standing {np.mean([r['rate'] for r in std]):.1f}"
          f"/min; max mass err "
          f"{max(r['mass_err'] for r in runs):.1e}")
    figures.case2(sup[0], std[0], qs, qt, DATA_SUPINE,
                  DATA_STAND)
    return qs


# --------------------------------------------------------------
def case3():
    """Case 3: which index follows which autonomic level."""
    S_vals = (0.5, 1.0, 1.25, 1.5, 2.0)
    Pa_vals = (0.5, 1.0, 2.0)
    grid = [(S, Pa) for Pa in Pa_vals for S in S_vals]
    runs = run_many([dict(SUBJECT, S=S, Pa=Pa)
                     for S, Pa in grid])
    for (S, Pa), r in zip(grid, runs):
        show(f"CASE3 S={S:4.2f} Pa={Pa:3.1f} "
             f"spikes={r['rate']:.1f}/min", r["ind"])
    figures.case3(S_vals, Pa_vals, runs)


# --------------------------------------------------------------
def split(r, rp):
    """Indices of the passive and the active part of Z."""
    act = r["Z"] - rp["Z"] + rp["Z"].mean()
    return (rp["ind"],
            indices(act, r["U"], FS, SUBJECT["hr"]))


# --------------------------------------------------------------
def case4():
    """Case 4: active vs passive pulsing; denervation."""
    subs = [SUBJECT, dict(SUBJECT, innerv=0.0)]
    full = run_many(subs)
    frozen = run_many(subs, a_fixes=[r["a_mean"] for r in full])
    out = []
    for s, r, rp in zip(subs, full, frozen):
        pas, act = split(r, rp)
        lab = "intact" if s["innerv"] else "denervated"
        print(f"CASE4 {lab:10s}: mean Z {r['Z'].mean():.4f} "
              f"ohm, d {r['d'].mean():.3f} mm")
        for k in ("MR", "THR", "TPM"):
            print(f"CASE4 {lab:10s} {k:3s}: total "
                  f"{r['ind'][k]:6.2f}, passive {pas[k]:6.2f}, "
                  f"active {act[k]:6.2f} mOhm")
        out.append((lab, r["ind"], pas, act, r, rp))
    figures.case4(out)


# --------------------------------------------------------------
def patients():
    """Virtual patients: (label, subject, params)."""
    neuro = dict(SUBJECT, S=1.8, Pa=0.6, P_mean=120.0,
                 pulse=55.0)
    return [
        ("A: hypertension, sympathetic overdrive", neuro, PRM),
        ("B: hypertension, stiff arteries",
         dict(SUBJECT, P_mean=120.0, pulse=60.0),
         dict(PRM, K=6.0e4)),
        ("A after local denervation",
         dict(neuro, innerv=0.0), PRM),
    ]


# --------------------------------------------------------------
def case5(qs):
    """Case 5: radar charts of virtual patients."""
    pts = patients()
    runs = run_many([s for _, s, _ in pts],
                    params=[p for _, _, p in pts])
    ref = {k: qs[k][1] for k in KEYS}
    for (lab, _, _), r in zip(pts, runs):
        rr = normalise(r["ind"], ref)
        show(f"CASE5 {lab}", r["ind"])
        print(f"CASE5 {lab}: radar area {radar_area(rr):.2f}"
              f" (healthy median 2.74)")
    figures.case5(pts, runs, qs)


# --------------------------------------------------------------
def main():
    """Run all five cases."""
    case1()
    qs = case2()
    case3()
    case4()
    case5(qs)


# --------------------------------------------------------------
if __name__ == "__main__":
    main()
```

## figures.py

The plots for the five cases.

```python
"""
Figures for the five vessel_4 cases (plotting only; all
numbers come from run_cases.py).

Usage:
  import figures
  figures.case1(t, x, r, Zq)        # called by run_cases.py

Created: 2026-12-03
Last updated: 2026-12-03
"""
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from electroangiograph import KEYS, MAYER, TRAUBE, spectrum
from electroangiograph import normalise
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
           "Makarov et al. 2025 (median)")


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
    """Total, passive and active rms for MR, THR, TPM."""
    keys, w = ("MR", "THR", "TPM"), 0.13
    xs = np.arange(len(keys))
    j = 0
    for lab, tot, pas, act in rows:
        for part, vals, hatch in (("total", tot, None),
                                  ("passive", pas, "//"),
                                  ("active", act, "..")):
            col = C[0] if lab == "intact" else C[1]
            ax.bar(xs + (j - 2.5) * w, [vals[k] for k in keys],
                   w * .9, color=col, hatch=hatch,
                   alpha=1 if part == "total" else .55,
                   label=f"{lab}, {part}")
            j += 1
    ax.set_xticks(xs, keys)
    finish(ax, "rms (mOhm)", "Passive and active parts of Z")


# --------------------------------------------------------------
def case4(rows):
    """Active vs passive pulsing; denervation."""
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
    fig.suptitle("Case 4: active and passive pulsing, intact "
                 "and denervated vessel")
    save(fig, "case4_active_passive.png")


# --------------------------------------------------------------
def case5(pts, runs, qs):
    """Radar charts of patients against the healthy IQR."""
    ref = {k: qs[k][1] for k in KEYS}
    ang = np.linspace(0, 2 * np.pi, len(KEYS), endpoint=False)
    ring = np.r_[ang, ang[0]]
    lo = normalise({k: qs[k][0] for k in KEYS}, ref)
    hi = normalise({k: qs[k][2] for k in KEYS}, ref)
    fig = plt.figure(figsize=(9, 9.5))
    ax = fig.add_subplot(projection="polar")
    ax.fill_between(ring, np.r_[lo, lo[0]], np.r_[hi, hi[0]],
                    color=GREY, alpha=.3, label="healthy IQR")
    ax.plot(ring, np.ones_like(ring), color=GREY, lw=1)
    for i, ((lab, _, _), r) in enumerate(zip(pts, runs)):
        v = normalise(r["ind"], ref)
        ax.plot(ring, np.r_[v, v[0]], "o-", color=C[i],
                lw=2, label=lab)
    ax.set_xticks(ang, KEYS)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.06),
              ncol=2, fontsize=9)
    ax.set_title("Case 5: virtual patients, indices "
                 "normalised to the healthy median", pad=24)
    save(fig, "case5_radar.png")
```

## vessel_model.py

The artery: membrane, calcium, contraction, tube law and blood flow. Unchanged from vessel_3 apart from its header.

```python
"""
Blood vessel with electrical activity, blood flow and two
mechanoreceptors, in SI units (model and solver only).

vessel_4 uses this file unchanged from vessel_3. The new
parts (autonomic inputs, virtual electroangiograph) live in
autonomic.py and electroangiograph.py and talk to the model
only through simulate().

Changes in vessel_3 from vessel_2:
  - The hydraulic state is the lumen area A (not pressure).
    A tube law links them: P = K*(A/A_u - 1), where the
    unstressed area A_u = A0*(1 - amax*a)^2 is set by muscle
    tone. One wall stiffness K replaces vessel_2's separate
    compliance c0 and distensibility kp, and blood volume
    is conserved exactly.
  - Real blood and geometry: rho, mu, d0 = 3 mm. Inertance
    rho/A and Poiseuille resistance 8*pi*mu/A^2 per length.
  - The blood step is a theta-method (theta = 0.55, close
    to Crank-Nicolson) instead of backward Euler.
  - Each run reports the relative blood-volume error.

State per node: V, w, c, a (membrane, calcium, activation),
s (stretch receptor), f (flow receptor); area A on nodes,
flow Q on faces. Pressure in Pa, flow in m^3/s.

Usage:
  from vessel_model import PRM, MMHG, simulate
  p = dict(PRM, gs=0.0)              # stretch receptor off
  x, rec, state = simulate(20.0, 60.0, drive,
                           lambda t: 100 * MMHG, p)
  rec["d"], rec["mass_err"]          # diameter (mm), check

Created: 2026-12-03
Last updated: 2026-12-03
"""
import numpy as np
from scipy.linalg import solve_banded

MMHG = 133.322
DX, DT = 0.1, 0.02          # grid step (mm), time step (s)
FIELDS = ("V", "c", "a", "s", "f", "d", "P", "Q", "tau")
PRM = dict(
    # membrane (Morris-Lecar, as in vessel_1 and vessel_2)
    Cm=20.0, gCa=4.0, gK=8.0, gL=2.0, gKCa=0.5,
    ECa=120.0, EK=-84.0, EL=-60.0,
    V1=-1.2, V2=18.0, V3=12.0, V4=17.4, phi=0.067,
    TS=10.0, D=1.0,
    # calcium and contraction
    alpha=0.001, kc=0.012, Kc=0.5, tau_a=1.0, Ka=3.0,
    amax=0.35,
    # blood and wall, SI
    rho=1060.0, mu=3.5e-3, d0=3.0e-3, K=4.0e4, theta=0.55,
    Rout=1.0e10, Pv=10 * MMHG,
    # stretch receptor: senses d/d0
    gs=2.0, Es=0.0, s_half=1.035, s_k=0.033, tau_s=1.0,
    # flow receptor: senses wall shear stress (Pa)
    gf=0.5, f_half=2.0, f_k=0.4, tau_f=5.0,
)


# --------------------------------------------------------------
def sigmoid(x, half, k):
    """Logistic activation curve."""
    return 1.0 / (1.0 + np.exp(-(x - half) / k))


# --------------------------------------------------------------
def minf(V, p):
    """Open fraction of the L-type Ca channel."""
    return 0.5 * (1 + np.tanh((V - p["V1"]) / p["V2"]))


# --------------------------------------------------------------
def winf(V, p):
    """Steady-state K+ gate."""
    return 0.5 * (1 + np.tanh((V - p["V3"]) / p["V4"]))


# --------------------------------------------------------------
def tauw(V, p):
    """Relative time constant of the K+ gate."""
    return 1.0 / np.cosh((V - p["V3"]) / (2 * p["V4"]))


# --------------------------------------------------------------
def area0(p):
    """Relaxed unstressed lumen area (m^2)."""
    return np.pi * p["d0"]**2 / 4


# --------------------------------------------------------------
def unstressed(a, p):
    """Unstressed area set by contractile activation a."""
    return area0(p) * (1 - p["amax"] * a)**2


# --------------------------------------------------------------
def pressure(A, a, p):
    """Transmural pressure (Pa) from the tube law."""
    return p["K"] * (A / unstressed(a, p) - 1)


# --------------------------------------------------------------
def diameter(A, p):
    """Relative diameter d/d0."""
    return np.sqrt(A / area0(p))


# --------------------------------------------------------------
def node_flow(Q):
    """Flow at nodes from flow on faces (ends copied)."""
    return np.concatenate(([Q[0]], 0.5 * (Q[1:] + Q[:-1]),
                           [Q[-1]]))


# --------------------------------------------------------------
def shear(A, Q, p):
    """Poiseuille wall shear stress 4*mu*|Q|/(pi*r^3), Pa."""
    r = np.sqrt(A / np.pi)
    return 4 * p["mu"] * np.abs(node_flow(Q)) / (np.pi * r**3)


# --------------------------------------------------------------
def rhs(t, Y, drive, A, tau, p):
    """Right-hand side of the local equations per node."""
    V, w, c, a, s, f = Y
    TS, c2 = p["TS"], c * c
    ICa = p["gCa"] * minf(V, p) * (V - p["ECa"])
    gKt = p["gK"] * w + p["gKCa"] * c2 / (c2 + p["Kc"]**2)
    IK = gKt * (V - p["EK"])
    IL = p["gL"] * (V - p["EL"])
    Is = p["gs"] * s * (V - p["Es"])
    If = p["gf"] * f * (V - p["EK"])
    I_net = -ICa - IK - IL - Is - If + drive(t)
    s_inf = sigmoid(diameter(A, p), p["s_half"], p["s_k"])
    f_inf = sigmoid(tau, p["f_half"], p["f_k"])
    return np.array([
        TS * I_net / p["Cm"],
        TS * p["phi"] * (winf(V, p) - w) / tauw(V, p),
        TS * (-p["alpha"] * ICa - p["kc"] * c),
        (c2 / (c2 + p["Ka"]**2) - a) / p["tau_a"],
        (s_inf - s) / p["tau_s"],
        (f_inf - f) / p["tau_f"],
    ])


# --------------------------------------------------------------
def rk4(t, Y, h, drive, A, tau, p):
    """One RK4 step of the local equations (A, tau frozen)."""
    args = (drive, A, tau, p)
    k1 = rhs(t, Y, *args)
    k2 = rhs(t + h / 2, Y + h / 2 * k1, *args)
    k3 = rhs(t + h / 2, Y + h / 2 * k2, *args)
    k4 = rhs(t + h, Y + h * k3, *args)
    return Y + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)


# --------------------------------------------------------------
def cn_matrix(N, r):
    """Banded Crank-Nicolson matrix with sealed ends."""
    ab = np.zeros((3, N))
    ab[0, 1:] = -r / 2
    ab[1, :] = 1 + r
    ab[2, :-1] = -r / 2
    ab[0, 1] = -r
    ab[2, N - 2] = -r
    return ab


# --------------------------------------------------------------
def cn_rhs(V, r):
    """Explicit half of Crank-Nicolson with sealed ends."""
    rh = np.empty_like(V)
    lap = V[2:] - 2 * V[1:-1] + V[:-2]
    rh[1:-1] = V[1:-1] + r / 2 * lap
    rh[0] = V[0] + r * (V[1] - V[0])
    rh[-1] = V[-1] + r * (V[-2] - V[-1])
    return rh


# --------------------------------------------------------------
def face_coeffs(A, Q, k, p, dt):
    """Momentum per face, solved for the new flow.

    rho/A dQ/dt = -dP/dx - 8*pi*mu/A^2 Q, theta-weighted,
    gives Q_new = G - beta*(P_new[j+1] - P_new[j])/dx.
    """
    dx, th = DX * 1e-3, p["theta"]
    Af = 0.5 * (A[1:] + A[:-1])
    ind = p["rho"] / Af
    res = 8 * np.pi * p["mu"] / Af**2
    den = ind / dt + th * res
    dP = (k[1:] * A[1:] - k[:-1] * A[:-1]) / dx
    G = ((ind / dt - (1 - th) * res) * Q - (1 - th) * dP) / den
    return G, th / den


# --------------------------------------------------------------
def outflow(A, k, p):
    """Flow out through the downstream resistance."""
    return (k[-1] * A[-1] - p["K"] - p["Pv"]) / p["Rout"]


# --------------------------------------------------------------
def mass_system(A, Q, k, G, beta, p, dt):
    """Tridiagonal mass balance for the new area A."""
    dx, th, N = DX * 1e-3, p["theta"], A.size
    vol = np.full(N, dx)
    vol[-1] = dx / 2
    c = th * beta / dx
    ab = np.zeros((3, N))
    ab[1] = vol / dt
    ab[1, :-1] += c * k[:-1]
    ab[1, 1:] += c * k[1:]
    ab[0, 1:] = -c * k[1:]
    ab[2, :-1] = -c * k[:-1]
    flux = th * G + (1 - th) * Q
    b = vol / dt * A
    b[:-1] -= flux
    b[1:] += flux
    return ab, b


# --------------------------------------------------------------
def hyd_step(A, Q, a, P_in, p, dt):
    """Theta-method step of the blood line.

    Inlet pressure is fixed. The outlet drains through Rout
    to Pv, or has fixed pressure Pv when Rout = 0.
    Returns new A, Q and the step-mean inflow and outflow.
    """
    th, K = p["theta"], p["K"]
    Au = unstressed(a, p)
    k = K / Au
    G, beta = face_coeffs(A, Q, k, p, dt)
    ab, b = mass_system(A, Q, k, G, beta, p, dt)
    ab[1, 0], ab[0, 1], b[0] = 1.0, 0.0, Au[0] * (1 + P_in / K)
    if p["Rout"] > 0:
        q_old = outflow(A, k, p)
        ab[1, -1] += th * k[-1] / p["Rout"]
        b[-1] += (th * (K + p["Pv"]) / p["Rout"]
                  - (1 - th) * q_old)
    else:
        ab[1, -1], ab[2, -2] = 1.0, 0.0
        b[-1] = Au[-1] * (1 + p["Pv"] / K)
    An = solve_banded((1, 1), ab, b)
    dP = k[1:] * An[1:] - k[:-1] * An[:-1]
    Qn = G - beta * dP / (DX * 1e-3)
    q_in = th * Qn[0] + (1 - th) * Q[0]
    if p["Rout"] > 0:
        q_out = th * outflow(An, k, p) + (1 - th) * q_old
    else:
        q_out = th * Qn[-1] + (1 - th) * Q[-1]
    return An, Qn, q_in, q_out


# --------------------------------------------------------------
def volume_weights(N, p):
    """Cell lengths (m) of nodes whose area is not fixed."""
    w = np.full(N, DX * 1e-3)
    w[0] = 0.0
    w[-1] = DX * 1e-3 / 2 if p["Rout"] > 0 else 0.0
    return w


# --------------------------------------------------------------
def init_state(N, P0, p):
    """Rest: no Ca, no flow, relaxed lumen at pressure P0."""
    V0 = -60.0
    Y = np.array([np.full(N, V0), np.full(N, winf(V0, p)),
                  np.zeros(N), np.zeros(N),
                  np.zeros(N), np.zeros(N)])
    A = np.full(N, area0(p) * (1 + P0 / p["K"]))
    return Y, A, np.zeros(N - 1)


# --------------------------------------------------------------
def record(rec, Y, A, Q, p):
    """Append one frame of observables to rec."""
    frame = dict(V=Y[0], c=Y[2], a=Y[3], s=Y[4], f=Y[5],
                 d=diameter(A, p) * p["d0"] * 1e3,
                 P=pressure(A, Y[3], p) / MMHG,
                 Q=node_flow(Q) * 1e6, tau=shear(A, Q, p))
    for key in FIELDS:
        rec[key].append(frame[key].copy())


# --------------------------------------------------------------
def step(t, state, drive, p_in, p, cn, dt):
    """One split step: reaction, coupling, blood, reaction."""
    Y, A, Q = state
    ab, r = cn
    Y = rk4(t, Y, dt / 2, drive, A, shear(A, Q, p), p)
    Y[0] = solve_banded((1, 1), ab, cn_rhs(Y[0], r))
    A, Q, q_in, q_out = hyd_step(A, Q, Y[3], p_in(t + dt),
                                 p, dt)
    Y = rk4(t + dt / 2, Y, dt / 2, drive, A, shear(A, Q, p), p)
    return (Y, A, Q), dt * (q_in - q_out)


# --------------------------------------------------------------
def simulate(L, T, drive, p_in, p, every=10, state=None,
             dt=DT):
    """Integrate the coupled model.

    L in mm, T in s. drive(t): autonomic current (scalar or
    per node). p_in(t): inlet pressure (Pa). state: (Y, A, Q)
    to continue from. Returns x (mm), dict of time x space
    arrays (d mm, P mmHg, Q mL/s, tau Pa) plus "t" and
    "mass_err", and the final state.
    """
    N = int(round(L / DX)) + 1
    x = np.linspace(0, L, N)
    st = state if state else init_state(N, p_in(0), p)
    st = tuple(v.copy() for v in st)
    r = p["D"] * dt / DX**2
    cn = (cn_matrix(N, r), r)
    w = volume_weights(N, p)
    vol0, net = w @ st[1], 0.0
    rec = {key: [] for key in FIELDS + ("t",)}
    for k in range(int(round(T / dt))):
        st, dvol = step(k * dt, st, drive, p_in, p, cn, dt)
        net += dvol
        if k % every == 0:
            rec["t"].append(k * dt + dt)
            record(rec, *st, p)
    rec = {key: np.array(val) for key, val in rec.items()}
    vol = w @ st[1]
    rec["mass_err"] = abs(vol - vol0 - net) / vol
    return x, rec, st


# --------------------------------------------------------------
def upcross(v, ts, thr=0.0):
    """Interpolated times where v crosses thr upward."""
    i = np.where((v[:-1] < thr) & (v[1:] >= thr))[0]
    frac = (thr - v[i]) / (v[i + 1] - v[i])
    return ts[i] + frac * (ts[i + 1] - ts[i])
```

## Output of the last run (run.log)

```
CASE1 analyser MR: 0.7896 (exact 0.7906)
CASE1 analyser THR: 0.4243 (exact 0.4243)
CASE1 analyser TPM: 0.6519 (exact 0.6519)
CASE1 passive vessel: TPM 26.16 mOhm, quasi-static 26.16 mOhm (-0.0%), mass err 1.0e-08
CASE2 MR   supine   25.39 (20.41; 28.09) data  26.0 | standing  101.66 (100.31; 104.02) data 100.0
CASE2 THR  supine    2.86 (2.34; 3.11) data  19.0 | standing    2.71 (2.51; 2.80) data  39.0
CASE2 TPM  supine   20.62 (18.77; 21.61) data  22.0 | standing   13.48 (12.97; 13.92) data   9.0
CASE2 MV   supine   18.54 (15.06; 20.03) data  18.0 | standing   52.13 (51.60; 52.98) data  18.0
CASE2 THV  supine    2.99 (2.45; 3.25) data   5.0 | standing   13.70 (13.52; 13.79) data   8.0
CASE2 SPBR supine    8.68 (7.72; 14.34) data   1.1 | standing   37.53 (36.93; 40.72) data   2.5
CASE2 SPBV supine    5.66 (4.57; 6.39) data   3.2 | standing    3.82 (3.77; 3.86) data   2.9
CASE2 radar area supine 2.79, standing 17.70 (data 2.74, 9.28)
CASE2 vasomotion: supine 0.5/min, standing 3.0/min; max mass err 9.7e-09
CASE3 S=0.50 Pa=0.5 spikes=0.0/min: MR=12.05 THR=1.23 TPM=21.19 MV=8.81 THV=1.30 SPBR=9.83 SPBV=6.77
CASE3 S=1.00 Pa=0.5 spikes=0.0/min: MR=25.31 THR=1.24 TPM=20.61 MV=18.51 THV=1.35 SPBR=20.39 SPBV=13.74
CASE3 S=1.25 Pa=0.5 spikes=3.0/min: MR=105.25 THR=3.56 TPM=18.41 MV=53.14 THV=13.05 SPBR=29.59 SPBV=4.07
CASE3 S=1.50 Pa=0.5 spikes=3.0/min: MR=103.25 THR=3.16 TPM=18.40 MV=51.87 THV=13.70 SPBR=32.70 SPBV=3.79
CASE3 S=2.00 Pa=0.5 spikes=3.0/min: MR=99.21 THR=3.07 TPM=18.22 MV=50.15 THV=14.09 SPBR=32.28 SPBV=3.56
CASE3 S=0.50 Pa=1.0 spikes=0.0/min: MR=11.04 THR=2.47 TPM=21.36 MV=8.07 THV=2.58 SPBR=4.47 SPBV=3.12
CASE3 S=1.00 Pa=1.0 spikes=0.0/min: MR=24.44 THR=2.46 TPM=20.81 MV=17.93 THV=2.57 SPBR=9.94 SPBV=6.99
CASE3 S=1.25 Pa=1.0 spikes=3.0/min: MR=107.27 THR=4.64 TPM=18.47 MV=54.36 THV=12.17 SPBR=23.11 SPBV=4.47
CASE3 S=1.50 Pa=1.0 spikes=3.0/min: MR=104.72 THR=3.84 TPM=18.52 MV=52.46 THV=13.57 SPBR=27.27 SPBV=3.87
CASE3 S=2.00 Pa=1.0 spikes=3.0/min: MR=100.86 THR=3.05 TPM=18.36 MV=50.61 THV=14.72 SPBR=33.05 SPBV=3.44
CASE3 S=0.50 Pa=2.0 spikes=0.0/min: MR=9.31 THR=5.01 TPM=21.68 MV=6.79 THV=5.09 SPBR=1.86 SPBV=1.33
CASE3 S=1.00 Pa=2.0 spikes=0.0/min: MR=21.97 THR=4.95 TPM=21.19 MV=16.19 THV=5.08 SPBR=4.44 SPBV=3.19
CASE3 S=1.25 Pa=2.0 spikes=0.0/min: MR=28.94 THR=4.95 TPM=20.87 MV=20.91 THV=5.02 SPBR=5.84 SPBV=4.17
CASE3 S=1.50 Pa=2.0 spikes=3.0/min: MR=108.11 THR=6.37 TPM=18.65 MV=54.28 THV=12.17 SPBR=16.97 SPBV=4.46
CASE3 S=2.00 Pa=2.0 spikes=3.0/min: MR=103.47 THR=4.74 TPM=18.65 MV=51.37 THV=15.38 SPBR=21.81 SPBV=3.34
CASE4 intact    : mean Z 39.2338 ohm, d 3.053 mm
CASE4 intact     MR : total  24.44, passive   4.03, active  20.54 mOhm
CASE4 intact     THR: total   2.46, passive   2.69, active   0.49 mOhm
CASE4 intact     TPM: total  20.81, passive  20.80, active   0.54 mOhm
CASE4 denervated: mean Z 39.1989 ohm, d 3.124 mm
CASE4 denervated MR : total   7.50, passive   4.22, active   3.33 mOhm
CASE4 denervated THR: total   2.51, passive   2.81, active   0.40 mOhm
CASE4 denervated TPM: total  21.73, passive  21.73, active   0.09 mOhm
CASE5 A: hypertension, sympathetic overdrive: MR=101.92 THR=2.65 TPM=24.70 MV=51.80 THV=13.83 SPBR=38.44 SPBV=3.75
CASE5 A: hypertension, sympathetic overdrive: radar area 18.46 (healthy median 2.74)
CASE5 B: hypertension, stiff arteries: MR=14.59 THR=1.64 TPM=21.96 MV=12.00 THV=2.56 SPBR=8.90 SPBV=4.69
CASE5 B: hypertension, stiff arteries: radar area 1.72 (healthy median 2.74)
CASE5 A after local denervation: MR=13.13 THR=1.42 TPM=28.68 MV=4.70 THV=1.55 SPBR=9.26 SPBV=3.03
CASE5 A after local denervation: radar area 1.11 (healthy median 2.74)
```
