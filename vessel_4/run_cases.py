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
