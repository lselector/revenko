"""
Run the five vessel_4 cases: the vessel_3 model inside a
virtual subject, recorded by a virtual electroangiograph.

Cases:
  1. Instrument check: the harmonic analyser on a signal
     with known components, and the bioimpedance of a
     passive vessel against its quasi-static prediction.
  2. Healthy men, supine and standing (orthostatic test),
     against Makarov et al. 2025a, 2025b and 2026: medians,
     standing/supine ratios, scatter, radar areas.
  3. Marker specificity: sweep sympathetic S and
     parasympathetic Pa levels, see which index follows
     which.
  4. Tone-dependent part of the pulsation, and acute
     denervation (compared with Tikhomirova et al. 2022).
  5. Virtual patients on the 4-axis radar chart of
     Makarov et al. 2026, including a calcium-channel
     blocker.

Prints the numbers and saves case1..case5 PNGs next to this
script. Takes about 4 minutes on 8 cores.

Usage:
  python run_cases.py
  python run_cases.py > run.log

Created: 2026-12-03
Last updated: 2026-12-04
"""
import numpy as np
from scipy import signal

import figures
from vessel_model import MMHG, PRM
from autonomic import SUBJECT
from electroangiograph import KEYS, RADAR4, RADAR7
from electroangiograph import bioimpedance, highpass, indices
from electroangiograph import normalise, radar_area, with_noise
from recording import FS, L, T_REC, run_many, session

# Healthy men, medians. Pelvic: Makarov et al. 2025b (Russian
# Cardiology Bulletin), n = 19. Perirenal: Makarov et al. 2026
# (BEBM 181(2)), n = 28 men, 56 regions; TPM = 1/TPrms_inv.
DATA_PELVIC = (dict(MR=26, THR=19, TPM=22, MV=18, THV=5,
                    SPBR=1.1, SPBV=3.2),
               dict(MR=100, THR=39, TPM=9, MV=18, THV=8,
                    SPBR=2.5, SPBV=2.9))
DATA_RENAL = (dict(MR=18, THR=24, TPM=14.7, MV=16, THV=7.1),
              dict(MR=60, THR=83, TPM=9.1, MV=22, THV=7.8))
AREA7_PELVIC = (2.74, 9.28)              # 2025b
AREA4_RENAL = ((1.4, 2.3, 4.2), (7.2, 12.3, 19.9))  # 2026
# Per-subject standing/supine ratios, median (Makarov 2025a)
OSC_2025A = dict(pelvic=dict(MR=4.7, THR=2.8, MV=1.8),
                 lumbar=dict(MR=2.8, THR=2.8, MV=1.2))
# Controlled hypertension / healthy, supine (Makarov 2026)
CCB_RATIO = dict(MR=12 / 18, MV=9 / 16, TPM=14.5 / 14.7)
N_POP = 12
ALL = KEYS + ("TPM_inv",)


# --------------------------------------------------------------
def show(label, ind):
    """Print one line of indices."""
    txt = " ".join(f"{k}={ind[k]:.2f}" for k in KEYS)
    print(f"{label}: {txt}")


# --------------------------------------------------------------
def synthetic_check():
    """Analyser on a signal with known band rms values."""
    t = np.arange(0, T_REC, 1 / FS)
    harm = (0.8, 0.4, 0.2, 0.1)
    x = (1.0 * np.sin(2 * np.pi * 0.1 * t)
         + 0.5 * np.sin(2 * np.pi * 0.13 * t + 1.0)
         + 0.6 * np.sin(2 * np.pi * 0.35 * t)
         + sum(a * np.sin(2 * np.pi * 1.2 * (k + 1) * t + k)
               for k, a in enumerate(harm)))
    f = [0.1, 0.13, 0.35] + [1.2 * k for k in range(1, 5)]
    g = np.abs(signal.sosfreqz(highpass(FS), worN=f, fs=FS)[1])
    a = np.array([1.0, 0.5, 0.6] + list(harm)) * g
    exact = dict(MR=np.sqrt((a[0]**2 + a[1]**2) / 2),
                 THR=a[2] / np.sqrt(2),
                 TPM=np.sqrt(np.sum(a[3:]**2) / 2))
    got = indices(x * 1e-3, x, FS, 1.2)
    for k, v in exact.items():
        print(f"CASE1 analyser {k}: {got[k]:.4f} (exact "
              f"{v:.4f} after the 0.03 Hz high-pass)")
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
def stand_up(s, autonomic=True):
    """Active orthostasis: the same subject standing.

    autonomic=False keeps S and Pa at their supine values,
    leaving only the mechanical changes.
    """
    k_s, k_p = (1.8, 0.6) if autonomic else (1.0, 1.0)
    return dict(s, S=k_s * s["S"], Pa=k_p * s["Pa"],
                hr=1.45, pulse=0.75 * s["pulse"],
                P_mean=s["P_mean"] + 30.0)


# --------------------------------------------------------------
def quartiles(runs, keys=ALL):
    """Q1, median, Q3 of each index over runs."""
    return {k: np.percentile([r["ind"][k] for r in runs],
                             [25, 50, 75]) for k in keys}


# --------------------------------------------------------------
def scatter(q):
    """Relative scatter (Q3 - Q1) / median."""
    return (q[2] - q[0]) / q[1]


# --------------------------------------------------------------
def pelvic_table(qs, qt):
    """Model medians and IQR against the pelvic data."""
    ds, dt = DATA_PELVIC
    for k in KEYS:
        print(f"CASE2 {k:4s} supine {qs[k][1]:7.2f} "
              f"({qs[k][0]:.2f}; {qs[k][2]:.2f}) "
              f"data {ds[k]:5.1f} | standing "
              f"{qt[k][1]:7.2f} ({qt[k][0]:.2f}; "
              f"{qt[k][2]:.2f}) data {dt[k]:5.1f}")


# --------------------------------------------------------------
def ratio_table(sup, std, qs, qt):
    """Standing/supine ratios and scatter vs the data."""
    ds, dt = DATA_RENAL
    for k in ("MR", "THR", "TPM", "MV", "THV"):
        osc = np.median([b["ind"][k] / a["ind"][k]
                         for a, b in zip(sup, std)])
        ref = OSC_2025A["lumbar"].get(k)
        ref_txt = f", 2025a lumbar {ref}" if ref else ""
        print(f"CASE2 {k:4s} standing/supine: model "
              f"{qt[k][1] / qs[k][1]:5.2f} (per subject "
              f"{osc:5.2f}), perirenal 2026 "
              f"{dt[k] / ds[k]:5.2f}{ref_txt}; scatter "
              f"supine {scatter(qs[k]):.2f}, standing "
              f"{scatter(qt[k]):.2f}")


# --------------------------------------------------------------
def radar_areas(sup, std, qs):
    """Median radar areas, 7-axis and 4-axis."""
    ref = {k: qs[k][1] for k in ALL}
    for keys, name, data in ((RADAR7, "7-axis", AREA7_PELVIC),
                             (RADAR4, "4-axis", AREA4_RENAL)):
        a = [np.percentile([radar_area(normalise(
                 r["ind"], ref, keys)) for r in rs],
                 [25, 50, 75]) for rs in (sup, std)]
        print(f"CASE2 {name} radar area: supine "
              f"{a[0][1]:.2f} ({a[0][0]:.2f}; {a[0][2]:.2f}), "
              f"standing {a[1][1]:.2f} ({a[1][0]:.2f}; "
              f"{a[1][2]:.2f}); data {data}")


# --------------------------------------------------------------
def extra_lines(sup, std, mech):
    """Noise floor, mechanical TPM fall, vasomotion, mass."""
    thr = np.median([with_noise(r["ind"])["THR"] for r in sup])
    print(f"CASE2 THR with skin-contact noise (4 mOhm): "
          f"supine median {thr:.2f} mOhm")
    tpm = [np.median([r["ind"]["TPM"] for r in rs])
           for rs in (sup, mech, std)]
    print(f"CASE2 TPM supine {tpm[0]:.2f}, standing with S "
          f"and Pa unchanged {tpm[1]:.2f}, full standing "
          f"{tpm[2]:.2f} mOhm")
    rates = [np.mean([r["rate"] for r in rs])
             for rs in (sup, std)]
    err = max(r["mass_err"] for r in sup + std + mech)
    print(f"CASE2 vasomotion: supine {rates[0]:.1f}/min, "
          f"standing {rates[1]:.1f}/min; max mass err "
          f"{err:.1e}")


# --------------------------------------------------------------
def case2():
    """Case 2: supine vs standing against the data."""
    pop = population()
    runs = run_many(pop + [stand_up(s) for s in pop]
                    + [stand_up(s, False) for s in pop])
    sup, std = runs[:N_POP], runs[N_POP:2 * N_POP]
    mech = runs[2 * N_POP:]
    qs, qt = quartiles(sup), quartiles(std)
    pelvic_table(qs, qt)
    ratio_table(sup, std, qs, qt)
    radar_areas(sup, std, qs)
    extra_lines(sup, std, mech)
    ds, dt = DATA_PELVIC
    figures.case2(sup[0], std[0], qs, qt, ds, dt)
    return sup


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
    """Indices of the frozen-tone and tone-dependent parts."""
    tone = r["Z"] - rp["Z"] + rp["Z"].mean()
    return (rp["ind"],
            indices(tone, r["U"], FS, SUBJECT["hr"]))


# --------------------------------------------------------------
def case4():
    """Case 4: tone-dependent pulsation; denervation."""
    subs = [SUBJECT, dict(SUBJECT, innerv=0.0)]
    full = run_many(subs)
    frozen = run_many(subs, a_fixes=[r["a_mean"] for r in full])
    out = []
    for s, r, rp in zip(subs, full, frozen):
        fro, tone = split(r, rp)
        lab = "intact" if s["innerv"] else "denervated"
        print(f"CASE4 {lab:10s}: mean Z {r['Z'].mean():.4f} "
              f"ohm, d {r['d'].mean():.3f} mm, pulse phase "
              f"Z vs BP {r['ind']['PH']:.0f} deg")
        for k in ("MR", "THR", "TPM"):
            print(f"CASE4 {lab:10s} {k:3s}: total "
                  f"{r['ind'][k]:6.2f}, frozen tone "
                  f"{fro[k]:6.2f}, tone-dependent "
                  f"{tone[k]:6.2f} mOhm")
        out.append((lab, r["ind"], fro, tone, r, rp))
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
        ("C: controlled on Ca-channel blocker",
         dict(SUBJECT, P_mean=100.0), dict(PRM, gCa=3.2)),
        ("A after local denervation",
         dict(neuro, innerv=0.0), PRM),
    ]


# --------------------------------------------------------------
def case5(sup):
    """Case 5: 4-axis radar charts of virtual patients."""
    pts = patients()
    runs = run_many([s for _, s, _ in pts],
                    params=[p for _, _, p in pts])
    qs = quartiles(sup)
    ref = {k: qs[k][1] for k in ALL}
    healthy = np.percentile([radar_area(normalise(
        r["ind"], ref, RADAR4)) for r in sup], [25, 50, 75])
    print(f"CASE5 healthy 4-axis area {healthy[1]:.2f} "
          f"({healthy[0]:.2f}; {healthy[2]:.2f}); data 2.3 "
          f"(1.4; 4.2)")
    for (lab, _, _), r in zip(pts, runs):
        rel = normalise(r["ind"], ref, ("MR", "MV", "TPM"))
        area = radar_area(normalise(r["ind"], ref, RADAR4))
        print(f"CASE5 {lab}: 4-axis area {area:.2f}"
              f"; MR {rel[0]:.2f}, MV {rel[1]:.2f}, TPM "
              f"{rel[2]:.2f} of healthy median")
    print(f"CASE5 data, controlled hypertension / healthy: "
          f"MR {CCB_RATIO['MR']:.2f}, MV {CCB_RATIO['MV']:.2f},"
          f" TPM {CCB_RATIO['TPM']:.2f}")
    figures.case5(pts, runs, qs)


# --------------------------------------------------------------
def main():
    """Run all five cases."""
    case1()
    sup = case2()
    case3()
    case4()
    case5(sup)


# --------------------------------------------------------------
if __name__ == "__main__":
    main()
