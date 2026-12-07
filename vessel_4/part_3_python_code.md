# Vessel 4, Part 3: Python code

Version 4 of the vessel model, December 2026 (revised 4 December). Part 1 covers the research, Part 2 the model and its results.

## How to run

Requirements: Python 3.10 or newer with numpy (2.x), scipy and matplotlib.

```
cd vessel_4
python run_cases.py > run.log
```

The run takes about 2.5 minutes on 8 cores and writes `run.log` and the five figures `case1_instrument.png` to `case5_radar.png`.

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

Harmonic analysis, as in Makarov et al. 2026: 0.03 Hz
high-pass (2nd-order Bessel), Hann segments of 40.96 s with
50% overlap, averaged spectra. The papers' "effective value"
0.71*sqrt(sum Ai^2) of a peak equals the band rms used here.
  MR, MV    rms of Z, U in the Mayer band 0.03-0.2 Hz
  THR, THV  rms of Z, U in the Traube-Hering band 0.3-0.4 Hz
  TPM       total pulse magnitude (TPrms), rms of the first
            four heart harmonics of Z; TPM_inv = 1/TPM in kS
  SPBR = MR/THR, SPBV = MV/THV (sympathetic-parasympathetic
  balance)
  PH        phase of the first heart harmonic of Z relative
            to blood pressure, deg: near 180 = passive pulsing
            (Z falls as BP rises), near 0 = active pulsing
Radar charts: RADAR7 (Makarov et al. 2025b, pelvic) and
RADAR4 (Makarov et al. 2026, perirenal), each index divided
by the healthy supine median; S = polygon area.

Usage:
  from electroangiograph import bioimpedance, biopotential
  from electroangiograph import indices, with_noise
  Z = bioimpedance(rec["d"], L)       # ohm, per frame
  U = biopotential(rec["V"])          # uV, per frame
  ind = indices(Z, U, fs=25.0, hr=1.2, P=P_in)
  ind["MR"], ind["PH"]                # mOhm, deg
  with_noise(ind)["THR"]              # plus skin-contact noise

Created: 2026-12-03
Last updated: 2026-12-04
"""
import numpy as np
from scipy import signal

RHO_E = 1.5          # blood resistivity, ohm*m
# The two instrument gains below are the only constants fitted
# to data: healthy supine pelvic medians TPM = 22 mOhm,
# MV = 18 uV (Makarov et al. 2025b). The other indices, and
# all standing/supine ratios, are predictions.
Z_TISSUE = 40.0      # tissue between electrodes, ohm
KAPPA = 3.4          # uV at the skin per mV of membrane V
MAYER = (0.03, 0.2)  # Hz
TRAUBE = (0.3, 0.4)  # Hz
HARM_HW = 0.15       # half-width of each heart harmonic, Hz
SEG_S = 40.96        # spectral segment, s
HIGHPASS = 0.03      # Hz
# Skin-contact noise, band rms (Makarov et al. 2025a)
NOISE = dict(MR=7.0, THR=4.0, MV=1.3, THV=1.0)
KEYS = ("MR", "THR", "TPM", "MV", "THV", "SPBR", "SPBV")
RADAR7 = KEYS
RADAR4 = ("THR", "MR", "TPM_inv", "MV")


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
def highpass(fs):
    """2nd-order Bessel high-pass, -3 dB at HIGHPASS Hz."""
    return signal.bessel(2, HIGHPASS, "highpass", fs=fs,
                         norm="mag", output="sos")


# --------------------------------------------------------------
def spectrum(x, fs):
    """Averaged one-sided power per bin, freqs in Hz.

    Causal high-pass as in the instrument, then Welch with
    Hann segments of SEG_S and 50% overlap. Summing power
    over the bins of a band gives the squared rms of the
    filtered signal in that band.
    """
    y = signal.sosfilt(highpass(fs), x - x.mean())
    n = int(round(SEG_S * fs))
    f, psd = signal.welch(y, fs, window="hann", nperseg=n,
                          noverlap=n // 2, scaling="density")
    return f, psd * (f[1] - f[0])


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
def pulse_phase(Z, P, fs, hr):
    """Phase (deg) of Z's heart harmonic relative to P's."""
    w = np.exp(-2j * np.pi * hr * np.arange(Z.size) / fs)
    zc = np.sum((Z - Z.mean()) * w)
    pc = np.sum((P - P.mean()) * w)
    return np.degrees(np.angle(zc / pc))


# --------------------------------------------------------------
def ratios(out):
    """Add the balance ratios and 1/TPM to an index dict."""
    out["SPBR"] = out["MR"] / out["THR"]
    out["SPBV"] = out["MV"] / out["THV"]
    out["TPM_inv"] = 1.0 / out["TPM"]
    return out


# --------------------------------------------------------------
def indices(Z, U, fs, hr, P=None):
    """Electroangiology indices; Z-based ones in mOhm."""
    fz, pz = spectrum(Z * 1e3, fs)
    fu, pu = spectrum(U, fs)
    out = dict(MR=band_rms(fz, pz, *MAYER),
               THR=band_rms(fz, pz, *TRAUBE),
               TPM=pulse_rms(fz, pz, hr),
               MV=band_rms(fu, pu, *MAYER),
               THV=band_rms(fu, pu, *TRAUBE))
    if P is not None:
        out["PH"] = pulse_phase(Z, P, fs, hr)
    return ratios(out)


# --------------------------------------------------------------
def with_noise(ind):
    """Indices as measured with skin-contact noise added."""
    out = dict(ind)
    for k, v in NOISE.items():
        out[k] = np.hypot(ind[k], v)
    return ratios(out)


# --------------------------------------------------------------
def normalise(ind, ref, keys=RADAR7):
    """Indices divided by reference (healthy median) ones."""
    return np.array([ind[k] / ref[k] for k in keys])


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
245.76 s recording sampled at 25 Hz: eleven 40.96 s
spectral segments with 50% overlap, as in Makarov et al.
2026.

Frozen tone: session(..., a_fix=a) repeats the recording
with the muscle tone frozen at the given activation per
node (tau_a = inf). The wall then moves only because
pressure stretches it. The difference between the normal
and the frozen recording is the tone-dependent part of Z.
This is not the "active pulsing mode" of the rat papers,
which is a phase pattern (Z rising with BP in each beat).

Usage:
  from recording import session, run_many
  from autonomic import SUBJECT
  r = session(SUBJECT)                 # dict, see session()
  r["ind"]["MR"], r["Z"].mean()        # mOhm, ohm
  rs = run_many([SUBJECT, dict(SUBJECT, S=2.0)])

Created: 2026-12-03
Last updated: 2026-12-04
"""
from concurrent.futures import ProcessPoolExecutor

import numpy as np

from vessel_model import MMHG, PRM, simulate, upcross
from autonomic import inlet_pressure, drive
from electroangiograph import bioimpedance, biopotential
from electroangiograph import indices

L = 10.0                 # segment length, mm
DT, EVERY = 0.01, 4      # time step (s), record every 4th
FS = 1 / (DT * EVERY)    # sampling rate, Hz
WARM, T_REC = 60.0, 245.76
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
                ind=indices(Z, U, FS, subj["hr"],
                            P=p_in(rec["t"])))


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
CASE1 analyser MR: 0.7755 (exact 0.7702 after the 0.03 Hz high-pass)
CASE1 analyser THR: 0.4231 (exact 0.4233 after the 0.03 Hz high-pass)
CASE1 analyser TPM: 0.6518 (exact 0.6518 after the 0.03 Hz high-pass)
CASE1 passive vessel: TPM 26.15 mOhm, quasi-static 26.15 mOhm (-0.0%), mass err 2.1e-08
CASE2 MR   supine   24.66 (19.85; 27.24) data  26.0 | standing   88.81 (87.58; 90.69) data 100.0
CASE2 THR  supine    2.85 (2.34; 3.11) data  19.0 | standing    2.04 (1.78; 2.17) data  39.0
CASE2 TPM  supine   20.62 (18.92; 21.60) data  22.0 | standing   13.45 (12.91; 13.86) data   9.0
CASE2 MV   supine   18.03 (14.66; 19.46) data  18.0 | standing   49.92 (49.58; 50.55) data  18.0
CASE2 THV  supine    2.95 (2.42; 3.21) data   5.0 | standing   12.95 (12.75; 13.17) data   8.0
CASE2 SPBR supine    8.44 (7.51; 14.11) data   1.1 | standing   44.27 (40.77; 50.25) data   2.5
CASE2 SPBV supine    5.57 (5.13; 6.30) data   3.2 | standing    3.85 (3.77; 3.92) data   2.9
CASE2 MR   standing/supine: model  3.60 (per subject  3.60), perirenal 2026  3.33, 2025a lumbar 2.8; scatter supine 0.30, standing 0.04
CASE2 THR  standing/supine: model  0.71 (per subject  0.66), perirenal 2026  3.46, 2025a lumbar 2.8; scatter supine 0.27, standing 0.19
CASE2 TPM  standing/supine: model  0.65 (per subject  0.64), perirenal 2026  0.62; scatter supine 0.13, standing 0.07
CASE2 MV   standing/supine: model  2.77 (per subject  2.77), perirenal 2026  1.38, 2025a lumbar 1.2; scatter supine 0.27, standing 0.02
CASE2 THV  standing/supine: model  4.39 (per subject  4.47), perirenal 2026  1.10; scatter supine 0.27, standing 0.03
CASE2 7-axis radar area: supine 2.79 (2.22; 3.56), standing 18.13 (16.96; 19.49); data (2.74, 9.28)
CASE2 4-axis radar area: supine 1.88 (1.43; 2.12), standing 7.27 (6.86; 7.44); data ((1.4, 2.3, 4.2), (7.2, 12.3, 19.9))
CASE2 THR with skin-contact noise (4 mOhm): supine median 4.91 mOhm
CASE2 TPM supine 20.62, standing with S and Pa unchanged 15.10, full standing 13.45 mOhm
CASE2 vasomotion: supine 0.5/min, standing 3.2/min; max mass err 2.6e-08
CASE3 S=0.50 Pa=0.5 spikes=0.0/min: MR=11.71 THR=1.22 TPM=21.18 MV=8.56 THV=1.29 SPBR=9.59 SPBV=6.63
CASE3 S=1.00 Pa=0.5 spikes=0.0/min: MR=24.60 THR=1.22 TPM=20.60 MV=17.98 THV=1.31 SPBR=20.15 SPBV=13.71
CASE3 S=1.25 Pa=0.5 spikes=3.2/min: MR=92.22 THR=3.24 TPM=18.50 MV=51.18 THV=11.80 SPBR=28.46 SPBV=4.34
CASE3 S=1.50 Pa=0.5 spikes=3.2/min: MR=90.84 THR=2.58 TPM=18.44 MV=50.44 THV=12.76 SPBR=35.14 SPBV=3.95
CASE3 S=2.00 Pa=0.5 spikes=3.2/min: MR=87.89 THR=2.33 TPM=18.20 MV=49.46 THV=13.34 SPBR=37.66 SPBV=3.71
CASE3 S=0.50 Pa=1.0 spikes=0.0/min: MR=10.73 THR=2.46 TPM=21.35 MV=7.85 THV=2.57 SPBR=4.36 SPBV=3.05
CASE3 S=1.00 Pa=1.0 spikes=0.0/min: MR=23.74 THR=2.45 TPM=20.80 MV=17.44 THV=2.53 SPBR=9.68 SPBV=6.88
CASE3 S=1.25 Pa=1.0 spikes=3.2/min: MR=93.86 THR=4.54 TPM=18.62 MV=52.05 THV=10.46 SPBR=20.67 SPBV=4.97
CASE3 S=1.50 Pa=1.0 spikes=3.2/min: MR=92.00 THR=3.37 TPM=18.58 MV=50.73 THV=12.49 SPBR=27.26 SPBV=4.06
CASE3 S=2.00 Pa=1.0 spikes=3.2/min: MR=89.20 THR=2.01 TPM=18.34 MV=49.67 THV=14.15 SPBR=44.39 SPBV=3.51
CASE3 S=0.50 Pa=2.0 spikes=0.0/min: MR=9.05 THR=5.00 TPM=21.67 MV=6.61 THV=5.08 SPBR=1.81 SPBV=1.30
CASE3 S=1.00 Pa=2.0 spikes=0.0/min: MR=21.35 THR=4.95 TPM=21.18 MV=15.77 THV=5.03 SPBR=4.31 SPBV=3.13
CASE3 S=1.25 Pa=2.0 spikes=0.0/min: MR=27.86 THR=4.94 TPM=20.87 MV=20.29 THV=4.95 SPBR=5.64 SPBV=4.10
CASE3 S=1.50 Pa=2.0 spikes=3.2/min: MR=94.83 THR=6.28 TPM=18.76 MV=52.06 THV=10.24 SPBR=15.10 SPBV=5.08
CASE3 S=2.00 Pa=2.0 spikes=3.2/min: MR=91.26 THR=3.96 TPM=18.67 MV=49.93 THV=14.80 SPBR=23.03 SPBV=3.37
CASE4 intact    : mean Z 39.2333 ohm, d 3.054 mm, pulse phase Z vs BP 180 deg
CASE4 intact     MR : total  23.74, frozen tone   3.92, tone-dependent  19.93 mOhm
CASE4 intact     THR: total   2.45, frozen tone   2.68, tone-dependent   0.44 mOhm
CASE4 intact     TPM: total  20.80, frozen tone  20.80, tone-dependent   0.54 mOhm
CASE4 denervated: mean Z 39.1987 ohm, d 3.124 mm, pulse phase Z vs BP 180 deg
CASE4 denervated MR : total   7.29, frozen tone   4.10, tone-dependent   3.24 mOhm
CASE4 denervated THR: total   2.50, frozen tone   2.80, tone-dependent   0.40 mOhm
CASE4 denervated TPM: total  21.72, frozen tone  21.72, tone-dependent   0.09 mOhm
CASE5 healthy 4-axis area 1.88 (1.43; 2.12); data 2.3 (1.4; 4.2)
CASE5 A: hypertension, sympathetic overdrive: 4-axis area 4.80; MR 3.62, MV 2.77, TPM 1.19 of healthy median
CASE5 B: hypertension, stiff arteries: 4-axis area 0.93; MR 0.58, MV 0.65, TPM 1.06 of healthy median
CASE5 C: controlled on Ca-channel blocker: 4-axis area 1.17; MR 0.65, MV 0.63, TPM 1.04 of healthy median
CASE5 A after local denervation: 4-axis area 0.47; MR 0.52, MV 0.25, TPM 1.39 of healthy median
CASE5 data, controlled hypertension / healthy: MR 0.67, MV 0.56, TPM 0.99
```
