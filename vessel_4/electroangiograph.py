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
