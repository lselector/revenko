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
