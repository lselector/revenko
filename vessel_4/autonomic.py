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
