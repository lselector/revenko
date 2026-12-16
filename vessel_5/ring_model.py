"""
Electrical model of an artery built from short rings.

Each ring is a circuit (pressure = voltage, flow = current):
  - longitudinal branch: resistance R in parallel with
    inductance L (hydraulic resistance, blood inertia);
  - shunt branch: capacitance C (wall elasticity, dV/dP) in
    series with a pressure source E set by the muscle;
  - the muscle is a monostable: at rest until a jump of flow
    through the ring fires it, then one squeeze and release.
One ring is N = 1. A chain of N rings is an artery.
No nervous, Mayer or breathing inputs exist in the model.

All variables are deviations from the diastolic rest state.
Units: mmHg, uL/s, uL, s. Ring state: x (extra volume), I
(inductor flow), s (recent mean flow), v (trigger), h
(readiness), e (contraction).

Usage:
  from ring_model import Params, simulate
  r = simulate(Params(), g=1.0)          # one ring, active
  r = simulate(Params(), g=0.0, N=200)   # passive artery
  r["P"], r["area"]       # time x ring: mmHg, % of lumen

Created: 2026-12-15
Last updated: 2026-12-15
"""
from dataclasses import dataclass

import numpy as np
from scipy.integrate import solve_ivp

MMHG = 133.322               # Pa
UL = 1e-9                    # m^3
DT_OUT = 5e-4                # output step, s
REST = (0.0, 0.0, 0.0, 0.0, 1.0, 0.0)
KEYS = ("x", "I", "s", "v", "h", "e")


# --------------------------------------------------------------
@dataclass(frozen=True)
class Params:
    """Rat femoral artery, blood, pulse and monostable."""
    d: float = 0.5e-3        # lumen diameter, m
    c0: float = 10.0         # elastic wave speed, m/s
    rho: float = 1060.0      # blood density, kg/m^3
    mu: float = 3.5e-3       # blood viscosity, Pa s
    dx: float = 1e-3         # ring length, m
    f0: float = 7.1          # heart rate, Hz
    pulse: float = 34.0      # pulse pressure, mmHg
    t_up: float = 0.030      # pulse upstroke, s
    t_down: float = 0.035    # pulse decay constant, s
    series: bool = False     # True: R and L in series
    Emax: float = 160.0      # full muscle pressure, mmHg
    jump: float = 1.2        # flow-jump scale, units of Q0
    k: float = 2.0           # self-excitation strength
    v_on: float = 0.5        # half-activation of trigger
    v_off: float = 0.4       # half-inactivation
    tau_s: float = 0.015     # memory of recent flow, s
    tau_v: float = 0.004     # trigger, s
    tau_h: float = 0.025     # readiness (inactivation), s
    tau_e: float = 0.010     # contraction, s


# --------------------------------------------------------------
def poiseuille(p):
    """Physical (series) R, L and C per metre, SI units."""
    A = np.pi * p.d**2 / 4
    return (8 * np.pi * p.mu / A**2, p.rho / A,
            A / (p.rho * p.c0**2))


# --------------------------------------------------------------
def parallel_pair(p):
    """Parallel R, L per metre equal to the series pair at f0."""
    R, L, _ = poiseuille(p)
    q = 2 * np.pi * p.f0 * L / R
    return R * (1 + q**2), L * (1 + 1 / q**2)


# --------------------------------------------------------------
def z_long(f, p):
    """Longitudinal impedance per metre at frequency f, SI."""
    R, L, _ = poiseuille(p)
    if p.series:
        return R + 2j * np.pi * f * L
    Rp, Lp = parallel_pair(p)
    return 1 / (1 / Rp + 1 / (2j * np.pi * f * Lp))


# --------------------------------------------------------------
def line(f, p):
    """Propagation constant (1/m) and wave impedance (SI)."""
    z = z_long(f, p)
    y = 2j * np.pi * f * poiseuille(p)[2]
    return np.sqrt(z * y), np.sqrt(z / y)


# --------------------------------------------------------------
def load(p):
    """Far-end resistor |Z0|, mmHg s/uL: the artery beyond."""
    return abs(line(p.f0, p)[1]) * UL / MMHG


# --------------------------------------------------------------
def flow_scale(p):
    """Q0: flow of the full pulse into a long artery, uL/s."""
    return p.pulse / load(p)


# --------------------------------------------------------------
def pulse_wave(t, p):
    """Arterial pulse above diastolic pressure, mmHg."""
    ph, rest = t % (1 / p.f0), 1 / p.f0 - p.t_up
    if ph < p.t_up:
        return p.pulse * np.sin(np.pi * ph / 2 / p.t_up)**2
    end = np.exp(-rest / p.t_down)
    fall = np.exp(-(ph - p.t_up) / p.t_down)
    return p.pulse * (fall - end) / (1 - end)


# --------------------------------------------------------------
def monostable(Q, s, v, h, e, g, Q0, p):
    """Muscle trigger: time derivatives of s, v, h, e.

    g is the involvement: 0 silent, 1 full.
    """
    jump = np.maximum(Q - s, 0) / (p.jump * Q0)
    fire = g * h * v**4 / (v**4 + p.v_on**4)
    ready = 1 / (1 + (v / p.v_off)**4)
    return ((Q - s) / p.tau_s,
            (jump + p.k * fire - v) / p.tau_v,
            (ready - h) / p.tau_h,
            (fire - e) / p.tau_e)


# --------------------------------------------------------------
def ring_elements(p):
    """Per ring: 1/R parallel, R series, L, C (mmHg, uL, s)."""
    unit = p.dx * UL / MMHG
    C = poiseuille(p)[2] * p.dx * MMHG / UL
    if p.series:
        R, L, _ = poiseuille(p)
        return 0.0, R * unit, L * unit, C
    R, L = parallel_pair(p)
    return 1 / (R * unit), 0.0, L * unit, C


# --------------------------------------------------------------
def circuit(P_in, x, I, e, p):
    """Ring pressures, drops along the rings, ring flows."""
    G, _, _, C = ring_elements(p)
    P = x / C + p.Emax * e
    dP = np.concatenate(([P_in], P[:-1])) - P
    return P, dP, I + G * dP


# --------------------------------------------------------------
def rhs(t, y, g, Q0, p):
    """Kirchhoff's laws plus the monostable, for every ring."""
    x, I, s, v, h, e = y.reshape(-1, 6).T
    P, dP, Q = circuit(pulse_wave(t, p), x, I, e, p)
    _, Rs, L, _ = ring_elements(p)
    out = np.append(Q[1:], P[-1] * Q0 / p.pulse)
    mono = monostable(Q, s, v, h, e, g, Q0, p)
    return np.stack([Q - out, (dP - Rs * I) / L, *mono],
                    axis=1).ravel()


# --------------------------------------------------------------
def simulate(p, g, N=1, beats=10):
    """Run N rings for some beats; g is one value or per ring.

    Returns time x ring arrays for KEYS, "P" (mmHg), "Q"
    (uL/s) and "area" (% change of lumen area), plus "t" (s)
    and the inlet pressure "P_in" (time x 1).
    """
    g = np.broadcast_to(np.asarray(g, float), (N,))
    T = beats / p.f0
    band = dict(lband=11, uband=11) if N > 1 else {}
    sol = solve_ivp(rhs, (0, T), np.tile(REST, N), "LSODA",
                    t_eval=np.arange(0, T, DT_OUT), rtol=1e-6,
                    atol=1e-7, max_step=2e-3, **band,
                    args=(g, flow_scale(p), p))
    y = sol.y.T.reshape(-1, N, 6)
    r = dict(zip(KEYS, np.moveaxis(y, 2, 0)), t=sol.t)
    r["P_in"] = np.array([[pulse_wave(t, p)] for t in sol.t])
    rows = [circuit(pin[0], x, I, e, p) for pin, x, I, e in
            zip(r["P_in"], r["x"], r["I"], r["e"])]
    r["P"] = np.array([row[0] for row in rows])
    r["Q"] = np.array([row[2] for row in rows])
    rest = np.pi * p.d**2 / 4 * p.dx / UL
    r["area"] = 100 * r["x"] / rest
    return r
