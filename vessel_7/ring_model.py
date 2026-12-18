"""
Electrical model of an artery with a negative capacitance.

Each ring is a circuit (pressure = voltage, flow = current):
  - along the flow: R and L in series (friction, inertia);
  - to ground: the elastic wall C in series with the muscle
    pressure Pm, a source driven by the lumen pressure:
        x = C (P - Pm),  tau_w dPm/dt = G [P] - Pm
    G = G_max m^n h is the gain of the muscle and [P] the
    pulse pressure kept between 0 and P_max. For a steady G
    this is C in parallel with NC = -G C (Miller effect).
The gain G is gated like a sodium conductance:
  - m, activation: opened by a jump of flow (current);
  - h, inactivation: closed by high pressure (voltage) and
    after every opening. NC is therefore a monostable.
One ring is N = 1. A chain of N rings is an artery.

Volumes and flows are deviations from the diastolic state;
P is pressure above diastolic. Only the gate h sees the
full pressure, P_dia + P.
Units: mmHg, uL/s, uL, s. Ring state: x (extra volume), Q
(flow), s (recent mean flow), m, h, Pm (muscle pressure).

Usage:
  from ring_model import Params, simulate
  r = simulate(Params(), P_half=130)        # one ring
  r = simulate(Params(), P_half=20, N=200)  # artery
  r["P"], r["area"], r["NC"]    # time x ring: mmHg, % of
                                # lumen, |NC| / C = G

Created: 2026-12-18
Last updated: 2026-12-18
"""
from dataclasses import dataclass

import numpy as np
from scipy.integrate import solve_ivp

MMHG = 133.322               # Pa
UL = 1e-9                    # m^3
DT_OUT = 5e-4                # output step, s
KEYS = ("x", "Q", "s", "m", "h", "Pm")


# --------------------------------------------------------------
@dataclass(frozen=True)
class Params:
    """Rat femoral artery, blood, pulse and NC (fit.py)."""
    d: float = 0.5e-3        # lumen diameter, m
    c0: float = 10.0         # elastic wave speed, m/s
    rho: float = 1060.0      # blood density, kg/m^3
    mu: float = 3.5e-3       # blood viscosity, Pa s
    dx: float = 1e-3         # ring length, m
    f0: float = 7.1          # heart rate, Hz
    P_dia: float = 90.0      # diastolic pressure, mmHg
    pulse: float = 34.0      # pulse pressure, mmHg
    t_up: float = 0.030      # pulse upstroke, s
    t_down: float = 0.035    # pulse decay constant, s
    Q0: float = 27.2         # flow of a normal pulse, uL/s
    P_ref: float = 90.0      # diastolic pressure where unit = Q0
    G_max: float = 23.5      # largest gain, |NC| / C
    n_m: int = 1             # G = G_max m^n_m h
    P_max: float = 50.0      # NC saturates above this, mmHg
    P_slope: float = 8.0     # steepness of h_inf, mmHg
    J_half: float = 0.365    # half-activation, units of Q0
    J_slope: float = 0.05    # steepness of m_inf
    k: float = 1.0           # self-excitation of m
    tau_s: float = 0.010     # memory of recent flow, s
    tau_m: float = 0.005     # activation, s
    tau_h: float = 0.170     # inactivation and recovery, s
    tau_w: float = 0.015     # wall follows the muscle, s


# --------------------------------------------------------------
def poiseuille(p):
    """R, L and C of the artery per metre, SI units."""
    A = np.pi * p.d**2 / 4
    return (8 * np.pi * p.mu / A**2, p.rho / A,
            A / (p.rho * p.c0**2))


# --------------------------------------------------------------
def line(f, p, G=0.0):
    """Propagation constant (1/m), impedance (SI) at gain G."""
    R, L, C = poiseuille(p)
    jw = 2j * np.pi * f
    z = R + jw * L
    y = jw * C * (1 - G / (1 + jw * p.tau_w))
    return np.sqrt(z * y), np.sqrt(z / y)


# --------------------------------------------------------------
def load(p):
    """Far-end resistor |Z0|, mmHg s/uL: the artery beyond."""
    return abs(line(p.f0, p)[1]) * UL / MMHG


# --------------------------------------------------------------
def ring_elements(p):
    """R, L and C of one ring in mmHg, uL, s."""
    R, L, C = poiseuille(p)
    unit = p.dx * UL / MMHG
    return R * unit, L * unit, C * p.dx * MMHG / UL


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
def boltzmann(u):
    """Sigmoid of the Hodgkin-Huxley gates, 0 to 1."""
    return 1 / (1 + np.exp(-np.clip(u, -60, 60)))


# --------------------------------------------------------------
def h_inf(P_abs, P_half, p):
    """Share of NC available at a steady pressure."""
    return boltzmann((P_half - P_abs) / p.P_slope)


# --------------------------------------------------------------
def m_inf(J, p):
    """Steady activation by a relative flow jump J."""
    return boltzmann((J - p.J_half) / p.J_slope)


# --------------------------------------------------------------
def gain(m, h, p):
    """G = |NC| / C from the two gates."""
    return p.G_max * m**p.n_m * h


# --------------------------------------------------------------
def gates(Q, P_abs, s, m, h, P_half, p):
    """Time derivatives of s, m, h: the monostable.

    The flow jump is read relative to the resting flow, which
    scales with diastolic pressure (Q0 at P_ref).
    """
    jump = np.maximum(Q - s, 0) / (p.Q0 * p.P_dia / p.P_ref)
    loop = p.k * gain(m, h, p) / p.G_max
    return ((Q - s) / p.tau_s,
            (m_inf(jump + loop, p) - m) / p.tau_m,
            (h_inf(P_abs, P_half, p) * (1 - m) - h) / p.tau_h)


# --------------------------------------------------------------
def rhs(t, y, P_half, p):
    """Kirchhoff's laws plus the gates, for every ring."""
    x, Q, s, m, h, Pm = y.reshape(-1, 6).T
    R, L, C = ring_elements(p)
    P = x / C + Pm
    drop = np.concatenate(([pulse_wave(t, p)], P[:-1])) - P
    out = np.append(Q[1:], P[-1] / load(p))
    G = gain(m, h, p)
    dPm = (G * np.clip(P, 0, p.P_max) - Pm) / p.tau_w
    g = gates(Q, p.P_dia + P, s, m, h, P_half, p)
    return np.stack([Q - out, (drop - R * Q) / L, *g, dPm],
                    axis=1).ravel()


# --------------------------------------------------------------
def simulate(p, P_half, N=1, beats=10):
    """Run N rings; P_half (mmHg) is one value or per ring.

    P_half is the pressure at which half of NC is
    inactivated. Returns time x ring arrays for KEYS, "P"
    (mmHg), "area" (% change of lumen), "NC" (|NC| / C = G),
    plus "t" (s) and the inlet "P_in" (time x 1).
    """
    P_half = np.broadcast_to(np.asarray(P_half, float), (N,))
    y0 = np.zeros((N, 6))
    y0[:, 4] = h_inf(p.P_dia, P_half, p)
    T = beats / p.f0
    band = dict(lband=11, uband=11) if N > 1 else {}
    sol = solve_ivp(rhs, (0, T), y0.ravel(), "LSODA",
                    t_eval=np.arange(0, T, DT_OUT), rtol=1e-6,
                    atol=1e-8, max_step=2e-3, **band,
                    args=(P_half, p))
    if not sol.success:
        raise RuntimeError(sol.message)
    y = sol.y.T.reshape(-1, N, 6)
    r = dict(zip(KEYS, np.moveaxis(y, 2, 0)), t=sol.t)
    r["P_in"] = np.array([[pulse_wave(t, p)] for t in sol.t])
    r["P"] = r["x"] / ring_elements(p)[2] + r["Pm"]
    r["NC"] = gain(r["m"], r["h"], p)
    rest = np.pi * p.d**2 / 4 * p.dx / UL
    r["area"] = 100 * r["x"] / rest
    return r
