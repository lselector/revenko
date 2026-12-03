"""
Blood vessel with electrical activity, blood flow and
mechanoreceptors (model and solver, no plotting).

Extends vessel_1 (1-D smooth-muscle cable, Morris-Lecar
membrane, Ca-driven contraction) with:
  - blood flow along the vessel as a 1-D transmission line
    with inertance (blood inertia), resistance and
    compliance, all depending on the local diameter;
  - a flow (shear) mechanoreceptor on the endothelium that
    opens a hyperpolarising K+ conductance (flow-mediated
    dilation, NO/EDH-like);
  - a stretch mechanoreceptor that senses diameter
    expansion and opens a depolarising cation conductance
    (myogenic, Bayliss-like response).

State per node: V, w, c, a (as vessel_1), s (stretch
receptor activation), f (flow receptor activation).
Pressure P lives on nodes, flow Q on faces between nodes.

Usage:
  from vessel_model import PRM, simulate
  p = dict(PRM, gs=0.0)          # stretch receptor off
  x, rec, state = simulate(20.0, 60.0, drive, p_in, p)
  rec["d"]                      # diameter, time x space

Created: 2026-12-02
Last updated: 2026-12-02
"""
import numpy as np
from scipy.linalg import solve_banded

DX, DT = 0.1, 0.02
FIELDS = ("V", "c", "a", "s", "f", "d", "P", "Q", "tau")
PRM = dict(
    # membrane (Morris-Lecar, as in vessel_1)
    Cm=20.0, gCa=4.0, gK=8.0, gL=2.0, gKCa=0.5,
    ECa=120.0, EK=-84.0, EL=-60.0,
    V1=-1.2, V2=18.0, V3=12.0, V4=17.4, phi=0.067,
    TS=10.0, D=1.0,
    # calcium and contraction
    alpha=0.001, kc=0.012, Kc=0.5, tau_a=1.0, Ka=3.0,
    amax=0.35,
    # passive wall: d = (1 - amax*a)*(1 + kp*(P - Pref))
    kp=0.002, Pref=60.0,
    # hydraulics per mm of vessel at d = 1 (mmHg, s, flow u.)
    r0=0.5, l0=0.05, c0=2e-5, Rout=40.0, Pv=10.0,
    # stretch receptor: senses diameter d
    gs=2.0, Es=0.0, s_half=0.95, s_k=0.03, tau_s=1.0,
    # flow receptor: senses wall shear Q/d^3
    gf=0.5, f_half=2.5, f_k=0.5, tau_f=5.0,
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
def diameter(a, P, p):
    """Diameter d/d0: active constriction times distension."""
    return (1 - p["amax"] * a) * (1 + p["kp"] * (P - p["Pref"]))


# --------------------------------------------------------------
def node_flow(Q):
    """Flow at nodes from flow on faces (ends copied)."""
    return np.concatenate(([Q[0]], 0.5 * (Q[1:] + Q[:-1]),
                           [Q[-1]]))


# --------------------------------------------------------------
def shear(Q, d):
    """Relative wall shear stress, Poiseuille: Q/d^3."""
    return node_flow(Q) / d**3


# --------------------------------------------------------------
def rhs(t, Y, drive, P, tau, p):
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
    s_inf = sigmoid(diameter(a, P, p), p["s_half"], p["s_k"])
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
def rk4(t, Y, h, drive, P, tau, p):
    """One RK4 step of the local equations (P, tau frozen)."""
    args = (drive, P, tau, p)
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
def hyd_step(P, Q, d, P_in, p):
    """Backward-Euler step of the flow line; returns P, Q.

    Per face: l dQ/dt = -dP/dx - r Q. Per node:
    c dP/dt = -dQ/dx. Inlet pressure fixed, outlet drains
    through Rout to Pv. Q is eliminated, leaving one
    tridiagonal system for P.
    """
    df = 0.5 * (d[1:] + d[:-1])
    rf, lf = p["r0"] / df**4, p["l0"] / df**2
    k = p["c0"] * d**2 * DX / DT
    beta = 1.0 / (DX * (lf / DT + rf))
    keep = beta * lf * DX / DT * Q
    ab = np.zeros((3, P.size))
    ab[0, 1:] = -beta
    ab[2, :-1] = -beta
    ab[1] = k
    ab[1, :-1] += beta
    ab[1, 1:] += beta
    b = k * P
    b[1:] += keep
    b[:-1] -= keep
    ab[1, -1] += 1.0 / p["Rout"]
    b[-1] += p["Pv"] / p["Rout"]
    ab[1, 0], ab[0, 1], b[0] = 1.0, 0.0, P_in
    Pn = solve_banded((1, 1), ab, b)
    return Pn, keep + beta * (Pn[:-1] - Pn[1:])


# --------------------------------------------------------------
def init_state(N, P0, p):
    """Resting state: no Ca, no flow, uniform pressure."""
    V0 = -60.0
    Y = np.array([np.full(N, V0), np.full(N, winf(V0, p)),
                  np.zeros(N), np.zeros(N),
                  np.zeros(N), np.zeros(N)])
    return Y, np.full(N, P0), np.zeros(N - 1)


# --------------------------------------------------------------
def record(rec, Y, P, Q, p):
    """Append one frame of observables to rec."""
    d = diameter(Y[3], P, p)
    frame = dict(V=Y[0], c=Y[2], a=Y[3], s=Y[4], f=Y[5], d=d,
                 P=P, Q=node_flow(Q), tau=shear(Q, d))
    for key in FIELDS:
        rec[key].append(frame[key].copy())


# --------------------------------------------------------------
def simulate(L, T, drive, p_in, p, every=10, state=None):
    """Integrate the coupled model.

    drive(t): autonomic current (scalar or per node).
    p_in(t): inlet pressure (mmHg). state: (Y, P, Q) to
    continue from. Returns x, dict of time x space arrays
    (plus "t"), and the final state.
    """
    N = int(round(L / DX)) + 1
    x = np.linspace(0, L, N)
    Y, P, Q = state if state else init_state(N, p_in(0), p)
    Y, P, Q = Y.copy(), P.copy(), Q.copy()
    r = p["D"] * DT / DX**2
    ab = cn_matrix(N, r)
    rec = {key: [] for key in FIELDS + ("t",)}
    for k in range(int(round(T / DT))):
        t = k * DT
        tau = shear(Q, diameter(Y[3], P, p))
        Y = rk4(t, Y, DT / 2, drive, P, tau, p)
        Y[0] = solve_banded((1, 1), ab, cn_rhs(Y[0], r))
        d = diameter(Y[3], P, p)
        P, Q = hyd_step(P, Q, d, p_in(t + DT), p)
        tau = shear(Q, diameter(Y[3], P, p))
        Y = rk4(t + DT / 2, Y, DT / 2, drive, P, tau, p)
        if k % every == 0:
            rec["t"].append(t + DT)
            record(rec, Y, P, Q, p)
    rec = {key: np.array(val) for key, val in rec.items()}
    return x, rec, (Y, P, Q)


# --------------------------------------------------------------
def upcross(v, ts, thr=0.0):
    """Interpolated times where v crosses thr upward."""
    i = np.where((v[:-1] < thr) & (v[1:] >= thr))[0]
    frac = (thr - v[i]) / (v[i + 1] - v[i])
    return ts[i] + frac * (ts[i + 1] - ts[i])
