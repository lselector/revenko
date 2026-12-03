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
