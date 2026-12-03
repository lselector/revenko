"""
Propagation and slow rhythm along a blood-vessel wall.

Models the vessel as a 1-D cable of smooth-muscle cells
coupled by gap junctions. State per node:
  V  membrane potential (mV)
  w  K+ gate (Morris-Lecar, type-I excitability)
  c  cytosolic Ca (a.u.)
  a  contractile activation (0..1), diameter = d0*(1-0.35*a)

Equations (TS = 10 maps one model ms to 0.1 s):
  Cm dV/dt = -I_Ca - I_K - I_KCa - I_L + I_aut + I_stim
             + Cm*D d2V/dx2
  dw/dt = TS*phi*(w_inf - w)/tau_w
  dc/dt = TS*(-alpha*I_Ca - kc*c)
  da/dt = (c^2/(c^2 + Ka^2) - a)/tau_a
I_KCa = gKCa*c^2/(c^2 + Kc^2)*(V - EK) is the Ca-activated
K+ current. I_aut is the tonic autonomic current
(sympathetic > 0, parasympathetic/NO < 0).

Numerics: Strang splitting. RK4 reaction for dt/2,
Crank-Nicolson diffusion for dt (tridiagonal, sealed ends),
RK4 reaction for dt/2. dx = 0.1 mm, dt = 0.02 s.

Runs four cases, prints summary numbers and saves
case1..case4 PNG figures next to this script.

Usage:
  python vessel_model.py
  python vessel_model.py > run.log

Created: 2026-12-02
Last updated: 2026-12-02
"""
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.linalg import solve_banded

OUT = Path(__file__).parent
DX, DT = 0.1, 0.02
TS = 10.0
P = dict(
    Cm=20.0, gCa=4.0, gK=8.0, gL=2.0, gKCa=0.5,
    ECa=120.0, EK=-84.0, EL=-60.0,
    V1=-1.2, V2=18.0, V3=12.0, V4=17.4, phi=0.067,
    alpha=0.001, kc=0.012, Kc=0.5, tau_a=1.0, Ka=0.6,
)
L2, T2 = 2.0, 280.0
SCHED = [
    (0, 40, 40.0, "weak tone (40)"),
    (40, 100, 70.0, "sympathetic (70)"),
    (100, 160, 130.0, "strong sympathetic (130)"),
    (160, 220, 20.0, "withdrawal (20)"),
    (220, 280, -20.0, "parasympathetic/NO (-20)"),
]


# --------------------------------------------------------------
def minf(V):
    """Open fraction of the L-type Ca channel."""
    return 0.5 * (1 + np.tanh((V - P["V1"]) / P["V2"]))


# --------------------------------------------------------------
def winf(V):
    """Steady-state K+ gate."""
    return 0.5 * (1 + np.tanh((V - P["V3"]) / P["V4"]))


# --------------------------------------------------------------
def tauw(V):
    """Relative time constant of the K+ gate."""
    return 1.0 / np.cosh((V - P["V3"]) / (2 * P["V4"]))


# --------------------------------------------------------------
def diam(a):
    """Relative diameter d/d0 from contractile activation."""
    return 1.0 - 0.35 * a


# --------------------------------------------------------------
def const(I):
    """Drive function that returns the constant I."""
    return lambda t: I


# --------------------------------------------------------------
def node(xp):
    """Grid index of position xp (mm)."""
    return int(xp / DX)


# --------------------------------------------------------------
def rhs(t, Y, drive):
    """Right-hand side of the local (reaction) equations."""
    V, w, c, a = Y
    c2 = c * c
    ICa = P["gCa"] * minf(V) * (V - P["ECa"])
    IK = P["gK"] * w * (V - P["EK"])
    IKCa = P["gKCa"] * c2 / (c2 + P["Kc"]**2) * (V - P["EK"])
    IL = P["gL"] * (V - P["EL"])
    I_net = -ICa - IK - IKCa - IL + drive(t)
    return np.array([
        TS * I_net / P["Cm"],
        TS * P["phi"] * (winf(V) - w) / tauw(V),
        TS * (-P["alpha"] * ICa - P["kc"] * c),
        (c2 / (c2 + P["Ka"]**2) - a) / P["tau_a"],
    ])


# --------------------------------------------------------------
def rk4(t, Y, h, drive):
    """One classic RK4 step of the reaction equations."""
    k1 = rhs(t, Y, drive)
    k2 = rhs(t + h / 2, Y + h / 2 * k1, drive)
    k3 = rhs(t + h / 2, Y + h / 2 * k2, drive)
    k4 = rhs(t + h, Y + h * k3, drive)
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
def rest_state(N, V0=-60.0):
    """Uniform initial state: V0, gate at rest, no Ca."""
    return np.array([
        np.full(N, V0), np.full(N, winf(V0)),
        np.zeros(N), np.zeros(N),
    ])


# --------------------------------------------------------------
def simulate(drive, L, T, D, every=10, Y0=None):
    """Integrate the cable; return x, saved times, states."""
    N = int(round(L / DX)) + 1
    x = np.linspace(0, L, N)
    r = D * DT / DX**2
    ab = cn_matrix(N, r)
    Y = rest_state(N) if Y0 is None else Y0.copy()
    ts, out = [], []
    for k in range(int(round(T / DT))):
        t = k * DT
        Y = rk4(t, Y, DT / 2, drive)
        Y[0] = solve_banded((1, 1), ab, cn_rhs(Y[0], r))
        Y = rk4(t + DT / 2, Y, DT / 2, drive)
        if k % every == 0:
            ts.append(t + DT)
            out.append(Y.copy())
    return x, np.array(ts), np.array(out)


# --------------------------------------------------------------
def steady(I0, N, T=80.0):
    """Relax uncoupled nodes to the steady tone set by I0."""
    drive = const(I0)
    Y = rest_state(N)
    for k in range(int(T / DT)):
        Y = rk4(k * DT, Y, DT, drive)
    return Y


# --------------------------------------------------------------
def upcross(v, ts, thr=0.0):
    """Interpolated times where v crosses thr upward."""
    i = np.where((v[:-1] < thr) & (v[1:] >= thr))[0]
    frac = (thr - v[i]) / (v[i + 1] - v[i])
    return ts[i] + frac * (ts[i + 1] - ts[i])


# --------------------------------------------------------------
def local_rates(V, ts):
    """Mean spike rate (per min) at each node; 0 if < 2."""
    rates = np.zeros(V.shape[1])
    for i in range(V.shape[1]):
        isi = np.diff(upcross(V[:, i], ts))
        if isi.size:
            rates[i] = 60.0 / isi.mean()
    return rates


# --------------------------------------------------------------
def I_aut(t):
    """Stepped autonomic drive of Case 2."""
    for a, b, v, _ in SCHED:
        if a <= t < b:
            return v
    return SCHED[-1][2]


# --------------------------------------------------------------
def draw_map(ax, Z, ext, cmap, title):
    """Space-time map of Z (time x space) with colorbar."""
    im = ax.imshow(Z.T, origin="lower", aspect="auto",
                   extent=ext, cmap=cmap)
    plt.colorbar(im, ax=ax)
    ax.set_title(title)
    ax.set_xlabel("t (s)")
    ax.set_ylabel("x (mm)")


# --------------------------------------------------------------
def draw_traces(ax, t, Z, xs, ylabel, title, xlim=None):
    """Time traces of Z at positions xs (mm)."""
    for xp in xs:
        ax.plot(t, Z[:, node(xp)], label=f"x={xp} mm")
    if xlim:
        ax.set_xlim(*xlim)
    ax.set_xlabel("t (s)")
    ax.set_ylabel(ylabel)
    ax.set_title(title)
    ax.legend()
    ax.grid(alpha=.3)


# --------------------------------------------------------------
def save(fig, name):
    """Lay out, save next to the script and close."""
    fig.tight_layout()
    fig.savefig(OUT / name, dpi=130)
    plt.close(fig)


# --------------------------------------------------------------
def plot_case1(t, V, A, vel, L, T):
    """Figure for Case 1: maps and traces."""
    fig, ax = plt.subplots(2, 2, figsize=(13, 9))
    ext = [0, T, 0, L]
    xs = (10, 13, 15, 17, 19)
    draw_map(ax[0, 0], V, ext, "inferno",
             "Membrane potential V (mV)")
    draw_map(ax[0, 1], diam(A), ext, "viridis_r",
             "Vessel diameter (relative)")
    draw_traces(ax[1, 0], t, V, xs, "V (mV)",
                "Voltage traces; conduction velocity"
                f" ~ {vel:.1f} mm/s")
    draw_traces(ax[1, 1], t, diam(A), xs, "diameter / d0",
                "Constriction follows the electrical wave")
    fig.suptitle("Case 1: conducted action potential and "
                 "constriction (stimulus at centre, t<0.5 s)")
    save(fig, "case1_conduction.png")


# --------------------------------------------------------------
def case1():
    """Case 1: conducted spike from a central stimulus."""
    L, T, I0 = 20.0, 40.0, 55.0
    N = int(round(L / DX)) + 1
    x = np.linspace(0, L, N)
    mask = np.abs(x - L / 2) <= 1.0

    # --------------------------------------
    def drive(t):
        """Tone plus a 0.5 s stimulus at the centre."""
        return I0 + (300.0 * mask if t < 0.5 else 0.0)

    x, t, U = simulate(drive, L, T, 1.0, Y0=steady(I0, N))
    V, A = U[:, 0, :], U[:, 3, :]
    ia, ib = node(13), node(17)
    ta = upcross(V[:, ia], t)[0]
    tb = upcross(V[:, ib], t)[0]
    vel = (x[ib] - x[ia]) / (tb - ta)
    print(f"CASE1 conduction velocity = {vel:.2f} mm/s; "
          f"peak V = {V.max():.1f} mV; "
          f"min diameter = {diam(A.max()):.3f} d0")
    plot_case1(t, V, A, vel, L, T)


# --------------------------------------------------------------
def plot_case2(t, V, C, A, rates):
    """Figure for Case 2: drive, V, Ca and diameter."""
    fig, ax = plt.subplots(4, 1, figsize=(13, 11), sharex=True)
    starts = [s[0] for s in SCHED] + [T2]
    levels = [s[2] for s in SCHED] + [SCHED[-1][2]]
    ax[0].step(starts, levels, where="post", color="k")
    ax[0].set_ylabel("I_aut")
    ax[0].set_title("Case 2: autonomic drive")
    ax[1].plot(t, V, "b")
    ax[1].set_ylabel("V (mV)")
    ax[2].plot(t, C, "g")
    ax[2].set_ylabel("Ca (a.u.)")
    ax[3].plot(t, diam(A), "r")
    ax[3].set_ylabel("diameter / d0")
    ax[3].set_xlabel("t (s)")
    for a_ in ax:
        a_.grid(alpha=.3)
        for s in SCHED:
            a_.axvline(s[0], color="gray", ls=":")
    for s, rate in zip(SCHED, rates):
        ax[1].text(s[0] + 2, 25, f"{rate:.1f}/min", fontsize=9)
    save(fig, "case2_autonomic.png")


# --------------------------------------------------------------
def case2():
    """Case 2: uniform vessel under stepped autonomic drive."""
    _, t, U = simulate(I_aut, L2, T2, 1.0, every=25)
    V, C, A = U[:, 0, 10], U[:, 2, 10], U[:, 3, 10]
    sp = upcross(V, t)
    rates = []
    for a, b, _, name in SCHED:
        n = ((sp >= a) & (sp < b)).sum()
        rate = 60.0 * n / (b - a)
        rates.append(rate)
        print(f"CASE2 {name:28s} spikes={n:3d}  "
              f"rate={rate:5.2f} /min")
    plot_case2(t, V, C, A, rates)


# --------------------------------------------------------------
def plot_case3(t, V, A, per, L, T):
    """Figure for Case 3: maps and traces."""
    fig, ax = plt.subplots(2, 2, figsize=(13, 9))
    ext = [0, T, 0, L]
    draw_map(ax[0, 0], V, ext, "inferno", "V (mV)")
    draw_map(ax[0, 1], diam(A), ext, "viridis_r",
             "Diameter / d0: travelling constriction waves")
    draw_traces(ax[1, 0], t, V, (1, 5, 10, 15, 22), "V (mV)",
                "Delay of spikes with distance from pacemaker",
                xlim=(40, 70))
    draw_traces(ax[1, 1], t, diam(A), (1, 10, 22),
                "diameter / d0", "Diameter at three positions",
                xlim=(40, 100))
    fig.suptitle("Case 3: pacemaker zone (x<3 mm, I=110) paces "
                 f"quiescent vessel (I=50); period {per:.1f} s")
    save(fig, "case3_pacemaker.png")


# --------------------------------------------------------------
def case3():
    """Case 3: pacemaker zone at one end of a quiet vessel."""
    L, T = 25.0, 100.0
    N = int(round(L / DX)) + 1
    x = np.linspace(0, L, N)
    Ix = np.where(x <= 3.0, 110.0, 50.0)
    Y0 = steady(Ix, N, 40.0)
    _, t, U = simulate(const(Ix), L, T, 1.0, Y0=Y0)
    V, A = U[:, 0, :], U[:, 3, :]
    s0, s1, s2 = (upcross(V[:, node(xp)], t)
                  for xp in (1, 15, 22))
    per = np.diff(s0).mean() if len(s0) > 2 else np.nan
    n = min(len(s1), len(s2))
    lags = [s2[i] - s1[i] for i in range(n) if s2[i] > s1[i]]
    vel = (22 - 15) / np.mean(lags[-3:])
    print(f"CASE3 pacemaker period = {per:.2f} s "
          f"({1/per:.3f} Hz, {60/per:.1f}/min); "
          f"wave speed ~ {vel:.2f} mm/s")
    plot_case3(t, V, A, per, L, T)


# --------------------------------------------------------------
def plot_case4(x, res, L, T):
    """Figure for Case 4: coupled (top) vs uncoupled."""
    fig, ax = plt.subplots(2, 3, figsize=(15, 8))
    ext = [0, T, 0, L]
    for j, D in enumerate((1.0, 0.0)):
        _, V, A, fr = res[D]
        draw_map(ax[j, 0], V, ext, "inferno",
                 f"V (mV), D={D} mm$^2$/s")
        draw_map(ax[j, 1], diam(A), ext, "viridis_r",
                 "diameter / d0")
        ax[j, 2].plot(x, fr, "b", label="measured rate")
        ax[j, 2].set_ylim(bottom=0)
        ax[j, 2].set_xlabel("x (mm)")
        ax[j, 2].set_ylabel("spikes / min")
        ax[j, 2].set_title("Local rhythm frequency")
        ax[j, 2].grid(alpha=.3)
    fig.suptitle("Case 4: intrinsic drive gradient 70 -> 130; "
                 "top: gap-junction coupled (entrained), "
                 "bottom: uncoupled")
    save(fig, "case4_coupling.png")


# --------------------------------------------------------------
def case4():
    """Case 4: drive gradient, coupled vs uncoupled."""
    L, T = 20.0, 120.0
    N = int(round(L / DX)) + 1
    x = np.linspace(0, L, N)
    Ix = 70.0 + 60.0 * x / L
    res = {}
    for D in (1.0, 0.0):
        Y0 = steady(Ix, N, 40.0)
        _, t, U = simulate(const(Ix), L, T, D, Y0=Y0)
        V = U[:, 0, :]
        fr = local_rates(V, t)
        res[D] = (t, V, U[:, 3, :], fr)
        print(f"CASE4 D={D}: rate min/max along vessel = "
              f"{fr.min():.2f} / {fr.max():.2f} per min")
    plot_case4(x, res, L, T)


# --------------------------------------------------------------
def main():
    """Run all four cases."""
    case1()
    case2()
    case3()
    case4()


# --------------------------------------------------------------
if __name__ == "__main__":
    main()
