# Vessel 3: tube law, SI units and a verified blood solver

## What changed from vessel_2

Vessel 3 keeps the vessel_2 model (Morris-Lecar membrane, calcium,
contraction, stretch and flow receptors) and rebuilds the blood part
after a review of two other AI-generated versions of the model. The
changes:

- **Area is the hydraulic state, linked to pressure by a tube law.**
  P = K·(A/A_u − 1), with the unstressed area A_u = A₀·(1 − 0.35a)².
  Muscle tone sets the size of the relaxed vessel, and pressure
  inflates it from there. One wall stiffness K replaces vessel_2's two
  unrelated constants (compliance `c0` and distensibility `kp`), and
  the diameter now follows the blood volume in the segment. Blood
  volume is conserved exactly.
- **Real units.** Blood density ρ = 1060 kg/m³, viscosity
  μ = 3.5 mPa·s, relaxed diameter d₀ = 3 mm, K = 40 kPa. Pressure is in
  Pa (shown in mmHg), flow in mL/s, shear stress in Pa.
- **A more accurate blood step.** A θ-method with θ = 0.55, close to
  Crank-Nicolson, replaces backward Euler. At the production time step
  it cuts the error in the heart-beat flow amplitude from 3.5% to 0.5%.
- **Two checks run with every case.** Case 1 compares blood inertia
  with the exact resistor-inductor (RL) formula, and every run reports
  how much blood volume the solver lost or gained.

## Files

- `vessel_model.py`: the model and solver, no plotting.
- `run_cases.py`: runs the four cases, prints numbers, saves figures.
- `run.log`: the printed numbers from the last run.
- `case1_inertia.png` to `case4_conduction.png`: the figures.
- `model_diagram.svg`: the equivalent-circuit diagram.

Run it with:

```
python run_cases.py > run.log
```

## Model

### Circuit diagram

![Equivalent circuit of the model](model_diagram.svg)

The diagram is the vessel_2 circuit with the blood part relabelled.
Resistance and inductance per section depend on the local area A. The
shunt capacitor is now the wall compliance from the tube law,
dA/dP = A_u/K, which depends on muscle tone. The wall box shows the
tube law that links blood volume, tone and pressure.

### Membrane, calcium and receptors

These are unchanged from vessel_2. See `../vessel_2/vessel_model.md`.
In short:

- Cm·∂V/∂t = −I_Ca − I_K − I_KCa − I_L − I_s − I_f + I_aut + I_stim + Cm·D·∂²V/∂x²
- I_s = g_s·s·(V − 0 mV): stretch-activated cation current.
- I_f = g_f·f·(V − E_K): shear-activated K⁺ current.
- Calcium drives activation a with Kₐ = 3, τₐ = 1 s.

Two receptor parameters moved with the units:

- The stretch receptor senses the relative diameter d/d₀ with
  half-activation at 1.035 and slope 0.033. Under 100 mmHg a relaxed
  vessel sits at d/d₀ = 1.15, so the set point is in the toned range.
- The flow receptor senses the Poiseuille wall shear stress
  τ_w = 4μ|Q|/(πr³), with half-activation at 2.0 Pa and slope 0.4 Pa.
  Resting shear in this vessel is about 1.5 Pa, in the normal arterial
  range of 1 to 2 Pa.

### Blood flow

On each face between grid nodes, momentum is:

- (ρ/A)·∂Q/∂t = −∂P/∂x − (8πμ/A²)·Q

ρ/A is the inertance (the hydraulic inductance), and 8πμ/A² is the
Poiseuille resistance, both per unit length. At each node, mass
conservation is:

- ∂A/∂t = −∂Q/∂x

and the tube law closes the system:

- P = K·(A/A_u − 1), A_u = A₀·(1 − 0.35a)²

When the muscle contracts, A_u shrinks. At the same blood volume the
pressure rises, blood is pushed out, and the lumen narrows. The
contraction is no longer applied to the diameter directly. It acts
through the blood.

The inlet pressure is given. The outlet drains through a downstream
resistance R_out = 10¹⁰ Pa·s/m³ into venous pressure P_v = 10 mmHg.
That gives a resting flow of 1.2 mL/s at 100 mmHg. For the inertia
check in Case 1, setting R_out = 0 fixes the outlet pressure instead.

The time constant of blood inertia is L/R = ρA/(8πμ), which is
0.11 s in this vessel at 100 mmHg. This is a 3 mm artery, and it is
the reason the model uses one: in small arterioles inertia is
negligible (well under 1 ms).

### Parameters

| Group | Values |
|---|---|
| Blood | ρ = 1060 kg/m³, μ = 3.5 mPa·s |
| Wall | d₀ = 3 mm, K = 40 kPa, maximal constriction 35% of d₀ |
| Ends | R_out = 1·10¹⁰ Pa·s/m³, P_v = 10 mmHg |
| Stretch receptor | g_s = 2, half 1.035·d₀, slope 0.033, τ_s = 1 s |
| Flow receptor | g_f = 0.5, half 2.0 Pa, slope 0.4 Pa, τ_f = 5 s |
| Numerics | dx = 0.1 mm, dt = 0.02 s, θ = 0.55 |

## Numerical methods

Each time step runs four stages:

1. **Reaction, half step.** RK4 on V, w, c, a, s, f at every node,
   with area and shear held fixed.
2. **Electrical coupling, full step.** Crank-Nicolson on the voltage
   diffusion term, sealed ends.
3. **Blood, full step.** θ-method (θ = 0.55) on the momentum and mass
   equations, with the tube law evaluated at the new tone. The momentum
   equation is solved for the new flow on each face and substituted
   into the mass balance. That leaves one tridiagonal system for the
   new areas, solved with `solve_banded`, after which the new flows
   follow directly. Coefficients are taken at the start of the step.
4. **Reaction, half step** again.

θ = 0.5 would be exact Crank-Nicolson. A slightly larger θ damps the
very fast pressure waves (a pulse crosses 20 mm in about 3 ms), which
the 20 ms step cannot resolve and which pure Crank-Nicolson would
leave ringing. The slow dynamics, including inertia, keep their
accuracy.

**Mass check.** The solver tracks the blood volume in the vessel and
the volume that entered and left through the ends. The relative
mismatch is printed for every run. It stays below 1.2·10⁻⁷ over 240 s
runs, which is round-off.

## Results

The vessel is 20 mm long in all cases. Traces are at the middle,
x = 10 mm. Numbers come from `run.log`.

### Case 1: blood inertia against the exact result

![Case 1: blood inertia](case1_inertia.png)

The vessel is passive: no spikes, both receptors off, fixed pressure at
both ends. The pressure difference across it oscillates around 20 Pa.
For a short vessel this is an RL circuit, and the flow amplitude
relative to the inertia-free case must be 1/√(1 + (ωτ)²), with a phase
lag of atan(ωτ). Each frequency runs twice, once with blood density
and once with ρ = 0, at dt = 2 ms.

| Frequency | Amplitude ratio, sim | Exact | Lag, sim | Exact |
|---|---|---|---|---|
| 0.25 Hz | 0.986 | 0.985 | −10.1° | −10.0° |
| 0.5 Hz | 0.942 | 0.942 | −19.7° | −19.6° |
| 1 Hz | 0.814 | 0.814 | −35.5° | −35.5° |
| 2 Hz | 0.574 | 0.574 | −54.9° | −55.0° |
| 4 Hz | 0.330 | 0.331 | −70.6° | −70.7° |
| 8 Hz | 0.172 | 0.173 | −79.8° | −80.1° |

The match is within 0.5° and 0.001 everywhere. The left panel shows the
same thing in time: after a step in pressure difference, flow without
inertia jumps at once, while flow with inertia rises over about
0.1 s.

The same test at the production step (dt = 0.02 s, 1.2 Hz, 72 beats
per minute) compares the two time schemes:

- θ = 0.55: amplitude ratio 0.756 against 0.760 exact, lag −40.4°
  against −40.6°.
- θ = 1 (backward Euler, as in vessel_2): 0.733 and −38.7°.

### Case 2: stretch receptor and the myogenic response

![Case 2: stretch receptor](case2_stretch.png)

The inlet pressure steps 60, 100, 140 and back to 60 mmHg, 60 s each,
at drive 50. The flow receptor is off. The grey line is the same
vessel with the stretch receptor off as well.

| Inlet P | d, receptor off | d, receptor on | spikes/min, on |
|---|---|---|---|
| 60 mmHg | 3.210 mm | 2.986 mm | 0 |
| 100 mmHg | 3.384 mm | 2.783 mm | 3.0 |
| 140 mmHg | 3.549 mm | 2.834 mm | 3.0 |
| 60 mmHg again | 3.210 mm | 2.985 mm | 0 |

The passive vessel widens with every pressure step. With the receptor,
the vessel at 100 and 140 mmHg ends up narrower than at 60 mmHg: the
myogenic response. Above 60 mmHg the stretch-driven rhythm of vessel_2
appears again, with the diameter swinging between about 2.5 and
3.1 mm. The period shortens from about 21 s at 100 mmHg to about 17 s
at 140 mmHg. When pressure returns to 60 mmHg the rhythm stops and the
vessel settles where it started.

### Case 3: flow receptor and flow-mediated dilation

![Case 3: flow receptor](case3_flow.png)

The inlet pressure stays at 100 mmHg and drive at 50. R_out drops from
1·10¹⁰ to 3.75·10⁹ Pa·s/m³ for 90 s, then returns, which raises flow
from 1.2 to 3.2 mL/s. The grey line has the flow receptor off.

| R_out (Pa·s/m³) | flow | d, receptor on | d, off | spikes/min, off |
|---|---|---|---|---|
| 1·10¹⁰ | 1.20 mL/s | 3.056 mm | 2.782 mm | 3.0 |
| 3.75·10⁹ | 3.18 mL/s | 3.161 mm | 2.820 mm | 2.6 |
| 1·10¹⁰ again | 1.20 mL/s | 3.055 mm | 2.811 mm | 3.4 |

With the receptor on, the vessel is quiet at rest. When flow rises,
shear goes from 1.5 to about 3.6 Pa, the cell hyperpolarises by about
2 mV and the vessel dilates by 3.4%. It returns to its resting size
when flow drops.

With the receptor off, the vessel keeps the stretch-driven vasomotion
throughout, whatever the flow. During each constriction the shear
stress peaks at 7.5 Pa under high flow, five times the resting value.
So the flow receptor does two things here: it stops the rhythm and
holds shear near its set point.

Flow is the same with and without the receptor. The 20 mm segment is a
tiny part of the total resistance, so R_out sets the flow. The short
spikes in flow at the two R_out steps are the blood stored in the
distended wall filling or emptying, against inertia.

### Case 4: conducted constriction with blood flow

![Case 4: conducted constriction](case4_conduction.png)

Inlet pressure 100 mmHg, drive 55, both receptors on, a 0.5 s pulse at
the centre.

- The spike travels both ways at 1.78 mm/s, and the diameter falls
  from 3.03 to 2.51 mm.
- Flow barely changes: from 1.196 to a minimum of 1.190 mL/s, under
  1%. Pressure along the vessel moves by less than 1 mmHg. A 3 mm
  artery 20 mm long carries little of the total resistance, so even a
  17% constriction hardly affects flow. In vessel_2, where the segment
  carried a quarter of the resistance, the same constriction cut flow
  by 22%.
- Shear rises strongly anyway, from 1.5 to 2.7 Pa, because it scales
  as 1/r³ at fixed flow. The flow receptor reacts (f rises from 0.27
  to 0.59) and helps the vessel relax.
- The stretch receptor switches off during the constriction and then
  overshoots. Stretch and diameter ring with a period of about 13 s
  and fade, as in vessel_2. This time no second spike starts.

## Limitations

- The membrane and receptor parameters are still phenomenological. The
  blood and wall now have physical values, but the receptor set points
  were tuned to give visible effects.
- The tube law is linear in area. Real arteries stiffen at large
  strain, and their walls are viscoelastic. Both are left out.
- Muscle tone changes the unstressed area directly. A force balance on
  the wall (Laplace's law), where high pressure can overpower the
  muscle, is left out.
- Because the segment is a conduit artery, its own constriction
  changes flow very little. To study how constriction controls flow,
  use a smaller vessel or put several segments in series. Inertia
  then matters much less.
- I_KCa is still saturated, as noted in vessel_1.

## Tuning

All parameters live in `PRM` in `vessel_model.py`. Override them per
run with `dict(PRM, name=value)`:

- `rho`, `mu`, `d0`, `K`: blood and wall. `rho=0` removes inertia.
- `Rout`, `Pv`: outlet. `Rout=0` fixes the outlet pressure at `Pv`.
- `theta`: time weighting of the blood step (0.5 to 1).
- `gs`, `s_half`, `s_k`, `tau_s`: stretch receptor.
- `gf`, `f_half`, `f_k`, `tau_f`: flow receptor.
- `Ka`, `amax`: calcium sensitivity and maximal constriction.

## Code: vessel_model.py

The full model and solver. The cases and figures are in `run_cases.py`.

```python
"""
Blood vessel with electrical activity, blood flow and two
mechanoreceptors, in SI units (model and solver only).

Changes from vessel_2:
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

## Literature

1. [https://pmc.ncbi.nlm.nih.gov/articles/PMC1576043/](https://pmc.ncbi.nlm.nih.gov/articles/PMC1576043/) (Vasomotion: cellular background for the oscillator and for the synchronization of smooth muscle cells)
2. [https://pmc.ncbi.nlm.nih.gov/articles/PMC11918294/](https://pmc.ncbi.nlm.nih.gov/articles/PMC11918294/) (The conducted vasomotor response and the principles of electrical communication)
3. [https://journals.physiology.org/doi/full/10.1152/ajpheart.00727.2006](https://journals.physiology.org/doi/full/10.1152/ajpheart.00727.2006) (A model of smooth muscle cell synchronization in the arterial wall)
4. [https://pubmed.ncbi.nlm.nih.gov/10519972/](https://pubmed.ncbi.nlm.nih.gov/10519972/) (Conducted vasomotor responses in arterioles)
5. [https://www.annualreviews.org/doi/10.1146/annurev-pharmtox-010617-052623](https://www.annualreviews.org/doi/10.1146/annurev-pharmtox-010617-052623) (The Conducted Vasomotor Response: Function, Biophysical Basis, and Pharmacological Control)
6. [https://pubmed.ncbi.nlm.nih.gov/37410448/](https://pubmed.ncbi.nlm.nih.gov/37410448/) (The conducted vasomotor response and the principles of electrical communication, PubMed entry)
7. [https://journals.physiology.org/doi/abs/10.1152/physrev.00035.2022](https://journals.physiology.org/doi/abs/10.1152/physrev.00035.2022) (The conducted vasomotor response and the principles of electrical communication, Physiological Reviews)
8. [https://www.ahajournals.org/doi/10.1161/hh0801.089603](https://www.ahajournals.org/doi/10.1161/hh0801.089603) (Hypothesis for the Initiation of Vasomotion)
9. [https://pmc.ncbi.nlm.nih.gov/articles/PMC13198173/](https://pmc.ncbi.nlm.nih.gov/articles/PMC13198173/) (The Cellular and Biophysical Origins of Microvascular Vasomotion)
10. [https://www.nature.com/articles/s42003-024-06010-1](https://www.nature.com/articles/s42003-024-06010-1) (Ca2+ oscillation in vascular smooth muscle cells control myogenic spontaneous vasomotion)
11. [https://www.ahajournals.org/doi/10.1161/01.res.79.4.631](https://www.ahajournals.org/doi/10.1161/01.res.79.4.631) (Gap Junctions in Vascular Tissues)
12. [https://onlinelibrary.wiley.com/doi/abs/10.1046/j.1365-201x.1999.00582.x](https://onlinelibrary.wiley.com/doi/abs/10.1046/j.1365-201x.1999.00582.x) (Conducted vasomotor responses in arterioles: characteristics, mechanisms and physiological significance)
