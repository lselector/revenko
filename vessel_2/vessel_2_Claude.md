# Vessel 2: electrical activity, blood flow and mechanoreceptors

## What changed from vessel_1

Vessel 1 modelled only the vessel wall: a cable of smooth-muscle cells
that fire calcium spikes, conduct them through gap junctions and
constrict. Blood inside the vessel played no part.

Vessel 2 adds the blood and closes the loop between the blood and the
wall:

- **Blood flow along the vessel.** Pressure and flow are computed along
  the same 1-D grid as the membrane potential. The flow equation has a
  resistance term and an inductance term (blood inertia). Both depend
  on the local diameter, so a constriction changes how blood moves.
- **Flow mechanoreceptor.** It sits on the inner surface and senses
  wall shear stress from longitudinal flow. It opens a K⁺ conductance
  that hyperpolarises the muscle, so more flow means dilation
  (flow-mediated dilation).
- **Stretch mechanoreceptor.** It senses the expansion of the diameter
  under pressure. It opens a non-selective cation conductance that
  depolarises the muscle, so more pressure means constriction (the
  myogenic or Bayliss response).
- **Contraction no longer saturates.** Kₐ was raised from 0.6 to 3, as
  the vessel_1 notes suggested. Each spike now produces a visible
  constriction and relaxation instead of a fixed floor.

The loop now runs both ways. Electrical activity sets the diameter,
the diameter sets pressure and flow, and pressure and flow act back on
the electrical activity through the two receptors.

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

The diagram draws the model as two circuits with signal paths between
them.

- **A, blood.** Each 0.1 mm grid step is one ladder section. Pressure
  plays the role of voltage and flow the role of current. Viscous
  resistance r and blood inertia l sit in series along the vessel, and
  wall compliance c is a shunt capacitor to ground. All three depend
  on the local diameter d. The inlet is a pressure source P_in(t), and
  the outlet drains through R_out into venous pressure P_v.
- **B, couplings.** Pressure distends the wall. Calcium contracts it.
  The resulting diameter sets r, l and c of the blood line, and it is
  what the stretch receptor senses. Flow and diameter together give
  the shear that the flow receptor senses.
- **C, membrane.** One cell is the classic parallel-conductance
  circuit: membrane capacitance C_m, the autonomic current source
  I_aut, and six conductances, each in series with its reversal
  potential. The two receptor conductances g_s·s and g_f·f are
  the new branches. Gap-junction resistors R_gj connect each cell to
  its neighbours. In the continuous cable they become the coupling
  coefficient D.

### State variables

Each node of the cable (spacing 0.1 mm) has six variables:

- **V, w, c, a:** membrane potential, K⁺ gate, cytosolic calcium and
  contractile activation, exactly as in vessel_1.
- **s:** activation of the stretch receptor (0 to 1).
- **f:** activation of the flow receptor (0 to 1).

Blood pressure P is stored at the nodes and blood flow Q on the faces
between nodes.

### Membrane

The voltage equation from vessel_1 gets two new currents:

- Cm·∂V/∂t = −I_Ca − I_K − I_KCa − I_L − I_s − I_f + I_aut + I_stim
  + Cm·D·∂²V/∂x²
- I_s = g_s·s·(V − E_s), with E_s = 0 mV. This is a stretch-activated
  cation current. Below 0 mV it is inward and depolarises.
- I_f = g_f·f·(V − E_K). This stands for the endothelial signal (NO
  and endothelium-derived hyperpolarisation) triggered by shear. It
  pulls V toward E_K = −84 mV and hyperpolarises.

The rest of the membrane (Morris-Lecar Ca²⁺ and K⁺ channels, I_KCa,
time scale TS = 10) is unchanged. See `../vessel_1/vessel_model.md`.

### Vessel wall

The diameter combines active constriction and passive distension by
pressure:

- d/d₀ = (1 − 0.35·a)·(1 + k_p·(P − P_ref)), with k_p = 0.002 per
  mmHg and P_ref = 60 mmHg.

So 20 mmHg of extra pressure widens a relaxed vessel by 4%, and full
activation narrows it by 35%.

### Blood flow

Blood flow is a 1-D transmission line, the hydraulic version of the
electrical cable:

- Momentum (per face): l(d)·∂Q/∂t = −∂P/∂x − r(d)·Q
- Mass (per node): c(d)·∂P/∂t = −∂Q/∂x

The three coefficients per mm of vessel depend on the diameter:

- **Resistance** r = r₀/d⁴ (Poiseuille). Halving the diameter raises
  resistance sixteen times.
- **Inductance** l = l₀/d² (blood inertia, mass of blood over the
  cross-section). It resists changes of flow, so flow lags behind
  the pressure that drives it.
- **Compliance** c = c₀·d² (how much blood the wall stores when
  pressure rises).

At d = 1 the inertial time constant is l₀/r₀ = 0.1 s, which is in the
range of a small artery (ρr²/8μ gives 0.1 s for a radius of about
1.5 mm).

Boundary conditions: the inlet pressure P_in(t) is given. The outlet
drains through a downstream resistance R_out = 40 into venous pressure
P_v = 10 mmHg. R_out stands for the whole downstream vascular bed. Its
value makes the vessel itself carry about a quarter of the total
resistance at rest.

Units are mmHg for pressure and seconds for time. Flow is in relative
units (about 1 to 2 at rest), so only ratios of flow are meaningful.

### Mechanoreceptors

Both receptors follow their stimulus with first-order kinetics and a
sigmoid activation curve:

- **Stretch:** ∂s/∂t = (σ((d − 0.95)/0.03) − s)/τ_s, τ_s = 1 s.
  The stimulus is the total diameter d/d₀.
- **Flow:** ∂f/∂t = (σ((τ_w − 2.5)/0.5) − f)/τ_f, τ_f = 5 s.
  The stimulus is the wall shear τ_w = Q/d³, which is Poiseuille shear
  stress up to a constant.

σ is the logistic function. The flow receptor is slow (5 s), so it
averages over heart beats and follows mean flow. The stretch receptor
is faster (1 s) and partly follows each pulse.

The stretch receptor senses the total diameter, not only the part
caused by pressure. A wall cannot tell why it is stretched. This makes
the receptor a negative feedback on diameter: pressure widens the
vessel, the receptor depolarises it, the vessel constricts and the
stretch falls again. The flow receptor is a negative feedback too, but
on shear: constriction raises Q/d³, the receptor hyperpolarises and
the vessel widens.

## Numerical methods

Each time step (dt = 0.02 s) runs three operators in sequence:

1. **Reaction, half step.** RK4 on V, w, c, a, s, f at every node,
   with P and shear held fixed.
2. **Electrical coupling, full step.** Crank-Nicolson on the V
   diffusion term, one tridiagonal solve, sealed ends (as vessel_1).
3. **Blood flow, full step.** Backward Euler on the transmission line
   with the coefficients frozen at the current diameter. Q is
   eliminated from the momentum equation, which leaves one tridiagonal
   system for P, solved with `solve_banded`. Then Q is recovered.
4. **Reaction, half step** again.

Backward Euler is used for the blood because the hydraulic waves are
much faster than anything electrical. A pressure wave crosses a 20 mm
vessel in milliseconds. The implicit step stays stable at
dt = 0.02 s and damps those unresolved waves, while the slower inertial
lag (0.1 s and more) is kept. Case 1 records every step to resolve the
heart beat. The other cases save a frame every 0.2 s.

## Results

The vessel is 20 mm long in all cases. Traces are taken at the middle,
x = 10 mm. All numbers below come from `run.log`.

### Case 1: blood inertia under pulsatile pressure

![Case 1: blood inertia](case1_inertia.png)

The inlet pressure pulses between 60 and 100 mmHg at 1.2 Hz
(72 beats/min). The vessel is quiet (drive 30, no spikes), so only the
passive wall and the blood move. The same run is repeated with three
inertances: l₀ = 0 (no inertia), 0.05 (default) and 0.5 (ten times
more).

| l₀ | mean flow | pulse amplitude of flow | flow lags pressure | diameter pulse |
|---|---|---|---|---|
| 0 | 1.36 | 0.43 | about 0° | 0.035 |
| 0.05 | 1.36 | 0.42 | 8° | 0.035 |
| 0.5 | 1.36 | 0.22 | 55° | 0.026 |

Inertia leaves the mean flow alone and acts only on the pulse. More
inertia makes the flow pulse smaller and later, which is what blood
inertia does in real arteries. At the default value the effect is
small (8°), because most of the resistance lies downstream and the
vessel's own inertia is small next to it. In a large artery, where l₀
is larger, the lag grows toward the 55° of the last run.

The bottom panel shows how the two receptors see the pulse. The
stretch receptor follows each beat with a small ripple (0.54 to 0.63).
The flow receptor, with its 5 s time constant, averages the beats out
and reads only mean flow.

### Case 2: stretch receptor and the myogenic response

![Case 2: stretch receptor](case2_stretch.png)

The inlet pressure steps 60, 100, 140 and back to 60 mmHg, 60 s each,
at drive 45. The flow receptor is off to isolate the stretch receptor.
The grey line is the same vessel with the stretch receptor off too.

| Inlet P | d, receptor off | d, receptor on | spikes/min, on |
|---|---|---|---|
| 60 | 0.974 | 0.919 | 0 |
| 100 | 1.048 | 0.886 | 1.5 |
| 140 | 1.125 | 0.874 | 3.0 |
| 60 again | 0.974 | 0.919 | 0 |

Without the receptor the vessel is a passive tube: more pressure, wider
vessel. With the receptor the trend reverses. Higher pressure gives a
narrower vessel, which is the myogenic response that keeps flow to
tissues steady when blood pressure changes.

The receptor also starts vasomotion. At 60 mmHg the vessel is quiet.
At 100 and 140 mmHg it fires spikes and the diameter swings between
about 0.80 and 0.97. This rhythm is a mechanical loop, not a membrane
clock: stretch depolarises the cell, it fires and constricts, the
constriction removes the stretch (s drops to near 0), the cell
repolarises and relaxes, the wall is stretched again and the cycle
repeats. At 140 mmHg the period is about 15 s. When pressure returns to
60, the rhythm stops and the vessel returns to its starting state.

### Case 3: flow receptor and flow-mediated dilation

![Case 3: flow receptor](case3_flow.png)

The inlet pressure stays at 100 mmHg and drive at 45, with both
receptors present. The downstream resistance R_out drops from 40 to 15
for 90 s and then returns. This mimics the downstream tissue opening
up, for example in working muscle, and roughly doubles the flow. The
grey line has the flow receptor off.

| R_out | flow, on | d, on | flow, off | d, off | spikes/min, off |
|---|---|---|---|---|---|
| 40 | 1.71 | 0.946 | 1.52 | 0.863 | 3.0 |
| 15 | 3.40 | 0.967 | 3.16 | 0.930 | 0 |
| 40 again | 1.71 | 0.946 | 1.69 | 0.933 | 0 |

With the receptor on, the extra flow raises shear from 2.0 to about
3.8. The receptor hyperpolarises the cells by about 3 mV and the vessel
dilates from 0.946 to 0.967 d₀. With the receptor off, the vessel stays
narrower and carries about 7% less flow.

The receptor has a second effect at rest. Even at R_out = 40 it keeps
the vessel quiet. Without it, the same vessel shows vasomotion at
3 spikes/min with swings down to 0.75 d₀. So in this model shear
damps the stretch-driven rhythm of Case 2.

The run without the receptor also shows hysteresis. When R_out drops,
the pressure inside the vessel falls, the stretch falls and the
vasomotion stops. When R_out returns to 40, the vasomotion does not
come back within the next 90 s. The vessel settles at 0.933 d₀ instead
of oscillating. The same conditions allow two behaviours, and history
decides which one appears.

### Case 4: conducted constriction with blood flow

![Case 4: conducted constriction](case4_conduction.png)

The inlet pressure is a steady 100 mmHg, the drive is 55, both
receptors are on, and a 0.5 s pulse at the centre starts one spike.

- **Conduction.** The spike travels both ways at 1.68 mm/s (vessel_1:
  1.32 mm/s at the same drive). The stretch receptor holds the resting
  potential higher, near −30 mV, so cells reach threshold sooner.
- **Constriction and flow.** The diameter falls to 0.737 d₀ along the
  whole vessel. Resistance goes up, flow drops from 1.70 to 1.33
  (−22%), and the outlet pressure falls from 78 to 63 mmHg.
- **Shear rises even though flow falls.** Shear scales as Q/d³, so the
  narrower vessel has higher shear (up to 3.5) despite less flow. The
  flow receptor responds (f rises from 0.3 to 0.55) and helps the
  vessel relax.
- **Stretch receptor.** It switches off during the constriction
  (s near 0) and overshoots to 0.57 when the vessel relaxes at about
  17 s.
- **A second spike from mechanics alone.** At about 25 s a new spike
  starts at the inlet end, where pressure and stretch are highest. No
  stimulus caused it; the relaxation overshoot did. It travels about
  4 mm and dies out, leaving a local constriction to 0.74 d₀ with the
  highest shear of the run (3.78).
- **Damped ringing.** After that, s and diameter oscillate with a
  period of about 13 s and fade. This is the same stretch loop as in
  Case 2, here below the level that sustains it.

## Limitations

- The parameters are phenomenological, like in vessel_1. Flow is in
  relative units, and the receptor curves were tuned to give visible
  effects, not fitted to data.
- The shear receptor really sits on the endothelium and acts on muscle
  through NO, prostacyclin and myoendothelial gap junctions. Here it is
  a single K⁺ conductance on the muscle cell. The direct effect of NO
  on calcium sensitivity is left out.
- Pulsatile pressure is used only in Case 1. The other cases use steady
  pressure, so the slow electrical effects are not mixed with the
  1.2 Hz beat.
- The hydraulic line is short compared with the pulse wavelength, so it
  behaves almost like a lumped resistor plus inductor. Wave reflection
  and pulse-wave travel are not resolved.
- I_KCa is still saturated, as noted in vessel_1. The spontaneous
  membrane rhythm still comes from the Morris-Lecar membrane, while the
  new stretch-driven rhythm comes from the mechanical loop.

## Tuning

All parameters live in `PRM` in `vessel_model.py`. Override them per
run with `dict(PRM, name=value)`:

- `gs`, `s_half`, `s_k`, `tau_s`: strength, set point, steepness and
  speed of the stretch receptor. `gs=0` turns it off.
- `gf`, `f_half`, `f_k`, `tau_f`: the same for the flow receptor.
- `r0`, `l0`, `c0`: resistance, inertance and compliance per mm.
- `Rout`, `Pv`: downstream resistance and venous pressure.
- `kp`, `Pref`: passive distensibility of the wall.
- `Ka`, `amax`: calcium sensitivity and maximal strength of
  contraction.
