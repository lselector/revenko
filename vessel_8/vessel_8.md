# An artery with a negative capacitance: one gate for current, one for voltage

Version 8 of the vessel model, December 2026. Built to the
specification of S. V. Revenko, who proposed the negative capacitance
and the gates used here.

![Figure 1. Electrical circuit of the artery.](circuit_diagram.svg)

**Figure 1.** A: a short ring of the artery as an electrical circuit.
Voltage stands for blood pressure and current for blood flow. R and L
are in series along the flow. C is the elasticity of the wall. NC is a
negative capacitance and stands for the muscle. Its size is set by two
gates: m reads only the flow, h reads only the pressure. B: many such
rings in a row. C: how the muscle makes a negative capacitance. A
source of pressure that follows the lumen pressure with a gain G,
placed in series with the wall, acts as a capacitance −GC in parallel
with it.

## 1. Summary

Revenko asked for the gates of version 7 to be rebuilt as a full
analog of Hodgkin and Huxley, with one change: **h depends only on
pressure (voltage), m depends only on blood flow (current)**, each
through the simplest relaxation equation. He added that separating
the effects of voltage and current into different variables would
already be a success, and that h is the parameter that switches the
active mode of pulsation on and off.

Version 8 does exactly this.

- **Two gates, two signals.** τ~m~ · dm/dt = m∞(Q) − m and
  τ~h~ · dh/dt = h∞(P) − h. Each steady curve is one sigmoid, each time
  constant one number. Nothing else enters either gate.
- **What was removed.** Version 7 had three extra couplings: a memory
  of recent flow s (so m read a flow jump), a self-excitation term
  k · m · h inside m, and a factor (1 − m) that made h close after
  every opening. All three are gone, together with four constants
  (k, τ~s~, P~ref~ and the flow memory). Each ring now has five state
  variables instead of six.
- **h is the switch.** With h near 0, NC stays shut however much blood
  flows, and the artery is passive. With h near 1, every pulse of flow
  opens NC, and the artery is active. Between them lies the
  intermediate mode. P~half~, the pressure that half-closes h, moves
  the switch: dissection lowers it, probe current raises it.
- **Fitted to the rat recordings,** with a short search (80 trials,
  7 minutes). The fit is approximate. The 4 mm segment pulses 8.4
  times more strongly in active mode than in passive mode (rats: 11,
  range 7 to 15), with phase 28° (version 7: 40°). In blood loss it
  turns from passive to active as diastolic pressure falls from 20 to
  8 mmHg, with the midpoint at 13 mmHg, as in the rats. Version 7
  missed this target.
- **What is lost.** NC alone is no longer a monostable. It stays open
  as long as the flow lasts and needs no time to recover. In the
  beating artery each opening still ends, because the flow of each
  pulse ends.
- **A long artery behaves better.** A 20 cm artery that is
  intermediate along its whole length now carries the pulse with
  little loss and equal beats (version 7: pulse of 144 mmHg, beats
  alternating). A long artery that is active everywhere still
  amplifies the pulse to 200 mmHg and more.

## 2. How a negative capacitance works

This section repeats the argument of version 7 with the new fitted
constants.

### 2.1 The element law

An ordinary capacitor obeys

::: eq
| q = C · V,     I = dq/dt = C · dV/dt
:::

In the artery q is the extra volume of the ring x, V is the pressure
above diastolic P, and I is the net inflow. C = dV/dP is how easily the
wall stretches.

A negative capacitance obeys the same law with a minus sign:

::: eq
| q~NC~ = −|NC| · P,     I~NC~ = −|NC| · dP/dt − P · d|NC|/dt
:::

The first term is the anti-elastic reply: when pressure rises, NC
pushes blood out instead of taking it in. The second is the active
stroke: if the gates open while the ring is under pressure, NC expels
volume even with pressure held still. The sodium current
I~Na~ = g~Na~ · (V − E~Na~) has the same two parts. |NC| plays the part
of the conductance and P the part of the driving force.

### 2.2 How the muscle produces it

No passive material has a negative capacitance; it needs a source of
energy. In electronics a capacitor C between the input and the output
of an amplifier with gain A looks, from the input, like C(1 − A). With
A > 1 this is negative (the Miller effect, Miller, 1920).

The artery has the same structure (Figure 1C). The wall stretches by
the difference between the blood pressure and the pressure Pm with
which the muscle squeezes it:

::: eq
| x = C · (P − Pm)
:::

If the muscle answers the blood pressure with a gain G, Pm = G · P,
then

::: eq
| x = C · (1 − G) · P,     NC = −G · C
:::

G is the size of NC in units of C, and the three modes are three ranges
of G:

| Mode | G = \|NC\|/C | Ring holds | When pressure rises the artery |
|---|---|---|---|
| passive | 0 | C · P | widens |
| intermediate | close to 1 | about 0 | hardly moves |
| active | above 1 | −(G − 1) · C · P | narrows |

### 2.3 The muscle is not instantaneous

The muscle follows pressure with a delay τ~w~ and cannot squeeze
without limit:

::: eq
| τ~w~ · dPm/dt = G · [P] − Pm
:::

[P] is the pressure above diastolic kept between 0 and P~max~ = 50 mmHg.
For small sinusoidal signals the ring has the admittance

::: eq
| Y(ω) = jω · C · [1 − G / (1 + jωτ~w~)]
:::

so NC acts as a negative capacitance at low frequencies and fades above
1/(2πτ~w~), about 16 Hz for the fitted τ~w~ = 10 ms. Figure 2 (middle)
shows what a constant NC does under the rat pulse. With an instant NC
the swing would be |1 − G| times the passive one. The 10 ms lag leaves
at least 53% of it, near G = 0.75 to 1. A constant NC can make the
artery only partly rigid; to cancel the passive widening it has to
open in step with the pulse, as the gated NC does.

![Figure 2. A constant negative capacitance.](case1_negative_capacitance.png)

**Figure 2.** A ring with a constant NC. Left: its volume over one beat
of the rat pulse. Middle: the size of the pulsation against NC. Right:
speed of a pulse wave in a long artery with constant NC.

### 2.4 The wave

For a row of rings with R, L and C per unit length and a constant NC,
the pressure obeys the telegraph equation

::: eq
| ∂²P/∂z² = L C (1 − G) · ∂²P/∂t² + R C (1 − G) · ∂P/∂t
:::

with wave speed c = c₀/√(1 − G) when friction is neglected.

- **0 < G < 1.** The wall looks stiffer and the pulse loses less
  height. At the heart rate the decay falls from 9.2% per cm at G = 0
  to 1.4% per cm at G = 1. The speed rises only from 4.4 to 5.1 m/s,
  because the lag and the friction of this narrow artery dominate.
- **G > 1.** C(1 − G) is negative. Without a lag a ripple of
  wavenumber k grows at the rate k · c₀/√(G − 1), without limit for
  short ripples (452 per second for a ripple 10 cm long, 31,205 per
  second for one 2 mm long, at G = 2). The lag cures this: the growth
  rate then solves

  ::: eq
  | C L τ~w~ · s³ + C (τ~w~ R + (1 − G) L) · s² + (C (1 − G) R + k² τ~w~) · s + k² = 0
  :::

  and never exceeds (G − 1)/τ~w~, 100 per second at G = 2.

### 2.5 Energy

Over a beat the blood does on NC the work W = −C · ∮ P · dPm, the area
of the loop of P against Pm. When NC opens during the rise of pressure
and closes during its fall, W is negative: the muscle gives energy to
the blood. That energy amplifies the pulse in the active mode.

## 3. The gates, written like Hodgkin and Huxley

### 3.1 The nerve

Hodgkin and Huxley (1952) wrote the squid axon membrane as

::: eq
| C~m~ · dV/dt = −g~Na~ · m³ · h · (V − E~Na~) − g~K~ · n⁴ · (V − E~K~) − g~L~ · (V − E~L~) + I
| dm/dt = α~m~(V) · (1 − m) − β~m~(V) · m
| dh/dt = α~h~(V) · (1 − h) − β~h~(V) · h
:::

or, with a steady value and a time constant,

::: eq
| τ · dm/dt = m∞ − m,     m∞ = α / (α + β),     τ = 1 / (α + β)
:::

In the nerve both gates read one signal, V. The membrane is a
monostable because the two gates read the same voltage at different
speeds: depolarization opens m fast and closes h slowly.

### 3.2 The artery: the complete model

Ring i, with Q~i~ the flow entering it from ring i − 1, has five state
variables: x~i~, Q~i~, m~i~, h~i~, Pm~i~. Blood moves by

::: eq
| L · dQ~i~/dt = P~i−1~ − P~i~ − R · Q~i~     (1)
| dx~i~/dt = Q~i~ − Q~i+1~     (2)
| P~i~ = x~i~ / C + Pm~i~     (3)
:::

The muscle squeezes the wall with

::: eq
| τ~w~ · dPm/dt = G · [P] − Pm,     G = G~max~ · m · h     (4)
:::

Activation reads only the flow entering the ring:

::: eq
| τ~m~ · dm/dt = m∞(Q) − m     (5)
| m∞(Q) = 1 / (1 + exp((Q~half~ − Q/Q₀) / Q~slope~))
:::

Inactivation reads only the blood pressure:

::: eq
| τ~h~ · dh/dt = h∞(P~dia~ + P) − h     (6)
| h∞(p) = 1 / (1 + exp((p − P~half~) / P~slope~))
:::

In the α, β form of Hodgkin and Huxley, α~m~ = m∞/τ~m~,
β~m~ = (1 − m∞)/τ~m~, and the same for h. The time constants do not
depend on flow or pressure; that is the simplest choice and the data
give no reason for more.

The first ring is driven by the heart pulse. The last drains into a
resistor equal to the characteristic impedance of the artery, which
stands for the rest of the arterial tree. Differentiating (3) and
using (2) and (4) gives the ring in the form of the membrane equation:

::: eq
| C · dP~i~/dt = Q~i~ − Q~i+1~ + (C / τ~w~) · (G · [P~i~] − Pm~i~)
:::

The last term is the muscle current, which drives the ring toward a
moving target G · [P] as the sodium current drives the membrane toward
E~Na~.

### 3.3 Activation, m: the current gate

m opens when blood flows into the ring. Q is the flow above its
diastolic value and Q₀ = 27 µL/s is the peak flow of a normal pulse. A
flow of Q~half~ = 0.167 Q₀ (4.5 µL/s) opens m halfway. τ~m~ = 5 ms, ten
to fifty times slower than the sodium activation of a nerve.

### 3.4 Inactivation, h: the voltage gate and the switch

h is the share of NC available at the present pressure. It falls with
pressure, as the steady inactivation of the sodium channel falls with
depolarization, and follows it with τ~h~ = 150 ms, longer than a rat
heartbeat (141 ms). h therefore reads the mean pressure more than the
pulse.

P~half~ is the pressure at which h∞ = ½. It is the switch of the active
mode (Figure 3, top left):

| State of the artery | P~half~, mmHg | h at 90 mmHg | Mode |
|---|---|---|---|
| dissected | 13.5 | 0.00 | passive |
| moderate probe current | 77 | 0.16 | intermediate |
| probe current 2 mA | 130 | 0.99 | active |

Surgery lowers P~half~ and turns the artery off, as injury inactivates
the sodium channels of a nerve fibre. Probe current raises P~half~ and
turns it on, as a hyperpolarizing current removes inactivation. In
blood loss the pressure itself falls below P~half~ and h opens.

### 3.5 What NC does alone

![Figure 3. The gates of NC.](case2_gates.png)

**Figure 3.** One ring fed by a step of flow, its pressure free, as in
a current clamp. Top left: h∞ for the three states of the artery. Top
right: |NC|/C for steps of three sizes lasting 100 ms; dotted, G~max~ ·
h. Bottom left: the peak against the size of the step for the three
values of P~half~. Bottom right: a second step after a first one.

- **Threshold.** The peak of NC rises most steeply for steps between
  0.15 and 0.20 Q₀ and is full above about 0.3 Q₀.
- **The switch works.** With P~half~ = 13.5 mmHg NC stays at zero for
  any flow. With 77 mmHg it reaches 1.6 C. With 130 mmHg it reaches
  11 C.
- **NC follows the flow.** It stays open as long as the step lasts:
  10, 30, 100 or 300 ms. The step builds a pressure of a few to 34
  mmHg, which lowers h only a little within 100 ms (Figure 3, top
  right, dotted).
- **No refractory period.** A second step 50 ms after the first opens
  NC to 94% of the first height.

So the element is a flow-driven switch whose availability is set by
pressure. The all-or-none, self-ending opening of version 7 came from
the two couplings that Revenko asked to remove. In the beating artery
each opening still ends (Section 5), because the flow of each pulse
falls back to zero.

### 3.6 Side by side

| | Sodium channel | NC of the artery |
|---|---|---|
| element | conductance g~Na~ · m³ · h | capacitance −G~max~ · C · m · h |
| driving force | V − E~Na~ | pressure above diastolic, up to 50 mmHg |
| activation m reads | voltage | flow (current) only |
| inactivation h reads | voltage | pressure (voltage) only |
| half-inactivation | V~1/2~ | P~half~ |
| injury | depolarizes the fibre, h falls | dissection lowers P~half~, h falls |
| recovery from injury | hyperpolarizing current | probe current raises P~half~ |
| time constants | m: 0.1 to 0.5 ms, h: 1 to 10 ms | m: 5 ms, h: 150 ms, muscle: 10 ms |
| power supply | ion gradients | muscle metabolism |

### 3.7 Values

| Quantity | Value | Where it comes from |
|---|---|---|
| Heart rate, pulse pressure | 7.1 Hz, 34 mmHg | rat recordings |
| Diastolic pressure | 90 mmHg | close to the rat recordings |
| Diameter | 0.5 mm | estimate in Tarakanov 2021 |
| Blood density, viscosity | 1060 kg/m³, 3.5 mPa·s | standard |
| Elastic wave speed c₀ (sets C) | 10 m/s | assumed |
| Ring length | 1 mm | short against the wavelength |
| G~max~ | 11.3 | fitted |
| Q~half~ | 0.167 Q₀ | fitted |
| τ~m~, τ~h~, τ~w~ | 5, 150, 10 ms | fitted |
| P~half~ after dissection | 13.5 mmHg | fitted |
| P~half~, moderate probe current | 77 mmHg | smallest swing of the fitted model |
| P~half~, probe current 2 mA | 130 mmHg | chosen, deep in the active range |
| Q~slope~, P~slope~, P~max~ | 0.05 Q₀, 8 mmHg, 50 mmHg | chosen |

R, L and C follow from Poiseuille flow: per metre, R = 8πμ/A²,
L = ρ/A and C = A/(ρc₀²), with A the lumen area.

## 4. Fitting the gates to the experiments

### 4.1 What was measured

The rat experiments give these numbers for a 4 mm segment of the
femoral or carotid artery recorded in situ:

- **Size.** Switching the probe current from 0.2 to 2 mA turned the
  segment from passive to active and raised the swing of impedance
  11-fold (range 7 to 15; Revenko et al., 2019).
- **Timing.** In active mode the constriction starts with the pressure
  upstroke and lasts nearly to the pressure peak (2019). The arterial
  potential lasts about 50 ms (2018).
- **Intermediate mode.** Under a moderate current the swing is smaller
  than in the passive or active mode (2019) and can fall nearly to zero
  (2023).
- **Blood loss.** The segment went from passive through intermediate
  to active as blood pressure fell below 13 (8 to 15) mmHg, with a
  pulse of a few mmHg (2023).

### 4.2 How the fit was done

The model copies the experiment: 40 rings (4 cm) in which only rings 21
to 24 (4 mm) carry the state under test. `fit.py` runs this artery in
the active state (P~half~ = 130 mmHg), at seven values of P~half~
around the diastolic pressure, and in blood loss (dissected segment,
pulse 6 mmHg, diastolic 20, 13 and 8 mmHg). It sums squared, scaled
misses of the targets above, as in version 7.

Six numbers were free: G~max~, Q~half~, τ~m~, τ~h~, τ~w~ and the
P~half~ of the dissected segment, with τ~m~ ≥ 5 ms, τ~h~ ≥ 50 ms and
τ~w~ ≥ 10 ms. A Nelder-Mead search ran 80 trials (7 minutes on 10
cores). It is a short search, enough to show that the new gates can
reproduce the experiments, not to find the best values. The cost
fell to 2.9 (version 7, 200 trials: 2.7).

### 4.3 Result

| Target | Rats | Version 8 | Version 7 |
|---|---|---|---|
| active / passive swing | 11 (7 to 15) | 8.4 | 9.7 |
| active phase | near 0° | 28° | 40° |
| widening before the constriction | none to little | 1% of the swing | 5% |
| narrowest point | near the pressure peak (30 ms) | 38 ms | 43 ms |
| electrical impulse / NC open | about 50 ms | 76 ms | 60 ms |
| smallest intermediate swing | below passive, to about 0 | 0.52 of passive | 0.49 |
| blood loss: passive at 20 mmHg | yes | 168° | 167° |
| blood loss: intermediate at 13 mmHg | yes | 113° | 35° (active) |
| blood loss: active at 8 mmHg | yes | 47° | 31° |

Both search bounds τ~m~ = 5 ms and τ~w~ = 10 ms were reached. As in
version 7, the recordings demand a fast muscle: the constriction must
fit into an upstroke of 30 ms.

The blood-loss threshold now comes out right, and for a simple reason.
h reads only pressure, so it opens as pressure falls, whatever the
pulse. m opens at a low flow (Q~half~ is a sixth of a normal pulse),
so a 6 mmHg pulse is enough to trigger it. Version 7 needed a special
rule for this (the trigger was scaled by diastolic pressure).

## 5. Step one: a short segment

![Figure 4. The 4 mm segment in three modes.](case3_ring.png)

**Figure 4.** The middle of a 4 mm segment in a 4 cm passive artery,
driven by the rat pulse. "−area" is the lumen area upside down, so that
it moves like electrical impedance: up means constriction. Dotted line:
G = 1. Bottom row: the loops, then the size and phase of the pulsation
against pressure. Phase 180° is passive, 0° is active.

| Mode | P~half~ | Largest G | Area swing | Relative to passive | Phase |
|---|---|---|---|---|---|
| passive (dissected) | 13.5 | 0 | 3.5% | 1 | 180° |
| intermediate (moderate current) | 77 | 1.0 | 1.9% | 0.54 | 109° |
| active (2 mA) | 130 | 10.7 | 29% | 8.4 | 28° |

In intermediate mode NC rises to G = 1 and no further. The segment
widens for the first 23 ms, then NC holds it and narrows it slightly
(by 0.4%) at 52 ms, after the pressure peak. This is the late
constriction near the peak that Revenko et al. (2019) describe. In
active mode the segment widens by only 0.3% in the first 10 ms, then
constricts by 29% and is narrowest at 38 ms. NC stays open for about
76 ms of each beat and closes as the flow of the pulse dies away.

### 5.1 Pressure selects the mode

h reads pressure only through the distance to P~half~, so raising blood
pressure and lowering P~half~ by the same amount have the same effect.
The sweep of Figure 4 (bottom) shows a smooth switch:

- 25 mmHg or more above P~half~ the segment is passive (swing 0.83 to
  1 of passive, phase above 175°);
- 10 to 15 mmHg above P~half~ it is intermediate: the swing has its
  minimum, 0.52, and the phase crosses 90° at +12 mmHg;
- at P~half~ and below it is active, and the swing grows from 2.2 to
  8.8 times the passive one 60 mmHg below.

The switch is softer than in version 7 (there it took 10 mmHg, here
about 25), because NC no longer jumps all-or-none.

### 5.2 Blood loss

The dissected segment (P~half~ = 13.5 mmHg), pulse 6 mmHg:

| Diastolic pressure, mmHg | 40 | 30 | 20 | 17 | 15 | 13 | 10 | 8 | 5 |
|---|---|---|---|---|---|---|---|---|---|
| phase, ° | 179 | 178 | 168 | 158 | 142 | 113 | 63 | 47 | 36 |
| swing / passive | 0.95 | 0.84 | 0.64 | 0.58 | 0.58 | 0.66 | 0.79 | 0.88 | 1.00 |
| largest G | 0.09 | 0.30 | 0.82 | 1.04 | 1.20 | 1.37 | 1.61 | 1.77 | 1.97 |

As pressure falls, h opens and the segment passes through an
intermediate state (smallest swing at 15 to 17 mmHg) to active phase
below 10 mmHg. The phase crosses 90° near 12 mmHg; the rats switched
at 13 (8 to 15). The swing, however, does not grow beyond the passive
one, because a 6 mmHg pulse opens m only partly (G stays below 2). The
model thus predicts that in a bled rat the active swing is small. The
fit did not use the size of this swing.

### 5.3 What does not fit

- **Active phase 28°, not near 0°.** NC needs the flow to rise first.
  The same 4 mm segment placed 5 cm along a 20 cm artery has phase 2°
  (Section 6), so the phase depends on the surroundings of the
  segment as much as on the gates.
- **Absolute size.** The active swing is 29% of the lumen area (muscle
  pressure up to 259 mmHg), far more than the 0.4% estimated from
  impedance (Tarakanov et al., 2021). Only the ratio of active to
  passive swing was fitted.

## 6. Step two: the wave

![Figure 5. The wave along the artery.](case4_wave.png)

**Figure 5.** 200 rings (20 cm) in the same state everywhere.

| Pulse height, mmHg | inlet | 5 cm | 10 cm | 15 cm |
|---|---|---|---|---|
| passive | 33.6 | 19.6 | 11.8 | 7.8 |
| intermediate (P~half~ = 77) | 33.9 | 28.6 | 25.3 | 24.2 |
| active (P~half~ = 130) | 34.3 | 117.7 | 200.4 | 265.3 |

**Intermediate.** This is the main change from version 7. A whole
artery in intermediate mode keeps G near 1, as the theory of Section
2.4 asks for a wall that looks rigid, and carries the pulse far: at
10 cm it keeps 75% of its height against 35% in a passive artery. The
beats stay equal. In version 7 the same state amplified the pulse to
144 mmHg and the beats alternated.

**Active.** A whole artery in active mode still amplifies the pulse, to
200 mmHg at 10 cm, though the beats now stay equal. The switch from
fading to growing lies between P~half~ = 77 and 80 mmHg, where G at
10 cm passes from 1.1 to 2.2. The conclusion of version 7 stands: with
the fitted gain only short stretches of artery can be active at the
same time.

![Figure 6. Active segments of different length.](case5_segment.png)

**Figure 6.** Left: a 4 mm active segment 5 cm along an otherwise
passive artery, and a point 2 cm upstream. Right: phase in the middle
of the active segment as the segment gets longer.

| Active segment | 4 mm | 10 mm | 2 cm | 5 cm | 10 cm |
|---|---|---|---|---|---|
| phase in the middle | 2° | 18° | 39° | 47° | 65° |
| pulse in the middle, mmHg | 25 | 31 | 35 | 79 | 137 |

A short active segment pulses in phase with pressure and hardly
changes the pulse around it: 25 mmHg against 20 at the same place in a
passive artery. From 5 cm on it amplifies the pulse.

## 7. What the formulas say about the experiments

- **The mode is set by G against 1, and h sets G.** m only says
  whether blood is flowing in. Whether that flow makes the artery
  passive, intermediate or active is decided by h, that is, by
  pressure relative to P~half~.
- **Voltage and current act through different variables.** Blood
  pressure enters only through h, blood flow only through m. Each
  can be tested on its own: a pressure step should move the mode with
  a delay of about τ~h~ = 150 ms; a flow step should open NC within
  τ~m~ = 5 ms and keep it open as long as the flow lasts.
- **Active swing grows with passive swing.** |NC| = G · C makes the two
  proportional, the arterial Frank-Starling relation of Tarakanov et
  al. (2021).
- **The muscle must not be instantaneous.** Without τ~w~ the active
  artery has no solution (Section 2.4).

## 8. Checks

- The passive row of rings agrees with transmission-line theory: pulse
  heights at 2, 5 and 10 cm within 0.12%, phases within 0.04°.
- Blood volume in the fully active artery is conserved to 2.5 parts in
  100,000 of the volume moved.
- Rings of 0.5 mm instead of 1 mm change the pulse heights by less than
  1.5% in the active artery and 0.4% in the intermediate one.
- The rounded constants of Section 3.7 give the same cost as the fit
  (2.91 against 2.92).

## 9. Limitations, and questions for S. V. Revenko

- The fit is short and approximate. Six constants were fitted to medians
  over rats; the fit shows that this pair of gates can produce the
  recordings, not that the rat artery has these values.
- Two time constants stopped at their bounds (τ~m~ = 5 ms,
  τ~w~ = 10 ms).
- NC acts on the pressure above diastolic, not on the full pressure.
- R and L do not change with the lumen, which matters at 29% change of
  area.
- The passive wall does not soften at low pressure, although the rats'
  passive swing per mmHg rose 3.2-fold in blood loss (2023).

Questions:

1. NC now follows the flow: it is open while blood flows in and has no
   refractory period. Is that acceptable for the muscle, or should
   the muscle be refractory after a contraction? That would need a
   coupling between the gates or a third gate.
2. m reads the flow entering the ring above its diastolic value. Is
   this the flow you mean, or the flow through the ring, or its rate
   of change?
3. Is an activation of 5 ms and a muscle lag of 10 ms acceptable for a
   rat femoral artery? The fit cannot work with slower values.
4. In bled rats, was the active swing as large as under 2 mA probe
   current, or small? The model predicts small.

## 10. How to run

```
cd vessel_8
python run_cases.py > run.log
python fit.py 1 > fit.log
```

`run_cases.py` takes about 6 minutes and writes `run.log`, which holds
the numbers behind the tables and figures, and the five plots.
`fit.py` repeats the short fit (about 7 minutes).

- `ring_model.py`: equations (1) to (6), and the row of rings.
- `fit.py`: the targets and the search.
- `run_cases.py`: the cases and their printed numbers.
- `figures.py`: the plots.
- `circuit_diagram.svg`: Figure 1.

## Sources

1. Revenko SV, Tikhomirova LN, Nesterov AV, Tarakanov IA. Bimodal
   electrical properties of rat major artery segment in situ. Bull Exp
   Biol Med. 2018;164(6):701-706.
2. Revenko SV, Tikhomirova LN, Gavrilov IY, Tarakanov IA. Effect of
   alternating electric current on pulsation mode of rat major
   arteries in situ. Bull Exp Biol Med. 2019.
3. Tarakanov IA, Tikhomirova LN, Gavrilov IY, Revenko SV. Relationship
   between passive and active pulsations of rat artery as vascular
   extension of Frank-Starling law. Bull Exp Biol Med.
   2021;170(6):719-723.
4. Revenko SV, Tikhomirova LN, Gavrilov IYu, et al. Pulsatile features
   of major arteries in rats during hypotension caused by acute blood
   loss. Bull Exp Biol Med. Translated from 2023;176(8):148-155.
5. Hodgkin AL, Huxley AF. A quantitative description of membrane
   current and its application to conduction and excitation in nerve.
   J Physiol. 1952;117:500-544.
6. Miller JM. Dependence of the input impedance of a three-electrode
   vacuum tube upon the load in the plate circuit. Scientific Papers of
   the Bureau of Standards. 1920;15:367-385.
7. S. V. Revenko, personal communication, December 2026: the negative
   capacitance, and the gates m (flow) and h (pressure).
