# An artery with a negative capacitance: the equations

Version 7 of the vessel model, December 2026. Built to the
specification of S. V. Revenko, who proposed the negative capacitance.

![Figure 1. Electrical circuit of the artery.](circuit_diagram.svg)

**Figure 1.** A: a short ring of the artery as an electrical circuit.
Voltage stands for blood pressure and current for blood flow. R and L
are in series along the flow. C is the elasticity of the wall. NC is a
negative capacitance and stands for the muscle. B: many such rings in a
row. C: how the muscle makes a negative capacitance. A source of
pressure that follows the lumen pressure with a gain G, placed in
series with the wall, acts as a capacitance −GC in parallel with it.

## 1. Summary

Version 6 introduced the negative capacitance and gated it like a
sodium channel. This version writes the whole model down as formulas,
in the way Hodgkin and Huxley wrote down the nerve membrane, explains
what a negative capacitance is and how a muscle can produce one, and
fits the gates to the rat recordings.

- **What NC is.** A capacitance stores more charge at higher voltage.
  A negative one stores less. In the artery the charge is the volume of
  the ring: NC is a part of the wall that gives volume away when
  pressure rises.
- **How the muscle makes it.** The muscle squeezes the wall with a
  pressure Pm that follows the blood pressure P with a gain G. Then the
  ring holds C(1 − G)P, which is C and NC = −GC in parallel. Electrical
  engineers know this as the Miller effect, and it is how negative
  capacitances are built from amplifiers. The muscle is the amplifier
  and its metabolism is the power supply.
- **Activation and inactivation.** G = G~max~ · m · h. A jump of flow
  (current), measured relative to the resting flow, activates m. High
  pressure (voltage) and the opening itself inactivate h. The gates
  need not copy the nerve: the exponent of m was left free and the data
  do not distinguish m, m² and m³, so the simplest, m, is used.
- **Fitted to the experiments.** The gates were fitted to the
  recordings of a 4 mm segment of rat femoral artery (Section 4). The
  fitted gates are much slower than those of a nerve: activation 5 ms,
  inactivation 170 ms, muscle lag 15 ms. The fitted segment pulses
  9.7 times more strongly in active mode than in passive mode (rats:
  11, range 7 to 15), and its swing falls to half of the passive one in
  intermediate mode. Two targets are missed: the active phase is 40°
  instead of near 0°, and in blood loss the segment turns active at 20
  to 25 mmHg instead of 13.
- **Analytical results.** With NC the pulse wave obeys a telegraph
  equation with capacitance C(1 − G). Near G = 1 the wave loses less
  height. Above G = 1 the equation has no stable solution unless the
  muscle lags behind pressure.
- **A long artery cannot be active everywhere.** With the fitted gain a
  20 cm artery in intermediate or active state amplifies the pulse to
  hundreds of mmHg. In the experiments only a few millimetres were
  activated, and the model agrees with them there.

## 2. How a negative capacitance works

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

The current through NC has two terms, and each one has a meaning.

- **−|NC| · dP/dt** is the anti-elastic reply. When pressure rises, NC
  pushes blood out instead of taking it in.
- **−P · d|NC|/dt** is the active stroke. If the gates open while the
  ring is under pressure, NC expels volume even with pressure held
  still. This is a contraction.

The sodium current has the same two parts. In I~Na~ = g~Na~ · (V − E~Na~)
the current changes when the conductance g~Na~ opens and when the
voltage moves. Here |NC| plays the part of the conductance and P the
part of the driving force V − E~Na~. NC does nothing at diastolic
pressure, just as the sodium current vanishes at E~Na~.

### 2.2 How the muscle produces it

No passive material has a negative capacitance. It needs a source of
energy. Electronics gets one from an amplifier: put a capacitor C
between the input and the output of an amplifier with gain A, and the
input sees the capacitance C(1 − A). With A > 1 the result is negative.
This is the Miller effect (Miller, 1920).

The artery has the same structure (Figure 1C). The wall C stretches by
the difference between the blood pressure and the pressure Pm with
which the muscle squeezes it:

::: eq
| x = C · (P − Pm)
:::

Let the muscle answer the blood pressure with a gain G, so that
Pm = G · P. Then

::: eq
| x = C · (1 − G) · P = (C − G C) · P
:::

which is C in parallel with

::: eq
| NC = −G · C
:::

The gain G is the size of NC in units of C. The three modes of
pulsation are three ranges of G:

| Mode | G = \|NC\|/C | Ring holds | When pressure rises the artery |
|---|---|---|---|
| passive | 0 | C · P | widens |
| intermediate | close to 1 | about 0 | hardly moves |
| active | above 1 | −(G − 1) · C · P | narrows |

Seen this way, version 5 (a muscle pressure source in series with the
wall) and version 6 (a negative capacitance in parallel with it) were
the same circuit drawn two ways. The parallel drawing is the more
useful one, because it shows at once that everything depends on how G
compares with 1.

### 2.3 The muscle is not instantaneous

A real muscle follows pressure with a delay τ~w~, and it cannot squeeze
without limit. The model therefore uses

::: eq
| τ~w~ · dPm/dt = G · [P] − Pm
:::

where [P] is the pressure above diastolic, kept between 0 and
P~max~ = 50 mmHg. The lower limit means the muscle does not push the
wall outward below diastolic pressure. The upper limit plays the part
of the sodium reversal potential: the driving force stops growing.

For small sinusoidal signals of angular frequency ω the ring then has
the admittance

::: eq
| Y(ω) = jω · C · [1 − G / (1 + jωτ~w~)]
:::

so NC behaves as a negative capacitance at low frequencies and fades
above 1/(2πτ~w~), about 11 Hz for the fitted τ~w~ = 15 ms. The volume of the ring follows pressure
in phase (0°) when G < 1 and in antiphase (180°) when G > 1. These are
the 180° and 0° of the impedance phase measured in the passive and
active artery, since impedance falls as the lumen widens.

Figure 2 (middle) shows the size of the volume swing under the rat
pulse. With an instant NC it would be |1 − G| times the passive swing,
zero at G = 1. The 15 ms lag leaves about 65% at best, near G = 1,
because the muscle is always late. A constant NC can therefore make the
artery only partly rigid; to cancel the passive widening it has to open
in step with the pulse, as the gated NC does.

![Figure 2. A constant negative capacitance.](case1_negative_capacitance.png)

**Figure 2.** A ring with a constant NC. Left: its volume over one beat
of the rat pulse. Middle: the size of the pulsation against NC. Right:
speed of a pulse wave in a long artery with constant NC, from the
formulas of Section 2.5.

### 2.4 Energy

The power that flows into NC is P · I~NC~. When pressure rises from 0 to
P with G held constant, NC receives

::: eq
| W~NC~ = −½ · G · C · P²
:::

that is, it gives energy back instead of storing it. Over a whole beat
the blood does on NC the work

::: eq
| W = ∮ P · dq~NC~ = −C · ∮ P · dPm
:::

the area of the loop of P against Pm. When the gates open during the
rise of pressure and close during its fall, W is negative: the muscle
does work on the blood instead of taking it. That is the energy that
amplifies the pulse in active mode.

### 2.5 The wave

For a row of rings much shorter than the wavelength, with R, L and C
per unit length, the pressure obeys the telegraph equation. With a
constant NC it becomes

::: eq
| ∂²P/∂z² = L C (1 − G) · ∂²P/∂t² + R C (1 − G) · ∂P/∂t
:::

Without friction the wave speed is

::: eq
| c = c₀ / √(1 − G),     c₀ = 1 / √(L C)
:::

Three consequences follow.

- **0 < G < 1.** The wall looks stiffer, the wave runs faster and it
  loses less height. In the rat artery, at the heart rate and with the
  15 ms lag, the decay of the pulse falls from 9% per cm at G = 0 to
  2.5% per cm at G = 1. With a 3 ms lag it would fall to 0.1% per cm.
  A long artery with G close to 1 carries its pulse far with little
  loss.
- **G = 1.** The wall is rigid. Without lag the speed would be
  infinite, which is the "speed of sound" of a rigid tube that Revenko
  et al. (2023) mention. With the 15 ms lag the speed at the heart rate
  stays near 4.5 m/s (Figure 2, right): the lag lets the wall move at
  the start of every change, and friction dominates in an artery this
  narrow.
- **G > 1.** C(1 − G) is negative and the equation changes type. A
  disturbance of wavenumber k no longer travels. It grows at the rate

  ::: eq
  | s = k · c₀ / √(G − 1)
  :::

  which has no upper limit: the shorter the ripple, the faster it
  grows. Such a problem has no meaningful solution. The lag cures it.
  With τ~w~ > 0 the growth rate s solves

  ::: eq
  | C L τ~w~ · s³ + C (τ~w~ R + (1 − G) L) · s² + (C (1 − G) R + k² τ~w~) · s + k² = 0
  :::

  and is never larger than (G − 1)/τ~w~, about 67 per second for G = 2
  and τ~w~ = 15 ms.
  Without the lag the same G gives 452 per second for a ripple 10 cm
  long and 31,205 per second for one 2 mm long. The active artery is
  an amplifier, but one that can be computed and could exist. Below
  G = 1 nothing grows.

## 3. The gates, written like Hodgkin and Huxley

### 3.1 The nerve

Hodgkin and Huxley (1952) wrote the membrane of the squid axon as

::: eq
| C~m~ · dV/dt = −g~Na~ · m³ · h · (V − E~Na~) − g~K~ · n⁴ · (V − E~K~) − g~L~ · (V − E~L~) + I
| dm/dt = α~m~(V) · (1 − m) − β~m~(V) · m
| dh/dt = α~h~(V) · (1 − h) − β~h~(V) · h
:::

Each gate opens at rate α and closes at rate β. The same equation can
be written with a steady value and a time constant:

::: eq
| τ · dm/dt = m∞ − m,     m∞ = α / (α + β),     τ = 1 / (α + β)
:::

The sodium conductance is a product of an activation gate m, fast and
opened by depolarization, and an inactivation gate h, slow and closed
by depolarization. Together they make the sodium channel a monostable:
it opens once and then shuts itself and stays shut until it has
recovered.

### 3.2 The artery: the complete model

Ring i, with Q~i~ the flow entering it from ring i − 1, has six state
variables: x~i~, Q~i~, s~i~, m~i~, h~i~, Pm~i~. Blood moves by

::: eq
| L · dQ~i~/dt = P~i−1~ − P~i~ − R · Q~i~     (1)
| dx~i~/dt = Q~i~ − Q~i+1~     (2)
| P~i~ = x~i~ / C + Pm~i~     (3)
:::

The muscle squeezes the wall with

::: eq
| τ~w~ · dPm/dt = G · [P] − Pm,     G = G~max~ · m · h     (4)
:::

Activation m reads the jump of flow J above its recent mean s,
measured relative to the resting flow, which falls with blood pressure:

::: eq
| τ~s~ · ds/dt = Q − s,     J = max(Q − s, 0) / (Q₀ · P~dia~ / P~ref~)     (5)
| dm/dt = α~m~ · (1 − m) − β~m~ · m     (6)
| α~m~ = m∞(J + k · m · h) / τ~m~,     β~m~ = [1 − m∞(J + k · m · h)] / τ~m~
| m∞(u) = 1 / (1 + exp((J~half~ − u) / J~slope~))
:::

Inactivation h reads the full blood pressure and the state of m:

::: eq
| dh/dt = α~h~ · (1 − h) − β~h~ · h     (7)
| α~h~ = h∞(P~dia~ + P) · (1 − m) / τ~h~,     β~h~ = [1 − h∞(P~dia~ + P) · (1 − m)] / τ~h~
| h∞(p) = 1 / (1 + exp((p − P~half~) / P~slope~))
:::

In the shorter form of Section 3.1, (6) and (7) read

::: eq
| τ~m~ · dm/dt = m∞(J + k · m · h) − m
| τ~h~ · dh/dt = h∞(P~dia~ + P) · (1 − m) − h
:::

The first ring is driven by the heart pulse P~0~(t). The last one drains
into a resistor equal to the characteristic impedance of the artery,
which stands for the rest of the arterial tree.

Differentiating (3) and using (2) and (4) gives the equation of the
ring in the form of the membrane equation:

::: eq
| C · dP~i~/dt = Q~i~ − Q~i+1~ + (C / τ~w~) · (G · [P~i~] − Pm~i~)
:::

The last term is the current of the muscle. Its "conductance" is
C/τ~w~, and it drives the ring toward a moving target G · [P], just as
the sodium current drives the membrane toward E~Na~.

Hodgkin and Huxley needed m³ to make the sodium current start with a
delay. The artery need not copy that. The fit of Section 4 was run with
G = G~max~ · mⁿ · h for n = 1, 2 and 3, and the recordings do not tell
them apart. The model uses n = 1.

### 3.3 Activation

m is the faster gate (τ~m~ = 5 ms, ten to twenty times slower than the
sodium activation of a nerve). A jump of flow of 0.365 units opens it
halfway. The unit is Q₀ = 27 µL/s, the flow jump of a normal pulse,
scaled by P~dia~/P~ref~ with P~ref~ = 90 mmHg. The jump is measured
against the flow of the last 10 ms (τ~s~), so a steady flow, however
large, does not open it. Because the unit shrinks with diastolic
pressure, the same small pulse is a larger stimulus when blood pressure
is low. This is what lets a bled rat with a pulse of a few mmHg fire
its arteries (Section 5.2). This makes NC an element that depends on
current, as Revenko's specification asks, while its effect, the term
G · [P], depends on voltage.

In the nerve the sodium gate is regenerative. Opening raises the
voltage, and the voltage opens more gates. In the artery the loop
through the blood has the wrong sign. When the muscle squeezes, the
ring's pressure rises and less blood flows in, which would close m. The
model therefore puts the positive feedback inside the muscle, as the
term k · m · h: an NC that has begun to open helps itself to open
further. In the muscle cell this is the role of its own membrane, where
stretch-activated and calcium channels depolarize the cell and open
more calcium channels. With k = 1 the opening is all-or-none; with
k = 0 it is graded and short (Section 3.6). The positive feedback uses
G/G~max~, so it works for any exponent n.

### 3.4 Inactivation

h is slow (τ~h~ = 170 ms, twenty to a hundred times slower than the
sodium inactivation of a nerve) and is closed by two things.

**Steady high pressure.** h∞ is the share of NC that is available at a
given pressure. It is the analog of the steady inactivation curve of
the sodium channel, which falls with depolarization. P~half~ is the
pressure at which half of NC is inactivated. Injury depolarizes a nerve
fibre and inactivates its sodium channels. In the same way, surgical
dissection is modelled as a lower P~half~, which inactivates NC at
normal blood pressure.

**Every opening.** The factor (1 − m) pulls h toward zero whenever m is
open. Hodgkin and Huxley took m and h to be independent. Later
recordings showed that sodium channels inactivate mostly from the open
state (Armstrong and Bezanilla, 1977; Aldrich, Corey and Stevens, 1983),
which is what this coupling does. It ends every opening even when
pressure is low, and it makes the element refractory until h has
recovered.

### 3.5 Side by side

| | Sodium channel | NC of the artery |
|---|---|---|
| element | conductance g~Na~ · m³ · h | capacitance −G~max~ · C · m · h |
| driving force | V − E~Na~ | pressure above diastolic, up to 50 mmHg |
| activation m | opened by depolarization | opened by a jump of flow |
| regenerative loop | through the membrane voltage | inside the muscle, term k · m · h |
| inactivation h | closed by steady depolarization | closed by steady high pressure |
| coupling of h to m | none in HH, present in real channels | factor (1 − m) |
| half-inactivation | V~1/2~ | P~half~ |
| injury | depolarizes the fibre, h falls | dissection lowers P~half~, h falls |
| recovery from injury | hyperpolarizing current | probe current or adrenaline raise P~half~ |
| time constants | m: 0.1 to 0.5 ms, h: 1 to 10 ms | m: 5 ms, h: 170 ms, muscle: 15 ms |
| power supply | ion gradients | muscle metabolism |

In the nerve both gates read the same signal, voltage. Here flow opens
and pressure closes, so the element depends on current and voltage at
once.

### 3.6 NC is a monostable

![Figure 3. The gates of NC.](case2_gates.png)

**Figure 3.** NC alone, with pressure held constant and flow changed in
steps, as in a voltage clamp. Top left: h∞ against steady pressure for
the three states of the artery used below. Top right: response to flow
jumps of four sizes. Bottom: the threshold at four pressures, and
recovery after one opening.

At low pressure a jump of 0.25 units does almost nothing and a jump of
0.30 gives the full response. Anything larger gives the same response
again. Under the clamp the opening lasts 120 ms whether the jump lasted
10, 30 or 100 ms. In the beating artery it is shorter, about 60 ms,
because the pulse itself raises pressure and inactivates h. Without
self-excitation (k = 0) the opening shrinks to 10 to 12 ms and its
height depends on the jump. Closer to P~half~ the threshold moves up and
the step becomes softer.

Recovery is slow, as expected from τ~h~ = 170 ms: a second jump one rat
heartbeat (141 ms) after the first opens NC to about half the first
height. In the beating artery this is enough, because each beat finds
h at the same partly recovered level, and the beats stay equal.

### 3.7 Values

| Quantity | Value | Where it comes from |
|---|---|---|
| Heart rate, pulse pressure | 7.1 Hz, 34 mmHg | rat recordings |
| Diastolic pressure | 90 mmHg | close to the rat recordings |
| Diameter | 0.5 mm | estimate in Tarakanov 2021 |
| Blood density, viscosity | 1060 kg/m³, 3.5 mPa·s | standard |
| Elastic wave speed c₀ (sets C) | 10 m/s | assumed |
| Ring length | 1 mm | short against the wavelength |
| G~max~ | 23.5 | fitted |
| J~half~ | 0.365 | fitted |
| τ~m~, τ~h~, τ~w~ | 5, 170, 15 ms | fitted |
| P~half~ after dissection | 39 mmHg | fitted |
| P~half~, moderate probe current | 90 mmHg | smallest swing of the fitted model |
| P~half~, probe current 2 mA | 130 mmHg | chosen, deep in the active range |
| n, J~slope~, P~slope~, P~max~, k, τ~s~ | 1, 0.05, 8 mmHg, 50 mmHg, 1, 10 ms | chosen |

R, L and C follow from Poiseuille flow in a tube: per metre,
R = 8πμ/A², L = ρ/A and C = A/(ρc₀²), with A the lumen area.

## 4. Fitting the gates to the experiments

### 4.1 What was measured

The rat experiments give these numbers for a 4 mm segment of the
femoral or carotid artery, isolated over 12 to 14 mm and recorded in
situ:

- **Size.** Switching the probe current from 0.2 to 2 mA turned the
  segment from passive to active and raised the swing of impedance
  11-fold (range 7 to 15, n = 28; Revenko et al., 2019). The ratio of
  active to passive reactivity was 10 (7 to 18) in 30 rats, and the two
  were correlated, RR = 31 + 7.6 · RE (Tarakanov et al., 2021).
- **Timing.** In active mode the constriction starts at the onset of
  the pressure upstroke and lasts nearly to the pressure peak, and the
  artery then dilates actively while pressure falls (2019). The
  arterial potential lasts about 50 ms and peaks in the middle of the
  constriction (Revenko et al., 2018).
- **Intermediate mode.** Under a moderate current the constriction comes
  late, near the peak of pressure, after a passive widening, and the
  swing is smaller than in either the passive or the active mode
  (2019). It can fall nearly to zero ("pseudo-rigidity", 2023).
- **Blood loss.** In bled rats the segment went from passive through
  intermediate to active as blood pressure fell below 13 (8 to 15)
  mmHg, with a pulse of only a few mmHg (Revenko et al., 2023).

### 4.2 How the fit was done

The model artery copies the experiment: 40 rings (4 cm) in which only
rings 21 to 24 (4 mm) carry the state under test, the rest being
passive. The script `fit.py` runs this artery in the three states and
sums squared, scaled misses of the targets above:

- active (P~half~ = P~dia~ + 40): swing 10.5 times passive within a
  factor 1.5, phase at most 20°, early widening at most 10% of the
  swing, narrowest between 25 and 50 ms, NC open 40 to 60 ms;
- intermediate: across seven values of P~half~ around P~dia~, the
  smallest swing at most 0.25 times passive;
- blood loss, dissected segment, pulse 6 mmHg: phase above 150° at
  20 mmHg, between 60° and 120° at 13 mmHg, below 45° at 8 mmHg.

Six numbers were free: G~max~, J~half~, τ~m~, τ~h~, τ~w~ and the
P~half~ of the dissected segment. The time constants were kept far
above those of a nerve: τ~m~ ≥ 5 ms, τ~h~ ≥ 50 ms, τ~w~ ≥ 10 ms. A
Nelder-Mead search was run for n = 1 (200 trials, about an hour).

On a single ring the three exponents gave almost the same cost (4.6,
4.8 and 5.0 for n = 1, 2, 3). The 4 mm segment was fitted with n = 1
only, because one search takes about an hour. Its cost fell to 2.7.

### 4.3 Result

| Target | Rats | Model |
|---|---|---|
| active / passive swing | 11 (7 to 15) | 9.7 |
| active phase | near 0° | 40° |
| widening before the constriction | none to little | about 5% of the swing, first 17 ms |
| narrowest point | near the pressure peak (30 ms) | 43 ms |
| electrical impulse / NC open | about 50 ms | 60 ms |
| smallest intermediate swing | below passive, down to about 0 | 0.49 of passive |
| blood loss: passive above | about 15 mmHg | 25 mmHg |
| blood loss: active below | 13 (8 to 15) mmHg | 20 mmHg |

Two things stand out.

**The fitted gates are slow, but not as slow as smooth muscle is
usually thought to be.** Activation sat at its lower bound of 5 ms. The
recordings show the artery constricting during an upstroke that lasts
only 30 ms, and a slower activation cannot do that. Inactivation,
170 ms, is longer than a rat heartbeat, so each beat starts with NC
only partly recovered.

**The size of the active swing comes out right, and so does the
Frank-Starling-like correlation.** In the model |NC| = G · C, so an
artery with a more compliant wall (larger C) also has a larger NC.
Active and passive swings then grow together, as in the regression of
Tarakanov et al. (2021).

The active phase stays at 40° because the first 17 ms of each beat,
before NC opens, are passive. The blood-loss threshold is 20 to 25 mmHg
rather than 13. Near that threshold the segment needs several beats to
ignite, so the 8-beat runs of the fit saw it as passive at 20 mmHg,
while the 10-beat runs of Section 5 see it as active.

## 5. Step one: a short segment

Revenko's specification starts with one ring, short against the
wavelength. A ring driven directly by the heart pulse, however, sees a
larger jump of flow than a piece of artery that has blood upstream and
downstream of it, and fires more easily. The fit was therefore made on
the arrangement of the experiments, and this section uses it too: a
4 mm segment, still short against the wavelength, in the middle of a
4 cm passive artery.

![Figure 4. The 4 mm segment in three modes.](case3_ring.png)

**Figure 4.** The middle of a 4 mm segment driven by the rat pulse.
"−area" is the lumen area upside down, so that it moves like electrical
impedance: up means constriction. The dotted line marks G = 1. Bottom
row: the loops, then the size and phase of the pulsation against
pressure. Phase 180° is passive, 0° is active.

| Mode | P~half~ | Largest G | Area swing | Relative to passive | Phase |
|---|---|---|---|---|---|
| passive (dissected) | 39 | 0 | 3.5% | 1 | 180° |
| intermediate (moderate current) | 90 | 2.4 | 1.7% | 0.49 | 164° |
| active (2 mA) | 130 | 13.8 | 33.5% | 9.7 | 40° |

In intermediate mode the segment widens for the first 20 ms, then NC
opens and holds it at its resting size through the rest of the beat:
the swing is half the passive one. This is the late, short constriction
during the pressure front that Revenko et al. (2019) describe. In
active mode the segment widens by 1.3% during the first 17 ms, then
constricts by 32% and is narrowest at 43 ms, 13 ms after the pressure
peak.

### 5.1 Pressure selects the mode

The gate h reads pressure only through the distance to P~half~. Raising
blood pressure by 10 mmHg and lowering P~half~ by 10 mmHg have the same
effect on h. The sweep of Figure 4 (bottom) shows:

- 5 mmHg or more above P~half~ the segment is passive, with the swing
  growing back from 0.6 to 1 of the passive one;
- at P~half~ itself it is intermediate, with the smallest swing, 0.49;
- 5 mmHg below P~half~ it is active, and 15 mmHg below it the swing is
  8 times the passive one.

The step from passive to active is steep: it takes 10 mmHg. A stable
intermediate mode needed a narrow range of probe current in the
experiments (0.3 to 0.5 mA), which agrees.

### 5.2 Blood loss

Blood pressure no longer acts only through h. The trigger reads the
flow jump relative to the resting flow, so a falling pressure also makes
the same pulse a stronger stimulus. The dissected segment (P~half~ =
39 mmHg) with a pulse of 6 mmHg behaves as follows:

| Diastolic pressure, mmHg | 40 | 30 | 25 | 20 | 15 | 13 | 10 | 5 |
|---|---|---|---|---|---|---|---|---|
| phase, ° | 180 | 180 | 179 | 52 | 38 | 36 | 33 | 30 |
| swing / passive | 0.97 | 0.89 | 0.75 | 11.1 | 9.6 | 9.9 | 10.0 | 10.0 |

The segment stays passive down to 25 mmHg, shrinks its swing as it
nears the threshold, and is active at 20 mmHg and below. The rats
switched at 13 (8 to 15) mmHg. The model threshold is therefore too high
by about 10 mmHg, but it has the right features: a 6 mmHg pulse is
enough, and the swing shrinks just before the switch, as in an
intermediate mode.

### 5.3 What does not fit

- **Active phase 40°, not near 0°.** NC opens only after the flow has
  jumped. During the first 17 ms the segment widens passively.
- **Muscle pressure.** The active swing of 33% of the lumen area
  corresponds to a muscle pressure Pm of up to 455 mmHg. Pm is the
  shift of the wall's resting volume written in pressure units, not a
  force the muscle has to develop against the blood. Still, 33% is far
  more than the 1 µm change of diameter (0.4% of area) that Tarakanov
  et al. (2021) estimated from impedance. The ratio of active to
  passive swing was fitted; the absolute size was not. Either the
  model wall is too soft (c₀ = 10 m/s), or the impedance of the segment
  contains tissue that does not move, which shrinks the measured
  change. The ratio is unaffected in both cases.

## 6. Step two: the wave

![Figure 5. The wave along the artery.](case4_wave.png)

**Figure 5.** 200 rings (20 cm) in the same state everywhere.

| Pulse height, mmHg | inlet | 5 cm | 10 cm | 15 cm |
|---|---|---|---|---|
| passive | 33.6 | 19.6 | 11.8 | 7.8 |
| intermediate (P~half~ = 90) | 34.6 | 81 | 144 | 206 |
| active (P~half~ = 130) | 42 | 464 | 692 | 701 |

With the fitted gain a long artery cannot be intermediate or active
everywhere. At P~half~ up to 80 mmHg the pulse fades as in a passive
artery. At 82 mmHg it fades more slowly (0.53 of the inlet height at
10 cm against 0.35). From 84 mmHg on it grows along the artery, and the
beats alternate between a large and a small one. In the intermediate
and active states the pulse reaches hundreds of mmHg. This is the
amplifier of Section 2.5 connected in a long row, with G up to 14
instead of 3 in version 6.

The experiments activated 4 mm of artery, and the model agrees with
them for a short segment. For a whole artery the model says one of two
things: either only short stretches are ever active at the same time,
or something that the model lacks limits NC in a long artery, for
example a muscle that cannot follow beat after beat, or a feedback from
the arterial tree.

![Figure 6. Active segments of different length.](case5_segment.png)

**Figure 6.** Left: a 4 mm active segment in an otherwise passive
artery, and a point 2 cm upstream. Right: phase in the middle of the
active segment as the segment gets longer.

| Active segment | 4 mm | 10 mm | 2 cm | 5 cm | 10 cm |
|---|---|---|---|---|---|
| phase in the middle | 40° | 46° | 45° | 66° | 79° |
| pulse in the middle, mmHg | 28 | 36 | 73 | 269 | 484 |

Up to 1 cm the segment pulses actively and raises the local pulse
moderately, to 28 and 36 mmHg against 20 mmHg at the same place in a
passive artery. From 2 cm on it amplifies the pulse strongly, and its
phase drifts toward 90°.

## 7. What the formulas say about the experiments

- **The mode is set by one number, G, against 1.** Anything that
  changes G (blood pressure through h∞ and the trigger, P~half~ through
  dissection or current, G~max~ through the amount of muscle) moves the
  artery between the modes.
- **Phase measures the sign of C − |NC|.** The impedance phase of 180°
  or 0° is the sign of the effective capacitance. An intermediate phase
  means the sign changes during the beat, as G crosses 1.
- **Active swing grows with passive swing.** |NC| = G · C makes the two
  proportional, the arterial version of the Frank-Starling law found by
  Tarakanov et al. (2021).
- **The active muscle must not be instantaneous.** Section 2.5 gives
  the largest growth rate, (G − 1)/τ~w~. The faster the muscle, the
  faster ripples grow, and an instant muscle makes the problem
  unsolvable.

## 8. Checks

- The passive row of rings was compared with the exact theory of a
  transmission line. Pulse heights at 2, 5 and 10 cm agree within 0.2%
  and phases within 0.05°.
- Blood volume in the fully active artery is conserved to 4 parts in
  10 million.
- Rings of 0.5 mm instead of 1 mm change the pulse heights by less than
  2.5% in the intermediate and active arteries.
- The fitted values, rounded for Section 3.7, give the same cost as the
  fit itself (2.69 against 2.67).
- With the parameters of version 6 the code of version 7 printed the
  numbers of version 6, so the rewrite in terms of Pm and G is exact.

## 9. Limitations, and questions for S. V. Revenko

- Six constants were fitted to seven kinds of measurement. All of them
  are medians over rats; the fit says that one set of gates can produce
  them, not that the rat artery has these values.
- The search stopped at the bound τ~m~ = 5 ms. The data want an
  activation at least this fast.
- The regenerative loop of activation sits inside the muscle (term
  k · m · h) and not in the circuit. It stands for the muscle membrane,
  which the model does not describe.
- NC acts on the pressure above diastolic and not on the full pressure.
  This is what makes G = 1 mean "rigid".
- R and L do not change with the lumen, which matters at 33% change of
  area.
- The passive wall does not soften at low pressure. The rats' passive
  swing per mmHg rose 3.2-fold during blood loss (2023), which the model
  does not include.
- The pulse during blood loss was taken as 6 mmHg. A measured curve of
  pulse against diastolic pressure would sharpen the threshold test.

Questions:

1. Is a 5 ms activation and a 15 ms muscle lag acceptable for the
   smooth muscle of a rat femoral artery? The fit cannot do with less.
2. Is a long artery ever active along its whole length, or only in
   short stretches? The model allows only the second.
3. What was the pulse pressure at the moment of the switch in the
   blood-loss experiments?
4. Is the regenerative step of the muscle, k · m · h, acceptable, or
   should the muscle membrane get its own voltage equation?

## 10. How to run

```
cd vessel_7
python run_cases.py > run.log
python fit.py 1 > fit.log
```

`run_cases.py` takes about 15 minutes and writes `run.log`, which holds
the numbers behind the tables and figures, and the five plots. `fit.py`
repeats the fit for the exponent given (about an hour).

- `ring_model.py`: equations (1) to (7), and the row of rings.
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
6. Armstrong CM, Bezanilla F. Inactivation of the sodium channel.
   II. Gating current experiments. J Gen Physiol. 1977;70:567-590.
7. Aldrich RW, Corey DP, Stevens CF. A reinterpretation of mammalian
   sodium channel gating based on single channel recording. Nature.
   1983;306:436-441.
8. Miller JM. Dependence of the input impedance of a three-electrode
   vacuum tube upon the load in the plate circuit. Scientific Papers of
   the Bureau of Standards. 1920;15:367-385.
9. S. V. Revenko, personal communication, December 2026: the negative
   capacitance and its properties.
