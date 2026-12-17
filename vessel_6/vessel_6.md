# An artery with a negative capacitance

Version 6 of the vessel model, December 2026. Built to the
specification of S. V. Revenko, who proposed the negative capacitance.

![Figure 1. Electrical circuit of the artery. A: one ring. B: the
artery as a row of rings.](circuit_diagram.svg)

**Figure 1.** A: a short ring of the artery as an electrical circuit.
Voltage stands for blood pressure and current for blood flow. R and L
are in series along the flow. Two capacitances in parallel lead to
ground. C is the ordinary elasticity of the wall. NC is a negative
capacitance and stands for the muscle: where C makes the artery widen
with pressure, NC makes it narrow. B: many such rings in a row.

## 1. Summary

In version 5 the muscle was a source of pressure in series with the
wall. Here it is a negative capacitance in parallel with it. The change
pays off at once, because the three modes of pulsation become three
relations between two numbers:

| Mode | Relation | What the artery does when pressure rises |
|---|---|---|
| passive | NC is close to 0 | widens |
| intermediate | \|NC\| is close to C | hardly moves |
| active | \|NC\| is larger than C | narrows |

NC follows equations of the sodium-channel type. Flow opens it,
pressure inactivates it.

- **Blood pressure alone switches the modes.** Lower the pressure and
  the same ring goes from passive through intermediate to active. This
  is the order seen in rats during blood loss. Version 5 could not do
  it.
- **"Surgical depolarization" gets a number.** If dissection shifts
  the inactivation curve of NC by about 70 mmHg to lower pressures, the
  model artery is passive at normal pressure and turns active near
  14 mmHg. The rats did so at 13 (8 to 15). The curve was placed to fit
  this number, so the agreement is a calibration and not a proof.
- **The intermediate artery sustains the pulse.** With
  \|NC\| close to C the pulse settles at 23 mmHg after about 5 cm and
  keeps that height. The passive pulse has faded to 8 mmHg by 15 cm.
- **A negative capacitance cannot be instantaneous.** If it were, a
  long active artery would have no stable solution at all. The muscle
  has to lag behind pressure and has to saturate.
- **Three things do not fit.** The active swing is 2.1 times the
  passive one, while rats show 11. The ring in intermediate mode loses
  37% of its passive swing, not all of it. A long fully active artery
  amplifies the pulse to heights nobody has seen.

## 2. The ring

### 2.1 What stayed from version 5

R, L and C are the same, with the same values. R is the friction of the
blood and L its inertia. They are in series because the same blood both
rubs and accelerates. With the two in parallel, steady flow would pass
through L without any resistance. C is how easily the wall stretches,
dV/dP, and does not say how much blood the ring holds.

### 2.2 What a negative capacitance means

A normal capacitance stores more charge at higher voltage. A negative
one stores less. For an artery the charge is the volume of the ring, so
NC is a part of the wall that gives up volume when pressure rises: the
muscle answers stretch with a squeeze. In parallel the two add up:

  extra volume = (C - |NC|) · P

When |NC| = C the bracket is zero. Pressure rises and falls, the volume
stays, and the artery behaves as if it were made of steel. Revenko et
al. (2023) called this state pseudo-rigidity. It needs no special
assumption about the wall, only two opposite reactions of equal size.

No passive material has a negative capacitance. It takes a source of
energy, which is why physicists use it to describe parametric
amplifiers. In the artery the energy comes from the muscle.

![Figure 2. A constant negative capacitance.](case1_negative_capacitance.png)

**Figure 2.** A ring with a constant NC under the rat pulse. Left: its
volume over one beat. Right: the size of the pulsation against NC.

### 2.3 Two properties NC must have

The specification gives the size of NC and what it depends on. The
equations of a long artery demand two more things.

**NC has to lag behind pressure.** Take a long artery with |NC| larger
than C and an instant response. A disturbance grows instead of
travelling, and the shorter it is, the faster it grows. At |NC| = 2C a
ripple 10 cm long grows at a rate of 452 per second, one of 2 mm at
31,205. Cut the artery into finer rings and the result gets worse
without limit, so the problem has no meaningful solution. If the muscle
follows pressure with a delay τ_w, every ripple grows at a limited
rate, at most

  (|NC| / C - 1) / τ_w

which for |NC| = 2C and τ_w = 3 ms is about 330 per second. The artery
is still an amplifier, but one that can be computed and that could
exist. Below |NC| = C nothing grows.

The delay has a price. Even a permanent |NC| = C now leaves 22% of the
passive swing, because the muscle is always slightly late.

**NC has to saturate.** No muscle pulls without limit. The model muscle
stops responding once pressure is 50 mmHg above diastolic, and it does
not respond to pressure below diastolic. The sodium current has a
similar limit, its reversal potential.

## 3. The gates of NC

### 3.1 The equations

The size of NC is a product of two gates, like a sodium conductance:

  |NC| = 4 · C · m · h

**m, activation, opened by flow (current).** It reacts to a jump J, the
flow above its own average over the last 10 ms:

  τ_s · ds/dt = Q - s,  J = max(Q - s, 0) / Q₀

  τ_m · dm/dt = m∞(J + k · m · h) - m

  m∞(u) = 1 / (1 + exp((0.35 - u) / 0.05))

The term k · m · h is self-excitation: an NC that has begun to open
helps itself to open further.

**h, inactivation, closed by pressure (voltage).**

  τ_h · dh/dt = h∞(P) · (1 - m) - h

  h∞(P) = 1 / (1 + exp((P - P_half) / 8 mmHg))

Here P is the full blood pressure. h∞ is the steady value of NC that
Revenko's letter describes: the lower the pressure, the higher it is,
and at high enough pressure it is zero. The factor (1 - m) closes the
gate after each opening.

**The volume held by NC** follows with the delay of Section 2.3:

  τ_w · dw/dt = -|NC| · P_pulse - w

where P_pulse is the pressure above diastolic, kept between 0 and
50 mmHg.

### 3.2 The parallel with the sodium channel

| Sodium channel | NC of the artery |
|---|---|
| conductance g · m³ · h | capacitance 4C · m · h |
| opened by depolarization | opened by a jump of flow |
| inactivated by steady depolarization | inactivated by steady high pressure |
| half-inactivation voltage | P_half |
| injury depolarizes the fibre, channels inactivate | dissection lowers P_half, NC inactivates |
| hyperpolarizing current brings the spike back | probe current (or adrenaline) raises P_half |

There is one difference. In the nerve both gates read the same signal,
voltage. Here flow opens and pressure closes, so the element depends on
current and voltage at once, as the specification asks.

### 3.3 NC is a monostable

![Figure 3. The gates of NC.](case2_gates.png)

**Figure 3.** NC alone, with pressure held constant and flow changed in
steps, as in a voltage clamp. Top left: the available share of NC
against steady pressure for the three states of the artery used below.
Top right: response to flow jumps of four sizes. Bottom: the threshold
at four pressures, and recovery after one opening.

At low pressure a jump of 0.2 Q₀ does almost nothing and a jump of
0.25 Q₀ gives the full response. Anything larger gives the same
response again. (Q₀ is the flow of one normal pulse, 27 µL/s.) The
opening lasts 39 to 40 ms whether the jump lasted 10, 30 or 100 ms.
This is a one-shot element in the strict sense. Without
self-excitation (k = 0) the opening shrinks to about 10 ms and its
height depends on the jump.

Closer to P_half the threshold moves up and the step becomes softer.
At 10 mmHg above P_half it is a slope. One rat heartbeat (141 ms) is
enough for 92% recovery.

### 3.4 Values

| Quantity | Value | Where it comes from |
|---|---|---|
| Heart rate, pulse pressure | 7.1 Hz, 34 mmHg | rat recordings |
| Diastolic pressure | 90 mmHg | close to the rat recordings |
| Diameter | 0.5 mm | estimate in Tarakanov 2021 |
| Blood density, viscosity | 1060 kg/m³, 3.5 mPa·s | standard |
| Elastic wave speed (sets C) | 10 m/s | assumed |
| P_half after dissection | 20 mmHg | fitted to the 13 mmHg threshold in blood loss |
| P_half of the intact artery | 90 mmHg | chosen to give intermediate mode |
| P_half under probe current | 130 mmHg | chosen to give active mode |
| Largest \|NC\| | 4 C | chosen |
| k, saturation | 1, 50 mmHg | chosen |
| τ_s, τ_m, τ_h, τ_w | 10, 3, 50, 3 ms | chosen |

Only one constant of NC, the P_half of the dissected artery, is tied to
a measurement. The rest show that such an element can work. They are
not measured properties of a rat artery.

## 4. Step one: one ring

![Figure 4. One ring in three modes.](case3_ring.png)

**Figure 4.** One ring driven by the rat pulse. "-area" is the lumen
area upside down, so that it moves like electrical impedance: up means
constriction. The dotted line marks |NC| = C. Bottom row: the loops,
then the size and phase of the pulsation against pressure. Phase 180
degrees is passive, 0 is active.

| Mode | P_half | Largest \|NC\|/C | Area swing | Relative to passive | Phase |
|---|---|---|---|---|---|
| passive | 20 | 0 | 4.2% | 1 | 180° |
| intermediate | 90 | 1.15 | 2.7% | 0.63 | 144° |
| active | 130 | 3.06 | 8.7% | 2.06 | 20° |

The intermediate trace has the shape described by Revenko et al.
(2019). The artery starts to widen, and in the middle of the upstroke
the muscle stops it and brings it back to its resting size while
pressure is at its peak. When NC closes, the artery widens a second
time.

In active mode the ring widens for the first 13 ms (18 in version 5)
and is narrowest at 31 ms, together with the pressure peak at 30 ms.

### 4.1 Pressure selects the mode

The model depends on pressure only through the distance to P_half.
Raising blood pressure by 10 mmHg and lowering P_half by 10 mmHg are
the same thing. One curve therefore describes blood loss, dissection
and probe current together (Figure 4, bottom row):

- 20 mmHg or more above P_half the ring is passive;
- within a few mmHg of P_half it is intermediate, with the smallest
  swing;
- the phase crosses 90 degrees 6 mmHg below P_half, and from about
  20 mmHg below it the ring is fully active.

A dissected artery with P_half = 20 mmHg crosses over at 14 mmHg.
The same artery at normal pressure is deep in the passive range, and to
make it active P_half has to rise by roughly 100 mmHg. In this model
that is the work done by the probe current.

### 4.2 What does not fit

**The intermediate ring is not rigid.** It keeps 63% of the passive
swing. Nearly all of this comes from timing. NC opens only after flow
has jumped, about 15 ms into the beat, and closes before pressure has
fallen. Full rigidity needs an NC that equals C through the whole beat.

**The active swing is too small**, 2.1 against 11 (7 to 15) in rats. To
reach 11, the largest |NC| would have to be 13 C. The area would then
change by 46% per beat and the muscle would have to produce about
420 mmHg. Version 5 had the same difficulty and needed 380. Two
different descriptions of the muscle give the same answer, so the
trouble is probably elsewhere: the impedance signal may contain more
than the lumen.

**A weak pulse does not fire NC.** The crossover at 14 mmHg was computed
with a pulse of normal size. At 10 mmHg of diastolic pressure the
dissected ring becomes active only if the pulse is 19 mmHg or more. In
the bled rat shown by Revenko et al. (2023, Fig. 2) the pulse in active
mode was only about 5 to 6 mmHg, as far as one can read it from the
plot.

There is a simple cure. Let the trigger read the jump relative to the
resting flow, which falls together with pressure. With a pulse of
6 mmHg the dissected ring is then passive at 25 mmHg of diastolic
pressure (phase 177°), intermediate at 20 (120°) and on the active side
at 15 (63°). We kept the fixed threshold in the other runs, where
pressure is normal and the two versions are identical.

The same figure shows something else. Active pulsing during blood loss
was weaker than passive pulsing before it, not 11 times stronger. In
terms of the model, |NC| exceeded C only slightly there.

## 5. Step two: the wave

### 5.1 Fading, sustained, growing

![Figure 5. The wave along the artery.](case4_wave.png)

**Figure 5.** 200 rings (20 cm) in the same state everywhere. Note the
different vertical scales of the active column.

| Pulse height, mmHg | inlet | 5 cm | 10 cm | 15 cm |
|---|---|---|---|---|
| passive | 33.6 | 19.6 | 11.8 | 7.8 |
| intermediate | 33.6 | 24.8 | 23.2 | 23.6 |
| active | 34.6 | 104 | 157 | 196 |

The intermediate artery is the interesting one. In version 5 its pulse
faded like the passive one. Now each ring gives the wave about as much
as viscosity takes, and the height stays at 23 to 24 mmHg between 10 and
15 cm. A nerve impulse is sustained in the same way. If most major
arteries really work in intermediate mode, this would be a reason for
it: the pulse loses a third of its height at first and nothing after
that, and it does not grow dangerously.

The margin is narrow. With P_half at 85 mmHg the pulse fades as in a
passive artery. At 92.5 it reaches 10 cm at its full initial height,
and at 95 it is already twice as high.

The intermediate wave also changes its shape. It becomes a train of
short peaks about 10 ms apart. Halving the length of the rings does not
change the heights, so the peaks belong to the model and are not an
artifact of the calculation. Whether they belong to arteries is an open
question.

**The wave runs faster.** Over the first 5 cm the passive upstroke
travels at 7.0 m/s and the intermediate one at 12.4 m/s. Revenko et
al. (2023) point out that in a truly rigid artery the pulse would move
at the speed of sound. In the model it does not come close, because NC
is open for only part of the beat and lags behind pressure.

**The fully active artery is not realistic.** The pulse grows to almost
200 mmHg and then swings 65 mmHg below diastolic. It is limited only by
the saturation of the muscle. This is what an amplifier does when many
stages are connected in a row. Active stretches of an artery should
therefore be short, or NC only slightly larger than C.

### 5.2 A short active segment

![Figure 6. Active segments of different length.](case5_segment.png)

**Figure 6.** Left: a 4 mm active segment in an otherwise passive
artery, and a point 2 cm upstream. Right: phase in the middle of the
active segment as the segment gets longer.

This is the arrangement of the rat experiments, where the current
passed through 3 to 5 mm of the artery. The segment constricts with
pressure (phase 32°, swing 5.9%) and the artery upstream stays passive.

Segments up to 5 cm remain active, with phases of 18 to 32 degrees. At
10 cm the phase is 67°, and in the fully active artery it passes 90°
near 10 cm. Version 5 lost the active phase sooner, at 45° for 2 cm.
The reason for the loss is the same: a ring can narrow only if more
blood leaves it than enters, and in a travelling wave the upstroke
reaches the upstream side first.

## 6. Answers to the letter

**Two capacitances in parallel?** Agreed, and the model confirms the
gain. Version 5 needed an adjustable "involvement" to choose the mode.
Here the mode follows from pressure.

**Is the artery rigid in intermediate mode?** In the model, partly: its
swing is 0.63 of the passive one, and with an NC that stayed equal to C
it would be 0.22. Ultrasound supports "partly" for people. Benetos et
al. (1993) measured a change of diameter of 3.5% per beat in the common
femoral artery of 78 people, against 6.1% in the carotid, even though
the pulse pressure in the femoral artery was higher. The femoral artery
is stiffer, but it moves.

**The silence under the stethoscope** is weaker evidence. The sounds
heard over a squeezed artery come from disturbed flow at the narrowing.
An open artery with smooth flow is silent whether its wall moves or
not.

**Pressure along the arterial tree.** The letter explains passive
aorta, intermediate large arteries and active small ones by falling
pressure. In the model this works if pressure falls by some tens of
mmHg. Between the aorta and the wrist, however, mean pressure drops by
only a few mmHg, and the large fall comes later, in arterioles. The
difference between aorta and radial artery therefore has to come from
the wall: more muscle, or a higher P_half. Nothing in the equations has
to change for that.

**Who coined "surgical depolarization"?** We could not find out. Two
web searches in December 2026 found no paper that uses the phrase as a
term. An AI model cannot tell where its own phrase came from, and it
may have put the words together itself. The phenomenon is old. The
established names for the electrical side of it are injury potential
and demarcation potential, from nineteenth-century electrophysiology.
The group's own paper of 2019 already describes depolarization of
arterial muscle "caused by surgical aggression". If the term is new, it
can be introduced in print with a definition.

## 7. Checks

- The passive row of rings was compared with the exact theory of a
  transmission line. Pulse heights at 2, 5 and 10 cm agree within 0.2%
  and phases within 0.03 degrees.
- Blood volume in the fully active artery is conserved to 9 parts in a
  million.
- Rings of 0.5 mm instead of 1 mm change the pulse heights by less than
  1% in the intermediate and active arteries.
- In the three named modes the last four beats at 10 cm are equal to
  within 0.2 mmHg.

## 8. Limitations, and questions for S. V. Revenko

- The constants of NC were chosen, with the one exception named in
  Section 3.4.
- NC multiplies the pulse above diastolic pressure and not the full
  pressure. This is what makes |NC| = C mean "rigid". If NC worked on
  the full pressure, every opening would squeeze the artery, even in a
  beat without a pulse.
- R and L do not change with the lumen. This is acceptable at a 10%
  change of area and not at 46%.
- The muscle responds within milliseconds, fast for smooth muscle. The
  recordings demand it and the model takes it as given.
- Impedance is not calibrated in Ohms. We compare phases, shapes and
  ratios.

Questions:

1. Is NC in the resting artery, before the flow jump, zero or already
   close to C? We assumed it is nearly zero and that pressure sets how
   much *can* open. An NC that is always partly open would make the
   intermediate artery much stiffer.
2. Does the trigger compare the flow jump with the current flow? The
   blood-loss recordings suggest that it does (Section 4.2).
3. At which blood pressure does the switch happen with the probe
   current on? The model predicts a shift of the threshold by as many
   mmHg as the current moves P_half. A curve of threshold pressure
   against current would measure "surgical depolarization" directly.

## 9. How to run

```
cd vessel_6
python run_cases.py > run.log
```

It takes about three minutes and writes `run.log`, which holds the
numbers behind the tables and figures, and the five plots.

- `ring_model.py`: the ring, the gates of NC and the row of rings.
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
6. Benetos A, Laurent S, Hoeks AP, Boutouyrie PH, Safar ME. Arterial
   alterations with aging and high blood pressure. A noninvasive study
   of carotid and femoral arteries. Arterioscler Thromb.
   1993;13(1):90-97. https://pubmed.ncbi.nlm.nih.gov/8422344
7. S. V. Revenko, personal communication, December 2026: the negative
   capacitance and its properties.
