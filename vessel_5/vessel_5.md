# An electrical model of an artery with a monostable muscle

Version 5 of the vessel model, December 2026. Built to the
specification of S. V. Revenko.

![Figure 1. Electrical circuit of the artery. A: one ring. B: the
artery as a row of rings.](circuit_diagram.svg)

**Figure 1.** A: a short ring of the artery as an electrical circuit.
Voltage stands for blood pressure and current for blood flow. The
longitudinal branch is a resistance R in parallel with an inductance
L. The branch to ground is the elasticity of the wall, C, in series
with the muscle, M. The muscle is a monostable: it rests until a jump
of flow through the ring fires it, squeezes the artery once, lets go
and returns to rest. B: many such rings in a row make an artery.

## 1. Summary

An artery can pulsate passively, like a rubber tube, or actively, by
squeezing itself on every beat. We describe both with one small
circuit. Three passive elements (R, L, C) are enough for the passive
artery. One more element, the monostable, adds the active behaviour,
and a single number g, its involvement, moves the artery from one mode
to the other.

- **One ring gives all three modes.** With the monostable silent the
  ring widens as pressure rises. With moderate involvement it starts
  to widen and is then stopped by its own muscle, so it moves less
  than a passive ring. With full involvement it narrows while pressure
  is high, and the phase of its impedance flips from 180 to 6 degrees.
- **A row of rings carries a wave, and the muscle decides its fate.**
  The passive pulse fades to 35% of its height in 10 cm. At g near 0.5
  it keeps its height. Above that it grows.
- **A short active segment and a fully active artery behave
  differently.** A segment of 0.4 to 2 cm constricts in step with
  pressure, as in the rat recordings. When the whole artery is active,
  most of it does not. Conservation of blood volume explains why.
- **The model falls short on the size of active pulsing.** It gives a
  swing 2.1 times the passive one. The rats show about 11 times. To
  reach 11, the muscle would have to produce about 380 mmHg.

There are no nerves in this model, no Mayer waves and no breathing
waves. The only input is the heart pulse.

## 2. The elements

### 2.1 Why a short ring

A ring is 1 mm long. In the passive model artery the wave at the heart
rate is 614 mm long, so pressure is practically the same all over the
ring and one value of each quantity is enough.

| Hydraulic quantity | Electrical analog |
|---|---|
| pressure P | voltage |
| flow Q | current |
| resistance to flow, from viscosity | resistance R |
| inertia of the moving blood | inductance L |
| elasticity of the wall | capacitance C |
| muscle that narrows the artery | monostable source M |

### 2.2 R and L: the moving blood

R and L sit in parallel along the ring. The flow splits between them:

  Q = (P_in - P) / R + I_L,  L · dI_L/dt = P_in - P

Their values come from the diameter of the artery and the known
density and viscosity of blood. The textbook equation of motion for
blood in a tube puts resistance and inertia in *series* (the pressure
drop is the sum of the two). Any series pair can be replaced by a
parallel pair that behaves identically at one chosen frequency, and we
chose the heart rate. Section 5 shows what this choice changes.

### 2.3 C: elasticity, not capacity

C says how much the ring's volume changes when pressure changes by one
unit, C = dV/dP. It does not say how much blood the ring holds. A wide
stiff artery holds a lot of blood and has a small C. A narrow soft one
is the opposite. All volumes in the model are therefore *changes* from
the resting state between beats.

### 2.4 M: the monostable

The muscle acts as a source of pressure E in series with C:

  P = x / C + E

Here x is the extra volume of the ring. At a given blood pressure P, a
larger E leaves a smaller x. That is how the muscle narrows the artery.

The muscle has its own four equations, written in the spirit of the
sodium channel of Hodgkin and Huxley:

  τ_s · ds/dt = Q - s  (memory of the recent flow)

  τ_v · dv/dt = J + k · F - v  (trigger)

  τ_h · dh/dt = 1 / (1 + (v/v_off)⁴) - h  (readiness)

  τ_e · de/dt = F - e,  E = E_max · e  (contraction)

with

  J = max(Q - s, 0) / (1.2 · Q₀),  F = g · h · v⁴ / (v⁴ + v_on⁴)

In words: a *jump* of flow is flow above its own average over the last
15 ms, so a steady flow never fires the muscle. A jump pushes the
trigger v up. Once v passes its threshold it feeds itself through F,
as sodium current does in a nerve. High v then removes the readiness
h, as sodium channels inactivate, and everything returns to rest. The
only stable state is rest, which is what makes the element a monostable.

The **involvement g** runs from 0 to 1. It is the share of the trigger
that is available. Blocking sodium channels with tetrodotoxin
corresponds to g = 0.

### 2.5 Values

| Element | Value | Where it comes from |
|---|---|---|
| Heart rate, pulse pressure | 7.1 Hz, 34 mmHg | rat recordings |
| Diameter | 0.5 mm | estimate in Tarakanov 2021 |
| Blood density, viscosity | 1060 kg/m³, 3.5 mPa·s | standard |
| Elastic wave speed (sets C) | 10 m/s | assumed |
| R, L, C of one ring | 0.0173 mmHg·s/µL, 0.00367 mmHg·s²/µL, 0.000247 µL/mmHg | computed from the rows above |
| Q₀, flow of a full pulse | 27 µL/s | computed |
| Muscle pressure E_max | 160 mmHg (real peak 83 mmHg) | chosen |
| τ_s, τ_v, τ_h, τ_e | 15, 4, 25, 10 ms | chosen |
| k, v_on, v_off | 2, 0.5, 0.4 | chosen |

The rat was used because the three modes have been recorded on a single
artery only in rats. The monostable's constants are not measured
values. They were picked so that one squeeze fits inside a rat
heartbeat and the active artery beats regularly.

### 2.6 What we compare with the recordings

Revenko's group reads the mode from the electrical impedance of the
artery. Impedance rises when the artery narrows, so the figures show
the lumen area upside down ("-area"), and up means constriction. The
**phase** compares impedance with blood pressure at the heart rate:
180 degrees is passive, 0 degrees is active.

## 3. Step one: a single ring

### 3.1 The monostable on its own

![Figure 2. The monostable alone.](case1_monostable.png)

**Figure 2.** The monostable alone, given rectangular jumps of flow.

At full involvement the monostable ignores jumps below about 0.4 Q₀
and gives nearly the same squeeze for anything larger: from 0.5 to
2 Q₀ its height changes by 3%. The squeeze peaks 18 ms after the jump
and is 34 ms wide at half height. After 60 ms a second squeeze reaches
71% of the first. After one rat heartbeat (141 ms) recovery is 99%
complete.

Lower involvement makes the squeeze weaker and raises the threshold.
By g = 0.3 the step has become a gradual slope: too little of the
trigger is left for it to feed itself.

### 3.2 Three modes of pulsation

![Figure 3. One ring in three modes.](case2_ring.png)

**Figure 3.** One ring driven by the rat pulse. Top rows: pressure,
impedance-like signal and muscle pressure. Bottom row: the
pressure-impedance loops, then the size and phase of the pulsation for
every g.

| Mode | g | Area swing | Relative to passive | Phase | Muscle peak |
|---|---|---|---|---|---|
| passive | 0 | 4.2% | 1 | 180° | 0 |
| intermediate | 0.4 | 2.9% | 0.68 | 176° | 28 mmHg |
| active | 1 | 9.0% | 2.14 | 6° | 83 mmHg |

**Passive.** The area follows pressure exactly and the loop is a
straight line.

**Intermediate.** The ring widens for 20 ms. Then the weak, late
squeeze stops the widening and brings the ring back to its resting
size while pressure is still near its peak. Widening and squeezing
partly cancel, and the swing is the smallest of the three. Revenko et
al. (2019) describe the same thing: a delayed, weak and short
constriction, with oscillations smaller than in either of the other
modes.

**Active.** The squeeze wins. The ring is narrowest at 36 ms, just
after the pressure peak at 30 ms.

The change of mode is gradual in size and abrupt in phase. As g grows
the swing first shrinks, reaches its minimum near 0.4 and then rises,
while the phase flips between g = 0.5 and 0.55. In the intermediate
mode the phase alone still reads "passive" (176°). The small swing
and the double wave give it away. For human recordings, where the
intermediate mode is the one seen most often, this means phase should
not be used on its own.

### 3.3 Two differences from the rats

**The active swing is too small**, 2.1 times the passive swing against
a median of 11 (7 to 15) in the rats. Raising the muscle pressure to a
peak of 384 mmHg does give 11, with the area changing by 46% per beat.
The required pressure does not depend on the assumed softness of the
wall, because C scales both swings equally. It is about three times
the mean blood pressure of the rat, which seems too much for this
muscle. Other explanations should be looked at first: a wall that
softens when it contracts, or an impedance signal that contains more
than the lumen.

**The squeeze starts late.** Even in active mode the model ring widens
for the first 17 ms. In the recordings active constriction begins at
the foot of the pulse.

## 4. Step two: the wave along many rings

### 4.1 Fading, sustained, growing

![Figure 4. The wave along the artery.](case3_wave.png)

**Figure 4.** 200 rings (20 cm) with the same involvement everywhere.
Top: pressure at four places. Middle: the impedance-like signal at the
same places. Bottom: pulse height along the artery, pulse height at
10 cm for every g, and phase along the artery.

| Pulse height, mmHg | inlet | 5 cm | 10 cm | 15 cm |
|---|---|---|---|---|
| passive (g = 0) | 33.6 | 19.0 | 11.8 | 8.0 |
| intermediate (g = 0.4) | 33.7 | 23.8 | 13.7 | 7.8 |
| active (g = 1) | 34.7 | 69.0 | 88.5 | 95.3 |

A nerve offers a close parallel. A weak stimulus fades along the
fibre, and a strong one is renewed by sodium channels at every point.
The passive artery is the first case. Viscosity wears the pulse down
and nothing renews it. In the intermediate artery the rings help the
wave for the first 10 cm or so. By then the flow jump has fallen below
the threshold, the monostables go silent one after another, and from
there on the artery is passive: the phase returns to 180°.

At g = 0.5 the pulse arrives at 10 cm with 93% of its height. The
muscle replaces almost exactly what viscosity takes. With more
involvement the pulse grows, to 2.5 times its initial height at g = 1.

That last number is a warning. A pulse of 95 mmHg has not been
reported in these rats. Either strongly active stretches are short, or
real involvement along a whole artery stays near the sustaining level.

### 4.2 A short active segment is not a long active artery

![Figure 5. Active segments of different length.](case4_segment.png)

**Figure 5.** Left: a 4 mm active segment in an otherwise passive
artery, and a point 2 cm upstream. Right: phase in the middle of the
active segment as the segment gets longer.

In the rat experiments the measuring current passed through only 3 to
5 mm of the artery, and that was the part it switched to active mode.
The same arrangement in the model gives clear active pulsing: phase
10° and a swing of 8.8%, while the artery 2 cm upstream stays passive.

Longer segments lose this. The phase is 18° for 2 cm, 48° for 5 cm and
69° for 10 cm. In the fully active artery it is 96° to 109° between 5
and 15 cm, neither active nor passive.

The reason is simple bookkeeping of blood. A ring can narrow only if
more blood leaves it than enters. During the upstroke flow is rising,
and in a wave that travels forward without changing its shape the
upstream side always has the larger flow. Such a ring must *widen*,
whatever its muscle does. It can narrow on the upstroke only where the
flow wave grows along the way, as it does inside a short active
segment that pushes its blood into passive neighbours.

So the rat result, constriction in step with pressure, is natural for
a short active segment. It cannot hold everywhere along a uniformly
active artery. This can be tested.

## 5. R and L: parallel or series?

![Figure 6. Parallel and series connection.](case5_parallel_series.png)

**Figure 6.** Longitudinal impedance of the artery against frequency
for the two ways of connecting R and L, made equal at the heart rate.

The specification asks for R and L in parallel, and all results above
use it. The equation of motion of blood gives them in series. The
difference matters in two places.

**Steady flow.** In the parallel circuit steady flow passes through L
with no loss of pressure. The model therefore describes pulsations
only, and says nothing about the slow fall of mean pressure along the
artery. In series, R acts on steady flow too.

**Fast changes.** In parallel, sharp fronts pass through R and inertia
does not slow them. In series, inertia resists them more and more.

For the rat artery this makes little difference, because it is so thin
that viscosity dominates (inertia is 0.11 of resistance at the heart
rate). One ring gives the same three modes to within 0.1% of swing.
The passive wave at 10 cm is 11.8 mmHg in both circuits. The
intermediate pulse lasts longer in series (22.1 against 13.7 mmHg at
10 cm), and the fully active artery begins to skip beats, with pulses
at 10 cm varying from 59 to 88 mmHg.

In a human femoral artery inertia is 4.6 times the resistance, and the
two circuits separate from the second harmonic upward. The matching
also has a price: in the rat the parallel L has to be 91 times the
physical inertance, and in the human artery the parallel R is 22 times
the physical resistance. In series, both elements keep their direct
physical meaning. We suggest settling this point before the model is
moved to human arteries.

## 6. Checks

- The passive row of rings was compared with the exact theory of a
  transmission line. Pulse heights at 2, 5 and 10 cm agree within 0.2%
  and phases within 0.5 degrees.
- Blood volume is conserved to 2 parts in 100,000.
- In the three named modes of the parallel circuit the last four beats
  at 10 cm are equal to within 0.1 mmHg. At g = 0.9 the beats still
  vary (69 to 79 mmHg), which is why that point sits off the curve in
  Figure 4.

## 7. Limitations

- **Impedance is not calibrated.** The rats' passive impedance changes
  by about 0.2 Ohm out of 1600. If all of that current ran through the
  lumen, the wall would be so stiff that the elastic wave would travel
  at about 180 m/s. Most of the measured current probably bypasses the
  blood. We therefore compare phases, shapes and ratios, and give no
  Ohms.
- The wall is linear, and R and L do not change when the lumen does.
  At a 9% change of area this is acceptable. At 46% it is not.
- The monostable's constants were chosen, not measured. A longer flow
  memory (30 ms) made the fully active artery skip beats, so regular
  beating at g = 1 is not guaranteed for other settings.
- A contraction that peaks in 18 ms is fast for smooth muscle. The
  recordings demand this speed and the model takes it as given.
- Blood pressure level has no effect on g. In the rats, active mode
  appears when pressure falls below about 13 mmHg, and the model does
  not explain why.

## 8. Questions for S. V. Revenko

1. Should R and L stay in parallel, or was series intended? (Section 5)
2. Was constriction in step with pressure ever seen along a long
   stretch of artery, or only between the electrodes? The model says
   it should weaken beyond a few centimetres. Two electrode pairs
   several centimetres apart would decide it.

## 9. How to run

```
cd vessel_5
python run_cases.py > run.log
```

It takes about two minutes and writes `run.log`, which holds the
numbers behind the tables and figures, and the five plots.

- `ring_model.py`: the ring, the monostable and the row of rings.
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
6. S. V. Revenko, personal communication, December 2026:
   specification of this model, and the human pulsing modes.
