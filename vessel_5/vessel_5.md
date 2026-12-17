# An electrical model of an artery with a monostable muscle

Version 5 of the vessel model, December 2026. Built to the
specification of S. V. Revenko. Revised on 16 December: R and L are now
in series (Section 2.2).

![Figure 1. Electrical circuit of the artery. A: one ring. B: the
artery as a row of rings.](circuit_diagram.svg)

**Figure 1.** A: a short ring of the artery as an electrical circuit.
Voltage stands for blood pressure and current for blood flow. The
longitudinal branch is a resistance R in series with an inductance L.
The branch to ground is the elasticity of the wall, C, in series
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
  than a passive ring. With full involvement it narrows while pressure is high, and the phase of its impedance flips from 180 to
  11 degrees.
- **A row of rings carries a wave, and the muscle decides its fate.**
  The passive pulse fades to 35% of its height in 10 cm. At g near
  0.53 it keeps its height. Above that it grows.
- **A short active segment and a fully active artery behave
  differently.** A segment of 0.4 to 1 cm constricts in step with
  pressure, as in the rat recordings. When the whole artery is active,
  most of it does not. Conservation of blood volume explains why.
- **The model falls short on the size of active pulsing.** It gives a
  swing 2.2 times the passive one. The rats show about 11 times. To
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

R and L stand for two different reasons why it takes pressure to move
blood through the ring.

**R is friction.** Blood is viscous. It drags on the wall and on
itself, so even a perfectly steady flow Q costs a pressure drop R · Q.
For a round tube of diameter d and length l,

  R = 128 · μ · l / (π · d⁴)

where μ is the viscosity. Halving the diameter makes R 16 times larger.

**L is inertia.** Blood has mass. To speed it up, or to slow it down,
something has to push, and that costs a pressure drop L · dQ/dt. When
flow is steady this part is zero. With ρ the density and A the area of
the lumen,

  L = ρ · l / A

### Why R and L are in series

Take the plug of blood inside one ring and apply Newton's second law.
Pressure pushes it from behind with a force P_in · A and from the front
with P · A. Friction holds it back. Whatever is left accelerates it:

  mass · acceleration = (P_in - P) · A - friction

The mass is ρ · l · A and the velocity is Q / A. Divide everything by A:

  P_in - P = R · Q + L · dQ/dt

The right side has one flow, Q, in both terms. The same blood rubs and
accelerates at the same time, so the pressure has to pay for both. In a
circuit, one current through both elements with the voltages adding up
is exactly what "in series" means.

A loaded cart on rough ground works the same way. The push has to beat
the friction and also get the mass moving. One cart, one speed, two
costs.

**What a parallel connection would say.** In parallel both elements
feel the full pressure drop, and the flow splits into one part that has
only friction and another that has only inertia. No blood behaves like
that, and the consequences are wrong at both ends of the scale:

| | Series (used here) | Parallel |
|---|---|---|
| Steady flow | loses pressure to friction, as in real arteries | passes through L with no loss at all |
| Very fast changes | held back by inertia | pass through R, inertia has no effect |

The first draft of this model had R and L in parallel. At any single
frequency a parallel pair can be made to imitate a series pair, so the
passive wave looked almost the same. To do it at the rat's heart rate,
however, L had to be 91 times the real inertia of the blood. In series
both elements keep their true physical values.

**Which of the two matters more** depends on the size of the artery and
on the heart rate f. The ratio of inertia to friction is 2πf · L / R. It
is 0.11 in the rat artery used here, where friction rules. In a human
femoral artery (8 mm, 1.2 beats per second) it is 4.6, and inertia
rules.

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
10 ms, so a steady flow never fires the muscle. A jump pushes the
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
| R, L, C of one ring | 0.0171 mmHg·s/µL, 0.0000405 mmHg·s²/µL, 0.000247 µL/mmHg | computed from the rows above |
| Q₀, flow of a full pulse | 27 µL/s | computed |
| Muscle pressure E_max | 160 mmHg (real peak 82 mmHg) | chosen |
| τ_s, τ_v, τ_h, τ_e | 10, 4, 25, 10 ms | chosen |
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
2 Q₀ its height changes by 4%. The squeeze peaks 18 ms after the jump
and is 33 ms wide at half height. After 60 ms a second squeeze reaches
72% of the first. After one rat heartbeat (141 ms) recovery is 99%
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
| intermediate | 0.45 | 3.1% | 0.73 | 180° | 27 mmHg |
| active | 1 | 9.3% | 2.21 | 11° | 82 mmHg |

**Passive.** The area follows pressure exactly and the loop is a
straight line.

**Intermediate.** The ring widens for 22 ms. Then the weak, late
squeeze stops the widening and brings the ring back to its resting
size while pressure is still near its peak. Widening and squeezing
partly cancel, and the swing is the smallest of the three. Revenko et
al. (2019) describe the same thing: a delayed, weak and short
constriction, with oscillations smaller than in either of the other
modes.

**Active.** The squeeze wins. The ring is narrowest at 38 ms, soon
after the pressure peak at 30 ms.

The change of mode is gradual in size and abrupt in phase. As g grows
the swing first shrinks, reaches its minimum at 0.45 and then rises,
while the phase flips between g = 0.5 and 0.6. In the intermediate
mode the phase alone still reads "passive" (180°). The small swing
and the double wave give it away. For human recordings, where the
intermediate mode is the one seen most often, this means phase should
not be used on its own.

### 3.3 Two differences from the rats

**The active swing is too small**, 2.2 times the passive swing against
a median of 11 (7 to 15) in the rats. Raising the muscle pressure to a
peak of 382 mmHg does give 11, with the area changing by 46% per beat.
The required pressure does not depend on the assumed softness of the
wall, because C scales both swings equally. It is about three times
the mean blood pressure of the rat, which seems too much for this
muscle. Other explanations should be looked at first: a wall that
softens when it contracts, or an impedance signal that contains more
than the lumen.

**The squeeze starts late.** Even in active mode the model ring widens
for the first 18 ms. In the recordings active constriction begins at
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
| passive (g = 0) | 33.6 | 19.6 | 11.8 | 7.8 |
| intermediate (g = 0.45) | 33.7 | 22.1 | 12.4 | 7.6 |
| active (g = 1) | 34.6 | 67.1 | 85.9 | 102.3 |

A nerve behaves in a similar way. A weak stimulus fades along the
fibre, and a strong one is renewed by sodium channels at every point.
The passive artery is the first case. Viscosity wears the pulse down
and nothing renews it. In the intermediate artery the rings help the
wave a little over the first centimetres. By 10 cm the flow jump has fallen below
the threshold, the monostables go silent one after another, and from
there on the artery is passive: the phase returns to 180°.

The change is sharp. At g = 0.5 the pulse arrives at 10 cm with 72% of
its height, at 0.55 with 115%. Somewhere near 0.53 the muscle replaces
exactly what viscosity takes. With more involvement the pulse grows, to
2.5 times its initial height at g = 1.

That last number is a warning. A pulse of 100 mmHg has not been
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
11° and a swing of 9.2%, while the artery 2 cm upstream stays passive.

Longer segments lose this. The phase is 25° for 1 cm, 45° for 2 cm, 74° for
5 cm and 100° for 10 cm. In the fully active artery it stays below 45°
only near the inlet and is 102° to 108° at the sites between 5 and
15 cm, neither active nor passive.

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

## 5. Checks

- The passive row of rings was compared with the exact theory of a
  transmission line. Pulse heights at 2, 5 and 10 cm agree within 0.1%
  and phases within 0.01 degrees.
- Blood volume is conserved to 6 parts in 100 million.
- In the three named modes the last four beats at 10 cm are equal to
  within 0.1 mmHg.

## 6. Limitations

- **Impedance is not calibrated.** The rats' passive impedance changes
  by about 0.2 Ohm out of 1600. If all of that current ran through the
  lumen, the wall would be so stiff that the elastic wave would travel
  at about 180 m/s. Most of the measured current probably bypasses the
  blood. We therefore compare phases, shapes and ratios, and give no
  Ohms.
- The wall is linear, and R and L do not change when the lumen does.
  At a 9% change of area this is acceptable. At 46% it is not.
- The monostable's constants were chosen, not measured. A longer flow
  memory (15 ms) made the fully active artery skip beats, so regular
  beating at g = 1 is not guaranteed for other settings.
- A contraction that peaks in 18 ms is fast for smooth muscle. The
  recordings demand this speed and the model takes it as given.
- Blood pressure level has no effect on g. In the rats, active mode
  appears when pressure falls below about 13 mmHg, and the model does
  not explain why.

## 7. Question for S. V. Revenko

Was constriction in step with pressure ever seen along a long stretch
of artery, or only between the electrodes? The model says it should
weaken beyond a centimetre or two. Two electrode pairs several
centimetres apart would decide it.

## 8. How to run

```
cd vessel_5
python run_cases.py > run.log
```

It takes about a minute and a half and writes `run.log`, which holds the
numbers behind the tables and figures, and the four plots.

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
