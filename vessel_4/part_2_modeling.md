# Vessel 4, Part 2: A virtual electroangiograph on a model artery

Version 4 of the vessel model, December 2026. Part 1 covers the
research it is built for, Part 3 holds the code.

## 1. The idea in one paragraph

Revenko's group puts electrodes on the skin, records how the
electrical impedance and the electrical potential of a body region
change over a few minutes, and splits those changes into
frequencies. The size of the slow waves near 0.1 Hz is read as
sympathetic activity, the size of the breathing wave as
parasympathetic activity, and the size of the heartbeat as the
pulsation of the arteries. Vessel 4 builds the whole chain inside a
computer. A virtual subject with adjustable nerves drives a model
artery. A virtual instrument records the artery the way the real
one does and computes the same indices. Because we set the nerves
ourselves, we can check which index really follows which nerve.

## 2. What changed from vessel_3

Vessel_3 was an artery on its own: an excitable muscle wall, blood
flowing through it, and two sensors in the wall that feel stretch
and flow. It was driven by a constant "autonomic current" and a
steady or stepped pressure.

Vessel_4 keeps that artery unchanged and adds three things around
it:

- **A virtual subject.** Sympathetic and parasympathetic nerves,
  each with its own rhythm, and a beating heart that supplies the
  inlet pressure.
- **A virtual electroangiograph.** It turns the state of the artery
  into the two signals Revenko records, bioimpedance and
  biopotential, and runs the same harmonic analysis on them.
- **A way to separate active from passive pulsing.** The same
  recording can be repeated with the muscle tone frozen.

The artery's own equations, numbers and solver are the vessel_3
ones. All the checks done in vessel_3 (blood inertia against the
exact formula, blood-volume conservation) still hold.

## 3. The model

### 3.1 The picture

![Block diagram of the vessel_4 model](model_diagram.svg)

Read the diagram from left to right. The subject (left) drives the
artery in two ways: through nerve currents into the muscle, and
through the blood pressure at the artery's inlet. The artery
(middle) responds. Its wall contracts and relaxes, its lumen
widens and narrows, blood flows, and the two wall sensors feed
back into the muscle. The instrument (right) sees only two things:
the membrane voltage of the muscle and the width of the lumen. From
them it makes the two signals and the seven indices.

### 3.2 The virtual subject

Three rhythms drive the artery:

- **Heart**, 1.2 beats per second (72 per minute). The inlet
  pressure has a pulse wave with a systolic peak and a dicrotic
  notch, 40 mmHg from trough to peak, around a mean of 95 mmHg.
- **Breathing**, 0.35 Hz, paced as in Revenko's protocol.
- **Mayer rhythm**, 0.1 Hz, the slow sympathetic wave.

Two numbers describe the nervous state, both equal to 1 in a
typical healthy person:

- **Sympathetic level S.** It does two things. It sends a
  depolarising current into the muscle (the effect of
  noradrenaline), and this current waxes and wanes at 0.1 Hz by
  ±50%. It also puts a Mayer wave of 3 mmHg per unit of S into
  the blood pressure, because the rest of the body's arteries get
  the same sympathetic signal. A separate factor, the
  **innervation** (1 = intact, 0 = cut), scales only the local
  current. Denervation cuts the nerves to this artery but leaves
  the pressure waves coming from the rest of the body.
- **Parasympathetic level Pa.** It sends a hyperpolarising,
  dilating current into the muscle, switched on and off by
  breathing (vagal outflow is strongly gated by the respiratory
  cycle). It also puts a breathing wave of 2 mmHg per unit of Pa
  into the pressure, and modulates the pulse height by 10% per unit
  of Pa (the two sources of Traube-Hering waves found by Barnett et
  al. 2020).

At S = 1 and Pa = 1, the net nerve current keeps the muscle just
below the level where it starts to oscillate on its own. This is
deliberate: a healthy artery at rest is toned but quiet.

### 3.3 The artery

The artery is a 10 mm segment with a relaxed diameter of 3 mm,
about the size of a small regional artery. It has three linked
parts, all from vessel_3.

**The muscle wall.** Each point along the segment is a smooth-muscle
cell with calcium and potassium channels (the Morris-Lecar model).
Cells are coupled to their neighbours through gap junctions, so
electrical activity spreads along the wall. Depolarisation lets
calcium in, and calcium makes the muscle contract with a delay of
about one second. When the drive is strong enough, the cells fire
slow calcium spikes and the vessel constricts rhythmically, about
three times a minute. That is vasomotion.

**The wall mechanics.** The lumen behaves like an elastic tube. Blood
pressure inflates it. Muscle contraction shrinks its relaxed size,
by up to 35% of the diameter. The two combine in one tube law:

  P = K · (A / A_u − 1),  A_u = A₀ · (1 − 0.35·a)²

where A is the lumen area, A_u the relaxed area set by the
contraction a, and K = 40 kPa the stiffness of the wall.

**The blood.** Blood flows along the segment with its real density
and viscosity, including inertia. Two sensors in the wall close the
loop: a stretch sensor that depolarises the muscle when the vessel
is widened (the myogenic response), and a flow sensor that
hyperpolarises it when wall shear stress rises (flow-mediated
dilation).

### 3.4 The virtual instrument

**Bioimpedance.** Blood conducts electricity better than tissue (its
resistivity is about 1.5 Ohm·m). Between the electrodes, the column
of blood in the artery and the surrounding tissue carry current in
parallel:

  Z = R_blood · Z_tissue / (R_blood + Z_tissue),
  R_blood = ρ_blood · ∫ dx / A(x)

When the artery widens, R_blood falls and so does Z. With these
numbers Z is about 39.2 Ohm and each heartbeat changes it by about
0.1 Ohm, a few tenths of a percent, as in real rheography.

**Biopotential.** The skin electrodes see the average membrane
voltage of the muscle in the segment, reduced by the tissue between
the vessel and the skin by a fixed factor κ.

**Harmonic analysis.** Each 120 s recording (sampled at 20 Hz, after
a 60 s settling period) goes through a Hann-windowed Fourier
transform, as in Makarov et al. 2025b. The rms of the spectrum in a
band gives the index: MR and MV in the Mayer band 0.03-0.2 Hz, THR
and THV in the Traube-Hering band 0.3-0.4 Hz, and TPM from the
first four heart harmonics (±0.15 Hz around each). Then SPBR =
MR/THR, SPBV = MV/THV, and the radar chart with its area.

**What was fitted.** The instrument has two gains that cannot be
known in advance: the tissue impedance Z_tissue and the skin
attenuation κ. They were set so that the healthy supine medians of
TPM and MV match Revenko's (22 mOhm and 18 µV): Z_tissue = 40 Ohm,
κ = 3.4 µV per mV. Nothing else was tuned to his data. The other
five supine indices and all seven standing indices are predictions.

### 3.5 Active and passive pulsing in the model

To split the pulsation into its two parts, each recording can be
run twice from the same starting state. The first run is normal.
In the second, the muscle contraction at every point is frozen at
its average value from the first run. The wall then moves only
because pressure stretches it: that is the **passive** pulsation.
The difference between the two impedance traces is the **active**
pulsation, the part the muscle makes.

### 3.6 Main parameters

| Group | Values |
|---|---|
| Subject | S = 1, Pa = 1, heart 1.2 Hz, breathing 0.35 Hz, Mayer 0.1 Hz |
| Pressure | mean 95 mmHg, pulse 40 mmHg, Mayer wave 3 mmHg per unit S, breathing wave 2 mmHg per unit Pa, pulse modulation 10% per unit Pa |
| Nerve current | base 40, sympathetic 10 per unit S (±50% at 0.1 Hz), parasympathetic −5 per unit Pa (±100% at 0.35 Hz), in µA/cm² |
| Artery | 10 mm long, relaxed diameter 3 mm, K = 40 kPa, maximal constriction 35% |
| Instrument | ρ_blood = 1.5 Ohm·m, Z_tissue = 40 Ohm, κ = 3.4 µV/mV |
| Recording | 60 s settling, 120 s record at 20 Hz, Hann window |
| Numerics | grid 0.1 mm, time step 10 ms (vessel_3 solver) |

## 4. Results

All numbers below come from `run.log`. The whole run takes about
75 seconds on an 8-core laptop.

### Case 1: does the instrument measure correctly?

![Case 1: instrument check](case1_instrument.png)

Two checks come before any physiology.

First, the harmonic analyser gets a test signal with known parts: a
Mayer component at 0.1 Hz plus one at 0.13 Hz that falls between
frequency bins, a breathing component, and four heart harmonics.
The analyser recovers the band rms values as follows:

| Index | Analyser | Exact |
|---|---|---|
| MR | 0.7896 | 0.7906 |
| THR | 0.4243 | 0.4243 |
| TPM | 0.6519 | 0.6519 |

The 0.1% shortfall in MR is the off-bin component leaking slightly
past the band edge.

Second, a passive artery (no muscle tone, no sensors, no nerves) is
driven by the pulse alone. For a 10 mm segment the pressure wave
crosses it in about 1.5 ms, so the lumen should simply follow
the inlet pressure through the tube law. The simulated impedance
and this quasi-static prediction lie on top of each other (right
panel). Both give TPM = 26.16 mOhm. Blood volume is conserved to
one part in 10⁸.

### Case 2: healthy men, lying and standing

![Case 2: orthostatic test](case2_orthostasis.png)

This case repeats the orthostatic test of Makarov et al. 2025b on 12
virtual healthy men. Each has his own S and Pa (between 0.7 and
1.3), pulse pressure (32 to 48 mmHg) and mean pressure (85 to
105 mmHg). Standing up is modelled from standard physiology:
sympathetic activity 1.8 times higher, parasympathetic 0.6 times,
heart rate from 72 to 87 per minute, pulse pressure down by a
quarter, and 30 mmHg more pressure in the pelvic arteries from the
weight of the blood column above them.

| Index | Model, supine | Data, supine | Model, standing | Data, standing |
|---|---|---|---|---|
| MR, mOhm | 25.4 | 26 | 101.7 | 100 |
| THR, mOhm | 2.9 | 19 | 2.7 | 39 |
| TPM, mOhm | 20.6 (fitted) | 22 | 13.5 | 9 |
| MV, µV | 18.5 (fitted) | 18 | 52.1 | 18 |
| THV, µV | 3.0 | 5 | 13.7 | 8 |
| SPBR | 8.7 | 1.1 | 37.5 | 2.5 |
| SPBV | 5.7 | 3.2 | 3.8 | 2.9 |
| Radar area | 2.79 | 2.74 | 17.7 | 9.28 |

What matches:

- **MR** is right both lying and standing, and it rises four times
  on standing, as measured. The model explains why the rise is so
  large. Standing pushes the artery over its threshold for
  vasomotion: the muscle starts firing slow calcium spikes about
  three times a minute (all 12 virtual subjects standing, 2 of 12
  lying). Each spike constricts the vessel strongly, and three per
  minute is 0.05 Hz, inside the Mayer band.
- **TPM falls on standing**, by 35% in the model and 59% in the
  data. In the model this comes from two things: a smaller pulse
  pressure, and a constricted artery whose relaxed lumen is smaller
  and so stretches less per mmHg.

What does not match:

- **THR is six to seven times too small lying, fourteen times too
  small standing, and does not rise on standing.** The breathing
  wave in arterial pressure (2 mmHg here, a typical value) moves the
  artery far too little to produce the measured THR. To reach
  19 mOhm through the artery alone, the breathing wave would need
  to be about 13 mmHg, which is not realistic at rest. So most of
  the measured respiratory impedance wave probably does not come
  from the arteries. Veins are the likely source: they fill and
  empty with each breath, and far more so when standing, when blood
  pools in the pelvis. This is a testable prediction (see
  Section 5).
- Because THR is too small, **SPBR is too large**.
- **MV rises three times on standing in the model, but not in the
  data.** In the model one artery goes from quiet to full
  vasomotion, and its voltage spikes are large. In a real region
  thousands of vessels oscillate out of step, and their voltages
  partly cancel at the skin. A model with many unsynchronised
  segments would be needed to test this.

### Case 3: does each index follow its own nerve?

![Case 3: marker specificity](case3_specificity.png)

This is the central test of electroangiology's assumptions. The
sympathetic level S was set to 0.5, 1.0, 1.25, 1.5 and 2.0, and the
parasympathetic level Pa to 0.5, 1.0 and 2.0, for 15 virtual
subjects in all.

**Below the vasomotion threshold, the indices behave almost
ideally.**

- MR and MV follow S in proportion. Doubling S from 0.5 to 1.0
  (at Pa = 1) doubles MR, from 11.0 to 24.4 mOhm, and MV, from 8.1
  to 17.9 µV.
- THR and THV follow Pa in proportion. At S = 1, THR goes 1.24,
  2.47, 4.95 mOhm for Pa = 0.5, 1, 2.
- Cross-talk is small. Quadrupling Pa lowers MR by 13% (25.3 to
  22.0 mOhm at S = 1), and THR does not depend on S at all.

**Above the threshold, the picture changes.**

- When S crosses the threshold (between 1.0 and 1.25 for Pa up
  to 1), MR jumps four times, to about 100-108 mOhm, and then stays
  flat. MR at S = 2 is no larger than at S = 1.25. The marker works
  like a switch, not a scale. It reports whether the vessels are
  oscillating, not by how much the sympathetic drive is raised.
- THV jumps to 12-15 µV and stops following Pa. The spikes of
  vasomotion are sharp, so their harmonics spill into the
  0.3-0.4 Hz band. A high THV can then mean strong sympathetic
  drive, not strong parasympathetic drive.
- Parasympathetic activity moves the threshold. At Pa = 2 the
  vessel stays quiet up to S = 1.25 and starts oscillating only at
  S = 1.5. So parasympathetic tone shows up in MR too, by deciding
  whether the vessel oscillates at all.

### Case 4: active and passive pulsing, and denervation

![Case 4: active and passive pulsing](case4_active_passive.png)

A healthy virtual subject (S = 1, Pa = 1) was recorded normally and
again with the muscle tone frozen. Then the same was done after
cutting the local sympathetic nerves (innervation 0).

| Vessel | Index | Total | Passive | Active |
|---|---|---|---|---|
| intact | MR | 24.4 | 4.0 | 20.5 |
| intact | THR | 2.5 | 2.7 | 0.5 |
| intact | TPM | 20.8 | 20.8 | 0.5 |
| denervated | MR | 7.5 | 4.2 | 3.3 |
| denervated | THR | 2.5 | 2.8 | 0.4 |
| denervated | TPM | 21.7 | 21.7 | 0.1 |

(rms in mOhm. The active and passive parts are not simply added,
because they partly cancel or reinforce each other in time.)

Three findings:

- **The Mayer wave of the impedance is mostly active.** The muscle
  makes 20.5 mOhm of it, while the passive stretching by the Mayer
  wave in pressure makes only 4.0 mOhm. This supports the core
  idea of electroangiology: MR reports the local sympathetic
  control of the vessel wall, not just the pressure wave passing
  through.
- **The heartbeat pulsation is almost all passive.** The active part
  is 0.5 mOhm out of 20.8. The muscle cannot follow a 1.2 Hz beat,
  because calcium in the cell rises and falls over several seconds
  and contraction adds another second of delay. If real arteries do
  pulsate actively at the heart rate, as the vascular Frank-Starling
  idea suggests, they must use a faster mechanism than the
  calcium-driven contraction in this model.
- **Acute denervation does not reproduce the rat results.** In the
  model, cutting the nerves relaxes the artery (diameter 3.053 →
  3.124 mm), MR drops by 69%, mean Z falls slightly (by 35 mOhm), and
  the passive pulsation rises by only 4%. In rats, months after
  denervation, mean Z rose and the passive pulsation rose 50 to 100
  times. A loss of tone cannot do that. The rat results point to slow
  structural changes after denervation: a different wall stiffness,
  remodelling of the vessel, or changes in the tissue around it.

### Case 5: virtual patients on the radar chart

![Case 5: radar charts](case5_radar.png)

Three virtual patients were compared with the healthy range (the
grey band is the interquartile range of the 12 healthy subjects
from Case 2, lying).

| Patient | What differs from healthy | Radar area |
|---|---|---|
| A | hypertension 120 mmHg with sympathetic overdrive (S = 1.8, Pa = 0.6) | 18.5 |
| B | hypertension 120 mmHg from stiff arteries (wall 1.5 times stiffer), normal nerves | 1.7 |
| A after denervation | patient A with the local sympathetic nerves cut | 1.1 |

- **Patient A** is far outside the healthy range: MR 4 times, MV 2.8
  times, SPBR 4.4 times the healthy median. This is the kind of
  chart that the 2026 paper proposes as a flag for renal
  denervation.
- **Patient B** has the same blood pressure but sits inside or below
  the healthy range. Its MR is lower than normal (0.57 of the
  median), because a stiff wall moves less under the same nerve
  drive. So the radar chart separates neurogenic hypertension from
  hypertension of mechanical origin, which is what it is meant to
  do. It also shows a trap: in a stiff artery, low MR does not mean
  low sympathetic activity.
- **After local denervation**, patient A's MV falls to a quarter of
  the healthy median and MR to half, while TPM rises by 39% because
  the relaxed artery is more compliant. The model predicts that
  successful denervation should show up as a collapse of the
  voltage Mayer peak (MV) together with a rise of the pulse
  magnitude (TPM).

## 5. Conclusions

1. **The approach holds together.** A model artery with realistic
   blood, wall and muscle, recorded by a virtual electroangiograph,
   gives impedance and voltage indices of the size Revenko
   measures. After fitting only two instrument gains, the model
   reproduces the lying and standing MR and the fall of TPM on
   standing.
2. **MR is a genuine local sympathetic marker.** Most of the Mayer
   wave in the impedance is made by the muscle, not by the passing
   pressure wave. Below the vasomotion threshold MR rises in
   proportion to sympathetic drive.
3. **But MR saturates.** Once the vessels start to oscillate on
   their own, MR jumps about four times and stops growing. Large MR
   values say "the vessels are oscillating", not "how strong the
   sympathetic drive is". Parasympathetic tone moves the threshold.
4. **The arteries cannot explain THR.** Realistic arterial pressure
   waves give a respiratory impedance wave six to fourteen times
   smaller than measured, and one that does not rise on standing.
   The measured THR probably comes mostly from veins or tissue
   movement. Reading THR as a parasympathetic marker needs care.
5. **THV can be contaminated by vasomotion.** Sharp vasomotion
   spikes put their harmonics into the respiratory band.
6. **Heartbeat pulsation is passive in this model, and the rat
   denervation results are not acute.** Active pulsing at the heart
   rate would need a faster mechanism than calcium-driven
   contraction. The large changes after denervation in rats point to
   structural remodelling, not loss of tone.

### Experiments the model suggests

- **Find the source of THR.** Record THR while changing venous
  filling without changing breathing: leg-raising, a thigh cuff
  inflated below arterial pressure, or a tilt table. If THR follows
  venous volume, the model's explanation holds.
- **Test the vasomotion switch.** Raise sympathetic drive in small
  steps (graded tilt or lower-body negative pressure) and look for
  a jump in MR rather than a smooth rise.
- **Check THV during vasomotion.** In recordings with large MV,
  look at the harmonics of the slow voltage wave and whether they
  reach the 0.3-0.4 Hz band.
- **Follow MV and TPM after renal denervation.** The model predicts
  MV down and TPM up when the procedure works.

## 6. Limitations

- One artery stands in for a whole body region. A real region has
  many vessels of many sizes, plus veins, that oscillate out of
  step. This is the most likely reason for the MV and THR
  mismatches.
- There are no veins and no breathing movement of tissue in the
  model, so its THR includes only the arterial part.
- The nerve inputs are sinusoids with fixed phases. Real Mayer waves
  wander in frequency and amplitude, and real sympathetic activity
  comes in bursts.
- The muscle, sensor and nerve-current parameters are
  phenomenological, carried over from vessel_1 to vessel_3. The
  strength of the nerve currents was chosen to put the healthy
  artery just below its vasomotion threshold.
- The wall is linear and elastic. Real arteries stiffen at high
  pressure, which would lower TPM further on standing.
- The voltage signal is assumed to come from the vessel muscle only.
  Skin, sweat glands and other muscles also make slow potentials.

## 7. Next steps (vessel_5)

- Add a venous compartment that fills and empties with breathing and
  posture, and check whether it brings THR to the measured size.
- Put several artery segments with slightly different properties in
  parallel, so their vasomotion can fall out of step, and see what
  happens to MV.
- Add a slow remodelling of wall stiffness after denervation and
  compare with the rat data.
- Replace the fixed sinusoidal nerve rhythms with a simple
  baroreflex loop, so the Mayer wave arises in the model instead of
  being imposed.

## 8. How to run

```
cd vessel_4
python run_cases.py > run.log
```

This writes `run.log` and the five figures. The files are:

- `vessel_model.py`: the vessel_3 artery, unchanged.
- `autonomic.py`: the virtual subject (nerves, heart, breathing).
- `electroangiograph.py`: the virtual instrument and harmonic
  analysis.
- `recording.py`: one virtual recording session, and parallel runs.
- `run_cases.py`: the five cases and their printed numbers.
- `figures.py`: the plots.

## Literature on the artery model

1. Aalkjaer C, Nilsson H. Vasomotion: cellular background for the
   oscillator and for the synchronization of smooth muscle cells.
   https://pmc.ncbi.nlm.nih.gov/articles/PMC1576043/
2. The conducted vasomotor response and the principles of
   electrical communication. Physiol Rev.
   https://journals.physiology.org/doi/abs/10.1152/physrev.00035.2022
3. A model of smooth muscle cell synchronization in the arterial
   wall. Am J Physiol Heart.
   https://journals.physiology.org/doi/full/10.1152/ajpheart.00727.2006
4. Hypothesis for the initiation of vasomotion. Circ Res.
   https://www.ahajournals.org/doi/10.1161/hh0801.089603
5. Ca²⁺ oscillation in vascular smooth muscle cells control
   myogenic spontaneous vasomotion. Commun Biol 2024.
   https://www.nature.com/articles/s42003-024-06010-1

The sources on electroangiology are listed in Part 1.
