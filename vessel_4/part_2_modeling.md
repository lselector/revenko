# Vessel 4, Part 2: A virtual electroangiograph on a model artery

Version 4 of the vessel model, December 2026 (revised 4 December
after reading the full papers). Part 1 covers the research it is
built for, Part 3 holds the code.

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

## 2. What changed

### From vessel_3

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
- **A frozen-tone test.** The same recording can be repeated with
  the muscle tone frozen, to see how much of each signal the muscle
  makes.

The artery's own equations, numbers and solver are the vessel_3
ones. All the checks done in vessel_3 (blood inertia against the
exact formula, blood-volume conservation) still hold.

### In the revision of 4 December

The first version was built from one full paper and the abstracts
of the others. After reading all nine papers (Part 1), the
following changed:

- The spectral analysis now follows Makarov et al. 2026 exactly:
  0.03 Hz high-pass, 40.96 s Hann segments with 50% overlap,
  averaged spectra. Recordings are 245.76 s long at 25 Hz.
- New outputs: the 4-axis radar chart of the 2026 paper (THR, MR,
  1/TPM, MV), the pulse phase of impedance against blood pressure
  (which tells passive from active pulsing), and skin-contact
  noise.
- New comparisons: perirenal data (Makarov 2026), per-subject
  standing/supine ratios (Makarov 2025a), and the spread of the
  healthy population.
- A new virtual patient on a calcium-channel blocker.
- Case 4 no longer calls its frozen-tone difference "active
  pulsing". In the rat papers "active pulsing" is a different
  thing, explained in Case 4.

### After Revenko's answers, 15 December

Four open questions were put to S. V. Revenko. His answers
(personal communication, 2026) do not change any computed number,
but they change how three results should be read, and the text now
says so:

- MR is the rms over the whole 0.03-0.2 Hz band, and real
  vasomotion enters it as irregular 1/f noise that is partly
  filtered out and partly discounted by the analyst. The model's
  MR jump at the vasomotion threshold (Case 3) is an upper bound.
- Active pulsing, and more often the intermediate mode, is seen in
  humans as well as rats. The model's "heartbeat pulsation is
  passive" (Case 4) describes the model, not the subjects.
- The rat probe current offsets the depolarisation left by the
  surgery, rather than driving the artery artificially. Whether
  that is the whole story is still open.
- The 2025a and 2026 healthy groups do not overlap, so the pelvic
  and perirenal comparisons are independent tests.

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
them it makes the two signals and the indices.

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
three times a minute. That is vasomotion. The cell has no fast
sodium current.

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

When the artery widens, R_blood falls and so does Z. All the papers
use the same convention: rising impedance means constriction. With
these numbers Z is about 39.2 Ohm and each heartbeat changes it by
about 0.1 Ohm, a few tenths of a percent, as in real rheography.

**Biopotential.** The skin electrodes see the average membrane
voltage of the muscle in the segment, reduced by the tissue between
the vessel and the skin by a fixed factor κ.

**Harmonic analysis.** As in Makarov et al. 2026: each 245.76 s
recording (sampled at 25 Hz, after a 60 s settling period) passes a
second-order Bessel high-pass at 0.03 Hz, is cut into eleven
40.96 s Hann-windowed segments with 50% overlap, and the segment
spectra are averaged. The rms of the spectrum in a band gives the
index. The papers' "effective value" 0.71·√ΣAᵢ² of a peak is the
same quantity.

- MR and MV: Mayer band 0.03-0.2 Hz.
- THR and THV: Traube-Hering band 0.3-0.4 Hz.
- TPM: the first four heart harmonics (±0.15 Hz around each),
  called TPrms in the 2026 paper.
- SPBR = MR/THR, SPBV = MV/THV.
- PH: the phase of the heartbeat in Z relative to blood pressure.
  Near 180° the artery dilates as pressure rises (passive
  pulsing). Near 0° it constricts as pressure rises (active
  pulsing in the rat papers).

**Radar charts.** Each index is divided by the healthy supine
median, and S is the area of the polygon. The 2025 Cardiobulletin
paper (pelvic region) uses 7 axes: MR, THR, TPM, MV, THV, SPBR,
SPBV. The 2026 paper (perirenal region) uses 4: THR, MR, 1/TPM,
MV. A healthy person sits near the unit polygon, whose area is 2.74
for 7 axes and 2.0 for 4.

**Skin-contact noise.** Makarov et al. 2025a give the noise of the
electrode contact as 7 and 4 mOhm (Mayer and Traube-Hering bands)
and 1.3 and 1.0 µV. The model can add it to its indices.

**What was fitted.** The instrument has two gains that cannot be
known in advance: the tissue impedance Z_tissue and the skin
attenuation κ. They were set so that the healthy supine pelvic
medians of TPM and MV match the 2025 Cardiobulletin data (22 mOhm
and 18 µV): Z_tissue = 40 Ohm, κ = 3.4 µV per mV. Nothing else was
tuned to the data. The other indices, all standing/supine ratios
and the radar areas are predictions. Ratios and radar areas do not
depend on the two gains at all, which is why they are used to
compare with the perirenal data.

### 3.5 The frozen-tone test

Each recording can be run twice from the same starting state. The
first run is normal. In the second, the muscle contraction at every
point is frozen at its average value from the first run, so the
wall moves only because pressure stretches it. The difference
between the two impedance traces is the **tone-dependent part** of
the signal: what the muscle adds or removes.

### 3.6 Main parameters

| Group | Values |
|---|---|
| Subject | S = 1, Pa = 1, heart 1.2 Hz, breathing 0.35 Hz, Mayer 0.1 Hz |
| Pressure | mean 95 mmHg, pulse 40 mmHg, Mayer wave 3 mmHg per unit S, breathing wave 2 mmHg per unit Pa, pulse modulation 10% per unit Pa |
| Nerve current | base 40, sympathetic 10 per unit S (±50% at 0.1 Hz), parasympathetic −5 per unit Pa (±100% at 0.35 Hz), in µA/cm² |
| Artery | 10 mm long, relaxed diameter 3 mm, K = 40 kPa, maximal constriction 35% |
| Instrument | ρ_blood = 1.5 Ohm·m, Z_tissue = 40 Ohm, κ = 3.4 µV/mV |
| Recording | 60 s settling, 245.76 s record at 25 Hz |
| Analysis | 0.03 Hz Bessel high-pass, 40.96 s Hann segments, 50% overlap |
| Numerics | grid 0.1 mm, time step 10 ms (vessel_3 solver) |

## 4. Results

All numbers below come from `run.log`. The whole run takes about
2.5 minutes on an 8-core laptop.

### Case 1: does the instrument measure correctly?

![Case 1: instrument check](case1_instrument.png)

Two checks come before any physiology.

First, the harmonic analyser gets a test signal with known parts: a
Mayer component at 0.1 Hz plus one at 0.13 Hz that falls between
frequency bins, a breathing component, and four heart harmonics.
The exact values allow for the high-pass filter, which removes 3%
of a 0.1 Hz wave, as in the real instrument.

| Index | Analyser | Exact |
|---|---|---|
| MR | 0.7755 | 0.7702 |
| THR | 0.4231 | 0.4233 |
| TPM | 0.6518 | 0.6518 |

The small excess in MR (0.7%) comes from the start-up of the
filter and from leakage near the band edge.

Second, a passive artery (no muscle tone, no sensors, no nerves) is
driven by the pulse alone. For a 10 mm segment the pressure wave
crosses it in about 1.5 ms, so the lumen should simply follow the
inlet pressure through the tube law. The simulated impedance and
this quasi-static prediction lie on top of each other (right
panel). Both give TPM = 26.15 mOhm. Blood volume is conserved to two
parts in 10⁸.

### Case 2: healthy men, lying and standing

![Case 2: orthostatic test](case2_orthostasis.png)

This case repeats the orthostatic test on 12 virtual healthy men.
Each has his own S and Pa (between 0.7 and 1.3), pulse pressure (32
to 48 mmHg) and mean pressure (85 to 105 mmHg). Standing up is
modelled from standard physiology: sympathetic activity 1.8 times
higher, parasympathetic 0.6 times, heart rate from 72 to 87 per
minute, pulse pressure down by a quarter, and 30 mmHg more pressure
in the lower-body arteries from the weight of the blood column
above them.

**Against the pelvic data** (2025 Cardiobulletin, medians):

| Index | Model, supine | Data, supine | Model, standing | Data, standing |
|---|---|---|---|---|
| MR, mOhm | 24.7 | 26 | 88.8 | 100 |
| THR, mOhm | 2.9 | 19 | 2.0 | 39 |
| TPM, mOhm | 20.6 (fitted) | 22 | 13.5 | 9 |
| MV, µV | 18.0 (fitted) | 18 | 49.9 | 18 |
| THV, µV | 3.0 | 5 | 13.0 | 8 |
| SPBR | 8.4 | 1.1 | 44.3 | 2.5 |
| SPBV | 5.6 | 3.2 | 3.9 | 2.9 |
| 7-axis area | 2.79 | 2.74 | 18.1 | 9.28 |

**Against the perirenal data** (Makarov 2026), as standing/supine
ratios, which do not depend on the instrument gains. The last
column is the per-subject ratio in the lumbar region from Makarov
2025a.

| Index | Model | Perirenal 2026 | Lumbar 2025a |
|---|---|---|---|
| MR | 3.60 | 3.33 | 2.8 |
| THR | 0.71 | 3.46 | 2.8 |
| TPM | 0.65 | 0.62 | |
| MV | 2.77 | 1.38 | 1.2 |
| THV | 4.39 | 1.10 | |

The 4-axis radar area is 1.88 lying and 7.3 standing, against 2.3
and 12.3 in the perirenal data.

What matches:

- **MR and its rise on standing.** MR lying is right, and it rises
  3.6 times on standing, against 3.3 (perirenal), 2.8 (lumbar) and
  3.8 (pelvic) in the data. The model explains why the rise is so
  large. Standing pushes the artery over its threshold for
  vasomotion: the muscle starts firing slow calcium spikes about
  three times a minute (all 12 virtual subjects standing, 2 of 12
  lying). Each spike constricts the vessel strongly, and three per
  minute is 0.05 Hz, inside the Mayer band.
- **TPM falls on standing** by 35%, against 38% in the perirenal
  data (59% in the pelvic set). Most of the fall is mechanical. A
  standing run with S and Pa left at their lying values brings TPM
  from 20.6 to 15.1 mOhm, three quarters of the full fall to 13.5.
  The smaller pulse pressure does most of it; the constriction of
  the artery does the rest. The 2026 paper reads 1/TPM as a
  sympathetic marker. The model says it mostly reports pulse
  pressure.

What does not match:

- **THR is 7 to 8 times too small lying and 20 to 40 times too
  small standing, and it falls instead of rising.** The breathing wave in
  arterial pressure (2 mmHg here, a typical value) moves the artery
  far too little. To reach the measured THR through the artery
  alone, it would need to be 13 to 17 mmHg, which is not realistic
  at rest. The model's THR (2.9 mOhm) is even below the skin-contact
  noise in that band (4 mOhm); with the noise added it reads
  4.9 mOhm. Makarov et al. 2025a themselves call THR
  "parasympathetic activity plus an irremovable respiratory
  artifact". So most of the measured respiratory impedance wave
  probably does not come from the arteries. Veins, which fill and
  empty with each breath and pool blood on standing, and breathing
  movement of the tissue are the likely sources.
- Because THR is too small, **SPBR is too large**.
- **MV rises too much on standing**: 2.8 times in the model, against
  1.2 to 1.8 in the data (and no change in the 2025 Cardiobulletin
  set). In the model one artery goes from quiet to full
  vasomotion, and its voltage spikes are large. In a real region
  many vessels oscillate out of step and their voltages partly
  cancel at the skin. In the lumbar regions 40-100% of MV is also
  cardiac pickup, which the model does not have.
- **The healthy spread is far too narrow.** The relative scatter
  (Q3 − Q1)/median of MR is 0.30 lying and 0.04 standing in the
  model, against about 0.95 for both in the perirenal data. Once
  every virtual subject is oscillating, they all give the same MR.
  The same narrowness keeps the model's standing radar area below
  the data's.

### Case 3: does each index follow its own nerve?

![Case 3: marker specificity](case3_specificity.png)

This is the central test of electroangiology's assumptions. The
sympathetic level S was set to 0.5, 1.0, 1.25, 1.5 and 2.0, and the
parasympathetic level Pa to 0.5, 1.0 and 2.0, for 15 virtual
subjects in all.

**Below the vasomotion threshold, the indices behave almost
ideally.**

- MR and MV follow S in proportion. Doubling S from 0.5 to 1.0
  (at Pa = 1) doubles MR, from 10.7 to 23.7 mOhm, and MV, from 7.9
  to 17.4 µV.
- THR and THV follow Pa in proportion. At S = 1, THR goes 1.22,
  2.45, 4.95 mOhm for Pa = 0.5, 1, 2.
- Cross-talk is small. Quadrupling Pa lowers MR by 13% (24.6 to
  21.4 mOhm at S = 1), and THR does not depend on S at all.

**Above the threshold, the picture changes.**

- When S crosses the threshold (between 1.0 and 1.25 for Pa up
  to 1), MR jumps almost four times, to about 88-95 mOhm, and then
  stays flat. MR at S = 2 is no larger than at S = 1.25. The marker
  works like a switch, not a scale. It reports whether the vessels
  are oscillating, not by how much the sympathetic drive is raised.
- THV jumps to 10-15 µV and stops following Pa. The spikes of
  vasomotion are sharp, so their harmonics spill into the
  0.3-0.4 Hz band. A high THV can then mean strong sympathetic
  drive, not strong parasympathetic drive.
- Parasympathetic activity moves the threshold. At Pa = 2 the
  vessel stays quiet up to S = 1.25 and starts oscillating only at
  S = 1.5. So parasympathetic tone shows up in MR too, by deciding
  whether the vessel oscillates at all.

How much of this jump would survive in a real recording is now
clearer. Revenko confirms that MR is the rms over the whole
0.03-0.2 Hz band, so vasomotion does enter MR; but real vasomotion
is irregular and arrives as "rosy" 1/f noise rather than as sharp
harmonics, it is partly removed by the 0.03 Hz high-pass, and when
such noise was visible his group deflated the reported Mayer peak
instead of counting it (personal communication, 2026). The model's
vasomotion is a clean periodic oscillator, so its harmonics all
fall inside the band and all count. The four-fold jump is
therefore an upper bound on the real effect. The direction stands:
MR saturates once the vessels oscillate, and part of a high MR can
be vasomotion rather than nerve drive.

### Case 4: tone-dependent pulsation and acute denervation

![Case 4: tone-dependent pulsation](case4_active_passive.png)

A healthy virtual subject (S = 1, Pa = 1) was recorded normally and
again with the muscle tone frozen. Then the same was done after
cutting the local sympathetic nerves (innervation 0).

| Vessel | Index | Total | Frozen tone | Tone-dependent |
|---|---|---|---|---|
| intact | MR | 23.7 | 3.9 | 19.9 |
| intact | THR | 2.5 | 2.7 | 0.4 |
| intact | TPM | 20.8 | 20.8 | 0.5 |
| denervated | MR | 7.3 | 4.1 | 3.2 |
| denervated | THR | 2.5 | 2.8 | 0.4 |
| denervated | TPM | 21.7 | 21.7 | 0.1 |

(rms in mOhm. The parts are not simply added, because they partly
cancel or reinforce each other in time.)

**The Mayer wave of the impedance is mostly made by the muscle.**
The muscle makes 19.9 mOhm of it, while the passive stretching by
the Mayer wave in pressure makes only 3.9 mOhm. This supports the
core idea of electroangiology: MR reports the local sympathetic
control of the vessel wall, not just the pressure wave passing
through.

**The heartbeat pulsation is passive, and the model can only be
passive.** The tone-dependent part of TPM is 0.5 mOhm out of 20.8,
and the pulse phase of Z against blood pressure is 180°: Z falls as
pressure rises. The muscle cannot follow a 1.2 Hz beat, because
calcium in the cell rises and falls over several seconds and
contraction adds another second.

This is not the "active pulsing" of the rat papers (Revenko 2018,
2019; Tarakanov 2021; Tikhomirova 2022; Revenko 2023). There, a
femoral artery segment in active mode constricts within every
beat, starting about 100 ms after the pressure upstroke, so Z rises
with pressure (phase near 0°). Its swing is about 10 times the
passive one, and a fast arterial potential of 100-200 µV, about
50 ms long, comes with it. TTX, a sodium-channel blocker, removes
the potential and turns the artery back to passive. Active mode
appears when the measuring current is raised from 0.2 to 2 mA, or
when blood pressure falls below about 13 mmHg. The model reproduces
only the passive or TTX-blocked state. Producing active mode needs
a fast sodium current and a fast contraction, which the model does
not have (see Section 7).

This gap is not confined to rats. Revenko reports signs of active
pulsing in humans too, in the pelvic and perirenal regions, with
the *intermediate* mode the one seen most often: a dilation
followed by a constriction inside the same beat, the two partly
cancelling (personal communication, 2026). Human TPM is therefore
not the purely passive quantity the model computes, and a model
TPM that matches the measured one may be matching a partly
cancelled sum by accident. It also turns the phase index into a
test that can be run on existing human recordings: a pulse phase
near 180° is passive, near 0° active, and an intermediate mode
shows as a phase in between with a smaller first harmonic.

**Acute denervation does not reproduce the rat results.** In the
model, cutting the nerves relaxes the artery (diameter 3.054 to
3.124 mm), MR drops by 69%, mean Z falls slightly (by 35 mOhm), and
the passive pulsation rises by 4%. In rats 4 to 6 weeks after
cutting the sciatic nerve (Tikhomirova 2022), mean Z rose 35-54% in
both hind legs, the passive swing rose about 100 times in the
intact leg and 50 times in the cut one, and the active swing rose
2.8 times in both. Blood pressure did not change. The effect is
body-wide and grows over weeks; the authors call it the Kedrov
reaction. A local loss of tone cannot do this, and neither can a
softer wall alone, which would widen the lumen and lower Z. The rat
data need a slow, body-wide change that narrows the relaxed lumen
and makes the wall more distensible at the same time.

### Case 5: virtual patients on the 4-axis radar chart

![Case 5: radar charts](case5_radar.png)

Four virtual patients were compared with the healthy range, using
the 4-axis chart of Makarov et al. 2026. The grey band is the
interquartile range of the 12 healthy subjects from Case 2, lying.
The model's healthy area is 1.88 (1.43; 2.12), against 2.3 (1.4;
4.2) in the data.

| Patient | What differs from healthy | Area | MR | MV | TPM |
|---|---|---|---|---|---|
| A | hypertension 120 mmHg with sympathetic overdrive (S = 1.8, Pa = 0.6) | 4.80 | 3.62 | 2.77 | 1.19 |
| B | hypertension 120 mmHg from stiff arteries (wall 1.5 times stiffer), normal nerves | 0.93 | 0.58 | 0.65 | 1.06 |
| C | blood pressure controlled at 100 mmHg on a calcium-channel blocker (20% less Ca conductance) | 1.17 | 0.65 | 0.63 | 1.04 |
| A after denervation | patient A with the local sympathetic nerves cut | 0.47 | 0.52 | 0.25 | 1.39 |

(MR, MV and TPM as fractions of the healthy median.)

- **Patient A** is outside the healthy range, with MR 3.6 times and
  MV 2.8 times the healthy median. In the terms of the 2026 paper,
  an area above Q3 suggests changing drugs or considering renal
  denervation.
- **Patient B** has the same blood pressure but sits below the
  healthy range. A stiff wall moves less under the same nerve
  drive, so MR is low. The chart separates neurogenic hypertension
  from hypertension of mechanical origin, but there is a trap: in a
  stiff artery, low MR does not mean low sympathetic activity.
- **Patient C** reproduces the controlled-hypertension group of the
  2026 paper. There, MR was 0.67 and MV 0.56 of the healthy median,
  with TPM unchanged (0.99). The model gives 0.65, 0.63 and 1.04
  with a 20% block of calcium channels and normal nerves. This
  supports the authors' suggestion that low MR in treated patients
  comes from calcium-channel blockers rather than from low
  sympathetic activity. Patient B shows the same low MR from stiff
  arteries, so the chart alone cannot tell the two causes apart.
- **After local denervation**, patient A's MV falls to a quarter of
  the healthy median and MR to half, while TPM rises by 39% because
  the relaxed artery is more compliant. The area drops below Q1.
  The model predicts that successful denervation should show up as
  a collapse of the voltage Mayer peak (MV) together with a rise of
  the pulse magnitude (TPM). The rat data warn that weeks later the
  picture may be very different.

## 5. Conclusions

1. **The approach holds together.** A model artery with realistic
   blood, wall and muscle, recorded by a virtual electroangiograph
   that follows the published protocol, gives impedance and voltage
   indices of the size Revenko measures. After fitting only two
   instrument gains, the model reproduces MR lying, its 3 to 4 times
   rise on standing, the fall of TPM on standing, and the low MR of
   patients on calcium-channel blockers.
2. **MR is a genuine local sympathetic marker.** Most of the Mayer
   wave in the impedance is made by the muscle, not by the passing
   pressure wave. Below the vasomotion threshold MR rises in
   proportion to sympathetic drive.
3. **But MR saturates, and the model's population is too uniform.**
   Once the vessels start to oscillate on their own, MR jumps about
   four times and stops growing. The jump is an upper bound: real
   vasomotion is irregular 1/f noise, part of which the filter and
   the analyst remove. A single artery also gives far less spread
   between subjects than the data.
4. **The arteries cannot explain THR.** Realistic arterial pressure
   waves give a respiratory impedance wave 7 to 40 times smaller
   than measured, below the contact noise, and one that does not
   rise on standing. The shortfall shows up against the pelvic and
   the perirenal data, which come from separate groups of men, so
   it is confirmed twice. The authors' own "respiratory artifact"
   label agrees. Reading THR as a parasympathetic marker needs care.
5. **THV can be contaminated by vasomotion.** Sharp vasomotion
   spikes put their harmonics into the respiratory band.
6. **TPM mostly reports pulse pressure.** Three quarters of its fall
   on standing comes from the smaller pulse, not from the nerves.
   A low MR can come from calcium-channel blockers or stiff
   arteries as well as from low sympathetic activity.
7. **The model has only passive pulsing.** The active mode, with
   in-beat constriction and a fast sodium potential, is outside the
   model, and so are the large changes in rats weeks after
   denervation. Since active and, more often, intermediate pulsing
   also occur in human pelvic and perirenal recordings, this is a
   limitation for the human cases too, not only for the rat ones.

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
- **Separate pulse pressure from TPM.** Record blood pressure with
  the impedance and divide TPM by the pulse pressure, as the rat
  papers do with RE and RR.
- **Map the pulsing mode in humans.** Report the phase of the
  heartbeat in Z against blood pressure: near 0° active, near 180°
  passive, in between intermediate. Revenko already sees active
  and, more often, intermediate pulsing in the pelvic and
  perirenal regions; a published phase distribution by region and
  posture would give vessel_5 a target to fit.
- **Follow MV and TPM after renal denervation**, early and weeks
  later. The model predicts MV down and TPM up at first.

## 6. Limitations

- One artery stands in for a whole body region. A real region has
  many vessels of many sizes, plus veins, that oscillate out of
  step. This is the most likely reason for the MV, THR and spread
  mismatches.
- There are no veins and no breathing movement of tissue in the
  model, so its THR includes only the arterial part.
- The muscle has no fast sodium current and no fast contraction, so
  the active pulsing mode of the rat papers cannot appear.
- The nerve inputs are sinusoids with fixed phases. Real Mayer waves
  wander in frequency and amplitude, and real sympathetic activity
  comes in bursts.
- The model's vasomotion is periodic, so all its harmonics fall
  inside the Mayer band. Real vasomotion is irregular and appears
  as 1/f noise, so the model overstates how much vasomotion adds
  to MR and THV.
- The muscle, sensor and nerve-current parameters are
  phenomenological, carried over from vessel_1 to vessel_3. The
  strength of the nerve currents was chosen to put the healthy
  artery just below its vasomotion threshold.
- The wall is linear and elastic. Real arteries stiffen at high
  pressure, which would lower TPM further on standing.
- The voltage signal is assumed to come from the vessel muscle only.
  Skin, sweat glands, other muscles and the heart also contribute.
- The two instrument gains were fitted to the pelvic data. The
  perirenal data are compared through ratios only.

## 7. Next steps (vessel_5)

- **Fast excitation and active pulsing.** Add a TTX-sensitive sodium
  current with inactivation, a stretch-driven depolarisation that
  acts within a beat, and a fast contraction (latency about
  100 ms). Make the resting potential a parameter, standing in for
  surgical depolarisation offset by the measuring current, and
  sweep it to get passive, intermediate and active modes. The
  intermediate mode is the first target, since it is the one seen
  most often in humans.
- **Irregular vasomotion.** Replace the periodic oscillator with
  jittered periods, or several segments running out of step, and
  check that its spectrum is 1/f rather than a comb of harmonics.
  Then repeat Case 3 to see how much of the four-fold MR jump
  survives.
- **A rat setup** to test against the rat papers: electrodes 4 mm
  apart directly on a 0.5 mm artery (Z about 1580 Ohm), heart rate
  7.1 Hz, breathing 1.4 Hz, blood pressure 126 mmHg with a 34 mmHg
  pulse. Targets: passive RE 6 and active RR 70 mOhm/mmHg with
  RR = 31 + 7.6·RE; the fast potential of 100-200 µV; the phase
  flip under sodium block; the switch to active mode at about
  13 mmHg during blood loss.
- **A slow body-wide remodelling state** after denervation,
  narrowing the relaxed lumen and softening the wall, compared with
  the full 2022 table.
- **Several artery segments with different thresholds** in
  parallel, to give the spread between subjects and partly
  cancelling voltages.
- **A venous compartment** that fills and empties with breathing
  and posture, to test whether it brings THR to the measured size.
- **A baroreflex loop**, so the Mayer wave arises in the model
  instead of being imposed.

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
