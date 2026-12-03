# Vessel 4, Part 1: The research behind the model

*Electroangiology of S. V. Revenko and colleagues, and why it needs a model*

Version 4 of the vessel model, December 2026. Part 2 describes the
model and its results, Part 3 holds the Python code.

## 1. The problem

Blood vessels are run by the autonomic nervous system. Sympathetic
nerves release noradrenaline onto the smooth muscle in the artery
wall and make it contract. Parasympathetic fibres act mostly
through the heart, but in some regions, the pelvis among them,
they also dilate vessels directly. The balance between the two
sets the tone of the arteries, and through the tone it sets local
blood flow and, summed over the body, blood pressure.

That balance goes wrong in common diseases. In resistant
hypertension, the kind that stays high on three or more drugs,
sympathetic activity is raised (Dudenbostel et al. 2015). This is
the reason for renal denervation, a catheter procedure that burns
the sympathetic nerves around the renal arteries (Agaeva et al.
2020). Not every patient benefits from it, and there is no simple
test that says in advance whose kidneys are under sympathetic
overdrive.

The tools that exist do not answer that question well:

- **Heart rate variability** is cheap and non-invasive, but it
  reports how the nervous system drives the heart. It says nothing
  about one region of the body.
- **Microneurography** records sympathetic bursts directly from a
  nerve with a needle electrode. It is the reference method, but it
  is invasive, slow, needs a specialist, and reaches only a few
  nerves in the limbs.
- **Plasma noradrenaline** and its spillover measure the whole body
  or need catheters.

A method that reads the autonomic drive of a chosen region from
skin electrodes, in a few minutes, would fill a real gap. That is
what Revenko's group has been building.

## 2. Background

### 2.1 Rheography and its harmonics

Rheography (impedance plethysmography) passes a weak high-frequency
current through a body region and records its electrical
impedance. Blood conducts better than the surrounding tissue, so
when an artery fills with blood at each heartbeat the impedance
drops a little, by a fraction of a percent. The method is more than
a century old. For most of that time it was read in the time
domain: the shape of the pulse wave, its amplitude, the time of its
peak.

In a 2012 review, Revenko argued for reading the rheogram in the
frequency domain instead, with a harmonic (Fourier) analysis over
many cardiac cycles (Revenko 2012). Modern electronics make this
cheap. A long record splits cleanly into separate peaks: the heart
rate and its harmonics, the breathing rate, and slow waves near
0.1 Hz. Each peak can then be measured on its own. An earlier
paper from the same circle showed that a finger bioimpedance
spectrum carries information about the circulation and its nervous
control at the same time (Mudraya, Revenko et al. 2011).

### 2.2 Slow waves in blood pressure

Two slow rhythms in blood pressure have been known since the
nineteenth century.

**Mayer waves** run at about 0.1 Hz in humans (a period near
10 s). They are closely tied to sympathetic vasomotor activity.
The leading explanation is that the baroreflex, the loop that
holds blood pressure steady through the sympathetic nerves, has a
built-in delay and so resonates near 0.1 Hz (Julien 2006). When
sympathetic activity rises, as on standing up, Mayer waves get
bigger.

**Traube-Hering waves** follow breathing. Barnett et al. (2020)
showed in healthy men that they come from two sources together:
respiratory sinus arrhythmia (the heart speeding up on inspiration
and slowing on expiration, a vagal effect) and the modulation of
pulse pressure by breathing. That makes the respiratory band a
candidate marker of parasympathetic activity, though not a pure
one.

### 2.3 The artery wall is excitable

Smooth-muscle cells in small arteries fire calcium action
potentials, contract, and pass the electrical signal to their
neighbours through gap junctions. This produces vasomotion, a slow
rhythmic constriction of the vessel, and conducted responses that
travel along the wall. The literature for this part is listed in
Part 2 and was the basis of vessel_1 to vessel_3. It matters here
for one reason: the electrical activity of the wall is a second,
independent signal that skin electrodes can pick up. Nikitin et
al. (2019) showed that the electric potential of the pelvic region
carries markers of autonomic dysfunction.

## 3. Revenko's electroangiology

### 3.1 The idea

Electroangiology records two signals from the same skin electrodes
over a body region:

- the **bioimpedance** (BI, the "ohmic" signal), which follows the
  blood volume in the region's arteries;
- the **biopotential** (BP, the "voltaic" signal), the slow
  electrical potential of the region.

Both are put through harmonic analysis. The rms (effective) value
of the spectrum in each band becomes an index:

| Band | Bioimpedance | Biopotential | Presumed meaning |
|---|---|---|---|
| Mayer, 0.03-0.2 Hz | MR | MV | sympathetic activity |
| Traube-Hering, 0.3-0.4 Hz (paced breathing) | THR | THV | parasympathetic activity |
| First four heart harmonics | TPM | | arterial pulsatile activity |

Two ratios, SPBR = MR/THR and SPBV = MV/THV, describe the
sympathetic-parasympathetic balance. All seven indices are divided
by the medians of healthy subjects and drawn as a 7-petal radar
chart. A healthy person sits near the unit heptagon, whose area is
2.74. The area of a patient's chart, called S in the papers, is a
single summary number.

The group also uses a concept they call **active and passive
pulsing**. The passive part of arterial pulsation is the wall being
stretched by each heartbeat. The active part is rhythmic
contraction of the smooth muscle under nervous control. A related
paper describes the link between the two as a vascular extension of
the Frank-Starling law of the heart (Tarakanov et al. 2021).

### 3.2 Methods

The most detailed published protocol is in the 2025 paper in the
Russian Cardiology Bulletin (Makarov et al. 2025b):

- Ag/AgCl electrodes on the coccyx and perineum, a neutral electrode
  on the right leg, ECG from chest leads V1 and V2.
- Impedance measured at 100 kHz and 1.25 mA. Notch filters at 50,
  100 and 150 Hz.
- Sampling at 533.33 Hz, segments of 16384 samples (31.1 s), Hann
  window, 50% overlap. Fragments of 1 to 3 minutes analysed,
  avoiding bursts of up to 1 mV.
- Breathing paced by a metronome at 0.35 Hz for 2 to 3 minutes, so
  the Mayer and Traube-Hering peaks do not overlap.
- Recordings supine at rest and during 5 minutes of active
  standing (orthostatic test).
- Impedance resolution 250 µOhm within ±4 Ohm.

Related studies use the same scheme over the dorsal perirenal
lumbar region (Makarov et al. 2026), over the pelvic and lumbar
regions of healthy men (Makarov et al. 2025a), and over the femoral
arteries of rats (Tikhomirova et al. 2022).

### 3.3 Results in humans

In 19 healthy men (Makarov et al. 2025b) the indices were, as
median (Q1; Q3):

| Index | Supine | Standing | Change |
|---|---|---|---|
| MR, mOhm | 26 (18; 39) | 100 (48; 159) | about 4 times up, p < 0.001 |
| THR, mOhm | 19 (8; 39) | 39 (26; 52) | about 2 times up, p < 0.01 |
| SPBR | 1.1 (0.8; 2.9) | 2.5 (1.4; 3.7) | trend up |
| TPM, mOhm | 22 (14; 27) | 9 (7; 14) | down, p < 0.001 |
| MV, µV | 18 (13; 22) | 18 (15; 36) | not significant |
| THV, µV | 5 (4; 9) | 8 (6; 9) | not significant |
| SPBV | 3.2 (2.1; 5.0) | 2.9 (1.9; 5.7) | not significant |
| Radar area S | 2.74 (1.19; 8.05) | 9.28 (3.08; 21.38) | up |

The authors read the fall in TPM on standing as stiffening and
constriction of the pelvic arteries. Among 39 patients with
somatoform autonomic dysfunction or prostatitis, 22 of them also
hypertensive, more than 80% showed raised sympathetic activity. The
hypertensive patients had a radar area of 6.9 supine and 20.1
standing, against 2.7 and 9.3 in the healthy men. In 8 of the 39,
voltage bursts coincided with episodes of arrhythmia.

In the dorsal perirenal lumbar region, the 2026 paper compares
healthy volunteers with hypertensive patients (Makarov et al.
2026). Its working hypothesis is that a radar chart outside the
healthy range in uncontrolled or refractory hypertension flags a
patient whose drugs need changing, or who may be a candidate for
renal denervation.

### 3.4 Results in rats

Tikhomirova et al. (2022) measured the impedance of an isolated
femoral artery segment in situ in 85 anaesthetised rats, months
after a modelled myocardial infarction, after thoracic trauma (the
sham operation), and after denervation of one hind limb. They
recorded the mean impedance Z and the swings of passive (ΔZp) and
active (ΔZa) pulsatile oscillations. From the abstract:

- After infarction, all rheographic parameters tended to fall.
- After thoracic trauma, ΔZp rose 4.3 times at months 2 to 4.
- After denervation, mean Z of both femoral arteries was
  significantly higher than in controls. ΔZp rose very strongly
  (the abstract gives 100-fold and 50-fold figures and calls the
  rise "paradoxically great"), and ΔZa was about 3 times higher in
  both legs.

### 3.5 What the measurements cannot say on their own

Electroangiology rests on a chain of assumptions: that the Mayer
band of the impedance reports local sympathetic activity, that the
respiratory band reports parasympathetic activity, that the voltage
signal comes from the vessel wall, and that the heart-rate harmonics
report the mechanics of the arteries. Each link is plausible. None
can be checked from the recordings alone, because many things
happen at once inside the region:

- Systemic blood pressure carries its own Mayer and respiratory
  waves into the region. An artery with no nerves at all would still
  show a Mayer peak in its impedance, just from being inflated and
  deflated by pressure.
- Arteries constrict on their own when stretched (the myogenic
  response) and can oscillate on their own (vasomotion). Vasomotion
  in small arteries often runs at 1 to 10 cycles per minute, which
  is inside the Mayer band.
- Respiration moves tissue, fills and empties veins, and changes
  abdominal pressure. All of these change impedance.
- The response of an artery to its nerves is not linear. A vessel
  can be quiet at one level of drive and oscillate at a slightly
  higher one.

The rat results show the same problem from another side. A 50- to
100-fold rise in passive pulsation after denervation is far beyond
what a simple loss of tone would do. Something else changed, and
the recordings cannot say what.

## 4. Why model it

A model works forward: it starts from known mechanisms and computes
the signals the instrument would record. It does not replace the
measurements. Its job is to make the chain of assumptions explicit
and test each link.

With a model of an artery inside a virtual subject, recorded by a
virtual electroangiograph, we can:

- **Turn one knob at a time.** In a patient, sympathetic and
  parasympathetic activity, pressure, heart rate and arterial
  stiffness all change together. In the model each can be changed
  alone, and we can see which index follows it.
- **Separate active from passive.** The model can freeze the muscle
  tone and run the same heartbeat again. The difference is exactly
  the active part of the pulsation, which no recording can isolate.
- **Check the numbers.** If the model, with realistic physiology,
  produces indices of the size Revenko measures, the interpretation
  is consistent. Where it does not, the mismatch points to a source
  the model leaves out.
- **Run experiments that are hard to do in people.** Denervation,
  orthostasis and drug effects can be tried on a virtual patient
  first, to decide which real experiment is worth doing.
- **Plan the protocol.** Recording length, breathing rate and band
  limits can be chosen so that the peaks of interest do not leak
  into each other.

Part 2 describes such a model, built on the excitable artery of
vessel_3, and compares what it predicts with the measurements
above.

## 5. Sources

Revenko and co-workers:

1. Makarov AD, Prosvirnin AV, Danilov NM, Popov EG, Popov EE,
   Gavrilov IY, Limonov EV, Revenko SV. Harmonic analysis of
   electrical activity of the autonomic nervous system in dorsal
   perirenal lumbar regions in healthy volunteers and patients with
   arterial hypertension. Bull Exp Biol Med 2026;181:235-244.
   https://link.springer.com/article/10.1007/s10517-026-06756-0
2. Makarov AD, Gavrilov IY, Limonov EV, Popov EE, Danilov NM,
   Revenko SV. Harmonic analysis of electrical activity in pelvic
   and lumbar regions of healthy men. Bull Exp Biol Med
   2025;179(1):86-93. (Makarov et al. 2025a.)
   https://link.springer.com/article/10.1007/s10517-025-06435-6
3. Makarov AD, Prosvirnin AV, Gavrilov IYu, et al. Harmonic
   analysis of pelvic electrophysiological signals in
   cardiovascular diseases for non-invasive assessment of the
   autonomic nervous system (in Russian). Russian Cardiology
   Bulletin 2025;20(4-2):117-125. (Makarov et al. 2025b.)
   https://doi.org/10.17116/Cardiobulletin202520042117
4. Tikhomirova LN, ..., Makarov AD, Revenko SV. Chronic effects of
   modeled myocardial infarction, thoracic trauma, and denervation
   of hind limb on rheographic parameters of rat femoral arteries
   in situ. Bull Exp Biol Med 2022;173(3):306-311.
   https://pmc.ncbi.nlm.nih.gov/articles/PMC9288922/
5. Revenko SV. Rheography: harmonic perspectives (in Russian).
   Neuromuscular Diseases 2012;2(4):8-18.
   https://nmb.abvpress.ru/jour/article/view/94/0
6. Mudraya IS, Revenko SV, Nesterov AV, et al. Bioimpedance
   harmonic analysis as a tool to simultaneously assess circulation
   and nervous control. Physiol Meas 2011;32:959-976.
7. Tarakanov et al. Relationship between passive and active
   pulsations of rat artery as vascular extension of Frank-Starling
   law. 2021. (Cited by item 4; not read.)

Background:

8. Julien C. The enigma of Mayer waves: facts and models.
   Cardiovasc Res 2006;70(1):12-21.
   https://doi.org/10.1016/j.cardiores.2005.11.008
9. Barnett WH, et al. Traube-Hering waves are formed by
   interaction of respiratory sinus arrhythmia and pulse pressure
   modulation in healthy men. J Appl Physiol 2020;129(5):1193-1202.
   https://doi.org/10.1152/japplphysiol.00452.2020
10. Nikitin SS, et al. Pelvic electric potential as a marker of
    autonomic dysfunctions and risk factor of neurogenic
    arrhythmias in humans. Bull Exp Biol Med 2019;166(3):404-408.
    https://doi.org/10.1007/s10517-019-04360-z
11. Dudenbostel T, et al. Refractory hypertension: evidence of
    heightened sympathetic activity. Hypertension
    2015;66(1):126-133.
    https://doi.org/10.1161/HYPERTENSIONAHA.115.05449
12. Agaeva RA, Danilov NM, et al. New opportunities of renal
    denervation. Therapeutic Archive 2020;92(6):84-88.
    https://doi.org/10.26442/00403660.2020.06.000588

How far each source was read: item 3 in full (methods and results
from the publisher page); items 4 and 5 from the abstract; items 1
and 2 from the bibliographic record only, since the full texts are
behind a login. Statements about items 1, 2, 6 and 7 go no further
than their titles and the summary in `electroangiology.md`.
