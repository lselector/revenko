# Vessel 4, Part 1: The research behind the model

*Electroangiology of S. V. Revenko and colleagues, and why it needs a model*

Version 4 of the vessel model, December 2026 (revised 4 December
after reading the full papers). Part 2 describes the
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

MR and MV are rms values over the whole Mayer band, not the height
of the fundamental Mayer peak (S. V. Revenko, personal
communication, 2026). Vasomotion is irregular and contributes
"rosy" 1/f noise rather than sharp harmonics; the 0.03 Hz
high-pass removes part of it, and when such noise was visible the
group reduced the reported Mayer peak rather than letting it
inflate the index.

Two ratios, SPBR = MR/THR and SPBV = MV/THV, describe the
sympathetic-parasympathetic balance. Each index is divided by the
median of healthy subjects lying down, and the results are drawn
as a radar chart. The 2025 Cardiobulletin paper uses all seven
indices; a healthy person then sits near the unit heptagon, whose
area is 2.74. The 2026 paper uses four axes: THR, MR, 1/TPM and MV
(unit square area 2.0). The area of a patient's chart, called S in
the papers, is a single summary number.

The rat studies add a second idea: **active and passive pulsing**
of an artery (section 3.4).

### 3.2 Methods

The human protocol, from Makarov et al. 2025a, 2025b and 2026:

- Ag/AgCl skin electrodes. Pelvic region: perineum to coccyx.
  Kidney (dorsal lumbar, perirenal) regions: an electrode at and
  below the 12th rib, 10-12 cm from the spine, paired with the
  coccyx. A neutral electrode on the right leg or on the chest. ECG
  from chest leads.
- Impedance measured at 100 kHz: 1.25 mA in 2025, 1.57 mA rms in
  2026. Notch filters at 50, 100 and 150 Hz; in 2026 also a
  second-order Bessel high-pass at 0.03 Hz.
- Spectra: Hann window, 50% overlap, averaged. Segments of 16384
  samples at 533.33 Hz in 2025; 40.96 s at 400 Hz in 2026.
  Fragments of 1 to 3 minutes analysed, avoiding bursts of up to
  1 mV.
- Breathing paced by a metronome at 0.35 Hz, so the Mayer and
  Traube-Hering peaks do not overlap.
- Recordings lying at rest and during 5 minutes of active standing
  (orthostatic test).
- A peak's "effective value" is 0.71·√ΣAᵢ² over the sinusoid
  amplitudes Aᵢ in the peak, which is the rms of the signal in that
  band.
- Impedance resolution 250 µOhm within ±4 Ohm. Skin-contact noise
  is 7 and 4 mOhm in the Mayer and Traube-Hering bands, and 1.3 and
  1.0 µV (Makarov et al. 2025a).

The rat protocol (Revenko et al. 2018, 2019; Tarakanov et al. 2021;
Tikhomirova et al. 2022; Revenko et al. 2023): an anaesthetised
rat, a femoral or carotid artery segment 12-14 mm long freed from
the tissue and laid on two Ag/AgCl wire electrodes 3-5 mm apart,
covered with oil. The same electrodes carry a 100 kHz measuring
current and record the arterial potential. Blood pressure is taken
by cannula from the opposite femoral artery and shifted by its
10 ms delay. Sampling 533 Hz.

### 3.3 Results in humans

**Pelvic region, 19 healthy men** (Makarov et al. 2025b), median
(Q1; Q3):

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

**Pelvic and lumbar regions, 26 healthy men** (Makarov et al.
2025a). Left and right lumbar regions did not differ and are
pooled. OSC is the standing/supine ratio, taken per subject.

| Index | Pelvic | Lumbar |
|---|---|---|
| MR, mOhm | 24 (18; 32) | 19 (12; 27) |
| OSC of MR | 4.7 (3.0; 6.6) | 2.8 (1.9; 5.2) |
| THR, mOhm | 20 (9; 39) | 34 (18; 49) |
| OSC of THR | 2.8 (1.6; 5.0) | 2.8 (1.5; 4.4) |
| MV, µV | 14 (10; 21) | 24 (17; 34) |
| OSC of MV | 1.8 (1.0; 2.6) | 1.2 (0.8; 2.0) |
| THV, µV | 6 (4; 9) | 8 (4; 18) |
| OSC of THV | 1.3 (1.0; 2.0), n.s. | 1.2 (0.6; 2.0) |

The spread between subjects is large: (Q3 − Q1)/median is 0.6 to
1.2 for the Mayer indices. The authors take MR as the cleanest
sympathetic marker in every region. They describe THR as
parasympathetic activity plus an "irremovable" respiratory
artifact. In the kidney regions 40% (left) to 100% (right) of the
voltage signal is cardiac pickup, so MV and THV there are
contaminated. One man with a right kidney stone had MR 106 and THR
58 mOhm on the right, against 23 and 10 on the left.

**Perirenal regions, healthy men and hypertension** (Makarov et
al. 2026): 28 healthy men (56 regions), 19 with controlled
hypertension (38 regions), and 10 with uncontrolled or refractory
hypertension shown as individual cases. TPM is given as its
reciprocal, 1/TPM, in kS; the TPM values below are converted.

| Index | Healthy supine | Healthy standing | Controlled HT supine | Controlled HT standing |
|---|---|---|---|---|
| THR, mOhm | 24 (13; 45) | 83 (50; 125) | 22 (12; 58) | 100 (45; 149) |
| MR, mOhm | 18 (11; 28) | 60 (36; 93) | 12 (8; 17) | 46 (26; 54) |
| TPM, mOhm | 14.7 (11.4; 20.8) | 9.1 (7.1; 12.5) | 14.5 | 7.7 |
| MV, µV | 16 (9; 24) | 22 (12; 34) | 9 (6; 41) | 16 (9; 50) |
| 4-axis area S | 2.3 (1.4; 4.2) | 12.3 (7.2; 19.9) | 1.4 (0.8; 4.4) | 14 (6; 21) |

All standing values rose (or 1/TPM rose) significantly. THV did not
change (7.1 to 7.8 µV). MR was lower in controlled hypertension
than in healthy men (p < 0.01), which the authors attribute to
calcium-channel blockers. Their working hypothesis: an area above
Q3 means sympathetic activity is not suppressed enough, so drugs
should be changed or renal denervation considered; an area below
Q1 means over-suppression. One uncontrolled patient (160/100 mmHg)
had S = 9.4 lying and 128.8 standing. The authors call the reading
of the bands as sympathetic and parasympathetic "a test
hypothesis". The healthy men of the 2025a and 2026 studies are
different people: the two groups do not overlap (S. V. Revenko,
personal communication, 2026), so the pelvic, lumbar and perirenal
results are independent samples.

**Pulsing mode in humans.** The active and intermediate modes
described below in rats are not confined to the animal preparation.
Signs of active pulsing have been seen in humans in the pelvic and
perirenal regions, although the mode seen most often there is the
intermediate one (S. V. Revenko, personal communication, 2026).
TPM is therefore not a purely passive, elastic quantity.

### 3.4 Results in rats

**Active and passive pulsing.** Revenko et al. (2018) recorded the
impedance and the electrical potential of a femoral artery segment
together with blood pressure. They found two modes:

- **Passive:** the impedance falls as pressure rises. The artery
  dilates in systole, like an elastic tube.
- **Active:** the impedance rises with pressure. The artery
  constricts in systole, starting at the pressure upstroke, about
  100 ms after the pulse arrives. A fast arterial potential comes
  with it: a peak of 100-200 µV lasting about 50 ms at mid-upstroke,
  then a second peak of 20-50 µV.
- TTX (a sodium-channel blocker) abolishes the potential, and
  procaine or lidocaine cut it to 4-20%. Each turns the artery from
  active to passive (a 180° phase flip). The authors propose that
  stretch-coupled sodium channels depolarise the muscle and trigger
  calcium entry.

Revenko et al. (2019) found that the measuring current sets the
mode. At 0.2 mA every segment pulsed passively. At 2 mA, 88% turned
active, with an impedance swing 11 (7-15) times larger. At
intermediate currents (0.3-0.5 mA) the segment pulsed in an
intermediate mode: a short, weak constriction late in the upstroke.
Switching took about a minute. The authors explain it by membrane
hyperpolarisation through rectifying potassium channels, which
frees sodium and calcium channels from inactivation; the passive
state would then be a depolarised, injured one.

Revenko states this reading directly: the probe current offsets
the depolarisation caused by the surgery, so the 2 mA recording
shows the artery closer to its intact state rather than driven
into an artificial one. Whether that accounts for the whole origin
of active pulsing in rats remains open, and the group is testing
it in human patients, where the current density at the artery is
far lower (personal communication, 2026).

Tarakanov et al. (2021) defined rheographic elasticity RE (the
passive impedance swing per mmHg of pulse pressure) and reactivity
RR (the same in active mode) in 30 rats: RE 6 (3; 11) and RR 70
(40; 110) mOhm/mmHg, with RR = 31 + 7.6·RE (r = 0.76). The more
distensible the artery, the stronger its active response: a
vascular extension of the Frank-Starling law of the heart. Neither
index depended on mean pressure or age.

**Blood loss.** Revenko et al. (2023) bled 14 rats until blood
pressure fell from 104 to about 12-19 mmHg, at a measuring current
set just below the intermediate level. Mechanosensitivity (impedance
swing per mmHg) rose 3.2 times, mean impedance rose
(constriction), and at 13 (8; 15) mmHg the arteries switched from
passive through intermediate to active pulsing. Below 5 mmHg, after
the heart stopped pumping, the arteries kept up their own
vasomotion, at first nearly in step with the ECG and then on their
own rhythm. The authors see the major arteries as a "peripheral
heart" whose boundaries move with blood pressure.

**Infarction, trauma and denervation.** Tikhomirova et al. (2022)
studied 85 rats. Values are median (Q1-Q3); blood pressure was the
same in all groups, 126 (114-138) mmHg.

| Group | n | Z, Ohm | ΔZp, mOhm | ΔZa, mOhm |
|---|---|---|---|---|
| Control | 39 | 1580 (1420-1910) | 250 (110-900) | 2580 (1490-5390) |
| Thoracic trauma (sham infarction), months 2-4 | 13 | 1890 (1500-1910) | 1080 (180-1540) | 3900 (2190-7360) |
| Myocardial infarction, days 80-90 | 8 | 1380 (1340-1470) | 160 (100-290) | 1900 (1120-3020) |
| Denervation, 4-6 weeks, intact leg | 16 | 2430 (2100-2480) | 25,280 (14,660-44,800) | 6680 (4040-10,310) |
| Denervation, 4-6 weeks, cut leg | 25 | 2140 (1900-2500) | 12,800 (3480-27,780) | 7190 (4500-10,880) |

ΔZp and ΔZa are the peak-to-peak impedance swings per beat in
passive mode (0.2 mA) and active mode (2 mA). After cutting the
right sciatic nerve, Z rose in both legs, the passive swing rose
about 100 times in the intact leg and 50 times in the cut one, and
the active swing rose about 2.8 times in both. The authors read the
rise in Z as chronic constriction and name the body-wide response
the Kedrov reaction.

Revenko et al. (2025) cut the hind-limb nerves in rats with
monocrotaline-induced pulmonary hypertension. The cut normalised
right-ventricular pressure (22 to 16 mmHg) and the rats that died
lived 25% longer (5 vs 4 weeks). No impedance was recorded, so this
paper is background only.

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
what a simple loss of tone would do. And the mode of pulsation
itself depends on the measuring current and on blood pressure.
Something more than tone is changing, and the recordings cannot
say what.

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

Revenko and co-workers, human studies:

1. Makarov AD, Prosvirnin AV, Danilov NM, Popov EG, Popov EE,
   Gavrilov IY, Limonov EV, Revenko SV. Harmonic analysis of
   electrical activity of the autonomic nervous system in dorsal
   perirenal lumbar regions in healthy volunteers and patients with
   arterial hypertension. Bull Exp Biol Med 2026;181(2):235.
   (Makarov et al. 2026.) DOI 10.1007/s10517-026-06756-0
2. Makarov AD, Gavrilov IYu, Limonov EV, Popov EE, Danilov NM,
   Revenko SV. Harmonic analysis of electrical activity in pelvic
   and lumbar regions of healthy men. Bull Exp Biol Med
   2025;179(1):86-93. (Makarov et al. 2025a.)
   DOI 10.1007/s10517-025-06435-6
3. Makarov AD, Prosvirnin AV, Gavrilov IYu, et al. Harmonic
   analysis of pelvic electrophysiological signals in
   cardiovascular diseases for non-invasive assessment of the
   autonomic nervous system (in Russian). Russian Cardiology
   Bulletin 2025;20(4-2):117-125. (Makarov et al. 2025b.)
   https://doi.org/10.17116/Cardiobulletin202520042117

Revenko and co-workers, rat studies:

4. Revenko SV, Tikhomirova LN, Nesterov AV, Tarakanov IA. Bimodal
   electrical properties of rat major artery segment in situ. Bull
   Exp Biol Med 2018;164(6):701. DOI 10.1007/s10517-018-4062-5
5. Revenko SV, Tikhomirova LN, Gavrilov IYu, Tarakanov IA. Effect
   of alternating electric current on pulsation mode of rat major
   arteries in situ. Bull Exp Biol Med 2019;167(3):305.
   DOI 10.1007/s10517-019-04515-y
6. Tarakanov IA, Tikhomirova LN, Gavrilov IYu, Revenko SV.
   Relationship between passive and active pulsations of rat artery
   as vascular extension of Frank-Starling law. Bull Exp Biol Med
   2021;170(6):719. DOI 10.1007/s10517-021-05140-4
7. Tikhomirova LN, Karpova MN, Klishina NYu, Kuznetsova LV,
   Kukushkin ML, Makarov AD, Revenko SV, Tarakanov IA. Chronic
   effects of modeled myocardial infarction, thoracic trauma, and
   denervation of hind limb on rheographic parameters of rat
   femoral arteries in situ. Bull Exp Biol Med 2022;173(3):306.
   DOI 10.1007/s10517-022-05539-7
8. Revenko SV, Tikhomirova LN, Gavrilov IYu, Egorov YuV, Popov EG,
   Tarakanov IA. Pulsatile features of major arteries in rats
   during hypotension caused by acute blood loss. Bull Exp Biol Med
   2023;176(2):126. DOI 10.1007/s10517-024-05981-9
9. Revenko SV, Tarakanov IA, Tikhomirova LN, Kuropatkina TA,
   Gavrilov IYu, Karpova MN, Kuznetsova LV, Klishina NYu. Effect of
   hindlimb denervation on survival rate and circulation and
   respiration systems in monocrotaline rat model of pulmonary
   arterial hypertension. Bull Exp Biol Med 2025;179(5):644.
   DOI 10.1007/s10517-026-06541-z

Revenko and co-workers, other:

10. Revenko SV. Rheography: harmonic perspectives (in Russian).
    Neuromuscular Diseases 2012;2(4):8-18.
    https://nmb.abvpress.ru/jour/article/view/94/0
11. Mudraya IS, Revenko SV, Nesterov AV, et al. Bioimpedance
    harmonic analysis as a tool to simultaneously assess
    circulation and nervous control. Physiol Meas
    2011;32:959-976.
12. Belousov YuM, Elkin NN, Man'ko VI, Popov EG, Revenko SV.
    Tomographic representation of electrocardiogram signals. J Russ
    Laser Res 2018;39(3). (ECG analysis; not used in the model.)

Background:

13. Julien C. The enigma of Mayer waves: facts and models.
    Cardiovasc Res 2006;70(1):12-21.
    https://doi.org/10.1016/j.cardiores.2005.11.008
14. Barnett WH, et al. Traube-Hering waves are formed by
    interaction of respiratory sinus arrhythmia and pulse pressure
    modulation in healthy men. J Appl Physiol 2020;129(5):1193-1202.
    https://doi.org/10.1152/japplphysiol.00452.2020
15. Nikitin SS, et al. Pelvic electric potential as a marker of
    autonomic dysfunctions and risk factor of neurogenic
    arrhythmias in humans. Bull Exp Biol Med 2019;166(3):404-408.
    https://doi.org/10.1007/s10517-019-04360-z
16. Dudenbostel T, et al. Refractory hypertension: evidence of
    heightened sympathetic activity. Hypertension
    2015;66(1):126-133.
    https://doi.org/10.1161/HYPERTENSIONAHA.115.05449
17. Agaeva RA, Danilov NM, et al. New opportunities of renal
    denervation. Therapeutic Archive 2020;92(6):84-88.
    https://doi.org/10.26442/00403660.2020.06.000588

How far each source was read: items 1-9 and 12 in full (English
texts in `papers_eng/`, Markdown copies in `papers_eng_md/`);
item 10 from the abstract; items 11 and 13-17 from their titles
and the summary in `electroangiology.md`.
