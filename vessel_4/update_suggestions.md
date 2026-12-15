# Vessel 4: suggested updates after reading the full literature

December 2026. Based on the 9 English papers in `papers_eng_md/`.

**Status, 15 December 2026:** Tier 1 is done. One change from the
plan: the perirenal data are compared through standing/supine
ratios and radar areas, which do not depend on the instrument
gains, instead of refitting the gains per region. Revenko has
answered the four questions (Section 3); his answers are folded
into Parts 1 and 2 and sharpen the vessel_5 list. Tier 2 waits for
vessel_5.
Vessel_4 was built from the 2025 Cardiobulletin paper (full text)
and the abstracts of the others. This note lists what the full
papers change, file by file, in order of importance.

## 1. What the papers change

### 1.1 "Active pulsing" means something different from Case 4

In the rat papers (Revenko 2018, 2019; Tarakanov 2021; Tikhomirova
2022; Revenko 2023), the pulsing mode is read from the phase of the
impedance against blood pressure in each beat:

- **Passive:** impedance falls as BP rises. The artery dilates in
  systole.
- **Active:** impedance rises with BP. The artery constricts in
  systole, starting at the upstroke, with a latency of about
  100 ms. The swing is about 10 times larger than in passive mode:
  RR/RE = 10 (7; 18), active/passive = 11 (7-15).
- **Intermediate:** dilation then constriction within one beat. The
  two can cancel ("pseudo-rigidity").

Only active mode shows a fast arterial potential: 100-200 µV, about
50 ms, at mid-upstroke, plus a second peak of 20-50 µV. TTX removes
it completely; procaine and lidocaine cut it to 4-20%. Each blocker
flips the impedance phase by 180°, from active to passive.

What switches the mode on:
- a 100 kHz probe current of 2 mA (0.2 mA gives passive);
- BP falling below 13 (8; 15) mmHg in blood loss.

Vessel_4 defines "active" as the normal run minus a run with tone
frozen, and finds it negligible at heart rate (0.5 of 20.8 mOhm).
That reproduces the rats' passive or TTX state only. The Case 4
conclusion "heartbeat pulsation is passive" must be restricted to
passive mode. The model cannot produce active mode at all: its
calcium-driven contraction takes seconds, and its membrane has no
fast Na⁺ current.

Open question for Revenko: in humans, at 1.25 mA (2025) or
1.57 mA rms (2026) through skin, the current density at the
artery is far lower than in the rat setup. Does human TPM contain
an active component?

### 1.2 Denervation: the model predicts the wrong direction

The full Tikhomirova 2022 table (Me, Q1-Q3), measured 4-6 weeks
after cutting the right sciatic nerve (not "months", as Part 2
says):

| Group | n | Z, Ohm | ΔZp, mOhm | ΔZa, mOhm |
|---|---|---|---|---|
| Control | 39 | 1580 (1420-1910) | 250 (110-900) | 2580 (1490-5390) |
| Thoracic trauma | 13 | 1890 (1500-1910) | 1080 (180-1540) | 3900 (2190-7360) |
| MI | 8 | 1380 (1340-1470) | 160 (100-290) | 1900 (1120-3020) |
| Denervated rat, intact leg | 16 | 2430 (2100-2480) | 25,280 (14,660-44,800) | 6680 (4040-10,310) |
| Denervated rat, cut leg | 25 | 2140 (1900-2500) | 12,800 (3480-27,780) | 7190 (4500-10,880) |

BP was the same in all groups, 126 (114-138) mmHg.

- Z rose 35-54% in **both** legs. Vessel_4 predicts a slight fall
  from relaxation.
- ΔZp rose about 100 times in the intact leg and 50 times in the
  cut one. Vessel_4 predicts +4%.
- ΔZa rose about 2.8 times, equally in both legs. Vessel_4
  predicts a fall.

The effect is systemic (the authors call it the Kedrov reaction)
and is stronger in the leg that kept its nerves. A local
`innervation` switch cannot reproduce it. Lowering wall stiffness
alone would widen the lumen and lower Z, also wrong. The data
need a slow, body-wide state that shrinks the relaxed lumen and
makes the wall more distensible at the same time.

### 1.3 THR: the conclusion holds, and is stronger

Perirenal region (Makarov 2026), healthy men: THR 24 mOhm supine,
83 standing. The model gives 2.9 and 2.7, so it is 8 times too
small lying and 31 times standing (pelvic data: 7 and 14 times).
Makarov 2025a label THR "parasympathetic activity plus an
irremovable respiratory artifact". The model's THR (2.9 mOhm) is
also below the skin-contact noise in that band (4 mOhm), so as
modelled it could not be measured.

### 1.4 MV: soften the claim

Part 2 says MV does not rise on standing. That holds only for the
2025 Cardiobulletin pelvic set. MV rises modestly elsewhere:
standing/supine 1.8 (pelvic) and 1.2 (lumbar) in Makarov 2025a;
16 to 22 µV (p < 0.05) in Makarov 2026. The model's 2.8 times is
about 2 times too large, not "rises vs flat". In the lumbar
regions 40-100% of MV is cardiac pickup, which the model lacks.

### 1.5 MR: right medians, wrong spread

Perirenal standing/supine MR is 3.3 (per-subject 2.8), against
4.0 in the model. The bigger problem is scatter: in the model the
standing IQR is 100-104 mOhm (relative scatter 0.04); in the data
it is 36-93 (0.95). A single switch-like oscillator cannot give
that spread. Several unsynchronised segments, or a population
with different thresholds, are needed.

### 1.6 TPM fits the perirenal data well

The perirenal fall on standing is 38% (TPrms about 14.7 to
9.1 mOhm). The model's 35% fits that better than the pelvic 59%.

### 1.7 The 2026 radar chart has 4 axes, not 7

Makarov 2026 uses THR, MR, 1/TPrms (in kS) and MV, each divided by
the healthy supine median. Healthy S = 2.3 (1.4; 4.2) supine and
12.3 (7.2; 19.9) standing. S above Q3 suggests drug change or
renal denervation; below Q1, over-suppression. In controlled
hypertension MR is lower than in healthy men (12 vs 18 mOhm),
which the authors attribute to calcium-channel blockers.

### 1.8 What stays as it was

- The sign convention: all papers read rising impedance as
  constriction, as in the model.
- The index formula: "0.71·√ΣAi²" is the band rms the model
  already computes.
- TPM over 4 pulse harmonics matches TPrms.
- Belousov 2018 (ECG tomograms) is not relevant to the model.

## 2. Suggested changes, file by file

Two tiers. Tier 1 fixes vessel_4 without new physics. Tier 2 needs
new mechanisms and is better done as vessel_5.

### Tier 1: revise vessel_4

**`electroangiograph.py`**
- Docstring: note that 0.71·√ΣAi² equals the band rms used.
- Use the 2026 spectral protocol: 40.96 s Hann segments, 50%
  overlap, averaged spectra, 0.03 Hz high-pass. This needs a
  longer recording (see `recording.py`).
- Add `TPM_inv = 1/TPM` and a 4-axis radar (THR, MR, TPM_inv, MV).
  `radar_area` already handles any number of axes.
- Add skin-contact noise as an option: 7 / 4 mOhm and
  1.3 / 1.0 µV in the Mayer / Traube-Hering bands (Makarov 2025a).
- Add a phase index: the phase of the first heart harmonic of Z
  against BP. This classifies the mode (passive near 180°, active
  near 0°), which TPM, as an rms value, cannot see.

**`recording.py`**
- Lengthen the recording from 120 s to about 245 s (11 segments
  of 40.96 s at 50% overlap).

**`run_cases.py`**
- Add perirenal targets next to the pelvic ones (Makarov 2026):
  supine THR 24, MR 18, TPM 14.7, MV 16, THV 7.1, S 2.3; standing
  THR 83, MR 60, TPM 9.1, MV 22, THV 7.8, S 12.3. Fit the two
  instrument gains per region, since they depend on electrode
  placement.
- Print relative scatter (Q3−Q1)/Me and per-subject
  standing/supine ratios, to compare with Makarov 2025a.
- Case 2: add a standing run with S unchanged, to separate the
  autonomic part of the TPM fall from the pulse-pressure part.
- Case 4: rename "active part" to "tone-dependent part" and say it
  is not the rats' active mode. Compare with the rats' passive
  mode only. Fix "months" to "4-6 weeks".
- Case 5: report the 4-axis S against 2.3 (1.4; 4.2). By hand from
  the current `run.log`: patient A about 6.0 (above Q3), A after
  denervation about 0.5 and patient B about 0.9 (both below Q1).
- New case: calcium-channel blocker (lower `gCa`) at S = 1. Test
  whether MR falls to about 0.67 of healthy with TPM unchanged, as
  in controlled hypertension.

**`part_1_research.md`**
- 3.1: the 7-petal radar is from the 2025 Cardiobulletin paper;
  Makarov 2026 uses 4 axes.
- 3.2: add the 2026 protocol (400 Hz, 40.96 s segments,
  1.57 mA rms, 0.03 Hz high-pass) and the 2025a electrode layout.
- 3.3: add the full tables from Makarov 2025a and 2026.
- 3.4: replace the abstract summary with the full 2022 table and
  add the rat mechanism papers: active/passive mode, the fast
  arterial potential, TTX, the probe-current switch, RE and RR
  (Tarakanov 2021), and blood loss (Revenko 2023).
- 3.4: add Revenko 2025 (hindlimb denervation in pulmonary
  hypertension: lifetime 25% longer, RV pressure normalised). No
  impedance data, so background only.
- Sources: all 9 papers now read in full; update the note.

**`part_2_modeling.md`**
- Case 2 and Conclusion 4: quote 8 and 31 times (perirenal) and
  the authors' "respiratory artifact" label.
- Soften the MV statement (1.4).
- Case 4 and Conclusion 6: restrict "heartbeat pulsation is
  passive" to passive mode, and say the model cannot produce
  active mode.
- Case 5: relabel the area as 7-axis and add the 4-axis S.
- Next steps: replace with the Tier 2 list below.

**`part_3_python_code.md`, PDFs, `run.log`, figures:** regenerate
after the changes.

### Tier 2: new physics (vessel_5)

1. **Fast excitation and active mode.** Add a TTX-sensitive Na⁺
   current with voltage-dependent inactivation, a stretch-driven
   depolarisation that acts within a beat, and a fast contraction
   component (latency about 100 ms). Make the resting potential a
   parameter standing in for surgical depolarisation or probe-
   current hyperpolarisation (Revenko 2019 gives a membrane model:
   320 Ohm·cm², 1.3 µF/cm²). Sweep it to get passive, then
   intermediate, then active. The papers give no contraction
   kinetics beyond the 100 ms latency, so this part must be fitted.
2. **Rat mode.** Direct electrodes on the vessel (4 mm segment,
   diameter about 0.5 mm, Z about 1580 Ohm), heart rate 7.1 Hz,
   breathing 1.4 Hz, BP 126/ΔBP 34 mmHg, peak-to-peak ΔZ per beat
   in expiration.
3. **Rat validation cases.**
   - Passive RE 6 (3; 11) and active RR 70 (40; 110) mOhm/mmHg,
     RR = 31 + 7.6·RE across virtual rats, no dependence on mean BP.
   - Fast potential 100-200 µV, about 50 ms, active mode only;
     removed by Na⁺ block with a 180° phase flip.
   - Blood loss: BP 104 to 12-19 mmHg; mechanosensitivity up 3.2
     times; Z rising; passive, then intermediate, then active at
     13 mmHg; autonomous vasomotion below 5 mmHg.
   - Chronic denervation: the 2022 table, through a slow systemic
     state acting on both legs.
4. **Population and veins** (from vessel_4's own conclusions, now
   backed by the scatter and THR data): several unsynchronised
   segments with different thresholds, and a venous/respiratory
   compartment for THR.

## 3. Questions for Revenko, with his answers

Answered by S. V. Revenko, personal communication, 15 December
2026.

**1. Is MR the fundamental Mayer peak only, or the whole
0.03-0.2 Hz band?**

The whole 0.03-0.2 Hz band. Vasomotion is not regular: it produces
"rosy" 1/f noise, partly suppressed by the high-pass filter. When
that noise was evident, the MR peak was "deflated" by hand rather
than inflated.

*Consequence for the model.* Case 3's four-fold jump of MR at the
vasomotion threshold is an upper bound. The model's vasomotion is
a clean, regular oscillator whose harmonics all land inside the
band; real vasomotion spreads as 1/f noise and is partly filtered
and partly discounted by the analyst. Vessel_5 should make
vasomotion irregular (jittered period or several segments out of
step) and check that its spectrum is 1/f rather than a comb.

**2. Could the human recordings contain active pulsing?**

Yes. Signs of active pulsing were seen in humans in the pelvic and
perirenal regions, but the most frequent human mode is
*intermediate*.

*Consequence for the model.* TPM in humans is not a purely passive
quantity, so Case 4's "heartbeat pulsation is passive" describes
the model, not the subjects. The phase index (Section 2, Tier 1)
is now a measurable prediction rather than a thought experiment,
and the intermediate mode (dilation then constriction within one
beat, partly cancelling) becomes the main target for vessel_5, not
the full active mode.

**3. Is the rat active mode physiological, or created by the probe
current?**

The probe current offsets the surgical depolarisation. Whether
that is the whole origin of active pulsing in rats is still open;
the group is testing it in human patients, where the current
density is far lower.

*Consequence for the model.* The vessel_5 resting-potential sweep
keeps its planned meaning: the probe current acts as
hyperpolarisation that restores excitability lost to surgery, not
as an artificial driver. Both readings should be left open in the
text.

**4. Do the 2025a and 2026 healthy groups overlap?**

No. The two healthy groups are independent.

*Consequence for the model.* Pelvic (2025a) and perirenal (2026)
targets come from separate cohorts, so a model that misses one and
fits the other cannot be excused by shared subjects. The 8-fold
(supine) and 31-fold (standing) THR shortfall against 2026 is an
independent confirmation of the pelvic shortfall, not a restatement
of it.
