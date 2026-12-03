# Vessel 1: electrical propagation and rhythm in a blood vessel

## Prompt

> Apparently blood vessels have electrical activity 
> which can be propagated along the vessel. It causes mechanical effects
> (constrictions). It also can be modulated by vegetative nervous
> system. And it can have its own very low-frequency rhythmical
> activity. Please write a python script modeling propagation along the
> vessel and also rhythmical activity. Please run it for several cases.
> Please provide the description of the model, the numeric methods, the
> graphs of the results.

## Description

The modeling is done.
The script `vessel_model.py` is attached.

## Model

The vessel is a 1-D cable of smooth-muscle cells coupled by gap
junctions. Each node has four variables:

- **V:** the membrane potential (mV).
- **w:** the K⁺ channel gate (0 to 1).
- **c:** the cytosolic calcium (arbitrary units).
- **a:** the contractile activation (0 to 1), which sets the diameter.

The equations are:

- **Voltage:**
  Cm·∂V/∂t = −I_Ca − I_K − I_KCa − I_L + I_aut + I_stim + Cm·D·∂²V/∂x²
- **K⁺ gate:** ∂w/∂t = φ·(w∞(V) − w)/τ_w(V)
- **Calcium:** ∂c/∂t = −α·I_Ca − k_c·c. Calcium enters through the
  L-type channels and is pumped out.
- **Contraction:** ∂a/∂t = (c²/(c² + Kₐ²) − a)/τₐ, with τₐ = 1 s.
  Diameter = d₀·(1 − 0.35·a).
- **Autonomic input:** I_aut is a tonic current. Sympathetic input
  (noradrenaline) is positive, and parasympathetic or NO input is
  negative.
- **Coupling:** D is the gap-junction coupling, set to 1 mm²/s.

The ionic currents are:

- I_Ca = g_Ca·m∞(V)·(V − E_Ca), the L-type calcium current.
- I_K = g_K·w·(V − E_K), the delayed-rectifier K⁺ current.
- I_KCa = g_KCa·c²/(c² + K_c²)·(V − E_K), the Ca²⁺-activated K⁺
  current.
- I_L = g_L·(V − E_L), the leak.

The voltage, gate and calcium equations are multiplied by a time scale
`TS = 10`, so one millisecond of the original Morris-Lecar model
becomes 0.1 s here. That slows the membrane by a factor of 100 and
brings spikes into the range of seconds, which is where vasomotion
lives. The contraction equation is not scaled.

### How the Morris-Lecar membrane works here

Morris and Lecar wrote their model in 1981 for the barnacle giant
muscle fibre, a muscle whose spikes are carried by calcium, not
sodium. That makes it a natural start for smooth muscle, which also
fires calcium spikes through L-type channels.

The model has only two membrane variables. The calcium channel opens
instantly: its open fraction is m∞(V), a sigmoid centred at
V₁ = −1.2 mV. The K⁺ channel opens slowly through the gate w, which
relaxes toward its own sigmoid w∞(V) (centred at V₃ = 12 mV) with
rate φ/τ_w(V). A spike goes like this:

1. Depolarisation opens calcium channels at once. Inward calcium
   current pushes V up further, which is the regenerative upstroke.
2. Near the peak, w climbs and K⁺ current grows.
3. K⁺ current wins and pulls V back down, and w closes again slowly.

The parameter set (g_Ca = 4, g_K = 8, g_L = 2, V₃ = 12, V₄ = 17.4,
φ = 0.067) is the standard "type I" Morris-Lecar set. In a type I
membrane, a steady current above a threshold makes the cell fire
repetitively, and just above that threshold the firing can be
arbitrarily slow. The voltage creeps for a long time through the place
where the resting state disappeared, then fires. Case 2 shows this
clearly: between spikes, V ramps slowly from −45 to −20 mV over about
ten seconds. This slow creep, not a separate slow current, sets the
low frequency in this model.

The Ca²⁺-activated K⁺ current was added as slow negative feedback,
but with the current parameters it does not act that way. During
firing, c stays between 4 and 16 units, far above K_c = 0.5, so I_KCa
is fully switched on all the time. It behaves like an extra constant
K⁺ conductance. A single-cell test confirms this: replacing the
calcium dependence with a constant gives the same rates (4.8, 12.2 and
14.6 spikes/min at drives 70, 100 and 130). The current still matters,
because it shifts the firing threshold and keeps the cell out of
depolarisation block at high drive. To make it a real calcium clock,
K_c would have to be raised into the range calcium actually visits
(around 5 to 10 units).

### How calcium drives the contraction

The chain is: spike, calcium entry, contraction, narrowing.

- Each spike opens L-type channels and lets calcium in (the −α·I_Ca
  term). Pumps remove it with rate TS·k_c = 0.12 s⁻¹, a time constant
  of about 8 s. Spikes come faster than that, so calcium climbs in a
  staircase (Case 2, middle panel).
- The activation a follows a Hill function of calcium,
  c²/(c² + Kₐ²), with Kₐ = 0.6 and Hill coefficient 2. This stands
  for the calcium-calmodulin, myosin light chain kinase and
  cross-bridge cascade. It lags calcium by τₐ = 1 s.
- Diameter falls linearly with activation, to at most 65% of d₀.

The sigmoid has a practical result. At tone 40 the vessel is silent,
c is about 0.5, a is about 0.4 and the diameter sits at about 0.85 d₀.
Once the vessel fires, c rises to 4 to 16, the Hill function saturates
and the diameter drops to its floor of 0.65 d₀ and stays there. Each
spike adds calcium, but the muscle is already fully contracted, so the
diameter hardly moves from beat to beat (Case 2 bottom panel, Case 4
diameter maps, which vary only between 0.651 and 0.656). In this
version, the diameter tells you whether the vessel is firing, not the
rhythm of the firing. Raising Kₐ toward the middle of the calcium
range (5 to 10 units) would let each spike produce a visible
constriction and relaxation, which is what vasomotion looks like in
real vessels.

Relaxation is slow for the same reason. After firing stops, calcium
has to fall all the way back near Kₐ before the muscle lets go. In
Case 1 that takes about 30 s, and in Case 2 the vessel stays fully
constricted for about 15 s after the drive is withdrawn.

### How gap junctions carry the wave

Gap junctions let current flow from a depolarised cell into its
neighbours. In the continuous cable this appears as the term
D·∂²V/∂x², where D lumps together the junction conductance, the cell
length and the membrane capacitance. Only voltage spreads. Calcium
stays in its own cell, so a constriction travels only because the
electrical wave reaches each cell and lets calcium in there.

Coupling does three things in the simulations:

- **Propagation.** A spiking cell drags its neighbours past threshold,
  they fire and drag the next ones. With D = 1 mm²/s the wave moves at
  about 1.3 mm/s (Case 1). For a reaction-diffusion front with fixed
  membrane kinetics, speed grows as √D, so a fourfold increase in
  coupling should roughly double it. With D = 0 nothing propagates.
- **Load on small sources.** A small group of active cells has to
  charge all the quiet tissue around it. If the source is too weak or
  the tissue has not recovered, the wave fades out. Case 3 shows this
  conduction block.
- **Synchronisation.** When cells have different natural rates,
  coupling pulls them toward a common rhythm set by the fastest
  region (Case 4).

## Numerical methods

- **Splitting:** Each step uses Strang operator splitting.
- **Reaction:** The ionic and calcium equations are solved at every
  node with RK4, for half a step before and half a step after the
  diffusion.
- **Diffusion:** The axial coupling is solved with Crank-Nicolson,
  which is implicit and second-order. It needs one tridiagonal solve
  per step and stays stable with D·dt/dx² = 2. The vessel ends are
  sealed.
- **Grid:** dx = 0.1 mm and dt = 0.02 s. Saved frames are 0.2 s apart
  (0.5 s in Case 2).
- **Warm-up:** Cases 1, 3 and 4 start from the steady state set by the
  autonomic tone.

## Results summary

| Case | Setup | Result |
|---|---|---|
| 1. Conduction | 20 mm vessel, mild tone (I = 55), 0.5 s stimulus at the centre | The spike travels both ways at about 1.3 mm/s, with a peak near +36 mV. The diameter falls to about 0.66 d₀, and the constriction follows the electrical wave. |
| 2. Autonomic modulation | Uniform vessel, drive stepped through 40, 70, 130, 20 and −20 | No spikes at tone 40. Sympathetic drive of 70 gives 5 spikes/min, and 130 gives 15/min. The rhythm stops again when drive is withdrawn or made negative. |
| 3. Pacemaker zone | 25 mm vessel with a pacemaker zone (x < 3 mm, I = 110) and quiescent tissue elsewhere (I = 50) | The zone fires every 4.8 s (12.6/min). Only the first spike travels the full vessel, at about 1.1 mm/s. Later spikes die out within about 6 mm. |
| 4. Coupling | Drive rises from 70 to 130 along 20 mm, with D = 1 mm²/s and then D = 0 | Uncoupled, local rates range from 4.8 to 14.6 per min. Coupled, they narrow to 12.1 to 14.2 per min. |

## Walk-through of the four cases

### Case 1: conduction of a single spike

![Case 1: conduction](case1_conduction.png)

A 20 mm vessel sits at mild tone (I = 55). At rest V is about −37 mV
and the vessel is already partly constricted, at 0.74 d₀. A strong
current pulse for 0.5 s at the middle 2 mm starts one spike.

- The voltage map (top left) shows a V-shaped trace: the spike leaves
  the centre in both directions and reaches both ends after about 7 s.
  The straight arms mean constant speed, measured at 1.32 mm/s
  between 13 and 17 mm.
- The voltage traces (bottom left) show the stimulated spike peaking
  at +36 mV. The travelling spike is smaller, about +15 mV, and grows
  to +22 mV at x = 19 mm because the sealed end reflects current back.
- The diameter map (top right) has the same V shape, but wider and
  later. Each point narrows to about 0.656 d₀ a few seconds after its
  spike and takes about 30 s to relax (bottom right).

### Case 2: autonomic modulation

![Case 2: autonomic modulation](case2_autonomic.png)

A short uniform vessel (2 mm) behaves like one cell. The drive steps
every 40 to 60 s, and the panels show drive, voltage, calcium and
diameter at the middle.

- **Tone 40 (0 to 40 s):** silent. V settles near −42 mV and the
  vessel holds a steady tone of about 0.85 d₀.
- **Sympathetic 70 (40 to 100 s):** rhythmic spikes every 12 s
  (5/min), with the slow ramp between spikes that marks a type I
  membrane. Calcium oscillates between 4 and 9 and the vessel
  constricts to 0.65 d₀.
- **Strong sympathetic 130 (100 to 160 s):** the rate triples to
  15/min. V no longer repolarises fully and swings between −30 and
  +30 mV. Calcium builds up to about 15.
- **Withdrawal to 20 (160 to 220 s):** firing stops at once. Calcium
  falls over about 40 s and the vessel relaxes to 0.95 d₀, but only
  after the calcium has dropped near Kₐ.
- **Parasympathetic or NO, −20 (220 to 280 s):** the membrane
  hyperpolarises to −70 mV and the vessel opens fully to d₀.

### Case 3: pacemaker zone

![Case 3: pacemaker zone](case3_pacemaker.png)

The first 3 mm of a 25 mm vessel get a strong drive (I = 110) and fire
on their own every 4.8 s. The rest gets I = 50, below threshold, so it
can fire only if a wave arrives.

- The first pacemaker spike runs the whole length at about 1.1 mm/s
  and reaches the far end at about 22 s (the long diagonal stripe in
  the voltage map). The diameter map shows the matching constriction.
- Every later spike stops. The voltage map shows short stripes that
  fade out by 5 to 6 mm. In the traces, x = 5 mm gets alternating
  large and small responses that never become full spikes, and
  x = 10, 15 and 22 mm stay flat near −39 mV.
- The diameter ends up split in two: the pacemaker zone stays
  constricted at 0.65 d₀ and the rest relaxes to 0.78 d₀.

This is conduction block. The pacemaker fires every 4.8 s, faster
than the neighbouring tissue recovers after a spike, and the small
active zone has to charge a long quiet cable. In this setup, a
pacemaker can drive only a short stretch of vessel. A slower
pacemaker, a larger zone or quiet tissue closer to threshold should
let more spikes through.

### Case 4: rate gradient and coupling

![Case 4: coupling](case4_coupling.png)

The drive rises linearly from 70 at x = 0 to 130 at x = 20 mm, so each
point has a different natural rate. The same vessel runs twice: with
coupling (top row, D = 1 mm²/s) and without (bottom row, D = 0).

- **Uncoupled:** each point fires at its own rate, from 4.8/min at
  x = 0 to 14.6/min at x = 20 mm (bottom right). The voltage map shows
  curved stripes that bend more and more over time. These are phase
  patterns of independent oscillators, not waves; nothing travels.
- **Coupled:** the fast end takes over. Most of the vessel fires at
  about 14/min, and the spikes start at the high-drive end and spread
  toward x = 0. The slowest 2.5 mm settle at 12.1/min and skip a beat
  now and then (visible near 35, 65 and 110 s). After 120 s the
  vessel is not perfectly locked. A longer run or stronger coupling
  would be needed for full locking.
- **Diameter:** in both runs it stays between 0.651 and 0.656 d₀. All
  points fire, so calcium saturates the contraction everywhere (see
  "How calcium drives the contraction").

## What controls the vasomotion frequency

The rate comes from the type I Morris-Lecar membrane, so it is set by
how far the cell sits above its firing threshold and by how fast its
gates move. Single-cell test runs give these effects:

- **Autonomic drive I_aut.** The main control. The cell is silent
  below a threshold between 40 and 70. Above it the rate climbs
  steeply at first and then levels off: 4.8/min at 70, 12.2 at 100
  and 14.6 at 130.
- **Gate speed φ and time scale TS.** Every membrane rate is
  multiplied by TS·φ. Doubling φ raises the rate at I = 100 from 12.2
  to 17.9/min. TS scales all the membrane kinetics at once, so it is
  the main knob for moving the whole frequency range.
- **K⁺ conductances g_KCa and g_K.** These set the threshold. Raising
  g_KCa from 0.5 to 2 silences the cell at I = 100. Removing it lets
  the cell fire faster at low drive but sends it into depolarisation
  block at I = 130.
- **Ca²⁺ and L-type parameters g_Ca and V₁.** These set excitability
  and so shift the threshold the other way.
- **Coupling D.** In a vessel with mixed rates, coupling pulls the
  whole segment toward the rate of its fastest part (Case 4).

Some parameters have no effect on the rate in this version. Calcium
removal k_c, calcium entry α and K_c all act through I_KCa, which is
saturated: doubling k_c leaves the rate at 12.2/min. The contraction
parameters Kₐ and τₐ do not feed back on the membrane at all.

## Limitations

The parameters are phenomenological. I tuned them to give
vasomotion-like timescales, not fitted them to a specific vessel. The
model also leaves out the endothelium, the intracellular calcium stores
and any blood-flow feedback. Published vasomotion models use these
mechanisms, so treat this as a conceptual model.

Two points above limit what the current runs can show. I_KCa is
saturated, so the slow rhythm comes from the membrane alone and not
from calcium feedback. The contraction is saturated, so the diameter
does not oscillate with each spike. Raising K_c and Kₐ into the range
calcium actually reaches would address both.

## Tuning

Each case has its own tuning knobs in the script:

- `D` sets the coupling (the fourth argument of `simulate`).
- `SCHED` at the top of the script sets the Case 2 drive steps.
- `Ix` and `D` in `case4()` set the gradient and the coupling.
- `P` holds all membrane, calcium and contraction parameters, and
  `TS` sets the global time scale.


## Here are the sources from web search.

1. [https://pmc.ncbi.nlm.nih.gov/articles/PMC1576043/](https://pmc.ncbi.nlm.nih.gov/articles/PMC1576043/) (Vasomotion: cellular background for the oscillator and for the synchronization of smooth muscle cells)
2. [https://pmc.ncbi.nlm.nih.gov/articles/PMC11918294/](https://pmc.ncbi.nlm.nih.gov/articles/PMC11918294/) (The conducted vasomotor response and the principles of electrical communication)
3. [https://journals.physiology.org/doi/full/10.1152/ajpheart.00727.2006](https://journals.physiology.org/doi/full/10.1152/ajpheart.00727.2006) (A model of smooth muscle cell synchronization in the arterial wall)
4. [https://pubmed.ncbi.nlm.nih.gov/10519972/](https://pubmed.ncbi.nlm.nih.gov/10519972/) (Conducted vasomotor responses in arterioles)
5. [https://www.annualreviews.org/doi/10.1146/annurev-pharmtox-010617-052623](https://www.annualreviews.org/doi/10.1146/annurev-pharmtox-010617-052623) (The Conducted Vasomotor Response: Function, Biophysical Basis, and Pharmacological Control)
6. [https://pubmed.ncbi.nlm.nih.gov/37410448/](https://pubmed.ncbi.nlm.nih.gov/37410448/) (The conducted vasomotor response and the principles of electrical communication, PubMed entry)
7. [https://journals.physiology.org/doi/abs/10.1152/physrev.00035.2022](https://journals.physiology.org/doi/abs/10.1152/physrev.00035.2022) (The conducted vasomotor response and the principles of electrical communication, Physiological Reviews)
8. [https://www.ahajournals.org/doi/10.1161/hh0801.089603](https://www.ahajournals.org/doi/10.1161/hh0801.089603) (Hypothesis for the Initiation of Vasomotion)
9. [https://pmc.ncbi.nlm.nih.gov/articles/PMC13198173/](https://pmc.ncbi.nlm.nih.gov/articles/PMC13198173/) (The Cellular and Biophysical Origins of Microvascular Vasomotion)
10. [https://www.nature.com/articles/s42003-024-06010-1](https://www.nature.com/articles/s42003-024-06010-1) (Ca2+ oscillation in vascular smooth muscle cells control myogenic spontaneous vasomotion)
11. [https://www.ahajournals.org/doi/10.1161/01.res.79.4.631](https://www.ahajournals.org/doi/10.1161/01.res.79.4.631) (Gap Junctions in Vascular Tissues)
12. [https://onlinelibrary.wiley.com/doi/abs/10.1046/j.1365-201x.1999.00582.x](https://onlinelibrary.wiley.com/doi/abs/10.1046/j.1365-201x.1999.00582.x) (Conducted vasomotor responses in arterioles: characteristics, mechanisms and physiological significance)
