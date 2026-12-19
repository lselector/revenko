---
type: Module
title: Vessel 7
description: Vessel 6 rewritten as Hodgkin-Huxley-style formulas, with the gates fitted to the rat recordings of a 4 mm segment.
tags: [model, vessel_7]
timestamp: 2026-12-18T00:00:00Z
---

# Vessel 7

Same physics as [[Vessel_6]]; the article writes the whole ring as
equations (1) to (7) in Hodgkin-Huxley form and explains the
[[Negative_Capacitance]] analytically.

## What changed

- The muscle state is the muscle pressure `Pm` (mmHg), not the volume
  `w`. `x = C (P - Pm)`, `tau_w dPm/dt = G [P] - Pm`, `G = G_max m h`.
  Parameter `nc_max` is now `G_max`.
- `line(f, p, G)` gives the propagation constant with a lagged NC.
- Case 1 adds wave speed and decay against G at 7 and 28 Hz.
- The figure has panel C: the Miller equivalence.

## The fit (`fit.py`)

- Targets from the rat papers: active/passive swing 11 (7-15), in-phase
  constriction from the upstroke to the BP peak, AEP about 50 ms,
  intermediate swing below passive, blood-loss switch at 13 mmHg.
- Geometry matters: fit a 4 mm segment inside a 4 cm passive artery,
  as in the experiments. A lone ring driven by the heart fires far more
  easily, and a ring-fitted model left the 4 mm segment passive.
- Fitted (n = 1): G_max 23.5, J_half 0.365, tau_m 5 ms (at the bound),
  tau_h 170 ms, tau_w 15 ms, dissected P_half 39. Cost 2.7.
- Exponent of m (1, 2, 3) is not identifiable: single-ring costs 4.6,
  4.8, 5.0. One segment fit takes about 1 h; the 2 h background limit
  stopped a 3-exponent run.
- Result: active 9.7x passive, phase 40 deg (missed), intermediate
  0.49x, blood-loss switch at 20-25 mmHg (missed, rats 13).
- Trigger now reads the flow jump relative to resting flow
  (`Q0 * P_dia / P_ref`); this is what fires the bled segment with a
  6 mmHg pulse.
- With the fitted gain a 20 cm artery cannot be intermediate or active
  everywhere: the pulse grows to hundreds of mmHg and beats alternate.
  Only short active stretches are sane.

## What it found

- Before the fit, with vessel_6 parameters, the output matched vessel_6
  line for line except one number (424 vs 425 mmHg), so the rewrite in
  Pm and G is exact.
- Pulse decay at the heart rate falls as G goes to 1: 0.092 to 0.025
  per cm with the fitted 15 ms lag (0.001 with a 3 ms lag)
  ([[Pulsing_Modes]]).

## Gotchas

- The regenerative loop of m (`k m h`) is internal to the muscle. The
  loop through the blood has the wrong sign: squeezing cuts inflow.
- Coupled inactivation `(1 - m)` is not in HH; it follows real sodium
  channels (inactivation from the open state).

## Next

[[Vessel_8]]: m reads only flow, h only pressure; couplings removed.

## Sources

- `vessel_7/vessel_7.md`, `vessel_7/ring_model.py`
