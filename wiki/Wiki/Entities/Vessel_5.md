---
type: Module
title: Vessel 5
description: Electrical ring model of an artery with a monostable muscle, built to Revenko's specification of December 2026.
tags: [model, vessel_5]
timestamp: 2026-12-15T00:00:00Z
---

# Vessel 5

Each 1 mm ring has R and L in series along the flow, and wall
elasticity C in series with a muscle source M to ground. One ring gives
the three [[Pulsing_Modes]]. A row of 200 rings carries the wave.

It replaces the approach of [[Vessel_4]]: see
[[Decision_-_No_Neural_Inputs]]. The muscle is described in
[[Monostable_Muscle]], the choice of circuit in

[[Decision_-_Series_RL]].

Superseded by [[Vessel_6]], where the muscle is a negative capacitance.

## What it found

- The passive pulse fades to 35% in 10 cm. At involvement near 0.53 it
  keeps its height, above that it grows.
- The active swing is 2.2 times the passive one. Rats show about 11,
  which would need a muscle peak near 380 mmHg.
- Constriction in step with pressure is local: [[Active_Segment_Limit]].

## Gotchas

- With a 15 ms flow memory (`tau_s`) the fully active chain skips beats,
  and results then depend on when they are sampled. Check that beats
  are equal (`regular()` in `run_cases.py`) before quoting numbers.
- Impedance is not calibrated in Ohms. The rats' passive change (0.2 of
  1600 Ohm) read as pure lumen change would imply a wave speed near
  180 m/s.

## Sources

- `vessel_5/vessel_5.md`, `vessel_5/ring_model.py`
- S. V. Revenko, specification, December 2026 (`_prompts.txt`)
