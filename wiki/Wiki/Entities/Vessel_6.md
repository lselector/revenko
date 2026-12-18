---
type: Module
title: Vessel 6
description: Ring model of an artery whose muscle is a negative capacitance gated by flow and pressure.
tags: [model, vessel_6]
timestamp: 2026-12-17T00:00:00Z
---

# Vessel 6

Keeps R, L and C of [[Vessel_5]] and replaces its pressure source with
a [[Negative_Capacitance]] in parallel with C. The three
[[Pulsing_Modes]] follow from the size of NC against C, and blood
pressure selects the mode through one parameter, `P_half`.

Rewritten as formulas, with the same results, in [[Vessel_7]].

## What it found

- Diastolic pressure and `P_half` matter only through their difference.
  See [[Surgical_Depolarization]].
- With NC close to C a long artery keeps its pulse at 23 mmHg. With
  more it amplifies without realistic limit.
- The active swing is 2.1 times the passive one. The 11 of the rats
  would need NC = 13 C and about 420 mmHg of muscle pressure.
- In intermediate mode the ring keeps 63% of the passive swing, because
  NC opens about 15 ms into the beat.

## Gotchas

- A fixed flow threshold misses the weak pulse of a bled rat (19 mmHg
  needed, about 6 seen). A jump relative to resting flow works.
- `nc_max * m * h` is in units of C, and NC acts on pressure above
  diastolic only.

## Sources

- `vessel_6/vessel_6.md`, `vessel_6/ring_model.py`
- S. V. Revenko, letter, December 2026
