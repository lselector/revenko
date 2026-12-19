---
type: Concept
title: Monostable Muscle
description: The arterial muscle as a one-shot trigger fired by a jump of blood flow.
tags: [physiology, model]
timestamp: 2026-12-15T00:00:00Z
---

# Monostable Muscle

Revenko's name for the active element of the artery. It rests until a
jump of flow fires it, squeezes once and returns to rest, like sodium
channels in a nerve. [[Vessel_5]] gives it four equations: memory of
recent flow, trigger, readiness (inactivation) and contraction.

The involvement g (0 to 1) is the available share of the trigger. Zero
corresponds to tetrodotoxin and gives passive pulsing, 0.45 the
intermediate mode, 1 the active mode: see [[Pulsing_Modes]]. The time
constants are chosen, not measured.

In [[Vessel_6]] the element became a [[Negative_Capacitance]] and
pressure took over the role of g.

In [[Vessel_8]] m reads only flow and h only pressure, as Revenko
asked. NC alone then follows the flow and has no refractory period;
the one-shot behaviour of [[Vessel_7]] came from the couplings
`k m h` and `(1 - m)`. Each opening still ends in the beating artery
because the flow of each pulse ends. h is now the mode switch.

## Sources

- `vessel_5/ring_model.py`, function `monostable`
- S. V. Revenko, specification, December 2026
