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

## Sources

- `vessel_5/ring_model.py`, function `monostable`
- S. V. Revenko, specification, December 2026
