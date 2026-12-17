---
type: Concept
title: Negative Capacitance
description: The arterial muscle as a capacitance below zero, in parallel with the elastic wall.
tags: [physics, circuit, decision]
timestamp: 2026-12-17T00:00:00Z
---

# Negative Capacitance

Revenko's proposal of December 2026: the muscle is a part of the wall
that gives up volume when pressure rises. The ring holds
`(C - |NC|) P`, so it widens, stays put or narrows when NC is below,
equal to or above C. [[Vessel_6]] implements it.

NC = 4 C m h. A jump of flow opens m. High pressure, and every opening,
closes h. With self-excitation it is a true one-shot element, like the
[[Monostable_Muscle]] it replaces.

## Why it needs a lag and a limit

An instantaneous NC above C makes the equations of a long artery
ill-posed: the shorter the ripple, the faster it grows, so a finer grid
gives a worse answer. A lag `tau_w` limits the growth rate to
`(|NC|/C - 1) / tau_w`. Saturation at 50 mmHg keeps the amplified pulse
finite. Do not remove either one.

## Sources

- `vessel_6/vessel_6.md`, sections 2 and 3
- S. V. Revenko, letter, December 2026
