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

## How the muscle makes it

A pressure source `Pm = G P` in series with the wall C gives
`x = C (1 - G) P`: C in parallel with NC = -G C. This is the Miller
effect of electronics; the muscle is the amplifier. Version 5 (series
source) and version 6 (parallel NC) are the same circuit drawn two
ways. Worked out with formulas in [[Vessel_7]]. NC current has two
terms: `-|NC| dP/dt` (anti-elastic) and `-P d|NC|/dt` (the active
stroke when gates open under pressure).

With constant G the telegraph equation has capacitance `C (1 - G)`:
speed `c0 / sqrt(1 - G)`, decay vanishing at G = 1, ill-posed above 1.

## Why it needs a lag and a limit

An instantaneous NC above C makes the equations of a long artery
ill-posed: the shorter the ripple, the faster it grows, so a finer grid
gives a worse answer. A lag `tau_w` limits the growth rate to
`(|NC|/C - 1) / tau_w`. Saturation at 50 mmHg keeps the amplified pulse
finite. Do not remove either one.

In [[Vessel_8]] the gates read one signal each: m the flow, h the
pressure. h switches the active mode on and off.

## Sources

- `vessel_6/vessel_6.md`, sections 2 and 3
- `vessel_7/vessel_7.md`, sections 2 and 3
- `vessel_8/vessel_8.md`, section 3
- S. V. Revenko, letter, December 2026
