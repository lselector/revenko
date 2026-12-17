---
type: Decision
title: Decision - Series RL
description: R and L of an artery ring are in series, because the same blood both rubs and accelerates.
tags: [decision, circuit]
timestamp: 2026-12-16T00:00:00Z
---

# Decision - Series RL

[[Vessel_5]] puts R and L in series. Newton's second law for the blood
in a ring gives `P_in - P = R Q + L dQ/dt`: one flow, two pressure
costs that add up.

## Rejected: parallel

Revenko's specification said parallel, and the first draft followed it.
A parallel pair lets steady flow pass with no pressure loss and lets
fast changes bypass inertia, both unphysical. It can imitate the series
pair at one frequency only, and in the rat artery that took an L 91
times the real one. Changed by the project owner on 16 December 2026.

## Sources

- `vessel_5/vessel_5.md`, section 2.2
