---
type: Module
title: Vessel 8
description: Vessel 7 with Revenko's gates - m reads only blood flow, h only pressure - and a short refit to the rat data.
tags: [model, vessel_8]
timestamp: 2026-12-19T00:00:00Z
---

# Vessel 8

Same circuit as [[Vessel_7]]; only the gates of the
[[Negative_Capacitance]] changed, to Revenko's request of 2026-12-19.

## Revenko's request

- m and h as in Hodgkin-Huxley. h depends only on pressure (voltage),
  m only on flow (current). Simplest functions, relaxation equations.
- "Separating voltage and current into different variables is
  already a success."
- h is the parameter that switches the active mode on and off.

## What changed

- `tau_m dm/dt = m_inf(Q) - m`, `m_inf` a sigmoid of `Q / Q0`.
- `tau_h dh/dt = h_inf(P_dia + P) - h`.
- Removed: flow memory `s` (m read a flow jump), self-excitation
  `k m h`, coupling `(1 - m)` in h, `P_ref` scaling. 5 state variables
  per ring (was 6). Parameter `J_half` became `Q_half`.
- Case 2 is now a "current clamp": one ring fed by a flow step,
  pressure free (`run_cases.flow_step`). Under a pressure clamp h
  could not move at all.

## The fit

- Short Nelder-Mead, 80 trials, 7 min (user prefers short fits).
- G_max 11.3, Q_half 0.167 Q0, tau_m 5 ms and tau_w 10 ms (both at
  bounds), tau_h 150 ms, dissected P_half 13.5. Cost 2.9 (v7 2.7).
- Modes: P_half 13.5 passive, 77 intermediate, 130 active.
- Active 8.4x passive, phase 28 deg (v7 40). Blood-loss phase crosses
  90 deg at 12 mmHg (rats 13; v7 missed at 20-25).

## What it found

- NC alone is not a monostable any more: it stays open while flow
  lasts and has no refractory period. The all-or-none, self-ending
  opening of v7 came from the two couplings that were removed
  ([[Monostable_Muscle]]).
- A whole 20 cm artery in intermediate mode now keeps G near 1 and
  carries the pulse far (0.75 of inlet at 10 cm vs 0.35 passive),
  beats equal. In v7 it blew up with alternating beats.
- A whole active artery still grows the pulse to 200+ mmHg
  ([[Active_Segment_Limit]]).
- The phase of a 4 mm active segment depends on where it sits: 28 deg
  near the start of a 4 cm artery, 2 deg in a 20 cm one.
- In blood loss the swing does not grow beyond passive: a 6 mmHg pulse
  opens m only partly (G below 2). Open question to Revenko.

## Gotchas

- macOS paths are case-insensitive: `wiki/wiki` is `wiki/Wiki`. Run
  `wiki_tools.py` from the repo root, never from inside `wiki/`.

## Sources

- `vessel_8/vessel_8.md`, `vessel_8/summary_8.txt`,
  `vessel_8/ring_model.py`
- S. V. Revenko, letter, 2026-12-19
