# revenko

Computational models of an excitable blood vessel, built for
S. V. Revenko's electroangiology research (see
`electroangiology.md`).

- `hh_ActionPotential/`, `hh_propagation/`: Hodgkin-Huxley warm-ups.
- `vessel_1/`: smooth-muscle cable, calcium spikes, conduction.
- `vessel_2/`: adds blood flow and stretch and flow receptors.
- `vessel_3/`: tube law, SI units, verified blood solver.
- `vessel_4/`: the vessel_3 artery inside a virtual subject
  (sympathetic, parasympathetic, heart, breathing), recorded by a
  virtual electroangiograph (bioimpedance, biopotential, harmonic
  analysis of Mayer, Traube-Hering and pulse bands). Compared with
  Makarov et al. 2025a, 2025b, 2026 and the rat studies.
  `update_suggestions.md` lists what the full papers changed.
  Documents: `part_1_research`, `part_2_modeling`,
  `part_3_python_code` (`.md` and `.pdf`).
  Run: `cd vessel_4 && python run_cases.py > run.log`.
- `vessel_5/`: new start to Revenko's specification, no nerves. An
  artery as electrical rings (R and L in series, C, and a
  monostable muscle), then a wave along 200 rings in passive,
  intermediate and active modes. Article: `vessel_5.md` / `.pdf`.
  Run: `cd vessel_5 && python run_cases.py > run.log`.
- `vessel_6/`: the muscle becomes a negative capacitance NC in
  parallel with C (Revenko's idea), gated like a sodium channel: flow
  opens it, pressure inactivates it. Blood pressure now selects the
  mode. Article: `vessel_6.md` / `.pdf`.
  Changes, status and open questions: `summary_6.txt`.
  Email it to Revenko: `python send_vessel_6.py --send` (without
  `--send` it only shows a preview).
  Run: `cd vessel_6 && python run_cases.py > run.log`.
- `wiki/`: project knowledge base (decisions, concepts, findings).
- `papers_orig/`: the group's papers as received (Russian and
  English). `papers_eng/`: one English PDF per paper.
  `papers_eng_md/`, `papers_orig_md/`: Markdown text copies.
