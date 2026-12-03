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
  Makarov et al. 2025 and Tikhomirova et al. 2022.
  Documents: `part_1_research`, `part_2_modeling`,
  `part_3_python_code` (`.md` and `.pdf`).
  Run: `cd vessel_4 && python run_cases.py > run.log`.
