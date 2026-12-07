"""
One virtual electroangiography session: simulate a vessel
segment in a virtual subject, record bioimpedance and
biopotential as the instrument would, and compute the
harmonic indices.

A session is a 60 s warm-up (not recorded) followed by a
245.76 s recording sampled at 25 Hz: eleven 40.96 s
spectral segments with 50% overlap, as in Makarov et al.
2026.

Frozen tone: session(..., a_fix=a) repeats the recording
with the muscle tone frozen at the given activation per
node (tau_a = inf). The wall then moves only because
pressure stretches it. The difference between the normal
and the frozen recording is the tone-dependent part of Z.
This is not the "active pulsing mode" of the rat papers,
which is a phase pattern (Z rising with BP in each beat).

Usage:
  from recording import session, run_many
  from autonomic import SUBJECT
  r = session(SUBJECT)                 # dict, see session()
  r["ind"]["MR"], r["Z"].mean()        # mOhm, ohm
  rs = run_many([SUBJECT, dict(SUBJECT, S=2.0)])

Created: 2026-12-03
Last updated: 2026-12-04
"""
from concurrent.futures import ProcessPoolExecutor

import numpy as np

from vessel_model import MMHG, PRM, simulate, upcross
from autonomic import inlet_pressure, drive
from electroangiograph import bioimpedance, biopotential
from electroangiograph import indices

L = 10.0                 # segment length, mm
DT, EVERY = 0.01, 4      # time step (s), record every 4th
FS = 1 / (DT * EVERY)    # sampling rate, Hz
WARM, T_REC = 60.0, 245.76
MID = 50                 # middle node of the 10 mm segment


# --------------------------------------------------------------
def session(subj, p=PRM, a_fix=None):
    """Warm up, record and analyse one virtual session.

    Returns dict: t (s), Z (ohm), U (uV), d and V at the
    middle node, Pin (mmHg), a_mean per node, spikes/min,
    mass_err and ind (indices).
    """
    p_in, i_aut = inlet_pressure(subj), drive(subj)
    _, _, st = simulate(L, WARM, i_aut, p_in, p,
                        every=10**9, dt=DT)
    if a_fix is not None:
        st[0][3] = a_fix
        p = dict(p, tau_a=np.inf)
    _, rec, _ = simulate(L, T_REC, i_aut, p_in, p,
                         every=EVERY, dt=DT, state=st)
    t = rec["t"] + WARM
    Z, U = bioimpedance(rec["d"], L), biopotential(rec["V"])
    spikes = upcross(rec["V"][:, MID], t)
    return dict(t=t, Z=Z, U=U, d=rec["d"][:, MID],
                V=rec["V"][:, MID], Pin=p_in(rec["t"]) / MMHG,
                a_mean=rec["a"].mean(axis=0),
                rate=60.0 * spikes.size / T_REC,
                mass_err=rec["mass_err"],
                ind=indices(Z, U, FS, subj["hr"],
                            P=p_in(rec["t"])))


# --------------------------------------------------------------
def _session_args(args):
    """Unpack (subj, p, a_fix) for the process pool."""
    return session(*args)


# --------------------------------------------------------------
def run_many(subjects, params=None, a_fixes=None):
    """Run sessions in parallel; one per subject."""
    n = len(subjects)
    params = params or [PRM] * n
    a_fixes = a_fixes or [None] * n
    with ProcessPoolExecutor() as ex:
        return list(ex.map(_session_args,
                           zip(subjects, params, a_fixes)))
