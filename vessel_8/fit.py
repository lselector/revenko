"""
Fit the gates of NC to the rat recordings.

As in the experiments, a 4 mm segment of a 4 cm femoral
artery carries the state under test (probe current, blood
loss); the rest of the artery is passive. The segment is
driven by the rat pulse in the states measured by Revenko
et al. (2018-2023). The cost adds squared, scaled misses of
these targets, read in the middle of the segment:

  active (P_half = P_dia + 40, probe current 2 mA):
    swing 10.5 x passive (7-15), phase near 0 deg,
    constriction from the upstroke on, narrowest near the
    pressure peak, NC open about 50 ms (the AEP);
  intermediate: some P_half gives a swing below 0.25 x
    passive ("radically decreased", pseudo-rigidity);
  blood loss (dissected P_half, pulse 6 mmHg): passive at
    20 mmHg, phase 90 deg at 13, active at 8.

Free: G_max, Q_half, tau_m, tau_h, tau_w, dissected P_half,
for one exponent n_m (G = G_max m^n_m h). Gates of a smooth
muscle are slower than those of a nerve, so tau_m >= 5 ms,
tau_h >= 50 ms and tau_w >= 10 ms.

A short search (80 trials, about 7 min) gives an
approximate fit, enough to show the gates can do the job.

Usage:
  python fit.py 1 > fit.log              # n_m = 1, 7 min

Created: 2026-12-19
Last updated: 2026-12-19
"""
import sys
from concurrent.futures import ProcessPoolExecutor
from dataclasses import replace

import numpy as np
from scipy.optimize import minimize

from ring_model import Params, simulate

P0 = Params()
BEATS = 8
STEP = 5e-4
BEAT = int(round(1 / P0.f0 / STEP))
N_FIT, SEG, MID = 40, slice(20, 24), 21  # rings, segment
SWEEP = np.arange(-12, 13, 4.0)          # P_dia - P_half
LOSS = ((20.0, 150, 180), (13.0, 60, 120), (8.0, 0, 45))
FLOOR = np.log([0.005, 0.05, 0.010])     # tau_m, tau_h, tau_w


# --------------------------------------------------------------
def unpack(x, n_m):
    """Parameters and dissected P_half from the search vector."""
    lg, qh, *taus, P_dis = x
    tm, th, tw = np.exp(np.maximum(taus, FLOOR))
    p = replace(P0, G_max=float(np.exp(lg)), Q_half=float(qh),
                tau_m=tm, tau_h=th, tau_w=tw, n_m=n_m)
    return p, float(P_dis)


# --------------------------------------------------------------
def last_beat(r, key):
    """Last beat of one series in the middle of the segment."""
    return r[key][-BEAT:, MID]


# --------------------------------------------------------------
def phase(r):
    """0 deg when the lumen narrows with pressure, 180 widens."""
    t = r["t"][-2 * BEAT:]
    w = np.exp(-2j * np.pi * P0.f0 * t)
    a = w @ r["area"][-2 * BEAT:, MID]
    P = w @ r["P"][-2 * BEAT:, MID]
    return abs(np.degrees(np.angle(-a / P)))


# --------------------------------------------------------------
def describe(r):
    """Swing, phase, timing and opening of the last beat."""
    a, G = last_beat(r, "area"), last_beat(r, "NC")
    lo = a.argmin()
    early = a[:lo + 1].max() - a[0]
    prev = np.ptp(r["area"][-2 * BEAT:-BEAT, MID])
    open_ms = 1e3 * STEP * np.sum(G > G.max() / 2)
    return dict(swing=np.ptp(a), phase=phase(r),
                t_min=1e3 * STEP * lo, early=early / np.ptp(a),
                open=open_ms if G.max() > .5 else 0.0,
                steady=abs(np.ptp(a) / prev - 1))


# --------------------------------------------------------------
def segment(P_half):
    """P_half along the artery: P_half in the segment only."""
    out = np.full(N_FIT, -500.0)
    out[SEG] = P_half
    return out


# --------------------------------------------------------------
def run(job):
    """One artery for one (params, segment P_half) job."""
    p, P_half = job
    return describe(simulate(p, segment(P_half), N_FIT, BEATS))


# --------------------------------------------------------------
def jobs(p, P_dis):
    """Active, intermediate sweep and blood-loss runs."""
    out = [(p, p.P_dia + 40)]
    out += [(p, p.P_dia - d) for d in SWEEP]
    out += [(replace(p, P_dia=P, pulse=6.0), P_dis)
            for P, _, _ in LOSS]
    return out


# --------------------------------------------------------------
def passive_swing(pulse):
    """Area swing of the segment without NC, % per beat."""
    r = simulate(replace(P0, pulse=pulse), -500.0, N_FIT, BEATS)
    return np.ptp(last_beat(r, "area"))


# --------------------------------------------------------------
def outside(v, lo, hi, scale):
    """Squared distance of v outside [lo, hi], in scale units."""
    return (max(lo - v, 0, v - hi) / scale)**2


# --------------------------------------------------------------
def cost(res, base):
    """Scaled misses of the targets in the module docstring."""
    act, sweep, loss = res[0], res[1:-3], res[-3:]
    c = (np.log(act["swing"] / base[34] / 10.5) / np.log(1.5))**2
    c += outside(act["phase"], 0, 20, 20)
    c += outside(act["early"], 0, .1, .1)
    c += outside(act["t_min"], 25, 50, 15)
    c += outside(act["open"], 40, 60, 20)
    c += (act["steady"] / .05)**2
    least = min(s["swing"] for s in sweep) / base[34]
    c += outside(least, 0, .25, .25)
    for s, (_, lo, hi) in zip(loss, LOSS):
        c += outside(s["phase"], lo, hi, 30)
    return c


# --------------------------------------------------------------
class Objective:
    """Cost of a search vector, runs spread over all cores."""

    # --------------------------------------
    def __init__(self, pool, n_m, base):
        """Remember the pool, exponent and passive swings."""
        self.pool, self.n_m, self.base = pool, n_m, base
        self.best = (np.inf, None, None)

    # --------------------------------------
    def __call__(self, x):
        """Run the rings and score them."""
        p, P_dis = unpack(x, self.n_m)
        res = list(self.pool.map(run, jobs(p, P_dis)))
        c = cost(res, self.base)
        if c < self.best[0]:
            self.best = (c, x.copy(), res)
        return c


# --------------------------------------------------------------
def report(n_m, obj, base):
    """Print the best parameters and how they meet targets."""
    c, x, res = obj.best
    p, P_dis = unpack(x, n_m)
    print(f"FIT n_m={n_m}: cost {c:.3f}, G_max {p.G_max:.2f}, "
          f"Q_half {p.Q_half:.3f}, tau_m {1e3*p.tau_m:.1f} ms,"
          f" tau_h {1e3*p.tau_h:.1f} ms, tau_w "
          f"{1e3*p.tau_w:.1f} ms, dissected P_half {P_dis:.1f}")
    a = res[0]
    print(f"FIT n_m={n_m}: active swing "
          f"{a['swing']/base[34]:.2f} x passive, phase "
          f"{a['phase']:.0f}, early widening {a['early']:.2f},"
          f" narrowest at {a['t_min']:.0f} ms, NC open "
          f"{a['open']:.0f} ms, beat change {a['steady']:.3f}")
    ratios = [s["swing"] / base[34] for s in res[1:-3]]
    print(f"FIT n_m={n_m}: swing over P_dia-P_half {SWEEP}: "
          f"{np.round(ratios, 2)}")
    print(f"FIT n_m={n_m}: blood loss phase at 20, 13, 8 mmHg: "
          f"{[round(s['phase']) for s in res[-3:]]}")


# --------------------------------------------------------------
def fit(pool, n_m, base):
    """Nelder-Mead search for one exponent."""
    x0 = np.array([np.log(24), .12, np.log(.005), np.log(.17),
                   np.log(.015), 15.0])
    obj = Objective(pool, n_m, base)
    minimize(obj, x0, method="Nelder-Mead",
             options=dict(maxfev=80, xatol=1e-3, fatol=1e-3,
                          initial_simplex=simplex(x0)))
    report(n_m, obj, base)


# --------------------------------------------------------------
def simplex(x0):
    """Starting simplex with steps that suit each parameter."""
    steps = np.array([.4, .05, .5, .5, .4, 5.0])
    return np.vstack([x0] + [x0 + np.diag(steps)[i]
                             for i in range(len(x0))])


# --------------------------------------------------------------
if __name__ == "__main__":
    base = {34: passive_swing(34.0)}
    print(f"FIT passive area swing {base[34]:.2f}% at 34 mmHg")
    with ProcessPoolExecutor() as pool:
        fit(pool, int(sys.argv[1]) if len(sys.argv) > 1 else 1,
            base)
