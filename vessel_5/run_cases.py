"""
Five cases of the vessel_5 ring model. Prints every number
quoted in vessel_5.md and draws the figures.

Usage:
  python run_cases.py > run.log          # about 2 minutes

Created: 2026-12-15
Last updated: 2026-12-15
"""
from concurrent.futures import ProcessPoolExecutor
from dataclasses import replace

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

import figures
from ring_model import (Params, flow_scale, line, load,
                        monostable, parallel_pair, poiseuille,
                        ring_elements, simulate)

P0 = Params()
SERIES = replace(P0, series=True)
HUMAN = replace(P0, d=8e-3, f0=1.2)      # femoral artery
MODES = {"passive": 0.0, "intermediate": 0.4, "active": 1.0}
N = 200                      # rings in the artery
SITES = [0, 20, 50, 100, 150]            # ring index


# --------------------------------------------------------------
def run_all(jobs):
    """simulate() for a list of argument tuples, in parallel."""
    with ProcessPoolExecutor() as pool:
        return list(pool.map(simulate, *zip(*jobs)))


# --------------------------------------------------------------
def last_beats(r, n=2):
    """Mask of the last n heart beats."""
    return r["t"] >= r["t"][-1] + r["t"][1] - n / P0.f0


# --------------------------------------------------------------
def first_harmonic(r, key):
    """Complex heart-rate component of each ring."""
    m = last_beats(r)
    w = np.exp(-2j * np.pi * P0.f0 * r["t"][m])
    return 2 * (w @ r[key][m]) / m.sum()


# --------------------------------------------------------------
def pulse_phase(r):
    """Impedance vs pressure: 180 deg passive, 0 active."""
    ratio = -first_harmonic(r, "area") / first_harmonic(r, "P")
    return np.abs(np.degrees(np.angle(ratio)))


# --------------------------------------------------------------
def swing(r, key):
    """Peak-to-peak value over the last beats, per ring."""
    return np.ptp(r[key][last_beats(r)], axis=0)


# --------------------------------------------------------------
def kick(jumps, g, T=0.4):
    """Monostable alone; jumps: (start s, size Q0), 30 ms."""
    Q0 = flow_scale(P0)

    # --------------------------------------
    def rhs(t, y):
        """Isolated monostable under rectangular jumps."""
        Q = Q0 * sum(a for t0, a in jumps if t0 <= t < t0 + .03)
        return monostable(Q, *y, g, Q0, P0)

    t = np.arange(0, T, 5e-4)
    sol = solve_ivp(rhs, (0, T), [0, 0, 1, 0], t_eval=t,
                    max_step=5e-4, rtol=1e-7, atol=1e-9)
    return t, sol.y


# --------------------------------------------------------------
def second_squeeze(gaps):
    """Size of a second squeeze relative to the first."""
    first = kick([(.01, 1.0)], 1.0)[1][3].max()
    out = []
    for gap in gaps:
        t, y = kick([(.01, 1.0), (.01 + gap, 1.0)], 1.0)
        out.append(y[3][t > .015 + gap].max() / first)
        print(f"CASE1 second jump after {gap*1e3:.0f} ms: "
              f"{out[-1]:.2f} of the first squeeze")
    return out


# --------------------------------------------------------------
def case1():
    """Monostable alone: threshold, shape, refractoriness."""
    sizes = np.arange(0.2, 2.01, 0.05)
    curves = {g: [kick([(.01, a)], g)[1][3].max()
                  for a in sizes] for g in (1.0, 0.6, 0.3)}
    for g, top in curves.items():
        i = np.argmax(np.diff(top))
        at = [round(float(np.interp(a, sizes, top)), 3)
              for a in (.5, .7, 1, 2)]
        print(f"CASE1 g={g}: steepest rise at jump "
              f"{sizes[i]:.2f}-{sizes[i+1]:.2f} Q0; peak e at "
              f"0.5, 0.7, 1, 2 Q0: {at}")
    gaps = np.arange(0.04, 0.2001, 0.01)
    second = second_squeeze(gaps)
    t, y = kick([(.01, 1.0)], 1.0)
    above = t[y[3] > .5 * y[3].max()]
    print(f"CASE1 squeeze: peak {1e3*t[y[3].argmax()]-10:.0f} ms"
          f" after the jump, half-width "
          f"{1e3*np.ptp(above):.0f} ms")
    shapes = {a: kick([(.01, a)], 1.0) for a in (.5, .7, 1., 2.)}
    figures.case1(shapes, sizes, curves, gaps, second)


# --------------------------------------------------------------
def describe_ring(mode, r, base):
    """Print swing, phase and timing of one ring."""
    b = last_beats(r, n=1)
    a, t = r["area"][b, 0], 1e3 * (r["t"][b] - r["t"][b][0])
    print(f"CASE2 {mode:12s}: area swing {np.ptp(a):.2f}% "
          f"({np.ptp(a)/base:.2f} of passive), phase "
          f"{pulse_phase(r)[0]:.0f} deg, widest {a.max():+.2f}%"
          f" at {t[a.argmax()]:.0f} ms, narrowest "
          f"{a.min():+.2f}% at {t[a.argmin()]:.0f} ms, muscle "
          f"peak {P0.Emax*r['e'][b].max():.0f} mmHg")


# --------------------------------------------------------------
def needed_pressure(base):
    """Muscle pressure that gives the measured 11-fold swing."""
    # --------------------------------------
    def run(E):
        """One fully active ring with full pressure E."""
        return simulate(replace(P0, Emax=E), 1.0)

    E = brentq(lambda E: swing(run(E), "area")[0] / base - 11,
               200, 2000, xtol=1)
    r = run(E)
    print(f"CASE2 11-fold swing needs muscle peak "
          f"{E*r['e'][last_beats(r)].max():.0f} mmHg; area "
          f"swing {swing(r, 'area')[0]:.0f}%, phase "
          f"{pulse_phase(r)[0]:.0f} deg")


# --------------------------------------------------------------
def case2():
    """One ring: the three pulsing modes and what sets them."""
    runs = {m: simulate(P0, g) for m, g in MODES.items()}
    base = swing(runs["passive"], "area")[0]
    for m, r in runs.items():
        describe_ring(m, r, base)
    gs = np.arange(0, 1.01, 0.05)
    sweep = run_all([(P0, g) for g in gs])
    ratio = [swing(r, "area")[0] / base for r in sweep]
    phase = [pulse_phase(r)[0] for r in sweep]
    for row in zip(gs, ratio, phase):
        print("CASE2 g={:.2f}: swing {:.2f}, phase {:.0f}"
              .format(*row))
    needed_pressure(base)
    figures.case2(runs, gs, ratio, phase)


# --------------------------------------------------------------
def arrival(r):
    """Half-height time of the last pulse upstroke, ms."""
    m = last_beats(r, n=1)
    t, out = r["t"][m], []
    for y in r["P"][m].T:
        top = y.argmax()
        low = y[:top + 1].argmin()
        rise = slice(low, top + 1)
        out.append(np.interp((y[low] + y[top]) / 2, y[rise],
                             t[rise]))
    return 1e3 * (np.array(out) - t[0])


# --------------------------------------------------------------
def regular(r, i=100):
    """Pulse of the last 4 beats at one ring, mmHg."""
    n = int(round(1 / P0.f0 / r["t"][1]))
    P = r["P"][-4 * n:, i].reshape(4, n)
    return np.ptp(P, axis=1).round(1)


# --------------------------------------------------------------
def describe(tag, r):
    """Print pressure, area and phase at the chosen sites."""
    t = arrival(r)
    print(f"{tag}: pulse {swing(r, 'P')[SITES].round(1)} mmHg,"
          f" area {swing(r, 'area')[SITES].round(2)} %, phase "
          f"{pulse_phase(r)[SITES].round()}, arrival "
          f"{t[SITES].round(1)} ms; last 4 beats at 10 cm "
          f"{regular(r)} mmHg")


# --------------------------------------------------------------
def case3():
    """Wave along 200 rings in the three modes."""
    print(f"CASE3 {N} rings of 1 mm, sites (mm): {SITES}")
    gs = np.round(np.arange(0, 1.01, 0.1), 1)
    runs = dict(zip(gs, run_all([(P0, g, N) for g in gs])))
    gain = [swing(r, "P")[100] / swing(r, "P")[0]
            for r in runs.values()]
    for g, q in zip(gs, gain):
        print(f"CASE3 g={g}: pulse at 10 cm / inlet {q:.2f}")
    named = {m: runs[g] for m, g in MODES.items()}
    for m, r in named.items():
        describe(f"CASE3 {m:12s}", r)
    size = {m: swing(r, "P") for m, r in named.items()}
    phase = {m: pulse_phase(r) for m, r in named.items()}
    figures.case3(named, size, phase, gs, gain)


# --------------------------------------------------------------
def segment(n):
    """Involvement: n active rings starting at 5 cm."""
    i = np.arange(N)
    return ((i >= 50) & (i < 50 + n)).astype(float)


# --------------------------------------------------------------
def case4():
    """Short active segment inside a passive artery."""
    lengths, out = (4, 10, 20, 50, 100), []
    runs = run_all([(P0, segment(n), N) for n in lengths])
    for n, r in zip(lengths, runs):
        mid = 50 + n // 2
        out.append((pulse_phase(r)[mid],
                    swing(r, "area")[mid], swing(r, "P")[mid]))
        print("CASE4 active segment {} mm, middle: phase {:.0f}"
              " deg, area swing {:.2f}%, pulse {:.1f} mmHg"
              .format(n, *out[-1]))
    figures.case4(runs[0], 52, lengths, out)


# --------------------------------------------------------------
def case5():
    """R and L in parallel against R and L in series."""
    chains = run_all([(SERIES, g, N) for g in MODES.values()])
    for (m, g), r in zip(MODES.items(), chains):
        describe(f"CASE5 series {m:12s}", r)
        one = simulate(SERIES, g)
        print(f"CASE5 series one ring {m}: area swing "
              f"{swing(one, 'area')[0]:.2f}%, phase "
              f"{pulse_phase(one)[0]:.0f} deg")
    for name, p in (("rat", P0), ("human", HUMAN)):
        (R, L, _), (Rp, Lp) = poiseuille(p), parallel_pair(p)
        print(f"CASE5 {name}: wL/R {2*np.pi*p.f0*L/R:.2f}, "
              f"R_par/R {Rp/R:.2f}, L_par/L {Lp/L:.2f}")
    figures.case5(P0, HUMAN)


# --------------------------------------------------------------
def check_line(r):
    """Passive chain against exact transmission-line theory."""
    x, l = np.array([20, 50, 100]), N * P0.dx
    gam, Z0 = line(P0.f0, P0)
    Rt = abs(Z0)
    k = (Rt - Z0) / (Rt + Z0)            # far-end reflection
    d = (x + 1) * P0.dx
    exact = ((np.exp(-gam * d) + k * np.exp(gam * (d - 2 * l)))
             / (1 + k * np.exp(-2 * gam * l)))
    model = first_harmonic(r, "P")[x] / first_harmonic(r, "P_in")
    print(f"CHECK pulse at 2, 5, 10 cm / inlet: model "
          f"{np.abs(model).round(4)}, theory "
          f"{np.abs(exact).round(4)}, phase difference "
          f"{np.degrees(np.angle(model/exact)).round(2)} deg")
    print(f"CHECK decay length {1e2/gam.real:.1f} cm, phase "
          f"speed {2*np.pi*P0.f0/gam.imag:.2f} m/s, wavelength "
          f"{2e3*np.pi/gam.imag:.0f} mm")


# --------------------------------------------------------------
def check_volume(r):
    """Inflow minus outflow against the volume stored."""
    net = r["Q"][:, 0] - r["P"][:, -1] / load(P0)
    moved = np.trapezoid(np.abs(r["Q"][:, 0]), r["t"])
    err = r["x"][-1].sum() - np.trapezoid(net, r["t"])
    print(f"CHECK volume error / volume moved "
          f"{abs(err)/moved:.1e}")
    G, _, L, C = ring_elements(P0)
    print(f"CHECK one ring: R {1/G:.3e} mmHg s/uL, L {L:.3e} "
          f"mmHg s2/uL, C {C:.3e} uL/mmHg; load {load(P0):.3f} "
          f"mmHg s/uL, Q0 {flow_scale(P0):.1f} uL/s")


# --------------------------------------------------------------
if __name__ == "__main__":
    passive = simulate(P0, 0.0, N)
    check_line(passive)
    check_volume(passive)
    case1()
    case2()
    case3()
    case4()
    case5()
