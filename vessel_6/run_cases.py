"""
Five cases of the vessel_6 ring model. Prints every number
quoted in vessel_6.md and draws the figures.

Usage:
  python run_cases.py > run.log          # about 3 min

Created: 2026-12-17
Last updated: 2026-12-17
"""
from concurrent.futures import ProcessPoolExecutor
from dataclasses import replace

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

import figures
from ring_model import (Params, gates, h_inf, line, load,
                        poiseuille, pulse_wave, ring_elements,
                        simulate)

P0 = Params()
MODES = {"passive": 20.0, "intermediate": 90.0,
         "active": 130.0}                # P_half, mmHg
N = 200                      # rings in the artery
SITES = [0, 20, 50, 100, 150]            # ring index
BEAT = int(round(1 / P0.f0 / 5e-4))      # samples per beat


# --------------------------------------------------------------
def run_all(jobs):
    """simulate() for a list of argument tuples, in parallel."""
    with ProcessPoolExecutor() as pool:
        return list(pool.map(simulate, *zip(*jobs)))


# --------------------------------------------------------------
def first_harmonic(r, key):
    """Complex heart-rate component of each ring."""
    w = np.exp(-2j * np.pi * P0.f0 * r["t"][-2 * BEAT:])
    return (w @ r[key][-2 * BEAT:]) / BEAT


# --------------------------------------------------------------
def pulse_phase(r):
    """Impedance vs pressure: 180 deg passive, 0 active."""
    ratio = -first_harmonic(r, "area") / first_harmonic(r, "P")
    return np.abs(np.degrees(np.angle(ratio)))


# --------------------------------------------------------------
def swing(r, key):
    """Peak-to-peak value over the last two beats, per ring."""
    return np.ptp(r[key][-2 * BEAT:], axis=0)


# --------------------------------------------------------------
def top_nc(r):
    """Largest |NC| / C over the last two beats, per ring."""
    return r["NC"][-2 * BEAT:].max(axis=0)


# --------------------------------------------------------------
def constant_nc(n):
    """Volume over one beat if |NC| = n C all the time, mmHg."""
    t = np.arange(BEAT) / BEAT / P0.f0
    P = np.array([pulse_wave(a, P0) for a in t])
    w = 2j * np.pi * np.fft.rfftfreq(BEAT, t[1])
    gain = 1 - n / (1 + w * P0.tau_w)
    return 1e3 * t, np.fft.irfft(np.fft.rfft(P) * gain, BEAT)


# --------------------------------------------------------------
def growth(n, tau, wavelength):
    """Fastest growth rate (1/s) of a wave at |NC| = n C."""
    R, L, C = poiseuille(P0)
    q = (2 * np.pi / wavelength)**2
    return np.roots([C * tau * L, C * (tau * R + (1 - n) * L),
                     C * (1 - n) * R + q * tau, q]).real.max()


# --------------------------------------------------------------
def case1():
    """What a constant negative capacitance does."""
    ns = np.arange(0, 3.01, 0.25)
    size = [np.ptp(constant_nc(n)[1]) / P0.pulse for n in ns]
    for n, a in zip(ns, size):
        print(f"CASE1 |NC|/C={n:.2f}: swing {a:.2f} of passive")
    for mm in (1000, 100, 10, 2):
        a = [growth(2, tau, mm / 1e3) for tau in (0, P0.tau_w)]
        print(f"CASE1 |NC|=2C, wavelength {mm} mm: growth rate "
              f"{a[0]:.0f} 1/s without lag, {a[1]:.0f} with")
    top = max(growth(.9, P0.tau_w, a)
              for a in (.002, .01, .1, 1))
    print(f"CASE1 |NC|=0.9C: largest growth rate {top:.1f} 1/s")
    figures.case1({n: constant_nc(n) for n in (0, .5, 1, 2)},
                  ns, size)


# --------------------------------------------------------------
def clamp(a, P, width=.03, gap=None, p=P0):
    """|NC|/C of a ring at fixed pressure P after flow jumps.

    Jumps of a (units of Q0) start at 10 ms and, if gap is
    given, again gap seconds later. P_half is 90 mmHg.
    """
    starts = [.01] if gap is None else [.01, .01 + gap]

    # --------------------------------------
    def rhs(t, y):
        """Gates under rectangular jumps of flow."""
        Q = p.Q0 * a * any(b <= t < b + width for b in starts)
        return gates(Q, P, *y, 90.0, p)

    t = np.arange(0, .5, 5e-4)
    sol = solve_ivp(rhs, (0, .5), [0, 0, h_inf(P, 90.0, p)],
                    t_eval=t, max_step=5e-4, rtol=1e-7)
    return 1e3 * t - 10, p.nc_max * sol.y[1] * sol.y[2]


# --------------------------------------------------------------
def half_width(t, y):
    """Duration above half height, ms."""
    return np.ptp(t[y > y.max() / 2])


# --------------------------------------------------------------
def case2():
    """NC alone under pressure clamp: the monostable."""
    sizes = np.arange(.1, 1.51, .05)
    curves = {P: [clamp(a, P)[1].max() for a in sizes]
              for P in (50, 80, 90, 100)}
    for P, top in curves.items():
        i = np.argmax(np.diff(top))
        print(f"CASE2 P={P}: steepest rise at jump "
              f"{sizes[i]:.2f}-{sizes[i+1]:.2f} Q0, |NC|/C at "
              f"0.5 and 1.5 Q0 {top[8]:.2f} {top[-1]:.2f}")
    free = replace(P0, k=0.0)
    for tag, p in (("k=1", P0), ("k=0", free)):
        w = [half_width(*clamp(1, 50, a, p=p))
             for a in (.01, .03, .1)]
        print(f"CASE2 {tag}: |NC| lasts {np.round(w)} ms after "
              f"jumps of 10, 30, 100 ms")
    gaps = np.arange(.05, .201, .01)
    first = clamp(1, 50)[1].max()
    back = []
    for g in gaps:
        t, y = clamp(1, 50, gap=g)
        back.append(y[t > 1e3 * g].max() / first)
    print("CASE2 recovery at 50, 80, 110, 140, 200 ms:",
          np.round(np.array(back)[[0, 3, 6, 9, 15]], 2))
    shapes = {a: clamp(a, 50) for a in (.2, .3, .5, 1.0)}
    figures.case2(shapes, sizes, curves, 1e3 * gaps, back)


# --------------------------------------------------------------
def describe_ring(mode, r, base):
    """Print swing, phase and timing of one ring."""
    a = r["area"][-BEAT:, 0]
    t = 1e3 * (r["t"][-BEAT:] - r["t"][-BEAT])
    print(f"CASE3 {mode:12s}: area swing {np.ptp(a):.2f}% "
          f"({np.ptp(a)/base:.2f} of passive), phase "
          f"{pulse_phase(r)[0]:.0f} deg, widest {a.max():+.2f}%"
          f" at {t[a.argmax()]:.0f} ms, narrowest "
          f"{a.min():+.2f}% at {t[a.argmin()]:.0f} ms, top "
          f"|NC|/C {top_nc(r)[0]:.2f}")


# --------------------------------------------------------------
def eleven_fold(base):
    """NC that gives the 11-fold swing measured in rats."""
    # --------------------------------------
    def run(n):
        """One active ring with the largest |NC| = n C."""
        return simulate(replace(P0, nc_max=n), MODES["active"])

    n = brentq(lambda n: swing(run(n), "area")[0] / base - 11,
               4, 60, xtol=.1)
    r = run(n)
    C = ring_elements(P0)[2]
    print(f"CASE3 11-fold swing needs |NC|/C {top_nc(r)[0]:.1f}"
          f", area swing {swing(r, 'area')[0]:.0f}%, muscle "
          f"pressure {-r['w'].min() / C:.0f} mmHg, phase "
          f"{pulse_phase(r)[0]:.0f} deg")


# --------------------------------------------------------------
def case3():
    """One ring in three modes; the pressure that sets them."""
    runs = {m: simulate(P0, h) for m, h in MODES.items()}
    base = swing(runs["passive"], "area")[0]
    for m, r in runs.items():
        describe_ring(m, r, base)
    C = ring_elements(P0)[2]
    print(f"CASE3 muscle pressure in active mode: "
          f"{-runs['active']['w'].min() / C:.0f} mmHg")
    dP = np.arange(-60, 71, 5.0)
    sweep = run_all([(P0, P0.P_dia - d) for d in dP])
    out = np.array([(swing(r, "area")[0] / base,
                     pulse_phase(r)[0], top_nc(r)[0])
                    for r in sweep])
    for d, row in zip(dP, out):
        print("CASE3 P_dia-P_half={:+.0f}: swing {:.2f}, phase "
              "{:.0f}, |NC|/C {:.2f}".format(d, *row))
    flip = np.interp(90, out[:, 1], dP)
    print(f"CASE3 phase crosses 90 deg at {flip:+.1f} mmHg")
    eleven_fold(base)
    low_pulse()
    figures.case3(runs, dP, out)


# --------------------------------------------------------------
def low_pulse():
    """Blood loss: can the weak pulse still open NC?"""
    for a in (5, 10, 15, 16, 17, 18, 19, 20, 25):
        r = simulate(replace(P0, P_dia=10.0, pulse=a), 20.0)
        print(f"CASE3 P_dia 10, pulse {a} mmHg: phase "
              f"{pulse_phase(r)[0]:.0f}, |NC|/C "
              f"{top_nc(r)[0]:.2f}")
    for P in (25, 20, 15, 12, 10, 5):    # jump / resting flow
        p = replace(P0, P_dia=float(P), pulse=6.0,
                    Q0=P0.Q0 * P / P0.P_dia)
        r = simulate(p, 20.0)
        ratio = swing(r, "area")[0] / swing(
            simulate(p, -500.0), "area")[0]
        print(f"CASE3 relative trigger, P_dia {P}, pulse 6: "
              f"phase {pulse_phase(r)[0]:.0f}, swing {ratio:.2f}"
              f" of passive, |NC|/C {top_nc(r)[0]:.2f}")


# --------------------------------------------------------------
def arrival(r):
    """Half-height time of the last pulse upstroke, ms."""
    t, out = r["t"][-BEAT:], []
    for y in r["P"][-BEAT:].T:
        top = y.argmax()
        low = y[:top + 1].argmin()
        rise = slice(low, top + 1)
        out.append(np.interp((y[low] + y[top]) / 2, y[rise],
                             t[rise]))
    return 1e3 * (np.array(out) - t[0])


# --------------------------------------------------------------
def regular(r, i=100):
    """Pulse of the last 4 beats at one ring, mmHg."""
    P = r["P"][-4 * BEAT:, i].reshape(4, BEAT)
    return np.ptp(P, axis=1).round(1)


# --------------------------------------------------------------
def describe(tag, r):
    """Print pressure, area, phase, NC at the chosen sites."""
    t = arrival(r)
    print(f"{tag}: pulse {swing(r, 'P')[SITES].round(1)} mmHg,"
          f" area {swing(r, 'area')[SITES].round(2)} %, phase "
          f"{pulse_phase(r)[SITES].round()}, |NC|/C "
          f"{top_nc(r)[SITES].round(2)}, arrival "
          f"{t[SITES].round(1)} ms, mean speed 0-5 cm "
          f"{50 / (t[50] - t[0]):.1f} m/s; last 4 beats at "
          f"10 cm {regular(r)} mmHg")


# --------------------------------------------------------------
def case4():
    """Wave along 200 rings in the three modes."""
    hs = np.array([20, 50, 70, 75, 80, 82.5, 85, 87.5, 90,
                   92.5, 95, 100, 105, 110, 120, 130])
    runs = dict(zip(hs, run_all([(P0, h, N) for h in hs])))
    gain = np.array([swing(r, "P")[SITES[1:]]
                     / swing(r, "P")[0] for r in runs.values()])
    for h, g, r in zip(hs, gain, runs.values()):
        print(f"CASE4 P_half={h}: pulse at 2, 5, 10, 15 cm / "
              f"inlet {g.round(2)}, |NC|/C at 10 cm "
              f"{top_nc(r)[100]:.2f}, beats {regular(r)}")
    named = {m: runs[h] for m, h in MODES.items()}
    for m, r in named.items():
        describe(f"CASE4 {m:12s}", r)
    size = {m: swing(r, "P") for m, r in named.items()}
    phase = {m: pulse_phase(r) for m, r in named.items()}
    figures.case4(named, size, phase, P0.P_dia - hs, gain[:, 2])


# --------------------------------------------------------------
def segment(n):
    """P_half: n active rings at 5 cm, the rest passive."""
    i = np.arange(N)
    inside = (i >= 50) & (i < 50 + n)
    return np.where(inside, MODES["active"], MODES["passive"])


# --------------------------------------------------------------
def case5():
    """Active segment inside a passive artery."""
    lengths, out = (4, 10, 20, 50, 100), []
    runs = run_all([(P0, segment(n), N) for n in lengths])
    for n, r in zip(lengths, runs):
        mid = 50 + n // 2
        out.append((pulse_phase(r)[mid],
                    swing(r, "area")[mid], swing(r, "P")[mid]))
        print("CASE5 active segment {} mm, middle: phase {:.0f}"
              " deg, area swing {:.2f}%, pulse {:.1f} mmHg"
              .format(n, *out[-1]))
    figures.case5(runs[0], 52, lengths, out)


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


# --------------------------------------------------------------
def check_volume(r):
    """Inflow minus outflow against the volume stored."""
    net = r["Q"][:, 0] - r["P"][:, -1] / load(P0)
    moved = np.trapezoid(np.abs(r["Q"][:, 0]), r["t"])
    err = r["x"][-1].sum() - np.trapezoid(net, r["t"])
    print(f"CHECK active artery: volume error / volume moved "
          f"{abs(err)/moved:.1e}")
    print(f"CHECK Q0 {P0.pulse/load(P0):.1f} uL/s")


# --------------------------------------------------------------
def check_grid(mode, coarse):
    """Artery with rings of 1 mm and of 0.5 mm."""
    fine = simulate(replace(P0, dx=P0.dx / 2), MODES[mode],
                    2 * N)
    at = np.array([20, 50, 100, 150])
    print(f"CHECK {mode} pulse at 2, 5, 10, 15 cm: 1 mm rings "
          f"{swing(coarse, 'P')[at].round(1)}, 0.5 mm rings "
          f"{swing(fine, 'P')[2 * at + 1].round(1)} mmHg")


# --------------------------------------------------------------
if __name__ == "__main__":
    active = simulate(P0, MODES["active"], N)
    check_line(simulate(P0, MODES["passive"], N))
    check_volume(active)
    check_grid("active", active)
    check_grid("intermediate",
               simulate(P0, MODES["intermediate"], N))
    case1()
    case2()
    case3()
    case4()
    case5()
