"""
Five cases of the vessel_8 ring model, plus checks and the
fit summary. Prints every number quoted in vessel_8.md and
draws the figures.

Usage:
  python run_cases.py > run.log          # about 6 min

Created: 2026-12-19
Last updated: 2026-12-19
"""
from concurrent.futures import ProcessPoolExecutor
from dataclasses import replace

import numpy as np
from scipy.integrate import solve_ivp

import figures
import fit
from ring_model import (Params, gain, gates, h_inf, line, load,
                        poiseuille, pulse_wave, ring_elements,
                        simulate)

P0 = Params()
MODES = {"passive": 13.5, "intermediate": 77.0,
         "active": 130.0}                # P_half, mmHg
N = 200                      # rings in the artery
SITES = [0, 20, 50, 100, 150]            # ring index
BEAT = int(round(1 / P0.f0 / 5e-4))      # samples per beat


# --------------------------------------------------------------
def run_all(jobs, fn=simulate):
    """fn for a list of argument tuples, in parallel."""
    with ProcessPoolExecutor() as pool:
        return list(pool.map(fn, *zip(*jobs)))


# --------------------------------------------------------------
def in_situ(p, P_half):
    """Middle ring of a 4 mm segment in a passive artery."""
    r = simulate(p, fit.segment(P_half), fit.N_FIT)
    return {k: v[:, [fit.MID]] if v.ndim == 2 and
            v.shape[1] == fit.N_FIT else v for k, v in r.items()}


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
def wave(G, f):
    """Speed (m/s) and decay (1/cm) of f Hz wave at gain G."""
    gam = line(f, P0, G)[0]
    return 2 * np.pi * f / gam.imag, gam.real / 100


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
    Gs = np.linspace(0, 1, 41)
    fs = (P0.f0, 4 * P0.f0)
    waves = np.array([[wave(G, f) for f in fs] for G in Gs])
    for G, row in zip(Gs[::4], waves[::4]):
        print(f"CASE1 G={G:.1f}: speed at 7 and 28 Hz "
              f"{row[:, 0].round(1)} m/s, decay "
              f"{row[:, 1].round(3)} per cm")
    figures.case1({n: constant_nc(n) for n in (0, .5, 1, 2)},
                  ns, size, Gs, waves[:, :, 0])


# --------------------------------------------------------------
def flow_step(a, P_half, width=.1, gap=None):
    """One ring fed by steps of flow, draining into the load.

    Steps of a (units of Q0) start at 10 ms and, if gap is
    given, again gap seconds later. Pressure is free, as in
    a current clamp. Returns time (ms), |NC|/C, P and h.
    """
    starts = [.01] if gap is None else [.01, .01 + gap]
    C, Rl = ring_elements(P0)[2], load(P0)

    # --------------------------------------
    def rhs(t, y):
        """Volume, gates and muscle of the fed ring."""
        x, m, h, Pm = y
        Q = P0.Q0 * a * any(b <= t < b + width for b in starts)
        P = x / C + Pm
        dm, dh = gates(Q, P0.P_dia + P, m, h, P_half, P0)
        G = gain(m, h, P0)
        dPm = (G * np.clip(P, 0, P0.P_max) - Pm) / P0.tau_w
        return [Q - P / Rl, dm, dh, dPm]

    t = np.arange(0, .5, 5e-4)
    y0 = [0, 0, h_inf(P0.P_dia, P_half, P0), 0]
    sol = solve_ivp(rhs, (0, .5), y0, t_eval=t, max_step=5e-4,
                    rtol=1e-7)
    x, m, h, Pm = sol.y
    return (1e3 * t - 10, gain(m, h, P0), x / C + Pm, h)


# --------------------------------------------------------------
def half_width(t, y):
    """Duration above half height, ms."""
    return np.ptp(t[y > y.max() / 2])


# --------------------------------------------------------------
def case2():
    """One ring under steps of flow: h switches NC on and off."""
    sizes = np.arange(.05, 1.51, .05)
    curves = {h: [flow_step(a, h)[1].max() for a in sizes]
              for h in MODES.values()}
    for h, top in curves.items():
        i = np.argmax(np.diff(top))
        print(f"CASE2 P_half={h}: steepest rise at step "
              f"{sizes[i]:.2f}-{sizes[i+1]:.2f} Q0, |NC|/C at "
              f"0.5 and 1.5 Q0 {top[9]:.2f} {top[-1]:.2f}")
    for a in (.3, 1.0):
        w = [half_width(*flow_step(a, 130.0, b)[:2])
             for b in (.01, .03, .1, .3)]
        print(f"CASE2 step {a} Q0: |NC| lasts {np.round(w)} ms "
              f"for steps of 10, 30, 100, 300 ms")
    gaps = np.arange(.05, .201, .01)
    first = flow_step(1, 130.0, .03)[1].max()
    back = []
    for g in gaps:
        t, y = flow_step(1, 130.0, .03, g)[:2]
        back.append(y[t > 1e3 * g].max() / first)
    print("CASE2 recovery at 50, 80, 110, 140, 200 ms:",
          np.round(np.array(back)[[0, 3, 6, 9, 15]], 2))
    shapes = {a: flow_step(a, 130.0) for a in (.1, .3, 1.0)}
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
def case3():
    """4 mm segment in three modes; pressure sets the mode."""
    runs = dict(zip(MODES, run_all([(P0, h) for h in
                                    MODES.values()], in_situ)))
    base = swing(runs["passive"], "area")[0]
    for m, r in runs.items():
        describe_ring(m, r, base)
    print(f"CASE3 muscle pressure in active mode: "
          f"{runs['active']['Pm'].max():.0f} mmHg")
    dP = np.arange(-60, 71, 5.0)
    sweep = run_all([(P0, P0.P_dia - d) for d in dP], in_situ)
    out = np.array([(swing(r, "area")[0] / base,
                     pulse_phase(r)[0], top_nc(r)[0])
                    for r in sweep])
    for d, row in zip(dP, out):
        print("CASE3 P_dia-P_half={:+.0f}: swing {:.2f}, phase "
              "{:.0f}, |NC|/C {:.2f}".format(d, *row))
    flip = np.interp(90, out[:, 1], dP)
    print(f"CASE3 phase crosses 90 deg at {flip:+.1f} mmHg")
    blood_loss()
    figures.case3(runs, dP, out)


# --------------------------------------------------------------
def blood_loss():
    """Dissected segment as BP falls with a 6 mmHg pulse."""
    p6 = replace(P0, pulse=6.0)
    base = fit.passive_swing(6.0)
    Ps = (40, 30, 25, 20, 17, 15, 13, 10, 8, 5)
    runs = run_all([(replace(p6, P_dia=float(P)),
                     MODES["passive"]) for P in Ps], in_situ)
    for P, r in zip(Ps, runs):
        print(f"CASE3 blood loss, P_dia {P}, pulse 6: phase "
              f"{pulse_phase(r)[0]:.0f}, swing "
              f"{swing(r, 'area')[0] / base:.2f} of passive, "
              f"|NC|/C {top_nc(r)[0]:.2f}")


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
    hs = np.array([13.5, 40, 60, 65, 68, 70, 72, 74, 76, 77,
                   80, 85, 90, 100, 115, 130])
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
def case6():
    """The fitted model against the targets of fit.py."""
    base = {34: fit.passive_swing(34.0)}
    with ProcessPoolExecutor() as pool:
        res = list(pool.map(fit.run,
                            fit.jobs(P0, MODES["passive"])))
    a = res[0]
    print(f"CASE6 4 mm segment, active: swing "
          f"{a['swing'] / base[34]:.2f} x passive, phase "
          f"{a['phase']:.0f}, early widening {a['early']:.2f}, "
          f"narrowest at {a['t_min']:.0f} ms, NC open "
          f"{a['open']:.0f} ms")
    ratios = [s["swing"] / base[34] for s in res[1:-3]]
    print(f"CASE6 swing over P_dia-P_half {fit.SWEEP}: "
          f"{np.round(ratios, 2)}")
    print(f"CASE6 blood loss phase at 20, 13, 8 mmHg: "
          f"{[round(s['phase']) for s in res[-3:]]}")
    print(f"CASE6 cost {fit.cost(res, base):.2f}")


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
    case6()
