import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# Hodgkin-Huxley squid axon parameters (modern convention, rest ~ -65 mV)
C_m = 1.0                      # uF/cm^2
g_Na, g_K, g_L = 120.0, 36.0, 0.3   # mS/cm^2
E_Na, E_K, E_L = 50.0, -77.0, -54.387  # mV

def a_m(V): return 1.0 if abs(V+40)<1e-7 else 0.1*(V+40)/(1-np.exp(-(V+40)/10))
def b_m(V): return 4.0*np.exp(-(V+65)/18)
def a_h(V): return 0.07*np.exp(-(V+65)/20)
def b_h(V): return 1.0/(1+np.exp(-(V+35)/10))
def a_n(V): return 0.1 if abs(V+55)<1e-7 else 0.01*(V+55)/(1-np.exp(-(V+55)/10))
def b_n(V): return 0.125*np.exp(-(V+65)/80)

def I_ext(t):
    return 10.0 if 5.0 <= t <= 8.0 else 0.0   # uA/cm^2 current pulse

def deriv(t, y):
    V, m, h, n = y
    I_Na = g_Na * m**3 * h * (V - E_Na)
    I_K  = g_K * n**4 * (V - E_K)
    I_L  = g_L * (V - E_L)
    dV = (I_ext(t) - I_Na - I_K - I_L) / C_m
    dm = a_m(V)*(1-m) - b_m(V)*m
    dh = a_h(V)*(1-h) - b_h(V)*h
    dn = a_n(V)*(1-n) - b_n(V)*n
    return np.array([dV, dm, dh, dn])

def rk4(t, y, dt):
    k1 = deriv(t, y)
    k2 = deriv(t+dt/2, y+dt/2*k1)
    k3 = deriv(t+dt/2, y+dt/2*k2)
    k4 = deriv(t+dt, y+dt*k3)
    return y + dt/6*(k1+2*k2+2*k3+k4)

def simulate(t_end=40.0, dt_min=0.005, dt_max=0.2, dv_target=0.5):
    """Adaptive step: dt chosen so |dV/dt|*dt ~ dv_target mV (small steps on steep slopes)."""
    V0 = -65.0
    y = np.array([V0, a_m(V0)/(a_m(V0)+b_m(V0)),
                  a_h(V0)/(a_h(V0)+b_h(V0)),
                  a_n(V0)/(a_n(V0)+b_n(V0))])
    t, dt = 0.0, dt_max
    ts, Vs, dts = [t], [y[0]], [dt]
    while t < t_end:
        slope = abs(deriv(t, y)[0])
        dt = float(np.clip(dv_target/(slope+1e-12), dt_min, dt_max))
        # do not step over the stimulus edges
        for edge in (5.0, 8.0):
            if t < edge < t+dt: dt = edge - t + 1e-9
        y = rk4(t, y, dt)
        t += dt
        ts.append(t); Vs.append(y[0]); dts.append(dt)
    return np.array(ts), np.array(Vs), np.array(dts)

if __name__ == "__main__":
    t, V, dts = simulate()
    print(f"steps: {len(t)}, dt range: {dts.min():.4f}-{dts.max():.4f} ms, peak V: {V.max():.1f} mV")
    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(10, 7), sharex=True,
                                   gridspec_kw={"height_ratios": [3, 1]})
    ax1.plot(t, V, "b-", lw=1.8)
    ax1.plot(t, V, "r.", ms=3, alpha=0.5)
    ax1.axvspan(5, 8, color="orange", alpha=0.2, label="Stimulus 10 uA/cm^2")
    ax1.set_ylabel("Membrane voltage (mV)")
    ax1.set_title("Hodgkin-Huxley action potential (adaptive RK4 step)")
    ax1.legend(); ax1.grid(alpha=0.3)
    ax2.plot(t, dts, "g-")
    ax2.set_ylabel("dt (ms)"); ax2.set_xlabel("Time (ms)"); ax2.grid(alpha=0.3)
    plt.tight_layout()
    plt.savefig("hodgkin_huxley_graph.png", dpi=150)
