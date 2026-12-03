"""Action potential propagation along a Hodgkin-Huxley axon (cable equation)
   C dV/dt = (a / 2Ra) d2V/dx2 - I_ion + I_stim
Solver: Strang operator splitting
   - reaction (HH ionic currents + gates): RK4 per node, half step each side
   - diffusion: Crank-Nicolson (implicit, 2nd order), tridiagonal solve, sealed ends
Units: mV, ms, cm, mS/cm^2, uA/cm^2, uF/cm^2, kOhm*cm
"""
import numpy as np
from scipy.linalg import solve_banded
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

Cm, gNa, gK, gL = 1.0, 120.0, 36.0, 0.3
ENa, EK, EL = 50.0, -77.0, -54.387
a_rad, Ra = 0.0238, 0.0354          # squid giant axon: radius 238 um, Ra 35.4 ohm*cm
D = a_rad / (2 * Ra * Cm)           # cm^2/ms

L, T = 6.0, 10.0                    # cm, ms
dx, dt = 0.01, 0.01
N, nt = int(round(L / dx)) + 1, int(round(T / dt))
x = np.linspace(0, L, N)

def am(V): return np.where(np.abs(V+40)<1e-6, 1.0, 0.1*(V+40)/(1-np.exp(-(V+40)/10)+1e-300))
def bm(V): return 4*np.exp(-(V+65)/18)
def ah(V): return 0.07*np.exp(-(V+65)/20)
def bh(V): return 1/(1+np.exp(-(V+35)/10))
def an(V): return np.where(np.abs(V+55)<1e-6, 0.1, 0.01*(V+55)/(1-np.exp(-(V+55)/10)+1e-300))
def bn(V): return 0.125*np.exp(-(V+65)/80)

def stim(t):
    s = np.zeros(N)
    if t <= 1.0: s[x <= 0.2] = 300.0     # uA/cm^2, 1 ms pulse at the left end
    return s

def f(t, Y):
    V, m, h, n = Y
    I = gNa*m**3*h*(V-ENa) + gK*n**4*(V-EK) + gL*(V-EL)
    return np.array([(stim(t) - I)/Cm, am(V)*(1-m)-bm(V)*m,
                     ah(V)*(1-h)-bh(V)*h, an(V)*(1-n)-bn(V)*n])

def rk4(t, Y, h_):
    k1 = f(t, Y); k2 = f(t+h_/2, Y+h_/2*k1)
    k3 = f(t+h_/2, Y+h_/2*k2); k4 = f(t+h_, Y+h_*k3)
    return Y + h_/6*(k1+2*k2+2*k3+k4)

# Crank-Nicolson matrices: (I - r/2 A) V^{n+1} = (I + r/2 A) V^n, A = 1D Laplacian, Neumann ends
r = D*dt/dx**2
ab = np.zeros((3, N))
ab[0, 1:] = -r/2; ab[1, :] = 1 + r; ab[2, :-1] = -r/2
ab[0, 1] = -r      # ghost-node reflection at x=0
ab[2, N-2] = -r    # and at x=L

def cn_step(V):
    rhs = np.empty(N)
    rhs[1:-1] = V[1:-1] + r/2*(V[2:] - 2*V[1:-1] + V[:-2])
    rhs[0]  = V[0]  + r*(V[1]  - V[0])
    rhs[-1] = V[-1] + r*(V[-2] - V[-1])
    return solve_banded((1, 1), ab, rhs)

V0 = -65.0
Y = np.array([np.full(N, V0), np.full(N, am(V0)/(am(V0)+bm(V0))),
              np.full(N, ah(V0)/(ah(V0)+bh(V0))), np.full(N, an(V0)/(an(V0)+bn(V0)))])

save_every = 5
snaps_t, snaps = [], []
for k in range(nt):
    t = k*dt
    Y = rk4(t, Y, dt/2)
    Y[0] = cn_step(Y[0])
    Y = rk4(t+dt/2, Y, dt/2)
    if k % save_every == 0:
        snaps_t.append(t+dt); snaps.append(Y[0].copy())
snaps_t = np.array(snaps_t); U = np.array(snaps)

# Conduction velocity from threshold-crossing (0 mV) times at two sites
def cross(i):
    idx = np.where(U[:, i] > 0)[0]
    if len(idx) == 0: return np.nan
    j = idx[0]; v0, v1 = U[j-1, i], U[j, i]
    return snaps_t[j-1] + (0 - v0)/(v1 - v0)*(snaps_t[j]-snaps_t[j-1])
i1, i2 = int(1.5/dx), int(4.5/dx)
vel = (x[i2]-x[i1])/(cross(i2)-cross(i1))   # cm/ms = 10 m/s
print(f"D={D:.4f} cm^2/ms, r={r:.3f}, grid {N}x{nt}")
print(f"peak V={U.max():.1f} mV; velocity={vel:.3f} cm/ms = {vel*10:.1f} m/s")

fig = plt.figure(figsize=(11, 11))
ax = fig.add_subplot(3, 1, 1)
im = ax.imshow(U.T, origin="lower", aspect="auto", cmap="inferno",
               extent=[0, snaps_t[-1], 0, L], vmin=-80, vmax=50)
ax.set_xlabel("Time (ms)"); ax.set_ylabel("Position (cm)")
ax.set_title("Action potential propagating along HH axon (V in mV)")
plt.colorbar(im, ax=ax)
ax = fig.add_subplot(3, 1, 2)
for xp in (0.5, 1.5, 3.0, 4.5, 5.5):
    ax.plot(snaps_t, U[:, int(round(xp/dx))], label=f"x = {xp} cm")
ax.set_xlabel("Time (ms)"); ax.set_ylabel("V (mV)"); ax.legend(loc="upper right"); ax.grid(alpha=.3)
ax.set_title(f"Voltage vs time at several positions (velocity ~ {vel*10:.1f} m/s)")
ax = fig.add_subplot(3, 1, 3)
for tp in (1, 2, 3, 4, 5):
    ax.plot(x, U[np.argmin(abs(snaps_t-tp))], label=f"t = {tp} ms")
ax.set_xlabel("Position (cm)"); ax.set_ylabel("V (mV)"); ax.legend(loc="upper right"); ax.grid(alpha=.3)
ax.set_title("Spatial snapshots")
plt.tight_layout(); plt.savefig("hh_propagation.png", dpi=140)
