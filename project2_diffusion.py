"""
Project 2: Diffusion-like Radiation Transport
Solve the 1D diffusion equation for radiation energy density:
    dE_r/dt = D * d²E_r/dx²
where D = c / (3 * alpha) is the diffusion coefficient.

Uses explicit (FTCS) scheme — stable only when dt <= dx^2 / (2D).
"""
import numpy as np
import matplotlib.pyplot as plt
import os

os.makedirs("outputs", exist_ok=True)

N = 100
L = 1.0
dx = L / N
x = np.linspace(dx / 2, L - dx / 2, N)

c = 3e10       # speed of light (cm/s)
alpha = 10.0   # opacity (cm^-1)
D = c / (3 * alpha)

# CFL-stable timestep for diffusion: dt <= dx^2 / (2D)
dt = 0.4 * dx**2 / D
print(f"D = {D:.3e} cm^2/s,  dt = {dt:.3e} s,  CFL ratio = {D*dt/dx**2:.3f}")

E = np.exp(-((x - 0.5) ** 2) / 0.005)  # Gaussian pulse at center
E_initial = E.copy()

snapshots = []
snapshot_times = [0, 50, 100, 200]
step = 0
for target in snapshot_times:
    while step < target:
        E_new = E.copy()
        E_new[1:-1] = E[1:-1] + D * dt / dx**2 * (E[2:] - 2 * E[1:-1] + E[:-2])
        E_new[0] = E_new[1]    # outflow BC
        E_new[-1] = E_new[-2]
        E = E_new
        step += 1
    snapshots.append((step, E.copy()))

fig, axes = plt.subplots(1, 2, figsize=(13, 4))

ax = axes[0]
ax.plot(x, E_initial, "k-", label="t=0 (initial)", linewidth=1.5)
colors = ["#1f77b4", "#ff7f0e", "#2ca02c"]
for color, (s, snap) in zip(colors, snapshots[1:]):
    ax.plot(x, snap, color=color, label=f"step {s}", linewidth=1.5)
ax.set_xlabel("x (cm)")
ax.set_ylabel(r"Radiation energy density $E_r$")
ax.set_title("Diffusion of a radiation pulse (stable dt)")
ax.legend()
ax.set_xlim(0, L)

# Show what CFL violation looks like
E_bad = np.exp(-((x - 0.5) ** 2) / 0.005)
dt_bad = 3.0 * dx**2 / D  # 7.5x too large
blew_up = False
for _ in range(10):
    E_new_bad = E_bad.copy()
    E_new_bad[1:-1] = E_bad[1:-1] + D * dt_bad / dx**2 * (E_bad[2:] - 2 * E_bad[1:-1] + E_bad[:-2])
    E_new_bad[0] = E_new_bad[1]
    E_new_bad[-1] = E_new_bad[-2]
    E_bad = E_new_bad
    if np.any(np.abs(E_bad) > 1e10):
        blew_up = True
        break

ax2 = axes[1]
ax2.plot(x, E_initial, "k-", label="t=0", linewidth=1.5)
if blew_up:
    ax2.set_title("CFL violation: solution blows up!")
    ax2.text(0.5, 0.5, "UNSTABLE\n(dt too large)", transform=ax2.transAxes,
             ha="center", va="center", fontsize=16, color="red")
else:
    ax2.plot(x, E_bad, "r-", label="unstable step", linewidth=1.5)
    ax2.set_title("CFL violation (dt x7.5 too large)")
ax2.set_xlabel("x (cm)")
ax2.set_ylabel(r"$E_r$")
ax2.legend()

plt.tight_layout()
plt.savefig("outputs/project2_diffusion.png", dpi=150)
print("Saved: outputs/project2_diffusion.png")
print(f"Final pulse peak (step 200): {snapshots[-1][1].max():.4f} (started at 1.0, spreading outward)")
