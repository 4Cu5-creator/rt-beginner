"""
Project 3: Ionization Front — Strömgren Radius
Balance UV photon emission rate against recombinations to find
the equilibrium radius of an HII region (Strömgren sphere).

r_S = (3 * N_dot / (4*pi * n_H^2 * alpha_B))^(1/3)

Also shows the time-dependent I-front expansion toward r_S.
"""
import numpy as np
import matplotlib.pyplot as plt
import os

os.makedirs("outputs", exist_ok=True)

# --- Basic Strömgren radius ---
N_dot = 1e49        # photons/s (massive O star)
n_H = 100.0         # cm^-3 (dense cloud)
alpha_B = 2.6e-13   # cm^3/s (case-B recombination at T=1e4 K)
pc = 3.086e18       # 1 parsec in cm

r_S = (3 * N_dot / (4 * np.pi * n_H**2 * alpha_B)) ** (1 / 3)
print(f"Strömgren radius: {r_S:.3e} cm = {r_S/pc:.3f} pc")
print(f"  (for N_dot={N_dot:.0e} ph/s, n_H={n_H:.0f} cm^-3)")

# --- r_S vs n_H (power law: r_S ~ n_H^{-2/3}) ---
n_arr = np.logspace(0, 4, 200)  # 1 to 10^4 cm^-3
r_arr = (3 * N_dot / (4 * np.pi * n_arr**2 * alpha_B)) ** (1 / 3) / pc

fig, axes = plt.subplots(1, 2, figsize=(12, 4))

ax = axes[0]
ax.loglog(n_arr, r_arr, "b-", linewidth=2)
ax.axvline(n_H, color="red", linestyle="--", label=f"n_H={n_H:.0f} cm⁻³")
ax.axhline(r_S / pc, color="green", linestyle="--", label=f"r_S={r_S/pc:.3f} pc")
ax.set_xlabel(r"$n_H$ (cm$^{-3}$)")
ax.set_ylabel(r"$r_S$ (pc)")
ax.set_title(r"Strömgren radius vs. density  ($\propto n_H^{-2/3}$)")
ax.legend()

# --- I-front time-dependent expansion ---
# Ionized volume grows as: dV/dt = N_dot/n_H - alpha_B * n_H * V
# => r(t) = r_S * (1 - exp(-t/t_rec))^{1/3}
# where t_rec = 1 / (alpha_B * n_H) is the recombination timescale

t_rec = 1.0 / (alpha_B * n_H)
t_rec_yr = t_rec / (3.156e7)
print(f"Recombination timescale: t_rec = {t_rec:.3e} s = {t_rec_yr:.1f} yr")

t_norm = np.linspace(0, 5, 400)  # in units of t_rec
r_norm = (1 - np.exp(-t_norm)) ** (1 / 3)

ax2 = axes[1]
ax2.plot(t_norm, r_norm, "b-", linewidth=2)
ax2.axhline(1.0, color="gray", linestyle=":", label=r"$r_S$ (equilibrium)")
ax2.axvline(1.0, color="red", linestyle="--", label=r"$t = t_{rec}$")
ax2.set_xlabel(r"$t / t_{rec}$")
ax2.set_ylabel(r"$r_I / r_S$")
ax2.set_title(r"I-front expansion: $r_I(t) = r_S\,(1 - e^{-t/t_{rec}})^{1/3}$")
ax2.legend()
ax2.set_xlim(0, 5)
ax2.set_ylim(0, 1.1)

plt.tight_layout()
plt.savefig("outputs/project3_stromgren.png", dpi=150)
print("Saved: outputs/project3_stromgren.png")
print("The I-front reaches ~86% of r_S after one recombination time.")
