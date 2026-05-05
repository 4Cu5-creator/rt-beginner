"""
Project 1: 1D Absorption/Emission Slab
Solve the steady-state RTE through a uniform slab and compare
numerical (step-through) vs analytic solutions.

Physics: dI/dtau = S - I
Exact solution: I(tau0) = I0 * exp(-tau0) + S * (1 - exp(-tau0))
"""
import numpy as np
import matplotlib.pyplot as plt
import os

os.makedirs("outputs", exist_ok=True)

N = 200
tau_total = 3.0
S = 1.0
I0 = 0.0

dtau = tau_total / N
tau = np.linspace(0, tau_total, N)

# Numerical: march through each cell with the exact-exponential step
I_num = np.zeros(N)
I_num[0] = I0
for i in range(1, N):
    I_num[i] = I_num[i-1] * np.exp(-dtau) + S * (1 - np.exp(-dtau))

# Analytic
I_ana = I0 * np.exp(-tau) + S * (1 - np.exp(-tau))

fig, axes = plt.subplots(1, 2, figsize=(12, 4))

ax = axes[0]
ax.plot(tau, I_ana, "k-", label="Analytic", linewidth=2)
ax.plot(tau, I_num, "r--", label="Numerical", linewidth=2)
ax.axhline(S, color="gray", linestyle=":", label=f"Source function S={S}")
ax.set_xlabel(r"Optical depth $\tau$")
ax.set_ylabel(r"Intensity $I$")
ax.set_title("1D RT through a uniform slab")
ax.legend()
ax.set_xlim(0, tau_total)

# Extension: spatially varying source S(tau) = tau (heated slab)
# Analytic: I(tau0) = I0 * exp(-tau0) + integral_0^tau0 tau' * exp(-(tau0 - tau')) dtau'
# = I0*exp(-tau0) + tau0 - 1 + exp(-tau0)
tau0 = tau_total
S_varying_analytic = I0 * np.exp(-tau) + tau - 1 + np.exp(-tau)  # full analytic

# Numerical with S(tau') = tau'
I_var = np.zeros(N)
I_var[0] = I0
tau_arr = np.linspace(0, tau_total, N)
for i in range(1, N):
    S_local = tau_arr[i - 1]  # S at the cell we're leaving
    I_var[i] = I_var[i - 1] * np.exp(-dtau) + S_local * (1 - np.exp(-dtau))

ax2 = axes[1]
ax2.plot(tau_arr, S_varying_analytic, "k-", label="Analytic S(τ)=τ", linewidth=2)
ax2.plot(tau_arr, I_var, "b--", label="Numerical S(τ)=τ", linewidth=2)
ax2.set_xlabel(r"Optical depth $\tau$")
ax2.set_ylabel(r"Intensity $I$")
ax2.set_title("Varying source function S(τ) = τ")
ax2.legend()
ax2.set_xlim(0, tau_total)

plt.tight_layout()
plt.savefig("outputs/project1_slab.png", dpi=150)
print("Saved: outputs/project1_slab.png")
print(f"At tau={tau_total:.1f}: I_num={I_num[-1]:.6f}, I_ana={I_ana[-1]:.6f}, error={abs(I_num[-1]-I_ana[-1]):.2e}")
print(f"Note: as tau->large, I -> S = {S}  (optically thick limit)")
