"""
Project 4: Convergence Experiment
Compare Forward Euler vs. RK2 (Heun) vs. RK4 on the 1D RTE slab.
Expected convergence orders: 1, 2, 4 — error halves/quarters/sixteens each time N doubles.

Physics: dI/dtau = S - I,  exact solution I(tau0) = I0*exp(-tau0) + S*(1-exp(-tau0))
"""
import numpy as np
import matplotlib.pyplot as plt
import os

os.makedirs("outputs", exist_ok=True)

TAU_TOTAL = 2.0
S = 1.0
I0 = 0.5

I_EXACT = I0 * np.exp(-TAU_TOTAL) + S * (1 - np.exp(-TAU_TOTAL))


def f(I):
    return S - I


def euler(N):
    dtau = TAU_TOTAL / N
    I = I0
    for _ in range(N):
        I = I + dtau * f(I)
    return I


def heun(N):
    dtau = TAU_TOTAL / N
    I = I0
    for _ in range(N):
        k1 = f(I)
        k2 = f(I + dtau * k1)
        I = I + dtau * (k1 + k2) / 2
    return I


def rk4(N):
    dtau = TAU_TOTAL / N
    I = I0
    for _ in range(N):
        k1 = f(I)
        k2 = f(I + dtau * k1 / 2)
        k3 = f(I + dtau * k2 / 2)
        k4 = f(I + dtau * k3)
        I = I + dtau * (k1 + 2 * k2 + 2 * k3 + k4) / 6
    return I


Ns = [10, 20, 40, 80, 160, 320, 640]
methods = [("Euler (order 1)", euler, "o-"), ("Heun/RK2 (order 2)", heun, "s-"), ("RK4 (order 4)", rk4, "^-")]

print(f"{'N':>6}  {'Euler error':>14}  {'Heun error':>14}  {'RK4 error':>14}")
errors = {name: [] for name, _, _ in methods}
for N in Ns:
    row = [N]
    for name, fn, _ in methods:
        err = abs(fn(N) - I_EXACT)
        errors[name].append(err)
        row.append(err)
    print(f"{row[0]:>6}  {row[1]:>14.2e}  {row[2]:>14.2e}  {row[3]:>14.2e}")

# Measure slopes from last two decades
def slope(name):
    errs = [e for e in errors[name] if e > 1e-14]  # ignore machine epsilon floor
    if len(errs) < 2:
        return float("nan")
    return np.polyfit(np.log(Ns[: len(errs)]), np.log(errs), 1)[0]

for name, _, _ in methods:
    s = slope(name)
    print(f"  {name}: measured slope ≈ {s:.2f}")

fig, ax = plt.subplots(figsize=(7, 5))
for name, _, fmt in methods:
    ax.loglog(Ns, errors[name], fmt, label=name, linewidth=1.5, markersize=6)

# Reference lines
ref_N = np.array([Ns[0], Ns[-1]])
ax.loglog(ref_N, 0.3 * (ref_N[0] / ref_N) ** 1, "k:", linewidth=1, alpha=0.5, label="O(1) slope")
ax.loglog(ref_N, 0.03 * (ref_N[0] / ref_N) ** 2, "k--", linewidth=1, alpha=0.5, label="O(2) slope")
ax.loglog(ref_N, 0.001 * (ref_N[0] / ref_N) ** 4, "k-.", linewidth=1, alpha=0.5, label="O(4) slope")

ax.set_xlabel("Number of steps N")
ax.set_ylabel("Absolute error")
ax.set_title("Convergence: Euler vs. Heun vs. RK4 on 1D RTE slab")
ax.legend(fontsize=9)
plt.tight_layout()
plt.savefig("outputs/project4_convergence.png", dpi=150)
print("\nSaved: outputs/project4_convergence.png")
print(f"Exact answer: I({TAU_TOTAL}) = {I_EXACT:.10f}")
