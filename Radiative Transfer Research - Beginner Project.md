# Radiative Transfer Research - Beginner Project

Source repository: [4Cu5-creator/rt-beginner](https://github.com/4Cu5-creator/rt-beginner)

This document explains the five beginner radiative-transfer projects in the repository: what equation or mathematical object each project studies, how the script solves or demonstrates it, and why it matters for building intuition toward radiation transport simulations.

## Repository Overview

The repository contains five self-contained Python scripts:

| Project | Script | Main idea |
| --- | --- | --- |
| 1 | [`project1_slab.py`](https://github.com/4Cu5-creator/rt-beginner/blob/main/project1_slab.py) | Steady radiative transfer through a 1D slab |
| 2 | [`project2_diffusion.py`](https://github.com/4Cu5-creator/rt-beginner/blob/main/project2_diffusion.py) | Diffusion of radiation energy density |
| 3 | [`project3_stromgren.py`](https://github.com/4Cu5-creator/rt-beginner/blob/main/project3_stromgren.py) | Stromgren radius and ionization-front growth |
| 4 | [`project4_convergence.py`](https://github.com/4Cu5-creator/rt-beginner/blob/main/project4_convergence.py) | Numerical convergence of ODE integrators |
| 5 | [`project5_healpix.py`](https://github.com/4Cu5-creator/rt-beginner/blob/main/project5_healpix.py) | HEALPix angular pixelization and ray directions |

Setup and run instructions are in the repository [`README.md`](https://github.com/4Cu5-creator/rt-beginner/blob/main/README.md).

---

## Project 1: 1D Absorption/Emission Slab

Source: [`project1_slab.py`](https://github.com/4Cu5-creator/rt-beginner/blob/main/project1_slab.py)

### What Equation Is It Solving?

This project solves the steady, one-dimensional radiative transfer equation written in optical-depth form:

```text
dI/dtau = S - I
```

Here:

- `I` is the radiation intensity.
- `tau` is optical depth.
- `S` is the source function.

For a uniform source function, the analytic solution is:

```text
I(tau) = I0 exp(-tau) + S (1 - exp(-tau))
```

The script also includes a varying-source extension:

```text
S(tau) = tau
```

For that case, the analytic expression used in the script is:

```text
I(tau) = I0 exp(-tau) + tau - 1 + exp(-tau)
```

### How Does It Solve It?

For the constant-source slab, the script marches across the slab in small optical-depth steps. Instead of using a first-order Euler update, each cell uses the exact exponential update:

```text
I_next = I_previous exp(-dtau) + S (1 - exp(-dtau))
```

This update matches the analytic form for constant `S`, so the numerical and analytic curves should lie almost exactly on top of each other.

For the varying-source example, the code approximates `S(tau)` locally in each step, using the source value from the cell being left.

### Why Does It Matter?

This is the simplest setting where the central behavior of radiative transfer becomes visible:

- In optically thin material, radiation can pass through with little change.
- In optically thick material, the intensity forgets the initial incoming value and approaches the local source function.
- This approach to `I -> S` is the thermalization limit.

This project builds intuition for absorption, emission, optical depth, and the meaning of the source function before adding geometry, time dependence, or multidimensional transport.

---

## Project 2: Diffusion-like Radiation Transport

Source: [`project2_diffusion.py`](https://github.com/4Cu5-creator/rt-beginner/blob/main/project2_diffusion.py)

### What Equation Is It Solving?

This project solves the one-dimensional diffusion equation for radiation energy density:

```text
dE_r/dt = D d^2E_r/dx^2
```

The diffusion coefficient is:

```text
D = c / (3 alpha)
```

Here:

- `E_r` is radiation energy density.
- `D` is the diffusion coefficient.
- `c` is the speed of light.
- `alpha` is opacity.

### How Does It Solve It?

The script uses an explicit FTCS scheme: forward time, centered space.

For interior cells, the update is:

```text
E_i_new = E_i + (D dt / dx^2) (E_{i+1} - 2E_i + E_{i-1})
```

The initial condition is a Gaussian pulse centered in the domain. As the simulation advances, the pulse spreads outward and its peak decreases.

The boundary condition is an outflow-style copy:

```text
E_0 = E_1
E_last = E_second_last
```

The script also intentionally runs an unstable case with too-large `dt`. For explicit diffusion, the stability condition is:

```text
dt <= dx^2 / (2D)
```

When that condition is violated, the solution grows unphysically and can blow up.

### Why Does It Matter?

Radiation behaves like diffusion in optically thick regimes, where photons scatter or are absorbed/re-emitted many times before escaping. This project shows two crucial numerical lessons:

- Diffusion smooths sharp radiation-energy features over time.
- Explicit diffusion solvers have strict timestep limits.

The CFL stability demonstration is especially important because a physically correct equation can still produce nonsense if the numerical method is unstable.

---

## Project 3: Stromgren Radius and Ionization Front Expansion

Source: [`project3_stromgren.py`](https://github.com/4Cu5-creator/rt-beginner/blob/main/project3_stromgren.py)

### What Equation Is It Solving?

This project models the equilibrium size of an ionized hydrogen region around a source of ionizing photons.

The equilibrium Stromgren radius comes from balancing ionizing photon production against recombinations:

```text
r_S = (3 N_dot / (4 pi n_H^2 alpha_B))^(1/3)
```

Here:

- `N_dot` is the ionizing photon emission rate.
- `n_H` is the hydrogen number density.
- `alpha_B` is the case-B recombination coefficient.
- `r_S` is the equilibrium Stromgren radius.

The script also shows the time-dependent ionization-front radius:

```text
r_I(t) = r_S (1 - exp(-t / t_rec))^(1/3)
```

where the recombination time is:

```text
t_rec = 1 / (alpha_B n_H)
```

### How Does It Solve It?

The first part directly evaluates the analytic expression for `r_S` using fixed physical parameters:

```text
N_dot = 1e49 photons/s
n_H = 100 cm^-3
alpha_B = 2.6e-13 cm^3/s
```

It then varies `n_H` over a logarithmic range to show the scaling:

```text
r_S proportional to n_H^(-2/3)
```

The second part uses the analytic time-dependent solution for ionization-front expansion. Instead of running a full radiation-hydrodynamics simulation, it plots `r_I / r_S` as a function of `t / t_rec`.

### Why Does It Matter?

The Stromgren sphere is a classic radiative-transfer benchmark because it connects radiation, ionization, and recombination in one simple model.

It shows:

- More ionizing photons make a larger ionized region.
- Denser gas produces more recombinations and shrinks the ionized region.
- The ionization front approaches equilibrium over a recombination timescale.

This project prepares the reader for comparing simple analytic expectations against full simulation tests, such as an Enzo Stromgren sphere test.

---

## Project 4: Numerical Convergence on the Slab Equation

Source: [`project4_convergence.py`](https://github.com/4Cu5-creator/rt-beginner/blob/main/project4_convergence.py)

### What Equation Is It Solving?

This project returns to the same slab equation from Project 1:

```text
dI/dtau = S - I
```

with exact solution:

```text
I(tau0) = I0 exp(-tau0) + S (1 - exp(-tau0))
```

The purpose is different from Project 1. Instead of demonstrating the physics of slab transfer, this project tests how numerical integration error decreases as the number of steps increases.

### How Does It Solve It?

The script integrates the ODE from `tau = 0` to `tau = 2` using three methods:

- Forward Euler, expected first-order convergence.
- Heun/RK2, expected second-order convergence.
- RK4, expected fourth-order convergence.

For each method, it computes the final intensity and compares it to the analytic answer. It repeats the experiment for:

```text
N = 10, 20, 40, 80, 160, 320, 640
```

The error is:

```text
absolute error = |I_numeric - I_exact|
```

The script then plots error versus step count on a log-log plot. The expected slopes are approximately:

```text
Euler: -1
Heun/RK2: -2
RK4: -4
```

### Why Does It Matter?

Radiative-transfer simulations often require solving coupled differential equations. This project teaches how to verify that a numerical method behaves as expected.

The main lesson is that convergence order is measurable:

- Doubling the number of steps should roughly halve Euler error.
- Doubling the number of steps should reduce RK2 error by about a factor of four.
- Doubling the number of steps should reduce RK4 error by about a factor of sixteen.

This is a core testing habit for scientific computing: compare against a known solution, refine the resolution, and verify that the error falls at the expected rate.

---

## Project 5: HEALPix Sky Pixelization and Ray Directions

Source: [`project5_healpix.py`](https://github.com/4Cu5-creator/rt-beginner/blob/main/project5_healpix.py)

### What Mathematical Object Is It Demonstrating?

This project demonstrates HEALPix, an equal-area pixelization of the sphere. It is not solving a differential equation. Instead, it shows how angular directions can be discretized for ray tracing.

The key relation is:

```text
Npix = 12 NSIDE^2
```

Each pixel covers equal solid angle:

```text
Delta Omega = 4 pi / Npix
```

For `NSIDE = 1`, there are:

```text
Npix = 12
```

base pixels, which correspond to 12 coarse ray directions.

### How Does It Work?

The script uses `healpy` to demonstrate several HEALPix operations:

- `nside2npix(NSIDE)` computes the number of pixels.
- `query_disc(...)` finds pixels inside a cone around a chosen direction.
- `pix2ang(...)` converts pixel indices into angular coordinates.
- The angular coordinates are converted into Cartesian unit vectors.
- `ring2nest(...)` compares RING and NESTED index orderings.

It also visualizes how increasing `NSIDE` improves angular resolution. Larger `NSIDE` means more pixels, smaller solid angle per pixel, and finer ray direction sampling.

### Why Does It Matter?

Radiative transfer is directional. In ray-tracing methods, radiation must be sent through space along angular directions. HEALPix is useful because it divides the sphere into equal-area angular bins, avoiding severe over- or under-weighting of different sky regions.

This matters for adaptive ray tracing methods such as Moray-style transport because:

- Rays need directions that cover the full `4 pi` steradians.
- Equal-area angular bins make photon or energy distribution more uniform.
- Refining `NSIDE` naturally increases angular resolution.
- A parent ray can split into child rays in a structured way.

This project connects geometry and numerical transport: before solving radiation propagation, one must decide how the sky is sampled.

---

## How These Projects Fit Together

Together, the five projects form a beginner path through radiative-transfer thinking:

1. Project 1 introduces absorption, emission, optical depth, and thermalization.
2. Project 2 shows the diffusion limit and the importance of timestep stability.
3. Project 3 connects ionizing radiation to gas chemistry through recombination balance.
4. Project 4 teaches convergence testing against analytic solutions.
5. Project 5 introduces angular discretization for ray tracing.

The shared theme is that radiative transfer is both physical and numerical. The physics determines the equation; the numerical method determines whether the computer solution is trustworthy.

## Verification Checklist

- Project 1 is represented and explains the slab RTE, analytic solution, exact exponential stepping, thermalization, and `S(tau)=tau` extension.
- Project 2 is represented and explains the diffusion equation, `D = c / (3 alpha)`, FTCS, outflow boundaries, Gaussian spreading, and CFL instability.
- Project 3 is represented and explains Stromgren balance, `r_S`, density scaling, recombination time, and ionization-front growth.
- Project 4 is represented and explains Euler, Heun/RK2, RK4, analytic comparison, and expected convergence orders.
- Project 5 is represented and explains HEALPix, `Npix = 12 NSIDE^2`, cone queries, ray directions, ordering schemes, and relevance to ray tracing.

