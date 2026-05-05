# Radiative Transfer — Beginner Projects

Five self-contained Python scripts that build intuition for radiative transfer physics and numerics, running entirely on your local machine (no cluster needed).

Based on [radiative-transfer-research-start.md](../radiative-transfer-research-start.md).

## Setup

```bash
pip install numpy matplotlib healpy
```

## Projects

| Script | Topic | What to observe |
|---|---|---|
| `project1_slab.py` | RTE through a 1D slab | At high τ, intensity saturates to S (thermalization) |
| `project2_diffusion.py` | Radiation diffusion (FTCS) | Gaussian pulse spreads; CFL violation causes blow-up |
| `project3_stromgren.py` | Strömgren radius | r_S ∝ n_H^{-2/3}; I-front exponentially approaches r_S |
| `project4_convergence.py` | Euler vs. RK2 vs. RK4 | Measured slopes ≈ 1, 2, 4 on log-log error plot |
| `project5_healpix.py` | HEALPix ray directions | 12 base rays (NSIDE=1) tile the full 4π steradians |

## Run

```bash
python project1_slab.py
python project2_diffusion.py
python project3_stromgren.py
python project4_convergence.py
python project5_healpix.py
```

Output PNGs are saved to `outputs/`.

## Next steps

1. Run the **Strömgren sphere test** in Enzo (RT7 in the test suite) and compare to `project3_stromgren.py`
2. Load the Enzo output with `yt` and slice the HII fraction
3. Extend Project 5 to NSIDE=2 and verify each base pixel splits into 4 sub-rays
