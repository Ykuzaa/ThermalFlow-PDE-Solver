<p align="center">
  <img src="assets/logo.png" alt="Project logo" width="180">
</p>

# ThermalFlow-FVM

Numerical simulation of steady-state heat transfer in a fluid heater using Finite Volume Method.

## Overview

This project solves a 2D coupled heat conduction-convection problem in a multi-domain system:
- Metal solid with Joule heating
- Fluid channel with laminar flow
- Energy transfer through diffusion and convection

## Quick Start

```python
import Lib_sol_stat as lib
import matplotlib.pyplot as plt

# Solve the problem
T = lib.solve_eqT(L=1.0, Hs=0.025, Hf=0.01, I=100, J=100,
                  ks=16.0, kf=0.6, rhof=1000, cf=4180,
                  umax=0.001, f=100000, xl=0.1, xr=0.9,
                  yd=-0.02, yu=-0.005, Te=300)

# Visualize
T2d = lib.convert_u1d2d(T, 100, 100)
plt.contourf(T2d, levels=50, cmap='hot')
plt.colorbar(label='Temperature (K)')
plt.show()
```

## Method

- **Discretization**: Finite Volume Method on structured grid
- **Scheme**: Upwind for advection, harmonic mean at interfaces
- **Solver**: Sparse matrix (scipy.sparse.linalg)

## Key Results

| Parameter | Effect |
|-----------|--------|
| Flow velocity | ↑ velocity → ↓ exit temperature |
| Channel gap | ↓ gap → ↑ efficiency |
| Fluid density | ↑ density → ↓ temperature rise |

Energy balance error: **< 4%**

## Files

- `main_sol_stat.py` - Main analysis script
- `Lib_sol_stat.py` - FVM assembly functions
- `results/` - Temperature fields and profiles

## Requirements

```
numpy>=1.21
scipy>=1.7
matplotlib>=3.4
```

## Installation

```bash
pip install numpy scipy matplotlib
python main_sol_stat.py
```

## Authors

El-Mehdi BOULAALAM, Matthias HERLA  
Supervisors: Philippe VILLEDIEU, Nicolas BERTIER  
INSA Toulouse - ModIA 2025-2026

## License

Educational project - INSA Toulouse