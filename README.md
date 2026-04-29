# Quasi-Random Monte Carlo 1D Neutron Transport

A 1D neutron transport code I developed while studying nuclear engineering. I plan to clean this up over time.

## Overview

Solves the 1D neutron transport equation using several methods, with a focus on comparing quasi-random (Halton sequence) Monte Carlo against standard analog Monte Carlo and deterministic solvers.

## Methods Implemented

- **Monte Carlo** — analog, survival biasing, and weight windows variance reduction
- **Quasi-Monte Carlo** — Halton low-discrepancy sequences in place of pseudo-random numbers
- **S_N (Discrete Ordinates)** — with DSA (Diffusion Synthetic Acceleration)
- **P1 / P2 / P_N** — spherical harmonic moment methods
- **SP3** — simplified P3
- **Quasi-Diffusion (QD)** — Eddington factor-based acceleration
- **MP1** — modified P1

## Code Structure

| Directory / File | Contents |
|---|---|
| `main.cpp`, `mcsn_1d.cpp` | Entry points and problem setup |
| `MC_Problem_1D.cpp` | Monte Carlo solver |
| `SN_Solver_1D.cpp` | Discrete ordinates solver |
| `QD_Problem_1D.cpp` | Quasi-diffusion solver |
| `P1/P2/PN/SP3_*` | Moment-based deterministic solvers |
| `Material.cpp`, `Region_1D.cpp` | Cross-section and geometry data |
| `HaltonFiles/` | Halton quasi-random sequence generator |
| `LegendreFiles/` | Legendre polynomial utilities |
| `ArrayFiles/` | Generic array class |
| `DiscreteFiles/` | Discrete PDF/CDF sampling |
| `validation/` | Reference solutions and MATLAB post-processing scripts |

## Input Format

Cross-section data is read in ANISN format. Problem traits (histories, batch size, solver type, tally order) are specified via an input file.

## Notes

- Written in late-1990s/early-2000s C++ (pre-standard headers, `iostream.h` style)
- Optional MPI + SPRNG parallel support (disabled by default via `#define RUN_PARALLEL`)
- Build files are Visual Studio 6 project files (`.dsp`/`.dsw`)
