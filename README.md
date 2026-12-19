# 2D Compressible CFD Solver

A custom finite-volume Euler solver developed in C++ with Python-based mesh generation, visualization, and numerical verification.

## NACA 0012 Airfoil Analysis

![Lift Comparison](naca0012/results/lift.png)

### Key Results

- Simulated Mach 0.5 flow across five angles of attack (0°–8°)
- Conducted mesh sensitivity studies using up to 40,960 cells
- Predicted lift-curve slope within 3.79% of corrected linear theory
- Captured local supersonic flow reaching Mach 1.389

### Numerical Methods

- Finite Volume Method
- Rusanov Numerical Flux
- MUSCL Reconstruction
- Second-Order Runge-Kutta Integration
- Barth-Jespersen Limiter

## Project Documentation

- [Technical Report](naca0012/REPORT.md)
- [Solver Source Code](naca0012/airfoil_grid.cpp)
- [Simulation Instructions](naca0012/README.md)
- [Aerodynamic Results](naca0012/results/sweep.csv)

## Technologies

C++ | Python | NumPy | Matplotlib
