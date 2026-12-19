# NACA 0012 at Mach 0.5

A two-dimensional compressible Euler solver written in C++ with Python mesh generation and analysis. The study asks how well the solver predicts low-angle lift and how refinement changes the flow near the leading edge at 8°.

![Lift curve and slope comparison](results/lift.png)

**Main result.** The computed lift slope over 0–4° was 0.1218 per degree, 3.79% below linear theory with the Prandtl–Glauert correction. At 8°, the fine mesh resolved a supersonic pocket that the medium mesh barely captured. Pressure drag remained sensitive to grid resolution.

[Technical report](REPORT.md) · [Rounded sweep data](results/sweep.csv)

## Quick start in PowerShell

From the extracted folder, use Python 3 and a C++17 compiler. These short runs check the mesh, solver and restart path. Use fresh output names for repeat runs.

```powershell
python -m pip install -r requirements.txt
g++ -O3 -std=c++17 airfoil_grid.cpp -o airfoil_grid.exe
python make_airfoil_grid.py 160 64
.\airfoil_grid.exe mesh_160x64.csv 0.002 2 test
.\airfoil_grid.exe mesh_160x64.csv 0.004 2 test2 test_flow.csv 0.002
```

The solver accepts a mesh, end time, angle in degrees and output prefix. A restart also needs a flow CSV and its simulation time. Each run writes flow, wall, force and residual CSV files. The solver refuses an existing output prefix.

## Reproduce the study

These production runs take considerably longer than the quick check. To analyze existing runs, place the matching CSV files beside the scripts and skip the solver commands. Close each figure to continue.

```powershell
foreach ($a in 0,2,4,6,8) {
    .\airfoil_grid.exe mesh_160x64.csv 16 $a "airfoil_${a}deg_t16"
    if ($LASTEXITCODE -ne 0) { throw "Solver stopped at $a degrees" }
}
python analyze_airfoil_sweep.py
python compare_lift.py
```

For the 8° comparison, keep the medium mesh and sweep outputs in place.

```powershell
python make_airfoil_grid.py 320 128
.\airfoil_grid.exe mesh_320x128.csv 16 8 fine_8deg
.\airfoil_grid.exe mesh_320x128.csv 24 8 fine_8deg_t24 fine_8deg_flow.csv 16
.\airfoil_grid.exe mesh_320x128.csv 32 8 fine_8deg_t32 fine_8deg_t24_flow.csv 24
python compare_sonic.py
python review_8deg.py
```

For the 4° grid study, generate 80 × 32, 160 × 64 and 320 × 128 meshes with the same generator and run each to t = 24 at 4° using distinct prefixes.

The bundled table and plot use rounded values from the original terminal output. Full simulation CSVs are excluded. The source is the available grid-capable version. Exact agreement with earlier solver builds has not been established.
