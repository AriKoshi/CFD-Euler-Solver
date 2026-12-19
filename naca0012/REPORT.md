# Lift response and local compression on a NACA 0012

## Question and method

How closely does computed lift follow small-angle theory, and how sensitive are the high-angle results to mesh spacing and simulation time?

The solver advances the compressible Euler equations for air (γ = 1.4) on a body-fitted O-grid. It uses a finite-volume Rusanov flux, least-squares MUSCL reconstruction with a Barth–Jespersen limiter and two-stage Runge–Kutta integration at CFL 0.4. Wall pressure supplies the slip-wall momentum flux. Integrated pressure forces are projected onto the lift and drag directions. Skin friction and viscous separation are outside this model.

## Lift over five angles

![Computed lift and reference slopes](results/lift.png)

At Mach 0.5, the 10,240-cell sweep ended at t = 16 for all angles. Fitting lift coefficient against angle at 0°, 2° and 4° gives 0.12183 per degree. The 0–2° slope alone is 0.12347 per degree. The linear thin-airfoil reference corrected for compressibility is

```text
a = 2π / sqrt(1 − M²) × π/180 = 0.12663 per degree
```

The fitted slope is 3.79% below this prediction. The experimental band in [McCroskey and Baeder, NASA TM 86777 (1985), Figure 4, upper left](https://ntrs.nasa.gov/api/citations/19860002740/downloads/19860002740.pdf#page=8) suggests roughly 0.13 per degree at Mach 0.5. The plotted diamond is a visual estimate. Its precision does not support a percentage error against experiment. This comparison addresses the small-angle slope only.

## Grid sensitivity at 4° and t = 24

| Cells | Lift coefficient | Pressure drag coefficient | Maximum wall Cp |
|---:|---:|---:|---:|
| 2,560 | 0.489498 | 0.024789 | 0.932782 |
| 10,240 | 0.501152 | 0.012946 | 0.981225 |
| 40,960 | 0.515661 | 0.006232 | 1.030567 |

Pressure drag fell about 52% on the last refinement. The absolute change in lift grew from 0.01165 to 0.01451. These results do not establish grid independence. The strong drag sensitivity limits any interpretation as physical drag.

## Leading-edge compression at 8°

At t = 16, refining the grid from 10,240 to 40,960 cells raised peak Mach from 1.015 to 1.355. The two isolated supersonic cells on the medium mesh became a connected region of 88 cells. The fine mesh gave 0.95939 lift versus 0.87923 on the medium mesh at the same time.

| Fine-grid time | Lift | Pressure drag | Peak Mach | Upper-row sonic crossing x/c | RMS residual |
|---:|---:|---:|---:|---:|---:|
| 16 | 0.95939 | 0.02760 | 1.35484 | 0.05793 | 1.32e-3 |
| 24 | 0.97004 | 0.02524 | 1.38918 | 0.06413 | 4.00e-4 |
| 32 | 0.97006 | 0.02494 | 1.38904 | 0.06413 | 1.36e-4 |

From t = 24 to 32, lift changed by 0.0025% and pressure drag fell 1.18%. Over the last two time units, lift spanned about 0.00029 and drag spanned 0.000077. The maximum residual remained near 0.01. Lift had largely settled on this mesh, while uncertainty in drag remained.

At t = 32, pressure rose about 25% across the two adjacent cells straddling the reported crossing. The Mach drop, pressure rise and entropy increase are consistent with a shock. The crossing is a grid-pair midpoint. Its repeatability gives a location to mesh resolution only. Numerical dissipation can produce entropy, and the sampled row need not follow a streamline.

## Scope of the evidence

The low-angle lift comparison and persistent compression support the qualitative flow interpretation. Quantitative validation of shock position and drag would require independent matched data and further mesh checks. All reported production values come from the recorded simulation outputs, rounded for presentation.
