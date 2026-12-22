# Ceramic slab heat-conduction simulation

This repository contains a 1D numerical heat-conduction model written in Python. It was prepared as a computational science-fair project.

The files here report **simulation results from this model**. They are not experimental measurements, and they are not evidence that a real material will perform the same way.

## Main finding

**With a realistic amount of phase-change material, the delay shrinks from +284% to about +40%, and most of it is not caused by melting.**

The first model below treats the whole slab as if it stored heat like paraffin while weighing as much as ceramic. `composite_model.py` replaces that with a true mixture, where only part of the volume is PCM.

| PCM share of volume | Time for mid-depth to reach 100 C | Delay versus plain ceramic |
| --- | ---: | ---: |
| 0% (plain ceramic) | 25.7 s | |
| 5% | 27.9 s | +2.2 s (+9%) |
| 10% | 30.3 s | +4.6 s (+18%) |
| 20% | 35.9 s | +10.2 s (+40%) |
| 30% | 42.8 s | +17.1 s (+67%) |

![Delay split into its causes](composite_delay_causes.png)

At 20% PCM, lower conductivity accounts for 7.8 s of the 10.2 s delay and latent heat for 2.9 s. Lower heat storage takes 0.4 s back. The paraffin-like spheres help mainly because they are poor conductors, so **an inert filler that conducts equally badly would give most of the same benefit**, without adding something flammable.

### Why these numbers can be trusted more

- Plain ceramic reaches 100 C at 25.67 s in the solver and 25.68 s in the exact series solution.
- Heat in equals heat stored to within rounding error.
- Doubling the grid changes the 20% result by less than 0.1%.
- Seven automated tests cover these checks.

### What is still assumed

- PCM is spread evenly as spheres, and conductivity follows the Maxwell-Eucken formula. That formula is least reliable at the 30% end.
- Properties do not change with temperature, and the material never cracks, leaks or burns. Real paraffin would not survive near an 800 C face.
- The split into causes uses Shapley averaging. A different accounting method would shift the shares somewhat.

## What the original code does

The script solves transient heat conduction through a 20 mm slab with the explicit finite-difference method.

Two cases are compared:

1. **Control ceramic.** Homogeneous slab with constant properties.
2. **Simplified phase-change case.** Same ceramic density and thermal conductivity, but with a temperature-dependent effective heat capacity. A smoothed latent-heat term is added near 50 C.

Shared setup:

- Initial temperature: 25 C
- Face at `x = 0`: held at 800 C
- Face at `x = L`: insulated
- Comparison metric: time for the **center** of the slab to reach 100 C

The 100 C value is a chosen threshold for comparing the two numerical cases. It is not a ceramic failure temperature.

## How to run

```bash
pip install -r requirements.txt
python3 composite_model.py              # mixture model, main finding
python3 heat_conduction_simulation.py   # original comparison
pytest -q
```

The original script prints the parameters and numerical results, then saves the figures in this folder.

## Original model results

These numbers come from `heat_conduction_simulation.py`. They are an upper bound, since the whole slab is given paraffin-like heat capacity at ceramic density. Its control time (26.20 s) is also about 2% above the exact 25.68 s, because of a simpler insulated-boundary formula and a sampling point just past the center.

| Quantity | Control ceramic | Simplified phase-change case |
| --- | ---: | ---: |
| Time for center to reach 100 C | 26.20 s | 100.66 s |
| Center temperature at about 300 s | 611.31 C | 319.83 C |

In this model, the simplified phase-change case reached 100 C 74.46 s later than the control case. Relative to the control time, that difference is +284.2%. That percentage describes only this model comparison.

Latent-heat sweep, using the same 100 C center metric:

| Latent heat | Time for center to reach 100 C | Delay versus control |
| --- | ---: | ---: |
| 100 kJ/kg | 84.71 s | 58.51 s |
| 150 kJ/kg | 92.81 s | 66.61 s |
| 200 kJ/kg | 100.66 s | 74.46 s |
| 250 kJ/kg | 108.34 s | 82.14 s |
| 300 kJ/kg | 115.86 s | 89.66 s |

In this sweep, the delay increased as latent heat increased. The sweep does not identify an optimum material.

A useful check: if latent heat is set to 0 and only the higher specific-heat values are kept, the center still reaches 100 C at 67.33 s. In this model, part of the delay comes from the higher specific heat, and part comes from the latent-heat term.

## Figures

- `temperature_vs_time.png`: center temperature versus time
- `temperature_profile.png`: temperature versus position at the end of the run
- `temperature_contour.png`: temperature field taken from the solver
- `latent_heat_sweep.png`: delay versus latent heat
- `bar_time_to_threshold.png`: time to the 100 C center threshold
- `bar_final_center_temperature.png`: final center temperature

## What this model does not show

- No physical samples were tested in this repository.
- No cracking, thermal-stress, or mechanical-failure calculation is included.
- The 800 C face temperature is a fixed boundary condition. It is not a full wildfire heat-transfer model.
- The simplified phase-change case applies the effective heat capacity through the whole slab. It does not include a PCM volume fraction, capsule geometry, or separate PCM conductivity.
- Paraffin-like property values are used only to build the effective heat capacity. Paraffin is combustible and can decompose at temperatures far below 800 C, so this case should not be read as a practical wildfire material.
- Material properties are treated as constant, apart from the effective heat capacity in the second case.
- The control solver is a standard explicit finite-difference calculation. The second case is a simplified teaching model of latent-heat absorption.

## Files

- `composite_model.py`: volume-fraction model, exact-solution check and cause split
- `tests/`: automated checks
- `heat_conduction_simulation.py`: original model and plotting code
- `requirements.txt`: Python dependencies
