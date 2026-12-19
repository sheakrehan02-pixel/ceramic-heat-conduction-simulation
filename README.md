# Ceramic slab heat-conduction simulation

This repository contains a 1D numerical heat-conduction model written in Python. It was prepared as a computational science-fair project.

The files here report **simulation results from this model**. They are not experimental measurements, and they are not evidence that a real material will perform the same way.

## What the code does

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
python3 heat_conduction_simulation.py
```

The script prints the parameters and numerical results, then saves the figures in this folder.

## Current model results

These numbers come from running the current code.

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

- `heat_conduction_simulation.py`: model and plotting code
- `requirements.txt`: Python dependencies
