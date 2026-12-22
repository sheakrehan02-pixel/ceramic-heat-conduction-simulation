# Ceramic slab heat-conduction simulation

This repository contains a 1D numerical heat-conduction model written in Python. It was prepared as a computational science-fair project.

The files here report **simulation results from this model**. They are not experimental measurements, and they are not evidence that a real material will perform the same way.

## Main finding

**A heat-absorbing filler protects the cold side best when it reacts just *below* the temperature you are trying to stay under. Paraffin is not needed, and it burns.**

Fire tests judge a wall by its cold face. ASTM E119 allows an average rise of 250 F (139 C), which is 164 C from a 25 C start. `filler_comparison.py` asks how long a 20 mm slab holds that limit with its hot face at 800 C and 20% of its volume replaced by a filler.

| Filler, 20% of volume | Time to limit | Versus plain ceramic | Burns? |
| --- | ---: | ---: | --- |
| None | 98.4 s | | no |
| Air pores | 106.4 s | +8% | no |
| Magnesium hydroxide, reacts from about 310 C | 119.2 s | +21% | no |
| Paraffin, melts near 50 C | 133.6 s | +36% | **yes** |
| Aluminium hydroxide, reacts from about 190 C | 134.7 s | +37% | no |

![Protection time against the temperature at which the filler absorbs heat](filler_reaction_temperature.png)

The curve gives every filler the same heat absorption per volume and changes only *where* it happens. Absorbing between 120 and 180 C more than doubles the time (228 s against 106 s with no reaction). Above the limit the benefit falls quickly, because the cold face fails before most of the slab has reacted. Gypsum wallboard, which dehydrates between about 100 and 200 C in fire conditions, sits near this best range.

### The result that could overturn this

The hydroxide figures assume the filler conducts heat as well as the ceramic does (1.5 W/mK). If its particles conduct at 10 W/mK, the aluminium hydroxide gain of +37% becomes a **loss of 6%**. Measuring that conductivity is the first experiment to run.

### Other things that are left out

- Steam moves toward the cold side and condenses there. This model ignores that, and it could shorten the times.
- A slab with hydroxide in it cannot be fired like normal ceramic, because firing would use up the reaction. It would need a cement or geopolymer binder.
- No cracking, no change in strength, no shrinkage.
- With the ISO 834 fire curve in place of a fixed 800 C, paraffin (+27%) edges out aluminium hydroxide (+23%) at 20 mm. At 40 mm they are level (+30% and +29%).

### Sources for the values

- Hydroxide heats and temperatures: [Hollingbery and Hull, review of huntite and hydromagnesite](https://clok.uclan.ac.uk/1139/1/1._The_thermal_decomposition_of_huntite_and_hydromagnesite_-_A_review.pdf), which reports 1170 to 1300 J/g from about 180 to 200 C for aluminium hydroxide, and a [table in Polymers 2020](https://pmc.ncbi.nlm.nih.gov/articles/PMC7077728/table/polymers-12-00429-t002) for magnesium hydroxide.
- Cold-face limit: [Gustaferro, ASTM STP44712S](https://store.astm.org/stp44712s.html).
- Gypsum range: [HEFAT 2012 paper on plasterboard conductivity](https://core.ac.uk/download/80906477.pdf).
- Heat capacities of the hydroxides and the 100 C width of each reaction are round-number assumptions.

## Earlier question: how much of the paraffin delay is melting?

**With a realistic amount of paraffin, the mid-depth delay shrinks from +284% to about +40%, and most of it is not caused by melting.**

The first model below treats the whole slab as if it stored heat like paraffin while weighing as much as ceramic. `composite_model.py` replaces that with a true mixture, where only part of the volume is PCM.

| PCM share of volume | Time for mid-depth to reach 100 C | Delay versus plain ceramic |
| --- | ---: | ---: |
| 0% (plain ceramic) | 25.7 s | |
| 5% | 27.9 s | +2.2 s (+9%) |
| 10% | 30.3 s | +4.6 s (+18%) |
| 20% | 35.9 s | +10.2 s (+40%) |
| 30% | 42.8 s | +17.1 s (+67%) |

![Delay split into its causes](composite_delay_causes.png)

At 20% PCM, lower conductivity accounts for 7.8 s of the 10.2 s delay and latent heat for 2.9 s. Lower heat storage takes 0.4 s back. The spheres help mainly because they are poor conductors. An earlier version of this page concluded that any inert poor conductor would do nearly as well. That was only half right: a filler identical to paraffin except that it never melts keeps 76% of the cold-face gain, but real air pores keep only 23%, because they store almost no heat.

### Why these numbers can be trusted more

- Plain ceramic reaches 100 C at 25.67 s in the solver and 25.68 s in the exact series solution.
- Heat in equals heat stored to within rounding error.
- Doubling the grid changes the 20% result by less than 0.1%.
- Automated tests cover these checks.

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
python3 filler_comparison.py            # four fillers, fire-test limit, main finding
python3 composite_model.py              # mixture model, what causes the delay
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

- `filler_comparison.py`: fillers compared at the cold face, reaction-temperature sweep
- `composite_model.py`: volume-fraction model, exact-solution check and cause split
- `tests/`: automated checks
- `heat_conduction_simulation.py`: original model and plotting code
- `requirements.txt`: Python dependencies
