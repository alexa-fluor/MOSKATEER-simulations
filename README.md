# MOSKATEER Simulations

Simulation code, model outputs, and experiment write-ups for **MOSKATEER** (iGEM 2026, IISc-Bengaluru). The modelling section of our [wiki](https://2026.igem.wiki/iisc-bengaluru/model) is built from the data files in `outputs/`.

## What this repo is trying to answer

MOSKATEER tests whether sugar-baited stations carrying an engineered *Asaia* bacterium can suppress *Anopheles gambiae* populations by passing sterility to the next generation. Instead of guessing whether the idea works, the scripts in this repository model the whole chain from the physical hardware to the mosquito population and back down to the bacterial construct:

1. **Hardware and encounter:** How big is our 3D-printed sugar station, how long does its bait last, when do mosquitoes seek sugar, and how often do they find a station?
2. **Population scale:** How does a real mosquito population respond once you account for larval crowding, field mortality, movement in and out of a treated area, and the one-generation lag of developmental sterility?
3. **Construct feasibility:** Can our engineered bacterium actually afford to express the construct (pMOSK1), and can it deliver enough RNA to a developing pupal ovary to cause sterility?

## Start here: plain-language write-ups

If you want to understand what each simulation does without reading raw Python code, start in [`write-ups/`](write-ups/README.md). Each experiment has its own standalone write-up:

| Write-up | Experiment | Main code |
|---|---|---|
| [01_station_geometry.md](write-ups/01_station_geometry.md) | Station CAD dimensions, reservoir volume, perch limits, and evaporation refill times | `station_geometry.py` |
| [02_diel_feeding_schedule.md](write-ups/02_diel_feeding_schedule.md) | 24-hour male vs female sugar-feeding schedule | `diel_feeding_schedule.py` |
| [03_effective_attraction_radius.md](write-ups/03_effective_attraction_radius.md) | Effective Attraction Radius (EAR) and hourly encounter probability | `effective_attraction_radius.py` |
| [04_population_lifecycle_model.md](write-ups/04_population_lifecycle_model.md) | Mosquito lifecycle ABM, larval density dependence, field mortality (`PHI`), and the 1-hectare test | `agent_based_model.py`, `parameters.py`, `run_population_model.py` |
| [05_developmental_sterility_and_scale.md](write-ups/05_developmental_sterility_and_scale.md) | Developmental sterility correction, block-size scaling rule, and sensitivity sweeps | `run_developmental_sterility.py`, `generate_*.py` |
| [06_in_mosquito_delivery_model.md](write-ups/06_in_mosquito_delivery_model.md) | Monte Carlo RNA delivery budget from bacteria to pupal ovary | `delivery_model.py`, `generate_delivery_data.py` |
| [07_flux_balance_burden.md](write-ups/07_flux_balance_burden.md) | Flux-balance analysis of pMOSK1 metabolic growth cost | `flux_balance_analysis/flux_balance_burden.py` |

## How to read the results

Read the population model and the delivery model together:

- **The population numbers are best-case ceilings, not forecasts.** They assume our lure performs like human foot odour (12.6x catch ratio, used as a positive control because our own blend has not been assayed yet) and set developmental sterility at its measured biological ceiling (`0.761`, from Yang et al. 2020). Under those assumptions, 1 hectare shows no effect at any station density, while a 10 km² block at 24 stations/ha gives roughly 10% to 16% adult reduction (rising to around 30% at 164 km²).
- **The delivery model says the current OMV construct falls far short.** Getting a ~10% population drop at 10 km² requires `P(sterile) >= 0.5`. Our vesicle-delivery budget shows that pMOSK1 as designed lands near `0.001`, mainly because conventional outer membrane vesicles cannot carry cytoplasmic RNA and bacterial counts crash during the pupal stage.
- **The metabolic burden model says the bacterium itself is not the bottleneck.** Expressing pMOSK1 costs only ~1% to 2.5% growth at realistic expression levels. That points the wet lab toward testing a simpler secreted-dsRNA arm alongside the OMV route rather than pushing promoter strength harder.

## Repository layout

| Path | What is inside |
|---|---|
| `write-ups/` | Plain-language write-up for every simulation in this repository |
| `parameters.py` | Central parameter registry; every value is tagged `EXACT`, `SOURCED`, `DERIVED`, or `NEEDS_SOURCE` with its citation |
| `station_geometry.py` | Reads and checks station dimensions directly from `station_cad/*.step` |
| `diel_feeding_schedule.py` | Hourly sugar-feeding probabilities for males and females (Gary and Foster 2006) |
| `effective_attraction_radius.py` | Byers Effective Attraction Radius and station encounter math |
| `agent_based_model.py` | Hourly agent-based lifecycle simulation (individual adults, age-structured aquatic cohorts) |
| `delivery_model.py` | 40,000-draw Monte Carlo model of vesicle-mediated amiRNA delivery to the pupal gonad |
| `run_population_model.py` | Component self-tests, habitat calibration, control arm, and 1-hectare station sweep |
| `run_developmental_sterility.py` | Developmental sterility mechanism across station density, block size, reach reading, and sterility level |
| `generate_*.py` | Scripts that regenerate the JSON tables in `outputs/` |
| `flux_balance_analysis/` | COBRApy flux-balance analysis of pMOSK1 growth burden using *E. coli* `iJO1366` as a proxy chassis |
| `station_cad/` | STEP files of the sugar station body and roof canopy |
| `outputs/` | Saved JSON outputs and plain-text run reports (`*_results.txt`) |
| `figures/` | Plots used on the wiki plus the scripts (`make_plots.py`, `render_cad.py`) that generate them |

## Running the code

Install the core dependencies:

```bash
pip install -r requirements.txt
```

Run the individual modules and main reports:

```bash
python station_geometry.py            # verify CAD dimensions and print station summary
python parameters.py                  # print full parameter registry and open NEEDS_SOURCE items
python effective_attraction_radius.py # print EAR and hourly encounter probabilities
python run_population_model.py        # full lifecycle pipeline (~3 min; add --quick for ~30 s)
python run_developmental_sterility.py # developmental sterility sweeps (~6 min on 10 cores)
python delivery_model.py              # print in-mosquito delivery budget and sensitivity report
```

Note that `run_developmental_sterility.py` (including with `--quick`) overwrites `outputs/developmental_sterility.json`, so run it on a copy if you want to keep the published file untouched.

### Regenerating the saved JSON tables

All scripts use fixed random seeds. `run_developmental_sterility.py` uses seeds 1 to 9 (reporting the mean), the reach and robustness grids use seeds 11, 22, ..., 99 (reporting the median), and `generate_delivery_data.py` runs 40,000 Monte Carlo draws with seed 0.

| Script | Output file | Approx. runtime |
|---|---|---|
| `run_developmental_sterility.py` | `outputs/developmental_sterility.json` | ~6 min |
| `generate_reach_reading_table.py` | `outputs/reach_reading_table.json` | ~10 min |
| `generate_robustness_grid.py` | `outputs/robustness_grid.json` | ~25 min |
| `generate_trajectory_grid.py` | `outputs/trajectory_grid.json` | ~6 min |
| `generate_delivery_data.py` | `outputs/delivery_model.json` | ~2 min |

### Running the flux-balance analysis

`flux_balance_analysis/flux_balance_burden.py` reads `pMOSK1_annotated.gb` and writes `growth_burden_scan.csv` and `growth_burden_scan.png` in the same folder. Because no curated genome-scale model exists for *Asaia*, it uses *E. coli* `iJO1366` in glucose minimal medium and reports relative growth loss (%). Ribosome sequestration is not modelled.

```bash
pip install cobra biopython matplotlib numpy
python flux_balance_analysis/flux_balance_burden.py
```

### Regenerating the figures

`figures/make_plots.py` draws the plots from the JSON files in `outputs/`, and `figures/render_cad.py` renders the station from `station_cad/`. The two helper scripts (`figures/extract_params.py` and `figures/extract_fba.py`) convert `parameters.py` and the FBA CSV into `outputs/params.json` and `outputs/fba_data.json`.

These plotting scripts were originally written to run from the wiki repository, so update `D` and `OUT` at the top of `make_plots.py` to `outputs/` and `figures/` before running them directly here:

```bash
pip install matplotlib numpy
python figures/make_plots.py
```

## Sources and what is not in this repo

Every literature citation behind a parameter is written directly next to it in `parameters.py` and `delivery_model.py` (the PDFs themselves are not stored in this repository).

A few items mentioned on the wiki are not part of this codebase: the browser-based dispenser-sizing calculator, the analytical outer-membrane-vesicle scission and MepS derivations, and earlier retired diffusion/C++ scripts.
