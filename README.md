# MOSKATEER Simulations

Simulation code, model outputs, and plain-language write-ups for **MOSKATEER** (iGEM 2026, IISc-Bengaluru). The modelling section of our [wiki](https://2026.igem.wiki/iisc-bengaluru/model) is built from the data files in [`outputs/`](outputs/).

## What this repo is trying to answer

MOSKATEER tests whether sugar-baited stations carrying an engineered *Asaia* bacterium can suppress *Anopheles gambiae* populations by passing sterility to the next generation. Instead of guessing whether the idea works, this repository is organised into seven self-contained model folders that walk the full chain from the physical hardware to the mosquito population and back down to the bacterial construct:

1. **Hardware and encounter (`01` to `03`):** How big is our 3D-printed sugar station, how long does its bait last, when do mosquitoes seek sugar, and how often do they find a station?
2. **Population scale (`04` to `05`):** How does a real mosquito population respond once you account for larval crowding, field mortality, movement in and out of a treated area, and the one-generation lag of developmental sterility?
3. **Construct feasibility (`06` to `07`):** Can our engineered bacterium actually afford to express the construct (pMOSK1), and can it deliver enough RNA to a developing pupal ovary to cause sterility?

## Models in this repository

Each folder contains both the simulation code and a plain-language `README.md` explaining what the experiment asks, how it works, what the numbers show, and what still needs to be measured.

| Folder | Experiment | Code inside |
|---|---|---|
| [`01_station_geometry/`](01_station_geometry/README.md) | Station CAD dimensions, reservoir volume, perch limits, and evaporation refill times | `station_geometry.py`, `station_cad/*.step` |
| [`02_diel_feeding_schedule/`](02_diel_feeding_schedule/README.md) | 24-hour male vs female sugar-feeding schedule (Gary and Foster 2006) | `diel_feeding_schedule.py` |
| [`03_effective_attraction_radius/`](03_effective_attraction_radius/README.md) | Byers Effective Attraction Radius (EAR) and hourly encounter probability | `effective_attraction_radius.py` |
| [`04_population_lifecycle_model/`](04_population_lifecycle_model/README.md) | Parameter registry, mosquito lifecycle ABM, larval density dependence (`PHI`), and the 1-hectare test | `parameters.py`, `agent_based_model.py`, `run_population_model.py` |
| [`05_developmental_sterility_and_scale/`](05_developmental_sterility_and_scale/README.md) | Developmental sterility correction, block-size scaling rule, and sensitivity sweeps | `run_developmental_sterility.py`, `generate_*.py` |
| [`06_in_mosquito_delivery_model/`](06_in_mosquito_delivery_model/README.md) | 40,000-draw Monte Carlo RNA delivery budget from bacteria to pupal ovary | `delivery_model.py`, `generate_delivery_data.py` |
| [`07_flux_balance_burden/`](07_flux_balance_burden/README.md) | COBRApy flux-balance analysis of pMOSK1 metabolic growth cost (*E. coli* `iJO1366` proxy) | `flux_balance_burden.py`, `pMOSK1_annotated.gb`, `growth_burden_scan.csv` |

Shared artefacts at the repo root:
- [`outputs/`](outputs/): Saved JSON outputs and plain-text run reports (`*_results.txt`) produced by the simulations.
- [`figures/`](figures/): Plots used on the wiki plus the plotting scripts (`make_plots.py`, `render_cad.py`, `extract_params.py`, `extract_fba.py`).

## How to read the results

Read the population model and the delivery model together:

- **The population numbers are best-case ceilings, not forecasts.** They assume our lure performs like human foot odour (12.6x catch ratio, used as a positive control because our own blend has not been assayed yet) and set developmental sterility at its measured biological ceiling (`0.761`, from Yang et al. 2020). Under those assumptions, 1 hectare shows no effect at any station density, while a 10 km² block at 24 stations/ha gives roughly 10% to 16% adult reduction (rising to around 30% at 164 km²).
- **The delivery model says the current OMV construct falls far short.** Getting a ~10% population drop at 10 km² requires `P(sterile) >= 0.5`. Our vesicle-delivery budget shows that pMOSK1 as designed lands near `0.001`, mainly because conventional outer membrane vesicles cannot carry cytoplasmic RNA and bacterial counts crash during the pupal stage.
- **The metabolic burden model says the bacterium itself is not the bottleneck.** Expressing pMOSK1 costs only ~1% to 2.5% growth at realistic expression levels. That points the wet lab toward testing a simpler secreted-dsRNA arm alongside the OMV route rather than pushing promoter strength harder.

## Running the code

Install the core dependencies:

```bash
pip install -r requirements.txt
```

Every script can be run directly from the repository root (or from inside its own folder):

```bash
python 01_station_geometry/station_geometry.py
python 02_diel_feeding_schedule/diel_feeding_schedule.py
python 03_effective_attraction_radius/effective_attraction_radius.py
python 04_population_lifecycle_model/parameters.py
python 04_population_lifecycle_model/run_population_model.py        # ~3 min (add --quick for ~30 s)
python 05_developmental_sterility_and_scale/run_developmental_sterility.py  # ~6 min on 10 cores
python 06_in_mosquito_delivery_model/delivery_model.py
```

Note that `run_developmental_sterility.py` (including with `--quick`) overwrites `outputs/developmental_sterility.json`, so run it on a copy if you want to keep the published file untouched.

### Regenerating the saved JSON tables

All scripts use fixed random seeds. `run_developmental_sterility.py` uses seeds 1 to 9 (reporting the mean), the reach and robustness grids use seeds 11, 22, ..., 99 (reporting the median), and `generate_delivery_data.py` runs 40,000 Monte Carlo draws with seed 0.

| Script | Output file | Approx. runtime |
|---|---|---|
| `05_developmental_sterility_and_scale/run_developmental_sterility.py` | `outputs/developmental_sterility.json` | ~6 min |
| `05_developmental_sterility_and_scale/generate_reach_reading_table.py` | `outputs/reach_reading_table.json` | ~10 min |
| `05_developmental_sterility_and_scale/generate_robustness_grid.py` | `outputs/robustness_grid.json` | ~25 min |
| `05_developmental_sterility_and_scale/generate_trajectory_grid.py` | `outputs/trajectory_grid.json` | ~6 min |
| `06_in_mosquito_delivery_model/generate_delivery_data.py` | `outputs/delivery_model.json` | ~2 min |

### Running the flux-balance analysis

`07_flux_balance_burden/flux_balance_burden.py` reads `pMOSK1_annotated.gb` and writes `growth_burden_scan.csv` and `growth_burden_scan.png` in the same folder. Because no curated genome-scale model exists for *Asaia*, it uses *E. coli* `iJO1366` in glucose minimal medium and reports relative growth loss (%). Ribosome sequestration is not modelled.

```bash
pip install cobra biopython matplotlib numpy
python 07_flux_balance_burden/flux_balance_burden.py
```

### Regenerating the figures

`figures/make_plots.py` draws the plots from the JSON files in `outputs/`, and `figures/render_cad.py` renders the station from `01_station_geometry/station_cad/`. The two helper scripts (`figures/extract_params.py` and `figures/extract_fba.py`) convert `parameters.py` and the FBA CSV into `outputs/params.json` and `outputs/fba_data.json`.

These plotting scripts were originally written to run from the wiki repository, so update `D` and `OUT` at the top of `make_plots.py` to `outputs/` and `figures/` before running them directly here:

```bash
pip install matplotlib numpy
python figures/make_plots.py
```

## Sources and what is not in this repo

Every literature citation behind a parameter is written directly next to it in `04_population_lifecycle_model/parameters.py` and `06_in_mosquito_delivery_model/delivery_model.py` (the PDFs themselves are not stored in this repository).

A few items mentioned on the wiki are not part of this codebase: the browser-based dispenser-sizing calculator, the analytical outer-membrane-vesicle scission and MepS derivations, and earlier retired diffusion/C++ scripts.
