# MOSKATEER simulations

Simulation code and model outputs for the MOSKATEER project, iGEM 2026, team IISc-Bengaluru.
The wiki's [Modelling page](https://2026.igem.wiki/iisc-bengaluru/model) is written from the files in `outputs/`.

MOSKATEER tests whether sugar-baited stations carrying an engineered *Asaia* bacterium could suppress
*Anopheles gambiae* by passing sterility to the next generation. These models ask what the station
can do, how mosquitoes meet it, and what happens to the whole population.

**How to read the results.** The population results set sterility at its measured ceiling (0.761,
from Yang et al. 2020), so they are upper bounds under that assumption, not forecasts. The delivery
model asks whether the current construct can reach that sterility; its answer is that it falls far
short. Read the two together.

## Layout

| Path | What it is |
|---|---|
| `parameters.py` | Every model parameter, each tagged EXACT, SOURCED, DERIVED or NEEDS_SOURCE, with its source |
| `station_geometry.py` | Station dimensions read from the CAD files in `station_cad/` |
| `diel_feeding_schedule.py` | Hourly sugar-feeding schedule for males and females (Gary and Foster 2006) |
| `effective_attraction_radius.py` | Effective attraction radius and the station's encounter probability |
| `agent_based_model.py` | The population simulation: individual adults, age-structured aquatic stages, one-hour steps |
| `delivery_model.py` | The delivery model: vesicles, RNA to the gonad, knockdown, sterility (Monte Carlo) |
| `run_population_model.py` | Tests, habitat calibration, untreated control, and the station-density sweep |
| `run_developmental_sterility.py` | The final sterility mechanism (passed to offspring) across station density, block size, reach and sterility level |
| `generate_*.py` | Scripts that produce the files in `outputs/` (table below) |
| `flux_balance_analysis/` | Flux-balance analysis of the construct's growth cost (see below) |
| `station_cad/` | STEP files of the station and its roof |
| `outputs/` | Model outputs (`.json`) and the text reports of the runs (`*_results.txt`) |
| `figures/` | The figures on the Modelling page, and the scripts that draw them from `outputs/` |

## Running

```bash
pip install -r requirements.txt
python station_geometry.py            # station dimensions from the CAD
python parameters.py                  # parameter registry and open items
python effective_attraction_radius.py # reach and encounter probability
python run_population_model.py        # full pipeline, about 3 min (--quick: about 30 s)
python run_developmental_sterility.py # about 6 min on 10 cores
python delivery_model.py              # delivery model report
```

`run_developmental_sterility.py` (including `--quick`) overwrites
`outputs/developmental_sterility.json`; run it in a copy if you want to keep the published file.

## Regenerating the outputs

| Script | Writes | Approx. time | Used on the wiki as |
|---|---|---|---|
| `run_developmental_sterility.py` | `outputs/developmental_sterility.json` | 6 min | `v7_data.json` |
| `generate_reach_reading_table.py` | `outputs/reach_reading_table.json` | 10 min | `radius_table.json` |
| `generate_robustness_grid.py` | `outputs/robustness_grid.json` | 25 min | `explainer_data.json` |
| `generate_trajectory_grid.py` | `outputs/trajectory_grid.json` | 6 min | `calculator_data.json` |
| `generate_delivery_data.py` | `outputs/delivery_model.json` | 2 min | `tract_data.json` |

Runs use fixed seeds. The developmental-sterility output uses seeds 1 to 9 and reports the mean over
seeds; the reach table and robustness grid use seeds 11, 22, ..., 99 and report the median over seeds.
The delivery model draws 40,000 Monte Carlo samples with seed 0.

## Sources

The literature behind each parameter is cited next to it in `parameters.py` and `delivery_model.py`.
The papers themselves are not included in this repository.

## Flux-balance analysis of the construct's cost

`flux_balance_analysis/flux_balance_burden.py` estimates how much growth the pMOSK1 construct costs
the bacterium: transcription, the two proteins, and the envelope lost as vesicles. The chassis is
the *E. coli* model iJO1366 as a stand-in for *Asaia*, in minimal glucose medium, so results are
relative costs (percent loss of baseline growth), not absolute *Asaia* growth rates. Ribosome
sequestration is not modelled. The script reads `pMOSK1_annotated.gb` and writes
`growth_burden_scan.csv` and `growth_burden_scan.png` beside it; the Modelling page's
"cost to the bacterium" section is drawn from that CSV.

```bash
pip install cobra biopython matplotlib numpy
python flux_balance_analysis/flux_balance_burden.py
```

## Figures

`figures/make_plots.py` draws every plot on the Modelling page from the files in `outputs/`, and
`figures/render_cad.py` renders the station from the STEP files in `station_cad/`. The two
extraction helpers, `figures/extract_params.py` and `figures/extract_fba.py`, turn `parameters.py`
and the flux-balance CSV into `outputs/params.json` and `outputs/fba_data.json`, which the plots and
the wiki's parameter tables read.

The scripts were written to run from the wiki repository, so their `D` and `OUT` paths point at the
wiki's own `src/` tree; set those to `outputs/` and `figures/` to run them here.

```bash
pip install matplotlib numpy
python figures/make_plots.py
```

## Not in this repository

The dispenser-sizing calculator on the wiki is a small browser tool and is not part of these
simulations. Neither are the two outer-membrane-vesicle sections of the Modelling page, the
stochastic scission size model and the MepS formation-rate model: those were worked through
analytically rather than as scripts in this codebase.
