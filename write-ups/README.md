# MOSKATEER Simulation Write-ups

This folder contains a plain-language write-up for each computational experiment whose code lives in this repository. Each document covers what question the experiment asks, how the code works, what the numbers actually show, what assumptions or bugs to watch out for, and what wet-lab or field measurements are still needed.

## How the experiments connect

The simulations are not a single chain that ends in one headline percentage. They run forward from the physical station to population-level suppression, then work backward to state what the biology and chemistry have to achieve, and finally test whether our actual genetic construct can meet those targets.

1. **[01_station_geometry.md](01_station_geometry.md)** (`station_geometry.py`, `station_cad/*.step`): Reads the real dimensions of the 3D-printed sugar station from the CAD files, checks its reservoir volume and perch capacity, estimates refill times from water evaporation, and defines three defensible readings of its physical size.
2. **[02_diel_feeding_schedule.md](02_diel_feeding_schedule.md)** (`diel_feeding_schedule.py`): Converts published 24-hour mosquito sugar-feeding data into hourly probabilities for males and females, showing why a male-first strategy makes sense.
3. **[03_effective_attraction_radius.md](03_effective_attraction_radius.md)** (`effective_attraction_radius.py`): Turns station dimensions and a baited-vs-unbaited catch ratio into an hourly probability that a flying mosquito finds a station, replacing unmeasurable odour-plume thresholds.
4. **[04_population_lifecycle_model.md](04_population_lifecycle_model.md)** (`agent_based_model.py`, `parameters.py`, `run_population_model.py`): Builds the full mosquito lifecycle (eggs, larvae, pupae, adults), explains larval density dependence and field mortality, and tests what happens when you put stations on a single hectare.
5. **[05_developmental_sterility_and_scale.md](05_developmental_sterility_and_scale.md)** (`run_developmental_sterility.py`, `generate_*.py`): Implements the corrected developmental sterility mechanism (sterility passed to offspring rather than acting on adult females), maps out the block-size scaling law, and sweeps across uncertain parameters.
6. **[06_in_mosquito_delivery_model.md](06_in_mosquito_delivery_model.md)** (`delivery_model.py`, `generate_delivery_data.py`): Tracks whether our engineered *Asaia* construct (pMOSK1) can actually deliver enough amiRNA to a developing pupal ovary to cause sterility.
7. **[07_flux_balance_burden.md](07_flux_balance_burden.md)** (`flux_balance_analysis/flux_balance_burden.py`): Estimates the metabolic growth cost of carrying and expressing pMOSK1 in a proxy *E. coli* metabolic model, including transcription, protein translation, and vesicle shedding.

## The short version of what we found

- **The hardware is already in good shape.** The 237.6 mL reservoir lasts roughly 29 to 106 days depending on humidity, and the four ports never bottleneck feeding.
- **The bacteria can afford the construct.** Metabolic burden is small (about 1% to 2.5% growth loss at realistic protein expression, and under 12% even at the scan maximum), so the cell is not starved of energy or building blocks.
- **One hectare is too small to work.** Mosquitoes move in and out of a 1 ha plot so quickly that no station density produces a real drop in adult numbers. You need a treated block larger than roughly 1 km² before mosquitoes stay inside long enough for the intervention to bite.
- **Sterility only works on the next generation, not on adults.** Published knockdown data show that silencing *mosGILT* in adult females does not stop egg development. Sterility has to pass vertically into eggs and act while the offspring's ovaries form in the pupa. At 24 stations/ha on a 10 km² block, the best-case ceiling (assuming 76.1% sterility) gives about 10% to 16% adult reduction, rising to around 30% at 164 km².
- **Delivery is the real bottleneck.** The in-mosquito delivery model shows that the current OMV-based construct falls many orders of magnitude short of the RNA needed in the pupa, largely because conventional outer membrane vesicles cannot carry cytoplasmic RNA and bacterial numbers crash during metamorphosis. Running a simpler secreted-dsRNA arm alongside the vesicle design is the clearest way forward.

## What is left out of this folder

Only models with code in this repository are written up here. Earlier or separate analyses whose code is not in this repo (such as the direct-diffusion active-space PDF, the spraying-diffusion PDF, the retired C++ grid simulation, and analytical OMV scission/MepS derivations) are omitted.
