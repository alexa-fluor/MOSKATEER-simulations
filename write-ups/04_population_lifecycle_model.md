# 4. Population Lifecycle Model and the Single-Hectare Test

**Code:** [`agent_based_model.py`](../agent_based_model.py), [`parameters.py`](../parameters.py), [`run_population_model.py`](../run_population_model.py)  
**Outputs:** [`outputs/population_model_results.txt`](../outputs/population_model_results.txt), [`outputs/params.json`](../outputs/params.json)  
**Related figures:** [`figures/trajectories.png`](../figures/trajectories.png)

## Why we need a full lifecycle simulation

It is tempting to look at how many mosquitoes visit a sugar station and assume the population will drop by the same fraction. In ecology, that almost never happens because of **density-dependent compensation**.

When fewer adult females lay eggs in puddles and drains, there are fewer larvae competing for food and space. With less crowding, a larger fraction of the surviving larvae make it to adulthood, so the population pushes back against the intervention. If a model leaves out larval mortality or competition (as an early retired C++ version of our simulation accidentally did), 100% of eggs become adults, the untreated population explodes, and any trap looks like a miracle.

To get an honest answer, `agent_based_model.py` simulates the entire *Anopheles gambiae* lifecycle in 1-hour steps:
- **Adults** are tracked individually (sex, age, mating status, gonotrophic timer, whether they carry engineered *Asaia*, and sterility status).
- **Aquatic stages** (larvae and pupae) are tracked as age-structured cohorts, because crowding is a group property of the breeding water rather than an individual trait.

## Parameter discipline (`parameters.py`)

Every number in the simulation is registered in `parameters.py` with one of three status tags:
- **`SOURCED`**: taken directly from a published paper, with the exact quote and citation.
- **`DERIVED`**: calculated from sourced numbers or from the CAD files, with the formula written out.
- **`NEEDS_SOURCE`**: not yet measured in the lab or field. These are swept over plausible ranges instead of quietly pinned to a guess.

### Adult demography (White et al. 2011)

All baseline mosquito survival and egg-laying rates come from the Bayesian MCMC posterior estimates in **White et al. (2011)** (*Parasites & Vectors* 4:153):

| Quantity | Value | Basis |
|---|---|---|
| Adult mortality rate `mu` | 0.096 /day | White et al. 2011 Table 1 |
| Daily adult survival | 0.908 | `exp(-0.096)` |
| Mean adult lifespan | 10.42 days | `1 / mu` |
| Gonotrophic cycle `delta_g` | 3 days | White et al. 2011 |
| Expected completed cycles | 3.00 | `1 / (exp(mu * delta_g) - 1)` (White et al. eq. 5) |
| Eggs per batch | 63.6 eggs | `21.19 eggs/day * 3 days` |
| Lifetime eggs per female | 190.6 eggs | `3.00 * 63.6` |
| Egg-to-adult survival for a steady population | 1.0496% | `2 / 190.6` (factor of 2 for 50% females) |
| Total aquatic development time | 11.0 days | Early larvae 6.64 d + late larvae 3.72 d + pupae 0.64 d |

## Larval density dependence and the missing field mortality (`PHI`)

To model crowding in the water, we use the clay-pot experiments of **Muriu et al. (2012)** (*Journal of Animal Ecology*), which measured how many *An. gambiae* larvae survive to pupation at three starting densities:

| Larval density | Survival to pupation |
|---|---|
| 333 larvae/m² | 43% |
| 1,330 larvae/m² | 32% |
| 5,322 larvae/m² | 9% |

Two standard mathematical curves fit these three points almost equally well:
1. **Exponential (scramble competition, overcompensatory):** `S(L) = 0.479 * exp(-L / 3229)` (`R^2 = 0.9997`)
2. **Beverton-Holt (contest competition, compensatory):** `S(L) = 0.532 / (1 + L / 1601)` (`R^2 = 0.9656`)

Because three data points cannot tell these two curves apart, the simulation always runs **both**.

### Why `PHI` had to be introduced

Notice a mismatch right away: White et al.'s adult demography requires **~1.05%** total egg-to-adult survival to keep a population steady, yet Muriu et al.'s *lowest* measured pupation survival is **9%**. Why? Because Muriu's clay pots were sheltered and excluded predators (water beetles, tadpoles), drying out, and rain flushing. They isolated larval competition and removed everything else that kills larvae in nature.

In an earlier version of this model (v3), we mistakenly treated Muriu's pot survival as total field survival. To force survival down from 9% to 1%, the model had to push equilibrium larval density up to **11,200 larvae/m²**, more than double the highest density Muriu ever measured. Out in that extrapolated region, the exponential and Beverton-Holt curves diverge by **4.46x** and even predict opposite signs for the trap effect (one predicted suppression, the other predicted a "hydra effect" where traps increased mosquitoes).

Fixing this was straightforward. Total field survival is written as:

```
S_field(L) = PHI * S_Muriu(L)
```

Here `PHI` is density-independent field larval survival. `PHI` is **not guessed**. It is derived directly from requiring the untreated population to sit at equilibrium inside Muriu's measured density range (`333` to `5,322` larvae/m²). That forces `PHI` into `0.03` to `0.16` (meaning 84% to 97% of larvae die from predators, drying, or flushing before competition even kicks in; for example, `PHI = 0.0558` at 2,500 larvae/m² under the exponential curve).

Inside Muriu's actual measured range, the exponential and Beverton-Holt curves agree closely (`1.02x` apart at 333/m², `1.06x` at 2,500/m², and `1.33x` at 5,322/m²). The choice of curve shape can no longer flip the sign of our results.

### The constraint triangle

Three pieces of information all bear on the standing larval density, and they do not line up perfectly:

| Source | What it implies |
|---|---|
| Muriu et al. (2012) | Competition measured across **333 to 5,322 larvae/m²** |
| Ndenga et al. (2011) | Field puddle productivity of 1.8 adults/m²/week implies **~57 larvae/m²** |
| This constant-habitat ABM | Self-regulating control arm requires **>= ~1,000 larvae/m²** |

Below ~1,000 larvae/m², larval competition is too weak to hold a constant-habitat simulation steady, so our operating band is `1,000` to `5,000` larvae/m². In the real world, populations at low larval densities (~57/m²) are almost certainly regulated by rainfall creating and drying out puddles over the seasons (which is how White et al. 2011 model carrying capacity `K(t)`). Holding habitat area constant over the year is the biggest structural simplification left in this model.

## What `run_population_model.py` found on one hectare

The main driver `run_population_model.py` passes all 11 component self-tests, calibrates the habitat area so an untreated control holds ~500 adults/ha (all six control arms stay stationary at `0.98x` to `1.01x`), and then sweeps station density from 0 to 50 stations/ha across both density-dependence forms and three larval operating densities (1,000, 2,500, and 5,000 larvae/m²) for 365 days over 9 random seeds.

The result on a **1-hectare** treated plot (`population_model_results.txt`, section [5]) is striking: **nothing happens.**

| Stations/ha | exp @1000 | exp @2500 | exp @5000 | B-H @1000 | B-H @2500 | B-H @5000 |
|---|---|---|---|---|---|---|
| 1 | +0.4% | -0.4% | +0.2% | +0.2% | +0.7% | -0.4% |
| 2 | -0.2% | +0.5% | +0.2% | -0.1% | +0.4% | -0.6% |
| 4 | +0.4% | -0.6% | 0.0% | +0.4% | +0.2% | -0.8% |
| 8 | +0.1% | -0.8% | +0.3% | -0.1% | +0.1% | +0.1% |
| 16 | -0.4% | -0.3% | +0.5% | +0.3% | +0.4% | +0.3% |
| 24 | +0.4% | -0.5% | -0.1% | 0.0% | +0.2% | -0.5% |
| 50 | +0.2% | -0.7% | +0.5% | -0.1% | +0.1% | 0.0% |

Every single cell sits between `-0.8%` and `+0.7%` (standard error ~0.22% per cell), with zero upward trend as you add stations. Switching between the three CAD interception radii (`port_equivalent`, `feeder_array`, `silhouette`) in section [6] gives the exact same flat noise around 0%.

Why? Because a 1-hectare square is only 100 m across. At a net daily mosquito displacement of 100 m/day, a 1-hectare plot swaps **100% of its adult mosquitoes with the untreated surroundings every single day**. Fresh mosquitoes from outside refill the plot faster than any number of sugar stations can suppress it. A 1-hectare deployment is not a smaller version of a large deployment; it fails completely.

## Known bug to avoid in `run_population_model.py` section [8]

If you read the bottom of `outputs/population_model_results.txt`, section [8] prints a block-size table that reports ~5.1% to 5.4% reduction at 1 hectare and 17.0% at 10 km². **Do not quote section [8].**

Our audit caught two linked bugs (tracked as F23 and F24 in the project audit):
1. Section [8] divides open-system treated arms (with immigration/emigration turned on) by a **closed-system** equilibrium (with exchange turned off).
2. In `agent_based_model.py`, arriving immigrants had their gonotrophic clock reset to zero instead of drawn uniformly across the 3-day cycle, causing any open control arm to sit 5% to 9% below the closed equilibrium even with **zero stations**.

Because of that baseline mismatch, section [8] inflates every block size by a fake 5% to 9% offset. For all block-size numbers, use the properly matched per-area controls in `run_developmental_sterility.py` and `outputs/reach_reading_table.json` (covered in [05_developmental_sterility_and_scale.md](05_developmental_sterility_and_scale.md)).
