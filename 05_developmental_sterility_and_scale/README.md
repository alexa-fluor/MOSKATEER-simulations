# 5. Developmental Sterility, Block-Size Scaling, and Robustness Sweeps

**Code:** [`run_developmental_sterility.py`](run_developmental_sterility.py), [`generate_reach_reading_table.py`](generate_reach_reading_table.py), [`generate_robustness_grid.py`](generate_robustness_grid.py), [`generate_trajectory_grid.py`](generate_trajectory_grid.py)  
**Outputs:** [`outputs/developmental_sterility_results.txt`](../outputs/developmental_sterility_results.txt), [`outputs/developmental_sterility.json`](../outputs/developmental_sterility.json), [`outputs/reach_reading_table.json`](../outputs/reach_reading_table.json), [`outputs/robustness_grid.json`](../outputs/robustness_grid.json), [`outputs/trajectory_grid.json`](../outputs/trajectory_grid.json)  
**Related figures:** [`figures/block-size.png`](../figures/block-size.png), [`figures/residence-time.png`](../figures/residence-time.png), [`figures/mechanism-correction.png`](../figures/mechanism-correction.png), [`figures/radius-readings.png`](../figures/radius-readings.png), [`figures/sterility-sensitivity.png`](../figures/sterility-sensitivity.png), [`figures/robustness-grid.png`](../figures/robustness-grid.png)

## The biology correction that changed the whole model (v6 to v7)

Early versions of our project assumed a direct adult mechanism: a male picks up engineered *Asaia* at a sugar station, mates with a female, passes her *Asaia*, and the amiRNA against *mosGILT* makes that adult female sterile.

When we read the full supplementary data of **Yang et al. (2020)** (*Journal of Experimental Medicine* 217:e20190682), that assumption fell apart. In Figure S5, Yang et al. injected *mosGILT* dsRNA into 2-day-old adult *An. gambiae* females (right in the mating window) and achieved **87.4% mRNA knockdown**. Nothing happened: vitellogenin levels in the fat body did not change. The reason is developmental biology. *mosGILT* is needed to **build** the ovary during the pupal stage (acting through the germ-cell gene *zpg*, confirmed by Arora et al. 2024). By the time an adult female emerges and mates, her ovaries already have their primary follicles.

So the actual causal chain has to go through the **next generation**:

1. Male visits a sugar station and gets colonised (`P = 0.65`, Favia et al. 2007).
2. Colonised male mates with a female and transfers *Asaia* venereally (`P = 0.50`, Favia et al. 2007; lower bound on n = 16).
3. Female passes *Asaia* vertically into her eggs and it persists to emerging adults (`P = 0.44`, Mancini et al. 2016).
4. *Asaia* delivers amiRNA during the offspring's larval and pupal development, so **her daughters and sons emerge sterile** (Yang et al. 2020 Fig S2d showed 100% of *mosGILT* mutant males also lacked testes).

### The 0.761 sterility ceiling

There was a second correction from the same paper. In Yang et al. Figure S1a, 0 of 48 *mosGILT*-null mutant females laid eggs, which sounds like 100% sterility. However, only **35 of 46 wild-type control females (76.1%)** laid eggs in the same assay. Any sterility probability scored on that assay cannot exceed `0.761`. Earlier runs that used `0.80` or `1.00` were above what untreated wild-type controls achieved.

Multiplying all four cascade steps together gives an end-to-end biological efficiency of `0.65 * 0.50 * 0.44 * 0.761 = 0.109` at the absolute biological ceiling, before accounting for any RNA delivery losses.

### What the v6-to-v7 correction cost

Running both cascades through the exact same simulation on a 10 km² block (`1,024 ha`, 2,500 larvae/m², 9 seeds, 365 days, `feeder_array` radius) shows how much the developmental lag cuts suppression (`developmental_sterility_results.txt` section [1b]):

| Stations/ha | Old adult-sterility assumption (falsified) | Corrected developmental route (v7) | Difference |
|---|---|---|---|
| 1 | 3.9% | 0.7% | -3.3 pt |
| 4 | 11.7% | 6.3% | -5.4 pt |
| 8 | 16.2% | 6.7% | -9.5 pt |
| 16 | 20.4% | 10.8% | -9.6 pt |
| 24 | 27.5% | 11.1% | -16.5 pt |
| 50 | 33.5% | 15.3% | -18.2 pt |

The developmental route roughly halves suppression at every station density, and introduces a **generation lag**: at 24 stations/ha, adult reduction is still `-1.4%` at day 30, reaches `3.7%` at day 60, and only hits `10.1%` at day 90, because you have to wait for the first cohort of sterile offspring to grow through the 11-day aquatic stage and enter the adult population.

One silver lining: because *mosGILT* also sterilises sons and *An. gambiae* females only mate once, sterile males remove an entire female's lifetime egg output when they win a mating. Switching male sterility off in the model (`run_developmental_sterility.py` section [3]) drops the 24 stations/ha reduction from **11.1%** down to **6.5%**. Nearly half of the effect comes from sterile sons.

## The governing result: residence time and block size

Why did 1 hectare fail in [04_population_lifecycle_model](../04_population_lifecycle_model/README.md) while 10 km² gave 11.1%? Everything about deployment scale comes from one geometric formula.

For a square treated block of area `A` hectares, the mean chord length (average straight-line distance across the block, `4 * Area / Perimeter`) is:

```
L = 100 * sqrt(A)   metres
```

If an adult mosquito has a net daily displacement of `delta` metres/day, the fraction of the block's population exchanged with the untreated surroundings each day is `delta / L`, and the average time a mosquito spends inside the treated block (**residence time**) is:

```
residence_time = L / delta = (100 / delta) * sqrt(A)   days
```

At our central displacement estimate of `delta = 100 m/day` (derived from mark-release-recapture data in Gambia and Kenya), this simplifies to a memorable rule of thumb: **residence time in days equals `sqrt(area in hectares)`**.

| Block size | Residence time (`delta = 100 m/day`) | Share of 10.42-day adult lifespan |
|---|---|---|
| 1 ha | 1.0 day | 10% |
| 16 ha | 4.0 days | 38% |
| 256 ha (2.6 km²) | 16.0 days | 154% |
| 1,024 ha (10 km²) | 32.0 days | 308% |

Setting residence time equal to the mean adult lifespan (`1 / mu = 10.42 days`) gives the **crossover block size** where a treated area finally holds mosquitoes long enough for the stations to act on them:

```
A_crossover = (delta / (100 * mu))^2
```

At `delta = 100 m/day`, that crossover is **109 ha (about 1.1 km²)**. Because it scales as `delta^2`, this single unmeasured movement parameter sets the entire deployment footprint:

| Net daily displacement `delta` | Crossover block size |
|---|---|
| 50 m/day | 27 ha (0.27 km²) |
| 100 m/day | 109 ha (1.1 km²) |
| 200 m/day | 434 ha (4.3 km²) |
| 400 m/day | 1,736 ha (17.4 km²) |

### Suppression across block sizes

At 24 stations/ha and the `0.761` sterility ceiling (`feeder_array` radius, 9 seeds), comparing `run_developmental_sterility.py` [1d] (mean over seeds 1-9) against the independent `reach_reading_table.json` run (median over seeds 11-99):

| Treated block | `run_developmental_sterility.py` [1d] | `reach_reading_table.json` |
|---|---|---|
| 1 ha | -0.1% | -0.5% |
| 2.6 km² (256 ha) | 4.7% | 3.5% |
| 10 km² (1,024 ha) | 11.1% | 10.1% |
| 164 km² (16,384 ha) | 32.9% | 29.3% |

*(Note: `run_developmental_sterility.py` [1d] also prints a 16 ha row at 0.5%, but we do not quote it as a trend point because its control arm happened to land unusually low at 435 adults/ha compared to 447-472 for every neighbouring block, and an 18-seed check straddles zero.)*

This block-size law also offers a clean explanation for the **ATSB Phase III field trials** (Ashton et al. 2026), which deployed up to 23.6 bait stations/ha across Kenya, Mali, and Zambia and found **no statistically significant effect on any randomised endpoint**, even though an observational within-trial density gradient showed an IRR of 0.81 per +10 stations/ha on clinical malaria incidence. Plot size, not station density, is the binding constraint.

## Sensitivity sweeps and what the construct must achieve

### 1. Sensitivity to CAD interception radius (`reach_reading_table.json` and [1c])

At 24 stations/ha on a 10 km² block (`run_developmental_sterility.py` [1c]):
- `port_equivalent` (27.5 mm): **9.9%** reduction
- `feeder_array` (46.25 mm, default): **11.1%** reduction
- `silhouette` (130.0 mm): **16.2%** reduction

Across all three physical readings of the CAD, the reduction is positive and sits in the 10% to 16% band.

### 2. Inverting the model: required `P(sterile)` ([4])

Because `P(sterile | carried through development)` is unmeasured, section [4] of `run_developmental_sterility.py` sweeps it from `0.0` to the `0.761` ceiling at 24 stations/ha on 10 km²:

| `P(sterile)` | Adult reduction |
|---|---|
| 0.000 | 0.6% (noise) |
| 0.100 | 4.3% |
| 0.250 | 5.5% |
| 0.500 | 10.4% |
| 0.761 (ceiling) | 11.1% |

This sets a concrete engineering requirement for the genetic construct: **to get roughly a 10% population reduction at 24 stations/ha on a 10 km² block, the construct must achieve `P(sterile) >= 0.5`.**

### 3. Robustness across density-dependence forms and larval crowding (`robustness_grid.json`)

`generate_robustness_grid.py` sweeps all 6 ecological combinations (Exponential and Beverton-Holt curves at 1,000, 2,500, and 5,000 larvae/m²) across three sterility levels (`pessimistic = 0.10`, `baseline = 0.50`, `optimistic = 0.761`) and five block sizes. At 24 stations/ha:

- **At 1 ha:** every single combination stays between `-0.5%` and `+0.7%`.
- **At 10 km² (1,024 ha), optimistic (0.761):** `13.6%` (exp@1000), `10.1%` (exp@2500), `0.8%` (exp@5000); `12.2%` (B-H@1000), `10.4%` (B-H@2500), `5.8%` (B-H@5000).
- **At 164 km² (16,384 ha), optimistic (0.761):** `47.9%` (exp@1000), `29.3%` (exp@2500), `5.0%` (exp@5000); `47.0%` (B-H@1000), `25.7%` (B-H@2500), `16.0%` (B-H@5000).

Two things jump out from this grid:
1. **Standing larval density is the dominant ecological uncertainty**, much larger than the choice between Exponential and Beverton-Holt. Lower larval densities (closer to Ndenga et al.'s field value of 57/m²) give much stronger suppression.
2. **One-at-a-time (OAT) sensitivity** at the 10 km², 24 stations/ha operating point confirms that `P(sterile)` (0% to 10.1%) and `vertical_transmission` (2.1% to 11.9%) move the outcome more than colonisation per meal (1.1% to 6.9%) or venereal transmission (1.4% to 7.6%).

### A note on the boundary condition (finite outside pool in `agent_based_model.py`)

In the v6/v7 exchange model, every colonised mosquito that leaves the treated block is deleted and replaced by a naive mosquito from an infinite outside reservoir. At 1 ha, that discards roughly 16,500 colonised adults per year. `agent_based_model.py` also includes an optional finite-surround pool (`exchange_band_m`, width `W = delta * sqrt(mean life)`) that remembers the *Asaia* and sterility state of emigrants in a buffer band around the block. Testing that pool lifts 2.6 km² and 10 km² by about `+2.2` to `+2.9` percentage points, while leaving 1 ha near zero (`+0.6%`). That confirms the main conclusion: small blocks fail because of residence time, not because of boundary bookkeeping.

## How to read every number in this write-up

All headline reductions above (10-16% at 10 km², ~30% at 164 km²) assume two things:
1. Our lure performs as well as human foot odour (`12.6x` catch ratio).
2. Our construct reaches the biological sterility ceiling (`P(sterile) = 0.761`).

The next write-up ([06_in_mosquito_delivery_model](../06_in_mosquito_delivery_model/README.md)) tests whether the construct can actually get anywhere near `P(sterile) = 0.5`, let alone `0.761`.
