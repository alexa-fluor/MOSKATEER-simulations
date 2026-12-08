# 6. In-Mosquito Delivery Model (Vesicle-to-Gonad RNAi Budget)

**Code:** [`delivery_model.py`](delivery_model.py), [`generate_delivery_data.py`](generate_delivery_data.py)  
**Outputs:** [`outputs/delivery_model_results.txt`](../outputs/delivery_model_results.txt), [`outputs/delivery_model.json`](../outputs/delivery_model.json)  
**Related figures:** [`figures/expression-load.png`](../figures/expression-load.png), [`figures/budget-waterfall.png`](../figures/budget-waterfall.png), [`figures/sensitivity.png`](../figures/sensitivity.png)

## Why we built this model

In [05_developmental_sterility_and_scale](../05_developmental_sterility_and_scale/README.md), the population simulation gave us a clear target: to suppress a mosquito population by around 10% on a 10 km² block, our engineered *Asaia* strain needs to sterilise at least **50% of the daughters** that carry it through development (`P(sterile) >= 0.5`).

`delivery_model.py` asks whether our actual genetic construct, **pMOSK1** (which expresses HlyF to boost vesicle production, a `tdMCP-2xMTS` fusion protein to tether RNA to the inner membrane, and a Tornado circular amiRNA targeting *mosGILT*), can physically deliver enough guide RNA to a developing pupal ovary to hit that bar.

The honest answer is **no**, and the model pinpoints the exact steps where the RNA budget collapses.

## The biological coincidence that makes this hard

Putting two published datasets side by side reveals the central constraint (`figures/expression-load.png`):

1. **When *mosGILT* is expressed (Yang et al. 2020, Fig S2c):** *mosGILT* transcript levels stay low through the larval instars (bottoming out at `0.025` relative to *rps7* on larval day 8) and then **spike in the female pupa** (`0.285`, about 11 times higher than the larval trough) right as the ovary is being built.
2. **When the bacteria are actually there (Kamel-Urmia et al. 2025):** Because no stage-by-stage bacterial load series exists for *Asaia*, the model uses transstadial colony counts from the mosquito symbiont *Serratia* AS1 for the life-stage shape (and sweeps pupal load from 2 to 100 CFU to cover species differences). Metamorphosis purges the larval gut, so bacterial numbers crash right at the pupal stage:

| Life stage | *Serratia* AS1 load (CFU) |
|---|---|
| Larva (L2) | 1,117 (+/- 275) |
| Larva (L4) | 182 (+/- 33) |
| **Pupa** | **13.4 (+/- 5.2)** |
| Adult male | 1,146 (+/- 283) |
| Adult female | 3,068 (+/- 1,587) |

In short, **the *mosGILT* target peaks at the exact life stage where the symbiont population hits its minimum** (13.4 CFU, about 1.2% of the L2 larval load). Roughly a dozen bacteria have to silence an entire developing ovary in a 15.4-hour pupal window.

## Why only OIMVs can carry the payload

In pMOSK1, the circular amiRNA is transcribed in the bacterial **cytoplasm**, and `tdMCP-2xMTS` anchors it to the cytoplasmic face of the inner membrane.

Conventional outer membrane vesicles (**bleb OMVs**) bud off the outer membrane alone. Their interior is periplasm, not cytoplasm, and a ~150-nucleotide RNA cannot cross the inner membrane on its own. That means **only outer-inner membrane vesicles (OIMVs)**, which capture cytoplasmic contents, can carry our RNA payload.

This introduces a hard multiplier called `f_cyto`: the fraction of all vesicles that are cargo-capable OIMVs. The team's working estimate is `0.1%` (`0.001`, swept from `1e-4` to `1e-2` in the Monte Carlo). That is a **1,000x penalty** applied before the vesicles even leave the bacterium. Worse, **HlyF** is a bleb-OMV driver (Murase et al. 2016); there is no evidence that it increases the OIMV fraction, so it mostly increases the class of vesicles that cannot carry cytoplasmic RNA.

## Monte Carlo results (40,000 draws)

Because almost every step in the in-mosquito vesicle chain is unmeasured (`NEEDS_SOURCE`), the script does not plug in single guesses. Instead, it draws **40,000 log-uniform samples** across the admissible parameter ranges (seed 0, passing all 11 self-tests) under two scenarios:

- **Scenario 1 (pupal delivery only):** Only vesicles produced by the ~13 bacteria during the 15.4-hour pupal window count.
- **Scenario 2 (larval pre-load, matching pMOSK1 as designed):** The much larger larval bacterial population produces amiRNA across the entire 248.6-hour larval stage, and the circular RNA decays into the pupal window according to `GUIDE_HALF_LIFE_HOURS` (swept from 6 hours to 14 days).

| Scenario | Mean `P(sterile)` | Draws with `P(sterile) > 0.5` | Draws with `P(sterile) < 0.05` |
|---|---|---|---|
| S1: Pupal delivery only | 0.000 | 0.0% | 100.0% |
| S2: Larval pre-load (pMOSK1) | 0.0007 (0.001) | 0.0% | 99.7% |

### Why Scenario 1 is physically impossible

Running Scenario 1 backward to ask what gut-to-gonad barrier-crossing fraction (`f_reach`) would be needed to achieve 90% *mosGILT* knockdown gives a median required `f_reach` of **52,370**, and **99.9% of draws require `f_reach > 1`** (more vesicles arriving at the ovary than the pupal bacteria even produce). Pupal-only delivery cannot work under any plausible parameters.

### Where the orders of magnitude go in Scenario 2

Even with larval pre-loading, pMOSK1 falls roughly **9 orders of magnitude short** on the median draw (`delivery_model_results.txt` section [8b], plotted in `figures/budget-waterfall.png`):

| Step in the chain | Factor (median draw) | Running total |
|---|---|---|
| Bacterium-hours across the larval stage | - | `3.48 x 10^4` bact-hours |
| Total vesicle yield (`NEEDS_SOURCE`) | x `58.7` vesicles/cell/h | `2.04 x 10^6` vesicles |
| `f_cyto`, OIMV fraction (`NEEDS_SOURCE`) | x `1.75 x 10^-4` | `356` OIMVs |
| circRNA copies per OIMV (`NEEDS_SOURCE`) | x `3.91` | `1,394` circRNA copies |
| Gut-to-gonad barrier crossing `f_reach` (`NEEDS_SOURCE`) | x `9.48 x 10^-6` | `0.0132` copies in gonad |
| Divided across gonad primordium cells (`NEEDS_SOURCE`) | / `51,800` cells | `2.55 x 10^-7` copies/cell |
| Compared with target *mosGILT* mRNA (`NEEDS_SOURCE`) | / `364` mRNA/cell | **`7.00 x 10^-10` guide:target** |

To get 50% knockdown on that draw requires a guide:target ratio of **~0.586**. Even when we condition Scenario 2 on the longest guide half-lives in the sweep (7 to 14 days), mean `P(sterile)` only edges up to `0.002`.

In the Spearman rank-correlation sensitivity analysis (`figures/sensitivity.png`), the Hill steepness of the knockdown-to-sterility curve (`hill_n`, `-0.835`) is the strongest single driver, followed by barrier crossing (`f_reach`, `+0.284`), vesicle production rate (`omv_rate`, `+0.209`), guide half-life (`+0.173`), copies per vesicle (`+0.146`), target mRNA (`-0.144`), and `f_cyto` (`+0.136`).

## Honest caveats

Every multiplier in the table above after bacterium-hours is `NEEDS_SOURCE`. In particular, `f_reach` (the fraction of vesicles crossing from the gut into the developing gonad) is swept from `10^-6` to `10^-2` as a broad estimate because no published study measures OMV traversal into an insect gonad. That means the exact `P(sterile)` number (`0.0007`) is soft. However, the structural findings do not depend on `f_reach`:
1. Pupal-only delivery is impossible even if `f_reach = 1`.
2. `f_cyto` is a property of vesicle biogenesis, not cargo capture, so improving the `tdMCP-2xMTS` fusion protein cannot fix it.

## What this tells the wet lab to do next

1. **Run a secreted-dsRNA arm alongside the OMV arm.** **Ding et al. (2023)** (*Microbiology Spectrum*) used an *rnc-* gut symbiont (*Serratia fonticola*) secreting free dsRNA directly into the larval gut with **no vesicle step at all**, and achieved **83-87% knockdown and 57.5-65% larval mortality** in *Anopheles* larvae. Free secreted dsRNA skips the `f_cyto` penalty completely. While OMVs do offer nuclease protection and potential uptake advantages (acting on `f_reach`), running a simple secreted-dsRNA construct in parallel is a low-cost backup that already has published proof of concept in the exact same host and life stage.
2. **Measure the five gating numbers in priority order:**
   - Track down or measure `f_cyto` in *Asaia* directly (two-colour fluorescent protein assay + nano-flow cytometry). If `f_cyto` is near zero, the OMV route cannot work regardless of the cargo.
   - Measure total vesicle yield (`+/- HlyF`) by NTA per OD600 per hour.
   - Measure in vivo guide half-life by stem-loop qPCR time course (the guide has to survive ~10 days from larval feeding to the pupal peak).
   - Measure circRNA copies per cargo-positive vesicle (ddPCR on NTA-counted vesicles).
   - Plate *Asaia* CFU in surface-sterilised pupae (repeating Kamel-Urmia et al.'s protocol in our actual chassis species).
