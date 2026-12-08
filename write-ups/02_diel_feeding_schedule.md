# 2. Diel Sugar-Feeding Schedule

**Code:** [`diel_feeding_schedule.py`](../diel_feeding_schedule.py)  
**Related figures:** [`figures/sugar-feeding.png`](../figures/sugar-feeding.png)

## Why we did this

Mosquitoes do not feed at a steady rate around the clock, and males and females have very different sugar-feeding habits. If a simulation assumes that every mosquito seeks sugar at the same constant rate all day, it misses both the timing of visits and the huge gap between the sexes. `diel_feeding_schedule.py` builds a 24-hour hourly probability table directly from published behavioural observations so the population model knows when mosquitoes are actually looking for a sugar meal.

## Where the numbers come from

The module transcribes the experimental findings of **Gary and Foster (2006)** (*Medical and Veterinary Entomology* 20:308-316) on *Anopheles gambiae* under a 13-hour light / 11-hour dark photoperiod with crepuscular transitions:

- **Daytime (hours 0 to 12, photophase):** Sugar feeding and flight are virtually absent for both sexes, so the hourly probability is set to `0`.
- **Dusk (hour 13):** A sharp burst of activity right before dark. Nearly half of all males visit a sugar feeder in a single 30-minute window.
- **Night (hours 14 to 23, scotophase):** Male activity drops to about one-third of the dusk peak and stays steady until dawn. Females dip slightly in the first few hours of night (hours 14 to 16), return to their dusk peak level for the middle of the night (hours 17 to 22), and drop off sharply just before dawn (hour 23).

The script assigns relative weights matching those shapes and then scales them so the 24-hour sums match the measured daily totals from the same paper:

- **Males:** `2.02` sugar meals per day (`+/- 0.11`, n = 15 males over 130 nights). At the dusk peak (hour 13), a male's probability of seeking sugar is `0.466` in that single hour.
- **Females:** `0.25` sugar meals per day (roughly one sugar meal every four days) when they have daily access to blood and egg-laying sites.

In addition, Gary and Foster observed that for **48 hours after a blood meal**, inseminated females stop flying and almost never feed on sugar (only 2 sugar meals observed across 98 gonotrophic cycles in 32 females). The population model enforces this 48-hour block directly on gravid females.

## Why this matters for the whole project

This single dataset is the main justification for MOSKATEER's **male-first** strategy:

1. **Males visit sugar stations about 8 times more often than females** (`2.02` vs `0.25` meals/day).
2. **Gravid females are unreachable for two out of every three days** of their egg-laying cycle.

In our traced population runs (`outputs/robustness_grid.json`), at 24 stations per hectare, **42.5% of males** reach a station on a given day compared to only **2.75% of females**. Because of that asymmetry, roughly **70% of all colonised females** in the simulation acquire *Asaia* from a colonised male during mating (venereal transmission), and only 30% pick it up by visiting a sugar station themselves.

## Limits and caveats

- **The female rate is probably pessimistic for field conditions.** Gary and Foster gave their lab females blood and oviposition sites every single night. Wild females that have to wait longer between blood meals take more sugar meals to stay alive. That means our model slightly underestimates how often wild females visit the station directly.
- **Hour-by-hour interpolation.** The paper gives exact daily totals and a detailed qualitative description (plus plots) of the dusk and night curves, so the relative weights at each specific hour are transcribed from the paper's description and scaled to hit the exact daily sums. Running `python diel_feeding_schedule.py` checks that the daily totals, zero daytime activity, dusk peak, and male-over-female dominance all hold.
