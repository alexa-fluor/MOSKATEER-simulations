# 3. Effective Attraction Radius and Encounter Rate

**Code:** [`effective_attraction_radius.py`](effective_attraction_radius.py)  
**Related figures:** [`figures/reach-vs-catch.png`](../figures/reach-vs-catch.png)

## Why we did this

To simulate how often a mosquito finds a sugar station, we need an hourly encounter probability. Early in the project, we tried to calculate an "active space" radius by modelling how attractant chemicals diffuse through the air and asking where the air concentration crosses a mosquito's detection threshold (`C_th` in g/m³).

We dropped that approach for a simple reason: **mosquito olfaction papers do not report air concentrations.** For example, Costantini et al. (2001) report a response threshold of `10^-6 g`, which is the amount of chemical loaded onto a filter-paper cartridge, not the concentration in the air. Converting a cartridge loading into an air concentration depends on the exact airflow and headspace physics of the test rig, which is almost never published. Treating a source loading as an air concentration is a unit-level category error.

Entomologists ran into this exact problem decades ago and solved it with **Byers' Effective Attraction Radius (EAR)** (Byers et al. 1989; Byers 2008). Instead of guessing an odour plume, EAR asks a clean empirical question: how big would a passive, unbaited sticky circle have to be to intercept the same number of flying insects as our baited station?

## How the math works

Because interception scales with cross-sectional area (which goes as radius squared), the Effective Attraction Radius is:

```
EAR = r_trap * sqrt(C_baited / C_unbaited)
```

Here `r_trap` is the physical interception radius of the station (from [01_station_geometry](../01_station_geometry/README.md)) and `C_baited / C_unbaited` is the **catch ratio**: how many times more mosquitoes a baited station catches compared to an identical unbaited one.

Once we have `EAR`, a mosquito flying a path length `v` metres in one active hour sweeps out an encounter strip of area `2 * EAR * v`. With `N` stations spread over an area `A` (in m²), the expected number of encounters per hour is:

```
lambda = 2 * EAR * v * N / A
P(encounter in one hour) = 1 - exp(-lambda)
```

One important detail: `v` here is the **total path length** flown along a winding route in an hour (we use 300 m/h as the central value and sweep 50 to 600 m/h), not the straight-line net displacement from a starting point.

## What the numbers look like for our station

Because our actual lure blend (acetoin + sulcatone) has not been tested in a catch-ratio experiment yet, the model uses **human foot odour** from **Schmied et al. (2008)** (*Malaria Journal* 7:230) as a positive control. In that semi-field study with *Anopheles gambiae*, worn-sock odour in an MM-X trap caught 63 mosquitoes/night versus 5/night for a clean sock, giving a catch ratio of **12.6x** (BG-Sentinel in the same study gave 5.8x).

Plugging `12.6x` into the EAR formula across our three CAD radius readings gives:

| CAD reading | Physical radius `r` | EAR at 12.6x catch ratio |
|---|---|---|
| `port_equivalent` (lower bound) | 27.50 mm | 0.098 m |
| `feeder_array` (default) | 46.25 mm | 0.164 m |
| `silhouette` (upper bound) | 130.00 mm | 0.461 m |
| *Old v4 guess (retracted)* | *150.00 mm* | *0.532 m* |

At the default `feeder_array` reading (`EAR = 0.164 m`, `v = 300 m/h`) on 1 hectare:
- 4 stations/ha gives a **3.9%** encounter chance per active hour.
- 8 stations/ha gives **7.6%** per active hour.
- 24 stations/ha gives **21.1%** per active hour.
- 50 stations/ha gives **38.9%** per active hour.

## Working the equation backward: what our lure needs to achieve

Because `EAR = r * sqrt(CR)`, we can flip the formula around and ask: at our station's default radius (`46.25 mm`), how strong does the catch ratio have to be to match each target reach?

- To reach like `port_equivalent` (0.098 m): **4x** catch ratio.
- To reach like `feeder_array` (0.164 m, current default): **13x** catch ratio.
- To reach like `silhouette` (0.461 m): **99x** catch ratio (roughly 8 times stronger than worn-sock odour).

Notice that `feeder_array` needing ~13x while foot odour gives 12.6x is not independent validation; it is just the definition inverted. It is a target for the chemistry team to beat.

## What is still unmeasured (and why it matters)

- **Our blend's catch ratio is unmeasured.** Every downstream population number in this repository should be read as: *what happens if our acetoin + sulcatone lure performs as well as human foot odour.* Foot odour is a strong host cue for blood-seeking females; a sugar-station lure may perform very differently.
- **No male-specific catch ratio exists in the literature.** Schmied et al. (2008) only tested females. Because MOSKATEER relies on males visiting the station 8 times more often than females, the **male catch ratio** is the single highest-value field or semi-field measurement for the trap.
- **Radius and catch ratio cannot be separated by the model.** Only the product `r * sqrt(CR)` enters the encounter rate. When we run a baited-vs-unbaited station assay (same nights, positions swapped, mosquitoes counted by sex), we should record the exact station geometry so it pins down both numbers together.
- **A note on isovaleric acid:** Although it is a documented foot-odour attractant, it cues host-seeking females looking for blood rather than sugar-seeking males, and putting a human-mimicking cue near houses risks pulling biting females toward people. It should only be evaluated if sex-separated catch data show a clear benefit.
