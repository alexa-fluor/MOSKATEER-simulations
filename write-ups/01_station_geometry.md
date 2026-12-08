# 1. Station Geometry and Physical Limits

**Code:** [`station_geometry.py`](../station_geometry.py), [`station_cad/iGEM_Sugar_Trap.step`](../station_cad/iGEM_Sugar_Trap.step), [`station_cad/iGEM_Trap_Roof.step`](../station_cad/iGEM_Trap_Roof.step)  
**Related figures:** [`figures/station-cad.png`](../figures/station-cad.png), [`figures/station-plan.png`](../figures/station-plan.png), [`figures/refill-time.png`](../figures/refill-time.png)

## Why we did this

Earlier versions of our population simulation treated the sugar trap as an abstract point with a guessed "capture radius" of 15 cm (`0.15 m`). That number had no connection to the actual station our hardware team designed. Once the CAD files existed, we wrote `station_geometry.py` to pull every dimension straight from the STEP files and automatically verify them whenever the code runs. If anyone edits the CAD later, the script raises an error so the simulation cannot silently keep using old dimensions.

## What the station actually looks like

Parsing the two STEP files (`iGEM_Sugar_Trap.step` and `iGEM_Trap_Roof.step`) gives the following physical measurements:

| Part | Measured value | Notes |
|---|---|---|
| Feeding ports | 4 vertical tubes, 27.5 mm inner diameter (32.5 mm outer diameter) | Arranged around the stem on a 30 mm pitch radius, 100 mm tall |
| Open bait surface | 23.76 cm² | Sum of the four port mouths; this is both the feeding area and the evaporating surface |
| Bait reservoir | 237.6 mL | Volume of the four feeding tubes combined |
| Central stem bore | 28.9 mL (excluded from reservoir) | Hollow bore of 17.52 mm ID, 120 mm tall |
| Flower head | 100.4 mm outer petal radius | Sits around the feeding tubes |
| Canopy (roof) | 130 mm radius, 33.2 degree slope | Overhangs the flower head by 29.6 mm to shed rain and shade the bait |
| Perch capacity | 37 mosquitoes at once | Based on 942 mm² of port rim area and a 25 mm² footprint per settled mosquito |

### A CAD detail caught by the script

Checking the geometry turned up a small hardware surprise: the four feeding-tube walls fuse into the central stem wall, so it prints as one solid piece, but their hollow interiors do not connect (`30 mm - 13.75 mm = 16.25 mm`, which stays outside the 15 mm outer radius of the stem). Because liquid cannot flow from the stem into the feeding tubes, the script leaves the 28.9 mL stem bore out of the usable bait volume. If the stem is meant to act as extra reservoir space, cross-holes need to be added to the CAD.

## Three ways to read the station's size

Our station is not a suction trap with an intake fan. It is a passive landing-and-feeding station where a mosquito has to land on the head and drink from one of four ports. In the encounter model (covered in [03_effective_attraction_radius.md](03_effective_attraction_radius.md)), we need a single radius `r` representing how big the station looks to a passing mosquito.

The CAD gives exact dimensions, but it cannot tell us how close a mosquito must get before it counts as having "found" the station. Instead of picking one arbitrary number, we carry three clear readings forward through every downstream simulation:

1. **Single-port equivalent (`port_equivalent`, 27.50 mm):** The radius of one circle with the same open area as all four port mouths combined. This is the strict lower bound (the mosquito has to hit the open liquid).
2. **Feeder-array footprint (`feeder_array`, 46.25 mm, default):** The outer circle enclosing all four feeding tubes (`30 mm pitch + 16.25 mm tube outer radius`). This is the part of the station a mosquito has to reach to land and feed.
3. **Whole canopy silhouette (`silhouette`, 130.00 mm):** The full footprint of the roof. This is the upper bound (anywhere under the roof counts as an encounter).

Notice that even the largest dimension on the real station (130 mm) is smaller than the old 150 mm guess. Using the default 46.25 mm radius instead of 150 mm cut every encounter probability in our model by a factor of 3.2, which immediately made our earlier station-density estimates look too optimistic.

## Does port crowding or evaporation limit the station?

### Feeding throughput

With 37 perches around the four port rims and an assumed 5-minute feeding time per visit, a single station can serve **444 meals per hour**. In the agent-based population simulations, adult densities never come close to saturating that limit (you would need more than 1,776 sugar-seeking mosquitoes arriving at one station in a single hour). Adding more feeding ports will not help; getting mosquitoes to find the station in the first place is the real bottleneck.

### Refill interval from water evaporation

Because the bait is a sugar solution (~10% sucrose, water activity ~0.99), water evaporation dominates how fast the reservoir dries out. Mosquito drinking is tiny by comparison (a sugar meal is roughly 1 uL, so even 1,000 meals a day is only 1 mL).

Using a standard mass-transfer evaporation formula (Mackay and Matsugu 1973, implemented in `figures/make_plots.py` for [`figures/refill-time.png`](../figures/refill-time.png)) on the CAD's 23.76 cm² open surface at 25 degrees C:

| Relative humidity | Evaporation rate | Days until 237.6 mL runs dry |
|---|---|---|
| 30% | 8.15 mL/day | 29 days |
| 50% | 5.79 mL/day | 41 days |
| 70% | 3.43 mL/day | 69 days |
| 80% | 2.25 mL/day | 106 days |

This matches the rough 2.4 to 12 mL/day engineering bracket in `parameters.py`. Even in fairly dry weather, the reservoir should last around a month, and in humid malaria-endemic settings it can last two to three months.

## What still needs to be measured

- **Field evaporation check:** Weighing a filled prototype station outdoors over a week will confirm whether the shaded canopy keeps actual evaporation near the low end of this range.
- **Lure depletion (not yet modelled):** Water evaporation tells us how long the station stays sugary, not how long the volatile attractants (acetoin and sulcatone) last before evaporating away. A station that still has sugar water but has lost its smell stops acting as a baited trap.
- **True interception radius:** Which of the three CAD readings (27.5, 46.25, or 130 mm) best matches real mosquito behaviour has to be pinned down experimentally alongside the catch-ratio assay.
