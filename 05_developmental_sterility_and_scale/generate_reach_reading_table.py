"""
Regenerate the interception-radius table (reduction by reading of reach, station density and block size).

The table is a 3 (CAD radius reading) x 7 (station density)
grid. It was generated under v5, so it carries the v5 sterility cascade and a
closed 1 ha box. Under v6 the block area is an axis in its own right, so the
same grid is produced at three block sizes and the page states which one it is
quoting.

Writes outputs/reach_reading_table.json.
"""
import copy, json, math, os, sys, time
from concurrent.futures import ProcessPoolExecutor

_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
for _d in ("01_station_geometry", "02_diel_feeding_schedule", "03_effective_attraction_radius", "04_population_lifecycle_model"):
    _p = os.path.join(_ROOT, _d)
    if _p not in sys.path:
        sys.path.insert(0, _p)

import numpy as np

import agent_based_model as abm, station_geometry as geo, run_population_model as runner

SEEDS    = (11, 22, 33, 44, 55, 66, 77, 88, 99)
DAYS     = 365
STATIONS = (0, 1, 2, 4, 8, 16, 24, 50)
AREAS_HA = (1, 256, 1024, 16384)
R_KEYS   = tuple(geo.R_TRAP_CANDIDATES.keys())
LARVAL   = 2500.0
FORM     = "exponential"

_BASE = None


def _tail(h):
    return float(h[-DAYS * 24 // 4:, 2].mean())


def _init(base):
    global _BASE
    _BASE = base


def _cell(job):
    rkey, area, st = job
    c = copy.copy(_BASE)
    c.r_trap_key = rkey
    c.treated_area_ha = area
    c.n_traps = st
    c.intervention_on = st > 0
    return job, float(np.median([_tail(abm.Sim(c, s).run()) for s in SEEDS]))


def main():
    t0 = time.time()
    base = abm.Config(days=DAYS, dd_form=FORM, target_larval_density=LARVAL)
    closed = copy.copy(base)
    closed.daily_displacement_m = 0.0
    hab, _ = runner.calibrate_habitat(runner.ADULTS_PER_HA_TARGET, closed)
    base.habitat_m2_per_ha = hab
    c0 = copy.copy(base)
    c0.n_traps = 0
    c0.intervention_on = False
    c0.daily_displacement_m = 0.0
    eq = float(np.median([_tail(abm.Sim(c0, s).run()) for s in SEEDS]))
    base.outside_density_per_ha = eq
    base.seed_adults_per_ha = eq
    print(f"habitat {hab:.2f} m2/ha, untreated equilibrium {eq:.1f} adults/ha",
          flush=True)

    jobs = [(r, a, s) for r in R_KEYS for a in AREAS_HA for s in STATIONS]
    got = {}
    with ProcessPoolExecutor(max_workers=max(1, (os.cpu_count() or 2) - 1),
                             initializer=_init, initargs=(base,)) as ex:
        for i, (job, v) in enumerate(ex.map(_cell, jobs, chunksize=1), 1):
            got[job] = v
            if i % 20 == 0 or i == len(jobs):
                print(f"  [{i:3d}/{len(jobs)}] {time.time()-t0:4.0f}s", flush=True)

    out = {"radii_mm": {k: round(v * 1e3, 2)
                        for k, v in geo.R_TRAP_CANDIDATES.items()},
           "stations": list(STATIONS), "areas": list(AREAS_HA),
           "form": FORM, "larval": int(LARVAL), "seeds": list(SEEDS),
           "days": DAYS, "habitat_m2_per_ha": round(hab, 3),
           "equilibrium": round(eq, 1), "table": {}}
    for area in AREAS_HA:
        out["table"][str(area)] = {}
        for r in R_KEYS:
            ctrl = got[(r, area, 0)]
            out["table"][str(area)][r] = [
                round(100.0 * (1.0 - got[(r, area, s)] / ctrl), 1)
                for s in STATIONS]
    with open(os.path.join(_ROOT, "outputs", "reach_reading_table.json"), "w") as f:
        json.dump(out, f, indent=1)
    print(f"wrote outputs/reach_reading_table.json ({time.time()-t0:.0f}s)")


if __name__ == "__main__":
    main()
