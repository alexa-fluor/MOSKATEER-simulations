"""
Generate the trajectory grid (adults over time by block size and station density).

v6. Two things changed from the data the v5 calculator shipped with:

  * TREATED AREA is now a real axis. The exchange term (parameters.py, mean-chord
    model) scales as 1/sqrt(area), so a 1 ha plot and a 10 km2 block are not
    the same intervention at the same station density. The calculator has
    always had an "area" input; until now it only multiplied the station count.

  * The control arm starts AT equilibrium. v5 seeded adults from an analytic
    estimate that overshot, so every trajectory - treated and untreated alike -
    fell for the first ~100 days while the model relaxed. That transient was
    cosmetic but it made the untreated line look like it was declining.

Writes outputs/trajectory_grid.json.
"""
import os
import copy, json, math, sys, time
_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
for _d in ("01_station_geometry", "02_diel_feeding_schedule", "03_effective_attraction_radius", "04_population_lifecycle_model"):
    _p = os.path.join(_ROOT, _d)
    if _p not in sys.path:
        sys.path.insert(0, _p)
import numpy as np
import parameters as prm, agent_based_model as abm, run_population_model as runner

DENSITIES = (0, 1, 2, 4, 6, 8, 12, 16, 24, 32, 50)
AREAS_HA  = (1, 4, 16, 64, 256, 1024)
SEEDS     = (11, 22, 33, 44, 55, 66, 77, 88, 99)
DAYS      = 365
WEEKLY    = np.arange(0, DAYS + 1, 7)


def tail_mean(h, days=DAYS):
    return float(h[-days * 24 // 4:, 2].mean())


def weekly(h):
    """Adults at each weekly sample point, smoothed over the surrounding 7 d."""
    ad = h[:, 2]
    out = []
    for d in WEEKLY:
        lo, hi = max(0, int(d * 24) - 84), min(len(ad), int(d * 24) + 84)
        out.append(round(float(ad[lo:hi].mean()), 1))
    return out


def main():
    t0 = time.time()
    base = abm.Config(days=DAYS, dd_form="exponential",
                      target_larval_density=2500.0)

    # 1. habitat area is the free scale parameter: solve for 500 adults/ha.
    #    Calibrate on the CLOSED system - exchange off. With exchange on, the
    #    solver chases a population that is partly being topped up from a
    #    hard-coded outside density, and lands ~4x high.
    print("calibrating habitat (closed system) ...", flush=True)
    closed = copy.copy(base); closed.daily_displacement_m = 0.0
    hab, _ = runner.calibrate_habitat(runner.ADULTS_PER_HA_TARGET, closed)
    base.habitat_m2_per_ha = hab

    # 2. closed-system equilibrium, with exchange OFF. This is the density of
    #    the untreated surroundings, and the self-consistent value for the
    #    exchange term: inflow == outflow when inside == outside.
    print("finding untreated equilibrium ...", flush=True)
    c0 = copy.copy(base); c0.n_traps = 0; c0.intervention_on = False
    c0.daily_displacement_m = 0.0
    eq = float(np.median([tail_mean(abm.Sim(c0, s).run()) for s in SEEDS]))
    base.outside_density_per_ha = eq
    base.seed_adults_per_ha = eq
    print(f"  habitat {hab:.1f} m2/ha, untreated equilibrium {eq:.1f} adults/ha",
          flush=True)

    # 3. the grid
    traj, n = {}, 0
    total = len(AREAS_HA) * len(DENSITIES)
    for A in AREAS_HA:
        traj[str(A)] = {}
        for d in DENSITIES:
            cfg = copy.copy(base)
            cfg.treated_area_ha = A
            cfg.n_traps = d
            cfg.intervention_on = d > 0
            hs = [abm.Sim(cfg, s).run() for s in SEEDS]
            series = np.median(np.array([weekly(h) for h in hs]), axis=0)
            traj[str(A)][str(d)] = [round(float(v), 1) for v in series]
            n += 1
            print(f"  [{n:3d}/{total}] area {A:5d} ha  {d:2d} st/ha  "
                  f"-> {np.median([tail_mean(h) for h in hs]):6.1f} adults/ha",
                  flush=True)

    ref = abm.Config()
    out = dict(
        days=[int(x) for x in WEEKLY],
        areas=list(AREAS_HA),
        densities=list(DENSITIES),
        traj=traj,
        equilibrium=round(eq, 1),
        habitat_m2_per_ha=round(hab, 2),
        p_enc={str(d): round(abm.Config(**{**base.__dict__, "n_traps": d,
                                           "intervention_on": d > 0}
                                        ).p_trap_encounter(), 5)
               for d in DENSITIES},
        ear_m=round(ref.ear(), 4),
        r_mm=round(ref.trap_radius_m * 1e3, 2),
        catch_ratio=ref.catch_ratio,
        v=ref.flight_path_m_per_hour,
        displacement_m_per_day=ref.daily_displacement_m,
        cascade=dict(colonise=ref.p_colonise_per_trap_meal,
                     sterile=ref.p_sterile_developmental,
                     venereal=ref.venereal_transmission,
                     vertical=ref.vertical_transmission),
        seeds=list(SEEDS),
    )
    with open(os.path.join(_ROOT, "outputs", "trajectory_grid.json"), "w") as f:
        json.dump(out, f, separators=(",", ":"))
    print(f"\nwrote outputs/trajectory_grid.json ({time.time()-t0:.0f}s)")


if __name__ == "__main__":
    main()
