"""
v7 headline: the sterility cascade acting through the DEVELOPMENTAL route.

What changed from v6, and why every number below differs:

  v6   station meal -> male colonised -> mates -> HER sterile
  v7   station meal -> male colonised -> mates -> she carries Asaia
                    -> vertical transfer into her eggs
                    -> silenced through their own development
                    -> HER SONS AND DAUGHTERS emerge sterile

[Yang2020] Fig S5 measured the v6 step and found nothing: 87.4% mosGILT
knockdown in 2-d-old adults, vitellogenin unchanged. mosGILT builds the ovary
during the pupal stage, and every ovariole already carries a primary follicle
at emergence, so an adult female cannot be sterilised this way.

Two consequences pull in opposite directions, which is why the net had to be
simulated rather than argued:
  SLOWER   a one-generation lag, and the effect is gated behind vertical
           transmission (0.44) instead of being amplified by it
  STRONGER it sterilises SONS too ([Yang2020] Fig S2d, 100% of mutant males
           had no testes). An. gambiae females mate once, so each sterile male
           that wins a mating removes a female's entire lifetime output. The
           station reaches males 8x more often than females ([Gary2006]).

    python run_developmental_sterility.py            # ~6 min on 10 cores
    python run_developmental_sterility.py --quick    # ~1 min
"""
import os
import copy
import json
import sys
from concurrent.futures import ProcessPoolExecutor

_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
for _d in ("01_station_geometry", "02_diel_feeding_schedule", "03_effective_attraction_radius", "04_population_lifecycle_model"):
    _p = os.path.join(_ROOT, _d)
    if _p not in sys.path:
        sys.path.insert(0, _p)

import numpy as np

import agent_based_model as abm
import parameters as prm
from run_population_model import calibrate_habitat

AREA = 1024.0          # treated block, ha (10 km2) - as the v6 headline table
OP_LARVAL = 2500.0     # larvae/m2, mid of the admissible band
STATIONS = [1, 2, 4, 8, 16, 24, 50]
SEEDS = [1, 2, 3, 4, 5, 6, 7, 8, 9]
DAYS = 365
TAIL_D = 30            # averaging window at the end of the run


TARGET_ADULTS_PER_HA = 480.0
_HAB = None


def base_cfg(**kw):
    c = abm.Config(days=DAYS, area_ha=1.0, treated_area_ha=AREA,
                   target_larval_density=OP_LARVAL,
                   seed_adults_per_ha=TARGET_ADULTS_PER_HA)
    if _HAB is not None:
        c.habitat_m2_per_ha = _HAB
    for k, v in kw.items():
        setattr(c, k, v)
    return c


def _run(job):
    cfg, seed = job
    h = abm.Sim(cfg, seed).run()
    tail = h[-TAIL_D * 24:]
    return {
        "adults": float(tail[:, 2].mean()),
        "females": float(tail[:, 3].mean()),
        "asaia": float(tail[:, 4].mean()),
        "sterile_f": float(tail[:, 5].mean()),
        "traj": h[::24, 2].tolist(),
    }


def sweep(pool, cfgs):
    jobs = [(c, s) for c in cfgs for s in SEEDS]
    out = list(pool.map(_run, jobs))
    return [out[i * len(SEEDS):(i + 1) * len(SEEDS)] for i in range(len(cfgs))]


def mean(rs, k):
    return float(np.mean([r[k] for r in rs]))


def main():
    quick = "--quick" in sys.argv
    stations = [8, 24] if quick else STATIONS
    seeds = SEEDS[:1] if quick else SEEDS
    globals()["SEEDS"] = seeds

    line = "=" * 78
    print(line)
    print("MOSKATEER v7 - sterility through the developmental route")
    print(line)
    print(f"\ntreated block {AREA:g} ha · {OP_LARVAL:g} larvae/m² · "
          f"{DAYS} d · {len(seeds)} seed(s) · radius {abm.Config().r_trap_key}")

    # Habitat area is the free scale parameter; solve it against the observed
    # adult density on the CLOSED system, exactly as run_population_model.py does, so these
    # numbers sit on the same footing as the v6 table.
    hab, got = calibrate_habitat(TARGET_ADULTS_PER_HA, base_cfg(), days=DAYS)
    globals()["_HAB"] = hab
    print(f"\nhabitat calibrated: {hab:.2f} m²/ha "
          f"(closed-system control landed at {got:.0f} adults/ha)")

    with ProcessPoolExecutor() as pool:
        # ---------- control ----------
        ctrl = sweep(pool, [base_cfg(n_traps=0)])[0]
        c_adults = mean(ctrl, "adults")
        print(f"\ncontrol arm: {c_adults:.0f} adults/ha "
              f"(seed spread {min(r['adults'] for r in ctrl):.0f}"
              f"-{max(r['adults'] for r in ctrl):.0f})")

        # ---------- [1] the headline sweep ----------
        print("\n[1] REDUCTION IN ADULTS vs UNTREATED CONTROL")
        print("    developmental route, P(sterile|carried through development)"
              f" = {abm.Config().p_sterile_developmental:.3f}")
        print("    (the ceiling from [Yang2020] Fig S1a: 35/46 of WT controls laid)")
        cfgs = [base_cfg(n_traps=n) for n in stations]
        res = sweep(pool, cfgs)
        print(f"\n    {'traps/ha':>9}{'adults':>9}{'reduction':>11}"
              f"{'Asaia+':>9}{'sterile ♀':>11}")
        table = []
        for n, rs in zip(stations, res):
            a = mean(rs, "adults")
            red = 1.0 - a / c_adults
            table.append({"traps": n, "adults": a, "reduction": red,
                          "asaia": mean(rs, "asaia"),
                          "sterile_f": mean(rs, "sterile_f")})
            print(f"    {n:>9}{a:>9.0f}{100 * red:>10.1f}%"
                  f"{mean(rs,'asaia'):>9.0f}{mean(rs,'sterile_f'):>11.0f}")

        # ---------- [1b] the same pipeline, the OLD mechanism ----------
        # The only honest way to say what the correction cost. v6's published
        # table came from run_population_model.py, which calibrates differently and seeds
        # differently, so comparing against it would confound mechanism with
        # pipeline. Instead: same script, same seeds, same calibrated habitat,
        # cascade flipped back to v6 - sterilise the colonised ADULT female at
        # the old 0.80 design target, nobody sterilised developmentally.
        print("\n[1b] WHAT THE CORRECTION COST - identical pipeline, both cascades")
        v6cfgs = [base_cfg(n_traps=n, p_sterile_adult=0.80,
                           p_sterile_developmental=0.0) for n in stations]
        res_v6 = sweep(pool, v6cfgs)
        print(f"\n    {'traps/ha':>9}{'v6 adult route':>16}{'v7 developmental':>18}"
              f"{'delta':>9}")
        compare = []
        for n, rs6, rs7 in zip(stations, res_v6, res):
            r6 = 1.0 - mean(rs6, "adults") / c_adults
            r7 = 1.0 - mean(rs7, "adults") / c_adults
            compare.append({"traps": n, "v6": float(r6), "v7": float(r7)})
            print(f"    {n:>9}{100 * r6:>15.1f}%{100 * r7:>17.1f}%"
                  f"{100 * (r7 - r6):>8.1f}")
        print("\n    The v6 column is NOT a prediction - [Yang2020] Fig S5 measured")
        print("    that mechanism at zero. It is here only to show the size of the")
        print("    correction, isolated from every other difference between runs.")

        # ---------- [1c] radius x station density, as the v6 page tabulates ----
        print("\n[1c] BY INTERCEPTION RADIUS - the three CAD readings")
        RKEYS = ["port_equivalent", "feeder_array", "silhouette"]
        rad_cfgs = [base_cfg(n_traps=n, r_trap_key=k)
                    for k in RKEYS for n in stations]
        rad_res = sweep(pool, rad_cfgs)
        radius = {k: [] for k in RKEYS}
        for i, k in enumerate(RKEYS):
            for j, n in enumerate(stations):
                rs = rad_res[i * len(stations) + j]
                radius[k].append(float(1.0 - mean(rs, "adults") / c_adults))
        import station_geometry as _geo
        print(f"\n    {'traps/ha':>9}" + "".join(
            f"{k + ' ' + format(1000 * _geo.R_TRAP_CANDIDATES[k], '.1f') + 'mm':>22}"
            for k in RKEYS))
        for j, n in enumerate(stations):
            print(f"    {n:>9}" + "".join(
                f"{100 * radius[k][j]:>21.1f}%" for k in RKEYS))

        # ---------- [1d] block size - the v6 headline sensitivity ----------
        print("\n[1d] BY TREATED BLOCK SIZE - 24 stations/ha")
        AREAS = [1.0, 16.0, 256.0, 1024.0, 16384.0]
        ALAB = {1.0: "1 ha", 16.0: "16 ha", 256.0: "2.6 km²",
                1024.0: "10 km²", 16384.0: "164 km²"}
        a_t = sweep(pool, [base_cfg(n_traps=24, treated_area_ha=a) for a in AREAS])
        a_c = sweep(pool, [base_cfg(n_traps=0, treated_area_ha=a) for a in AREAS])
        area = []
        print(f"\n    {'block':>9}{'control':>10}{'treated':>10}{'reduction':>11}")
        for a, rt, rc in zip(AREAS, a_t, a_c):
            ac, at = mean(rc, "adults"), mean(rt, "adults")
            r = 1.0 - at / ac
            area.append({"area_ha": a, "label": ALAB[a], "reduction": float(r)})
            print(f"    {ALAB[a]:>9}{ac:>10.0f}{at:>10.0f}{100 * r:>10.1f}%")
        print("\n    Unchanged from v6 in shape: the exchange term goes as")
        print("    1/sqrt(area), so a small block is refilled from outside faster")
        print("    than any station density can deplete it. The generation lag")
        print("    makes this WORSE, because the refill runs for a cycle longer")
        print("    before the first sterile offspring emerge.")

        # ---------- [2] the generation lag ----------
        print("\n[2] THE GENERATION LAG - reduction vs time, 24 stations/ha")
        i24 = stations.index(24) if 24 in stations else -1
        tr_t = np.mean([r["traj"] for r in res[i24]], axis=0)
        tr_c = np.mean([r["traj"] for r in ctrl], axis=0)
        lag = []
        for d in (30, 60, 90, 120, 180, 270, 365):
            if d < len(tr_t):
                r = 1.0 - tr_t[d] / tr_c[d]
                lag.append({"day": d, "reduction": float(r)})
                bar = "#" * max(0, int(round(100 * r / 2)))
                print(f"    day {d:>3}   {100 * r:>6.1f}%  {bar}")
        print("\n    v6 sterilised the female that was colonised, so its effect")
        print("    appeared within one gonotrophic cycle. v7 has to wait for her")
        print("    eggs to become adults - an aquatic stage of "
              f"{abm.Config().aquatic_days:.0f} d plus maturation.")

        # ---------- [3] where the effect comes from ----------
        print("\n[3] DECOMPOSITION - which half of the mechanism is doing the work")
        print("    Sterile males cannot be switched off independently of sterile")
        print("    females in the biology, but they can in the model, so:")
        variants = [
            ("both sexes (as modelled)", {}),
            ("daughters only, sons fertile", {"_sons": False}),
        ]
        dec = []
        for lbl, kw in variants:
            c = base_cfg(n_traps=24)
            if kw.get("_sons") is False:
                c = copy.copy(c)
                c.sons_sterile = False
            rs = sweep(pool, [c])[0]
            a = mean(rs, "adults")
            r = 1.0 - a / c_adults
            dec.append({"label": lbl, "reduction": float(r)})
            print(f"    {lbl:<30}{100 * r:>7.1f}%")

        # ---------- [4] sensitivity to the one open parameter ----------
        print("\n[4] SENSITIVITY TO P(sterile | carried through development)")
        print("    The delivery chain that sets this is modelled in delivery_model.py and")
        print("    is dominated by two unmeasured terms, so it is swept here.")
        ps_vals = [0.0, 0.1, 0.25, 0.5, 0.761]
        cfgs = [base_cfg(n_traps=24, p_sterile_developmental=p) for p in ps_vals]
        res_ps = sweep(pool, cfgs)
        sens = []
        print(f"\n    {'P(sterile)':>11}{'reduction':>11}")
        for p, rs in zip(ps_vals, res_ps):
            r = 1.0 - mean(rs, "adults") / c_adults
            sens.append({"p_sterile": p, "reduction": float(r)})
            print(f"    {p:>11.3f}{100 * r:>10.1f}%")

    out = {"compare_v6_v7": compare, "radius": radius,
           "radius_keys": RKEYS, "stations": stations, "area_sweep": area,
           "area_ha": AREA, "larval": OP_LARVAL, "days": DAYS,
           "seeds": seeds, "control_adults": c_adults,
           "table": table, "lag": lag, "decomposition": dec,
           "sensitivity_p_sterile": sens,
           "p_sterile_developmental": abm.Config().p_sterile_developmental}
    json.dump(out, open(os.path.join(_ROOT, "outputs", "developmental_sterility.json"), "w"), indent=1)
    print("\noutputs/developmental_sterility.json written")
    print(line)


if __name__ == "__main__":
    main()
