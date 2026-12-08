"""
Generate the robustness grid and the supporting tables quoted on the wiki's
Modelling page (feeding shares, exchange with the surroundings, route shares).

The wiki ships precomputed arrays rather than running the model in the browser,
so they have to be regenerated whenever parameters.py moves. They were last
generated under v5, which means they carry the v5 sterility cascade and the v5
closed-box landscape. Both are wrong now:

  * three of the four cascade probabilities are SOURCED as of v6
    ([Favia2007], [Mancini2016]) and the fourth is a declared design target
    with a ceiling from [Yang2020];

  * the landscape is no longer a closed box topped up by a constant
    2 adults/ha/day. It is the mean-chord exchange model, lambda = DELTA /
    (100*sqrt(A)), so TREATED BLOCK AREA is now an axis of every result.

Writes outputs/robustness_grid.json.

Scenario band, v7
-----------------
v5 swung all three of colonise / sterile / venereal together, because none of
them had a value. From v6 only P(sterile | colonised) is still open, so the band
varies that one parameter alone and holds the three sourced values fixed. The
band is narrower AND it means something different: it is now the spread over
one unmeasured probability, not over a three-dimensional guess.

v7 corrected the band itself. The v6 points (0.30 / 0.80 / 1.00) ran the model
ABOVE its own admissible ceiling: parameters.py declares P_STERILE_DEVELOPMENTAL
with hi=0.761, because [Yang2020] Fig S1a scored only 35/46 = 0.761 of WILD-TYPE
control females as laying at all, so no intervention scored the same way can
exceed 0.761. The band is now three of the five points run_developmental_sterility.py sweeps, all
inside [0, 0.761]:

  pessimistic   P(sterile) = 0.10    weak knockdown
  baseline      P(sterile) = 0.50    midpoint of the admissible range
  optimistic    P(sterile) = 0.761   the measured ceiling, [Yang2020] Fig S1a

There is deliberately no measured central value here: P_STERILE_DEVELOPMENTAL
is NEEDS_SOURCE, so "baseline" is the midpoint of a bracket, not an estimate.
The optimistic column is the ceiling and therefore the BEST case, and it is the
value abm.Config defaults to, so it is the column that matches run_developmental_sterility.py's
headline. Quote that one as the best case, not as the expected case.
"""
import copy, json, math, os, sys, time
from concurrent.futures import ProcessPoolExecutor

_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
for _d in ("01_station_geometry", "02_diel_feeding_schedule", "03_effective_attraction_radius", "04_population_lifecycle_model"):
    _p = os.path.join(_ROOT, _d)
    if _p not in sys.path:
        sys.path.insert(0, _p)

import numpy as np

import parameters as prm, agent_based_model as abm, station_geometry as geo, diel_feeding_schedule as diel
import run_population_model as runner

SEEDS       = (11, 22, 33, 44, 55, 66, 77, 88, 99)
DAYS        = 365
STATIONS    = (0, 1, 2, 4, 8, 16, 24, 50)
AREAS_HA    = (1, 16, 256, 1024, 16384)
LARVAL_PTS  = (1000.0, 2500.0, 5000.0)
FORMS       = ("exponential", "beverton_holt")
SCENARIOS   = {"pessimistic": 0.10, "baseline": 0.50, "optimistic": 0.761}

# Operating point every single-number headline on the pages is quoted at.
OP_FORM, OP_LARVAL, OP_AREA, OP_STATIONS = "exponential", 2500.0, 1024, 24


# ───────────────────────────── instrumentation ─────────────────────────────
class TracedSim(abm.Sim):
    """Sim that counts how each female acquired Asaia and how many station
    meals each sex took.

    `_mate` simply wraps the original and diffs the asaia flags. `_sugar` has
    to reproduce abm.Sim._sugar draw for draw, because the quantity wanted
    (arrivals by sex, before colonisation is rolled) is not recoverable from
    the outside. The draw ORDER is identical, so for any given seed this class
    produces the same trajectory as abm.Sim - asserted in main().
    """

    def __init__(self, cfg, seed):
        super().__init__(cfg, seed)
        self.f_from_station = 0
        self.f_from_venereal = 0
        self.meals = {abm.MALE: 0, abm.FEMALE: 0}
        self.alive_sex_hours = {abm.MALE: 0, abm.FEMALE: 0}

    def _females_positive(self):
        A = np.flatnonzero(self.alive[: self.n])
        f = A[self.sex[A] == abm.FEMALE]
        return int(self.asaia[f].sum())

    def _mate(self, A, h):
        before = self._females_positive()
        super()._mate(A, h)
        self.f_from_venereal += self._females_positive() - before

    def _sugar(self, A, h):
        """Verbatim abm.Sim._sugar, plus meal counters by sex."""
        c = self.cfg
        male = self.sex[A] == abm.MALE
        self.alive_sex_hours[abm.MALE] += int(male.sum())
        self.alive_sex_hours[abm.FEMALE] += int((~male).sum())

        p_enc = c.p_trap_encounter()
        if p_enc <= 0:
            return
        before = self._females_positive()

        want = np.where(male, self.male_rate[h], self.female_rate[h])
        want = np.where((~male) & (self.block_h[A] > 0), 0.0, want)
        seek = self.rng.random(len(A)) < want
        at_trap = seek & (self.rng.random(len(A)) < p_enc)

        ceiling = c.n_traps * c.station_throughput_per_hour
        n_arrivals = int(at_trap.sum())
        if n_arrivals > ceiling:
            self.port_limited_hours += 1
            self.turned_away += n_arrivals - int(ceiling)
            idx = np.flatnonzero(at_trap)
            served = self.rng.permutation(idx)[: int(ceiling)]
            at_trap = np.zeros_like(at_trap)
            at_trap[served] = True

        self.meals[abm.MALE] += int((at_trap & male).sum())
        self.meals[abm.FEMALE] += int((at_trap & ~male).sum())

        got = A[at_trap & (self.rng.random(len(A)) < c.p_colonise_per_trap_meal)]
        got = got[~self.asaia[got]]
        if len(got):
            self.asaia[got] = True
            self._sterilise_adult(got)
        self.f_from_station += self._females_positive() - before


# ───────────────────────────── worker plumbing ─────────────────────────────
_BASE = {}


def _calibrate(form, larval):
    """Habitat area and untreated equilibrium for one ecological operating point.

    Both are solved on the CLOSED system (exchange off), exactly as
    generate_trajectory_grid.py does: with exchange live the solver chases a
    population that is partly topped up from a fixed outside density.
    """
    base = abm.Config(days=DAYS, dd_form=form, target_larval_density=larval)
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
    return base, hab, eq


def _tail(h):
    return float(h[-DAYS * 24 // 4:, 2].mean())


def _cfg(form, larval, area, stations, p_sterile):
    c = copy.copy(_BASE[(form, larval)])
    c.treated_area_ha = area
    c.n_traps = stations
    c.intervention_on = stations > 0
    c.p_sterile_developmental = p_sterile
    return c


def _cell(job):
    form, larval, area, stations, p_sterile = job
    c = _cfg(form, larval, area, stations, p_sterile)
    return job, float(np.median([_tail(abm.Sim(c, s).run()) for s in SEEDS]))


def _init(bases):
    global _BASE
    _BASE = bases


# ──────────────────────────────── main ────────────────────────────────
def _assert_tracer_faithful():
    """TracedSim must not perturb the RNG stream. Cheap 45-day check."""
    c = abm.Config(days=45, dd_form="exponential", target_larval_density=2500.0,
                   n_traps=24, treated_area_ha=1024, habitat_m2_per_ha=5.81,
                   outside_density_per_ha=472.6, seed_adults_per_ha=472.6)
    assert np.allclose(abm.Sim(c, 11).run(), TracedSim(c, 11).run()), \
        "TracedSim diverges from abm.Sim - the _sugar copy is out of date"


def main():
    t0 = time.time()
    _assert_tracer_faithful()
    print("  PASS  tracer reproduces abm.Sim draw for draw", flush=True)

    print("calibrating six ecological operating points ...", flush=True)
    bases, calib = {}, {}
    for form in FORMS:
        for larval in LARVAL_PTS:
            base, hab, eq = _calibrate(form, larval)
            bases[(form, larval)] = base
            calib[f"{form}|{int(larval)}"] = dict(
                habitat_m2_per_ha=round(hab, 3), equilibrium=round(eq, 1))
            print(f"  {form:14s} {int(larval):5d}/m2  habitat {hab:7.2f} m2/ha"
                  f"  equilibrium {eq:6.1f} adults/ha", flush=True)

    # ---- the grid -------------------------------------------------------
    jobs = []
    for form in FORMS:
        for larval in LARVAL_PTS:
            for area in AREAS_HA:
                for scen, ps in SCENARIOS.items():
                    for st in STATIONS:
                        # station density 0 is the control: identical in all
                        # three scenarios, so run it once per (form, larval,
                        # area) and reuse.
                        if st == 0 and scen != "baseline":
                            continue
                        jobs.append((form, larval, area, st, ps))

    print(f"\n{len(jobs)} cells x {len(SEEDS)} seeds ...", flush=True)
    got = {}
    with ProcessPoolExecutor(max_workers=max(1, (os.cpu_count() or 2) - 1),
                             initializer=_init, initargs=(bases,)) as ex:
        for i, (job, val) in enumerate(ex.map(_cell, jobs, chunksize=1), 1):
            got[job] = val
            if i % 25 == 0 or i == len(jobs):
                print(f"  [{i:4d}/{len(jobs)}] {time.time()-t0:5.0f}s", flush=True)

    # ---- reductions -----------------------------------------------------
    res = {}
    for form in FORMS:
        for larval in LARVAL_PTS:
            for area in AREAS_HA:
                ctrl = got[(form, larval, area, 0, SCENARIOS["baseline"])]
                key = f"{form}|{int(larval)}|{area}"
                res[key] = {}
                for scen, ps in SCENARIOS.items():
                    row = []
                    for st in STATIONS:
                        v = ctrl if st == 0 else got[(form, larval, area, st, ps)]
                        row.append(round(100.0 * (1.0 - v / ctrl), 1))
                    res[key][scen] = row
                res[key]["control_adults_per_ha"] = round(ctrl, 1)

    # ---- one-at-a-time sensitivity at the headline operating point -------
    print("\none-at-a-time sensitivity ...", flush=True)
    opbase = bases[(OP_FORM, OP_LARVAL)]
    OAT_GRID = {
        "sterile":  [0.0, 0.1, 0.25, 0.4, 0.6, 0.761],
        "colonise": [0.1, 0.25, 0.45, 0.65, 0.85, 1.0],
        "venereal": [0.0, 0.1, 0.25, 0.50, 0.75, 0.9],
        "vertical": [0.1, 0.25, 0.44, 0.6, 0.8, 1.0],
    }
    FIELD = {"sterile": "p_sterile_developmental",
             "colonise": "p_colonise_per_trap_meal",
             "venereal": "venereal_transmission",
             "vertical": "vertical_transmission"}

    c_ctrl = copy.copy(opbase)
    c_ctrl.treated_area_ha = OP_AREA
    c_ctrl.n_traps = 0
    c_ctrl.intervention_on = False
    oat_ctrl = float(np.median([_tail(abm.Sim(c_ctrl, s).run()) for s in SEEDS]))

    oat_raw = {}
    with ProcessPoolExecutor(max_workers=max(1, (os.cpu_count() or 2) - 1)) as ex:
        for k, v in ex.map(_oat_one_top, [(opbase, OP_AREA, OP_STATIONS,
                                           SCENARIOS["baseline"], FIELD[p], p, val)
                                          for p, vals in OAT_GRID.items()
                                          for val in vals]):
            oat_raw[k] = v

    oat = {}
    for pname, vals in OAT_GRID.items():
        oat[pname] = dict(x=vals,
                          y=[round(100.0 * (1.0 - oat_raw[(pname, v)] / oat_ctrl), 1)
                             for v in vals])

    # ---- route split, sterile fraction, station meal rates ---------------
    print("tracing infection routes ...", flush=True)
    ctr = copy.copy(opbase)
    ctr.treated_area_ha = OP_AREA
    ctr.n_traps = OP_STATIONS
    ctr.intervention_on = True
    routes, sterile_frac, port_limited = [], [], 0
    for s in SEEDS:
        sim = TracedSim(ctr, s)
        h = sim.run()
        tot = sim.f_from_station + sim.f_from_venereal
        routes.append((sim.f_from_station / tot, sim.f_from_venereal / tot))
        tail = h[-DAYS * 24 // 4:]
        sterile_frac.append(float((tail[:, 5] / np.maximum(tail[:, 3], 1)).mean()))
        port_limited += sim.port_limited_hours
    r_st = float(np.median([r[0] for r in routes]))
    r_ven = float(np.median([r[1] for r in routes]))

    # ---- station feeding rate by sex vs density --------------------------
    # The quantity [Bilgo2018] measured is the fraction of collected mosquitoes
    # that had fed on a station, by sex. Here it is meals per mosquito-day,
    # counted event by event: station arrivals of each sex over that sex's
    # mosquito-hours alive. The female figure carries the 48 h post-bloodmeal
    # block, which no closed-form version of this can.
    print("counting station meals by sex ...", flush=True)
    feeding = {}
    for st in (1, 2, 4, 8, 24):
        c = copy.copy(opbase)
        c.treated_area_ha = OP_AREA
        c.n_traps = st
        c.intervention_on = True
        rows = []
        for sd in SEEDS:
            sim = TracedSim(c, sd)
            sim.run()
            hm = max(sim.alive_sex_hours[abm.MALE], 1)
            hf = max(sim.alive_sex_hours[abm.FEMALE], 1)
            rows.append((24.0 * sim.meals[abm.MALE] / hm,
                         24.0 * sim.meals[abm.FEMALE] / hf,
                         24.0 * (sim.meals[abm.MALE] + sim.meals[abm.FEMALE])
                         / (hm + hf)))
        med = np.median(np.array(rows), axis=0)
        feeding[str(st)] = dict(male_pct_day=round(100 * med[0], 1),
                                female_pct_day=round(100 * med[1], 2),
                                overall_pct_day=round(100 * med[2], 1))

    # ---- landscape exchange, analytic -----------------------------------
    exch = [dict(area_ha=A,
                 mean_chord_m=round(100.0 * math.sqrt(A), 0),
                 exchange_per_day=round(prm.DAILY_DISPLACEMENT_DEFAULT
                                        / (100.0 * math.sqrt(A)), 4))
            for A in (1, 4, 16, 64, 256, 1024, 4096, 16384)]

    ref = abm.Config()
    out = dict(
        version="v7",
        generated=time.strftime("%Y-%m-%d"),
        stations=list(STATIONS),
        areas=list(AREAS_HA),
        larval_points=[int(x) for x in LARVAL_PTS],
        forms=list(FORMS),
        scenarios={k: v for k, v in SCENARIOS.items()},
        calibration=calib,
        res=res,
        oat=oat,
        oat_operating_point=dict(form=OP_FORM, larval=int(OP_LARVAL),
                                 area_ha=OP_AREA, stations=OP_STATIONS,
                                 control_adults_per_ha=round(oat_ctrl, 1)),
        routes=dict(from_station=round(100 * r_st, 0),
                    from_venereal=round(100 * r_ven, 0),
                    sterile_fraction_of_females=round(
                        100 * float(np.median(sterile_frac)), 0),
                    port_limited_hours=port_limited),
        feeding=feeding,
        exchange=exch,
        cascade=dict(colonise=ref.p_colonise_per_trap_meal,
                     sterile=ref.p_sterile_developmental,
                     venereal=ref.venereal_transmission,
                     vertical=ref.vertical_transmission),
        ear_m=round(ref.ear(), 4),
        r_mm=round(ref.trap_radius_m * 1e3, 2),
        catch_ratio=ref.catch_ratio,
        v=ref.flight_path_m_per_hour,
        displacement_m_per_day=prm.DAILY_DISPLACEMENT_DEFAULT,
        p_enc={str(d): round(_pen(opbase, d), 5) for d in STATIONS},
        seeds=list(SEEDS),
        days=DAYS,
    )
    with open(os.path.join(_ROOT, "outputs", "robustness_grid.json"), "w") as f:
        json.dump(out, f, indent=1)
    print(f"\nwrote outputs/robustness_grid.json ({time.time()-t0:.0f}s)")


def _pen(base, d):
    c = copy.copy(base)
    c.n_traps = d
    c.intervention_on = d > 0
    return c.p_trap_encounter()


def _oat_one_top(arg):
    """Module-level so ProcessPoolExecutor can pickle it."""
    opbase, area, stations, ps_base, field, pname, val = arg
    c = copy.copy(opbase)
    c.treated_area_ha = area
    c.n_traps = stations
    c.intervention_on = True
    c.p_sterile_developmental = ps_base
    setattr(c, field, val)
    return (pname, val), float(np.median([_tail(abm.Sim(c, s).run())
                                          for s in SEEDS]))


if __name__ == "__main__":
    main()
