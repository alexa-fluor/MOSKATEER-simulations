"""
MOSKATEER sugar-trap simulation v3.

Question it answers: how many sugar stations per hectare are needed, and how
does the answer depend on what we don't know?

Structure
  adults   individual agents (numpy arrays)
  aquatic  age-indexed cohorts (count, asaia count) - density dependence is a
           cohort property, so individual larvae would be wasted work
  step     1 hour

Every demographic rate comes from parameters.py and is sourced. The four unsourced
parameters (trap radius, flight path length, habitat area, immigration) are
swept, never guessed.

Fixes carried over from moskateer.cpp
  - aquatic mortality exists at all (the original `continue` skipped it, so 100%
    of eggs became adults and the untreated population grew exponentially)
  - density dependence from [Muriu2012], so the control arm is stationary
  - trap encounter from Byers EAR, not a hard 6 m circle
  - sugar feeding is explicit and diel-structured [Gary2006]; gravid females are
    unreachable for 48 h after a blood meal
  - immigration from outside the treated hectare
  - traps and swarms placed independently (the original's deterministic lattices
    made 2 traps outperform 4)
  - fixed seeds, replicates, and a built-in untreated control arm
"""
from __future__ import annotations
from dataclasses import dataclass, field
import math, os, sys
_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
for _d in ("01_station_geometry", "02_diel_feeding_schedule", "03_effective_attraction_radius", "04_population_lifecycle_model"):
    _p = os.path.join(_ROOT, _d)
    if _p not in sys.path:
        sys.path.insert(0, _p)
import numpy as np
import parameters as prm
import station_geometry as geo
import diel_feeding_schedule as diel
import effective_attraction_radius as earmod

MALE, FEMALE = 0, 1


@dataclass
class Config:
    # landscape
    area_ha: float = 1.0
    n_traps: int = 4                     # total, over area_ha
    days: int = 365

    # swept (unsourced) ------------------------------------------------
    # Operating point on the [Muriu2012] curve. MUST lie inside their measured
    # range or the curve is extrapolated - which is the only regime in which the
    # sign of the trap effect flips. PHI (density-independent field larval
    # survival) is DERIVED from this, not guessed.
    target_larval_density: float = 2500.0
    flight_path_m_per_hour: float = 300.0
    habitat_m2_per_ha: float = 20.0

    # ---- EXCHANGE WITH UNTREATED SURROUNDINGS (v6) --------------------
    # v5 had a constant 2 adults/ha/day trickling into a closed box. See the
    # mean-chord derivation in parameters.py: a treated block bleeds its advantage
    # through its PERIMETER, so the exchange rate goes as 1/sqrt(treated area).
    # treated_area_ha is the size of the CONTIGUOUS TREATED BLOCK; area_ha stays
    # the size of the simulated box, and the simulated box is read as a
    # representative hectare of that block.
    treated_area_ha: float = 1.0
    daily_displacement_m: float = prm.DAILY_DISPLACEMENT_DEFAULT
    outside_density_per_ha: float = 480.0

    # ---- THE OUTSIDE IS FINITE AND REMEMBERS (v8) ---------------------
    # v6 deleted every emigrant outright - payload and all - and drew every
    # immigrant "never colonised, never sterile" from a fixed density. That is
    # an infinite, undepletable naive reservoir, and it biases the SMALL blocks
    # hardest: at 1 ha, 24 stations/ha exported ~16,500 colonised adults a year
    # against a standing crop near 450. v8 hands emigrants' asaia/sterile state
    # to a FINITE surrounding pool and draws immigrants with that pool's actual
    # composition.
    #
    # The pool is the band of width W around the block from which a mosquito can
    # reach the block within its life (params.EXCHANGE_BAND_WIDTH). W is
    # UNSOURCED; None derives it from this config's own daily_displacement_m by
    # the random-walk closure W = delta*sqrt(mean life), because the two
    # unknowns are not independent. W = 0 disables the pool and reproduces v6
    # exactly, bit for bit; W -> inf reproduces it by dilution.
    exchange_band_m: float | None = None

    # Seed the adult standing crop at a known equilibrium instead of the
    # analytic estimate below, which overshoots and leaves a ~100-day
    # relaxation transient on every trajectory. Set by run_population_model.py / the data
    # generator from the calibrated control arm; None keeps v5 behaviour.
    seed_adults_per_ha: float | None = None

    # ---- THE STERILITY CASCADE ----------------------------------------
    # v7: STERILITY IS DEVELOPMENTAL, NOT ADULT. [Yang2020] Fig S5 knocked
    # mosGILT down 87.4% in 2-d-old adults - the mating window - and
    # vitellogenin did not move. mosGILT builds the ovary during the pupal
    # stage; by mating, every ovariole already carries its primary follicle.
    # So a colonised adult female is NOT sterilised. Her offspring are, if the
    # symbiont rides into the egg and is still there through their pupal stage.
    #
    #   p_colonise        0.65   [Favia2007]   65% of 91 guts, one sugar meal
    #   venereal          0.50   [Favia2007]   8/16 females, lower bound
    #   vertical          0.44   [Mancini2016] newly emerged adults
    #   p_sterile_adult   0.00   [Yang2020]    Fig S5, MEASURED
    #   p_sterile_dev     0.761  ceiling from [Yang2020] Fig S1a control rate
    p_colonise_per_trap_meal: float = prm.P_COLONISE_PER_STATION_MEAL.value
    p_sterile_adult: float = prm.P_STERILE_ADULT.value
    p_sterile_developmental: float = prm.P_STERILE_DEVELOPMENTAL_TARGET
    venereal_transmission: float = prm.VENEREAL_TRANSMISSION.value
    vertical_transmission: float = prm.VERTICAL_TRANSMISSION_DEFAULT
    # Diagnostic switch only - the biology does not offer it. [Yang2020]
    # Fig S2d shows the same mutation that empties the ovary also empties the
    # testes, so sons and daughters are sterilised together. Setting this
    # False isolates how much of the effect rides on the male half.
    sons_sterile: bool = True

    # ---- STATION GEOMETRY, read off station_cad/*.step via station_geometry.py ---------
    # No longer swept as an unknown. What IS still open is which interception
    # cross-section the Byers r means for a landing-and-feeding station, so the
    # three CAD-derived readings are selected by name and swept in run_population_model.py.
    #   port_equivalent  27.50 mm   feeder_array 46.25 mm   silhouette 130 mm
    r_trap_key: str = geo.R_TRAP_DEFAULT_KEY

    # Ceiling on meals per station-hour from the port rim: 37 perches (942 mm2
    # of rim / 25 mm2 per settled mosquito), each occupied for feeding_time_min.
    # This is a hard physical limit the old point-trap model could not express.
    # It is enforced, not assumed away; run_population_model.py reports whether it ever binds.
    feeding_time_min: float = 5.0

    # sourced ----------------------------------------------------------
    catch_ratio: float = prm.TRAP_CATCH_RATIO.value
    daily_survival: float = prm.DAILY_SURVIVAL.value
    gono_days: float = prm.GONOTROPHIC_CYCLE.value
    eggs_per_batch: float = prm.EGGS_PER_BATCH.value
    aquatic_days: float = prm.AQUATIC_DURATION.value
    larval_to_pupa_days: float = prm.LARVAL_TO_PUPA_DAYS.value
    larval_S0: float = prm.LARVAL_S0.value
    larval_K: float = prm.LARVAL_K.value
    pupal_mortality: float = prm.PUPAL_MORTALITY.value
    post_bloodmeal_block_h: float = prm.POST_BLOODMEAL_BLOCK.value

    intervention_on: bool = True

    # Larval density-dependence functional form. [Muriu2012]'s three points
    # cannot distinguish these: exponential R2=0.9997, Beverton-Holt R2=0.9656,
    # and both lie inside the reported SE bars at all three densities. They
    # predict OPPOSITE SIGNS for the intervention effect, so both must be run.
    #   'exponential'   S(L) = S0*exp(-L/K)   scramble competition, overcompensatory
    #   'beverton_holt' S(L) = S0/(1+L/K)     contest competition, compensatory only
    dd_form: str = "exponential"
    bh_S0: float = 0.532
    bh_K: float = 1601.0

    @property
    def area_m2(self): return self.area_ha * 10_000.0

    @property
    def mean_chord_m(self):
        """Cauchy mean chord of the treated block, 4*Area/Perimeter [m].

        Square block of A hectares: 4*(1e4*A)/(4*100*sqrt(A)) = 100*sqrt(A).
        """
        return 100.0 * math.sqrt(max(self.treated_area_ha, 1e-9))

    @property
    def exchange_per_day(self):
        """Fraction of the block's adults exchanged with outside, per day."""
        return self.daily_displacement_m / self.mean_chord_m

    @property
    def band_width_m(self):
        """Width of the exchanging surround [m]; derived from delta if not set."""
        if self.exchange_band_m is not None:
            return float(self.exchange_band_m)
        return prm.exchange_band_width_m(self.daily_displacement_m,
                                         self.daily_survival)

    @property
    def outside_pool_ratio(self):
        """Exchanging-surround area / treated area. 0 = no pool (v6)."""
        return prm.exchange_pool_ratio(self.treated_area_ha, self.band_width_m)

    @property
    def outside_pool_adults(self):
        """Standing adults in the pool, scaled to the SIMULATED box.

        The box is read as a representative hectare of the block, so the pool it
        exchanges with is the block's pool scaled by area_ha / treated_area_ha,
        i.e. outside_density x ratio x area_ha.
        """
        return self.outside_density_per_ha * self.outside_pool_ratio * self.area_ha

    @property
    def trap_radius_m(self):
        """Interception radius for the selected CAD reading [m]."""
        return geo.R_TRAP_CANDIDATES[self.r_trap_key]

    @property
    def station_throughput_per_hour(self):
        """Max sugar meals one station can serve in an hour, from the CAD."""
        return geo.MAX_CONCURRENT_FEEDERS * (60.0 / self.feeding_time_min)

    @property
    def habitat_m2(self): return self.habitat_m2_per_ha * self.area_ha

    def ear(self): return earmod.ear_metres(self.catch_ratio, self.trap_radius_m)

    def p_trap_encounter(self):
        return earmod.encounter_prob_per_hour(
            self.ear(), self.flight_path_m_per_hour,
            self.n_traps if self.intervention_on else 0, self.area_m2)


# ─────────────────────── demographic consistency ───────────────────────
def lifetime_fecundity(cfg: Config):
    """Lifetime eggs and the egg-to-adult survival that stationarity demands.

    Completed gonotrophic cycles use [White2011] eq.5, 1/(exp(mu*delta) - 1),
    which is the exact expectation for an exponentially distributed lifespan:
    sum_{n>=1} exp(-mu*delta*n). The v3 approximation (mean_life - delta)/delta
    gave 2.47 against the correct 3.00 and understated lifetime eggs by 17%.
    """
    mu = -math.log(cfg.daily_survival)
    mean_life = 1.0 / mu
    cycles = 1.0 / (math.exp(mu * cfg.gono_days) - 1.0)
    eggs = cycles * cfg.eggs_per_batch
    needed = 2.0 / eggs if eggs > 0 else float("inf")   # 2 = 1/(female fraction)
    return dict(mean_life_days=mean_life, cycles=cycles, lifetime_eggs=eggs,
                egg_to_adult_survival_for_stationarity=needed)


def form_divergence(cfg: Config, L):
    """Ratio of the two candidate density-dependence forms at density L.

    ~1 means the choice of form cannot affect the answer at that density.
    """
    e = cfg.larval_S0 * math.exp(-L / cfg.larval_K)
    b = cfg.bh_S0 / (1.0 + L / cfg.bh_K)
    return max(e, b) / min(e, b)


def ndenga_implied_larval_density(cfg: Config):
    """
    Standing larval density implied by [Ndenga2011]'s measured habitat
    productivity, in closed form.

    At equilibrium the larval survival S is pinned by the demography, so the
    mean larval residence time T_eff and hence emergence per m2 of habitat
    depend on density only through the standing stock:

        adults per m2 per week = L * need * 7 / T_eff        (need = 2/lifetime eggs)

    Independent of habitat area and of adult density - so [Ndenga2011] alone
    fixes the operating point.
    """
    need = lifetime_fecundity(cfg)["egg_to_adult_survival_for_stationarity"]
    S = need / pupal_survival(cfg)
    T_eff = cfg.larval_to_pupa_days * (1.0 - S) / (-math.log(S))
    return prm.HABITAT_PRODUCTIVITY.value * T_eff / (need * 7.0)


def muriu_survival(cfg: Config, L):
    """Density-DEPENDENT larval survival as measured by [Muriu2012], in pots."""
    if cfg.dd_form == "beverton_holt":
        return cfg.bh_S0 / (1.0 + L / cfg.bh_K)
    if cfg.dd_form == "exponential":
        return cfg.larval_S0 * math.exp(-L / cfg.larval_K)
    raise ValueError(f"unknown dd_form {cfg.dd_form!r}")


def pupal_survival(cfg: Config):
    return math.exp(-cfg.pupal_mortality * (cfg.aquatic_days - cfg.larval_to_pupa_days))


def field_survival_factor(cfg: Config):
    """
    PHI - density-INDEPENDENT larval survival: predation, desiccation, flushing.
    [Muriu2012]'s clay pots excluded all three by design, so their curve is the
    competition term only, not total egg-to-adult survival.

    PHI is not free and is not guessed. It is pinned by the operating point:
    whatever value places the equilibrium at cfg.target_larval_density, which is
    itself constrained to the range [Muriu2012] actually measured.
    """
    need = lifetime_fecundity(cfg)["egg_to_adult_survival_for_stationarity"]
    return need / pupal_survival(cfg) / muriu_survival(cfg, cfg.target_larval_density)


def equilibrium_larval_density(cfg: Config):
    """
    Larval density at which PHI * S_Muriu(L) * pupal survival equals the
    stationarity requirement. By construction this returns target_larval_density;
    it is computed independently so disagreement signals a broken parameter set.
    """
    need = lifetime_fecundity(cfg)["egg_to_adult_survival_for_stationarity"]
    target = need / pupal_survival(cfg) / field_survival_factor(cfg)
    if cfg.dd_form == "beverton_holt":
        if target >= cfg.bh_S0:
            return 0.0
        return cfg.bh_K * (cfg.bh_S0 / target - 1.0)
    if target >= cfg.larval_S0:
        return 0.0
    return -cfg.larval_K * math.log(target / cfg.larval_S0)


class SanityError(AssertionError):
    pass


def check_parameter_set(cfg: Config, warn=print):
    """
    Gates that would have caught the original model's failures.

    Extrapolating past [Muriu2012]'s measured densities is now FATAL, not a
    warning: that regime is the only one in which the two candidate curve shapes
    disagree about the sign of the trap effect, so a run there reports an
    artefact of the extrapolation rather than a result.
    """
    lo, hi = prm.MURIU_MEASURED_DENSITY_RANGE
    f = lifetime_fecundity(cfg)
    if f["lifetime_eggs"] <= 2:
        raise SanityError(f"lifetime eggs {f['lifetime_eggs']:.1f} -> population "
                          "cannot persist even untreated")
    if cfg.target_larval_density > hi:
        raise SanityError(
            f"target larval density {cfg.target_larval_density:.0f}/m2 is ABOVE "
            f"the range [Muriu2012] measured ({lo:.0f}-{hi:.0f}/m2). Upward "
            "extrapolation is where the two candidate curve forms diverge and is "
            "what produced the spurious sign flip in v3. Refused.")
    if cfg.target_larval_density < lo:
        warn(f"  NOTE: operating point {cfg.target_larval_density:.0f}/m2 is BELOW "
             f"[Muriu2012]'s lowest measured density ({lo:.0f}/m2).")
        warn(f"        Downward extrapolation is benign: the two candidate forms "
             f"CONVERGE at low")
        warn(f"        density (S ratio {form_divergence(cfg, cfg.target_larval_density):.2f} "
             f"here vs {form_divergence(cfg, 11200.0):.2f} at v3's 11,200/m2),")
        warn(f"        so the sign of the result does not depend on the choice. "
             f"Density dependence")
        warn(f"        is simply weak here and regulation is mostly "
             f"density-independent.")
    phi = field_survival_factor(cfg)
    if not (0.0 < phi <= 1.0):
        raise SanityError(f"derived PHI = {phi:.3f} outside (0, 1]; the demography "
                          "cannot be reconciled with [Muriu2012] at this density")
    Leq = equilibrium_larval_density(cfg)
    if Leq <= 0:
        raise SanityError("no positive equilibrium larval density; parameters "
                          "imply the population dies out unaided")
    if abs(Leq - cfg.target_larval_density) > 1.0:
        raise SanityError(f"equilibrium {Leq:.0f} != target "
                          f"{cfg.target_larval_density:.0f}; PHI derivation is broken")
    return dict(**f, field_survival_phi=phi, equilibrium_larval_density=Leq)


def implied_habitat_productivity(cfg: Config, adults_per_ha):
    """
    Adults emerging per m2 of larval habitat per week, implied by the calibrated
    habitat area. [Ndenga2011] measured 1.8 for puddles, the most productive
    habitat type they surveyed. This is the independent check that v3 declared
    in parameters.py and then never called.
    """
    mean_life = lifetime_fecundity(cfg)["mean_life_days"]
    emerging_per_week = adults_per_ha / mean_life * 7.0
    return emerging_per_week / max(cfg.habitat_m2_per_ha, 1e-12)


def check_against_ndenga(cfg: Config, adults_per_ha, warn=print, fatal_factor=None):
    """Compare implied productivity with [Ndenga2011]; loud, and fatal if absurd."""
    got = implied_habitat_productivity(cfg, adults_per_ha)
    ref = prm.HABITAT_PRODUCTIVITY.value
    ratio = got / ref
    if fatal_factor is not None and ratio > fatal_factor:
        raise SanityError(
            f"implied habitat productivity {got:.1f} adults/m2/week is {ratio:.0f}x "
            f"[Ndenga2011]'s {ref} - the calibrated habitat area "
            f"({cfg.habitat_m2_per_ha:.2f} m2/ha) is not physically credible")
    if ratio > 3.0 or ratio < 1 / 3.0:
        warn(f"  NOTE: implied productivity {got:.1f} vs [Ndenga2011] {ref} "
             f"adults/m2/week ({ratio:.1f}x).")
        warn(f"        [Ndenga2011] measured PUDDLES specifically - most productive "
             f"habitat type,")
        warn(f"        5% of mapped habitats, holding water 43% of occasions - so "
             f"some gap is")
        warn(f"        expected. Habitat area implied by [Ndenga2011] instead: "
             f"{cfg.habitat_m2_per_ha * ratio:.1f} m2/ha.")
    return dict(implied_productivity=got, ndenga=ref, ratio=ratio)


# ─────────────────────────────── the model ───────────────────────────────
class Sim:
    MAXN = 200_000

    def __init__(self, cfg: Config, seed: int):
        self.cfg = cfg
        self.rng = np.random.default_rng(seed)
        self.phi = field_survival_factor(cfg)
        self.hour = 0
        self.male_rate, self.female_rate = diel.hourly_rates()
        # CAD port-capacity diagnostics (see _sugar)
        self.port_limited_hours = 0
        self.turned_away = 0
        self.emigrated = 0
        self.immigrated = 0
        self.died = 0
        self.seeded = 0
        self.emerged = 0

        # ---- the finite outside pool (v8) ----------------------------
        # A well-mixed composition ledger for the exchanging surround, indexed
        # [MALE, FEMALE]. Its HEAD COUNT is held at the untreated equilibrium:
        # the surround is untreated and therefore stationary by construction,
        # and a block mosquito that leaves replaces a pool mosquito that dies.
        # What responds is its COMPOSITION - the Asaia-positive, sterile and
        # mated-to-a-sterile-male fractions - which decays at the adult
        # mortality rate (colonised arrivals die and are replaced by locally
        # emerged naive adults) and is topped up only by what the block exports.
        #
        # The pool does NOT run the sterility cascade internally: no pool-side
        # mating, no pool-side vertical transmission. That is deliberate. It
        # would need a second demographic model and, because the symbiont's
        # per-generation reproduction number is of order venereal + vertical,
        # it could self-amplify - a separate question that must not be smuggled
        # in here. So this term removes the infinite-naive-reservoir artefact
        # but still UNDER-counts true spillover: the exported colonised males
        # mate outside and are not credited with it.
        self.pool_on = (cfg.outside_pool_ratio > 0.0
                        and math.isfinite(cfg.outside_pool_ratio)
                        and cfg.outside_pool_adults > 0.0)
        self.pool_n = np.full(2, 0.5 * cfg.outside_pool_adults)
        self.pool_asaia = np.zeros(2)
        self.pool_sterile = np.zeros(2)
        self.pool_mate_sterile = 0.0
        # ledgers, for the conservation gates
        self.pool_in_asaia = 0.0
        self.pool_out_asaia = 0.0
        self.pool_died_asaia = 0.0
        self.emigrated_asaia = 0
        self.immigrated_asaia = 0

        n_aq_bins = int(round(cfg.aquatic_days * 24)) + 1
        self.aq_n = np.zeros(n_aq_bins)        # larvae per age-bin (hours)
        self.aq_a = np.zeros(n_aq_bins)        # of which Asaia-positive

        z = lambda: np.zeros(self.MAXN)
        self.alive = np.zeros(self.MAXN, bool)
        self.sex = np.zeros(self.MAXN, np.int8)
        self.age_h = z(); self.mated = np.zeros(self.MAXN, bool)
        self.fed = np.zeros(self.MAXN, bool); self.gono_h = z()
        self.block_h = z()                     # post-bloodmeal sugar block
        self.asaia = np.zeros(self.MAXN, bool)
        self.sterile = np.zeros(self.MAXN, bool)
        # v7: a female mated to a developmentally sterile male. [Yang2020]
        # Fig S2d - 100% of mutant males had NO testes - so the developmental
        # route sterilises sons as well as daughters, and An. gambiae females
        # mate once, so one such mating costs her whole reproductive life.
        self.mate_sterile = np.zeros(self.MAXN, bool)
        self.n = 0

        # Seed AT the demographic equilibrium: stable age distribution in the
        # aquatic pipeline, and the adult standing crop that its emergence rate
        # supports. v3 spread larvae uniformly over age and derived the adult
        # count as if every larva emerged, which overshot by ~70x and left the
        # weakly-regulated low-density operating points still relaxing after
        # 600 simulated days - so habitat calibration chased a transient.
        Leq = equilibrium_larval_density(cfg)
        tot_larvae = Leq * cfg.habitat_m2
        S_lv = self.phi * muriu_survival(cfg, Leq)
        nb = len(self.aq_n)
        pupa_start = int(cfg.larval_to_pupa_days * 24)
        s_h_lv = S_lv ** (1.0 / (cfg.larval_to_pupa_days * 24.0))
        s_h_pu = math.exp(-cfg.pupal_mortality / 24.0)
        prof = np.ones(nb)
        for i in range(1, nb):
            prof[i] = prof[i - 1] * (s_h_lv if i <= pupa_start else s_h_pu)
        self.aq_n[:] = prof / prof.sum() * tot_larvae
        mean_life_h = -24.0 / math.log(cfg.daily_survival)
        if cfg.seed_adults_per_ha is not None:
            n0 = max(10, int(round(cfg.seed_adults_per_ha * cfg.area_ha)))
        else:
            n0 = max(10, int(round(self.aq_n[-1] * mean_life_h)))
        self.seeded = int(len(self._spawn_adults(min(n0, 20_000), randomise=True)))
        self.hist = []

    # ---------- helpers ----------
    def _slots(self, k):
        free = np.flatnonzero(~self.alive)
        if len(free) < k:
            raise RuntimeError("agent pool exhausted; raise Sim.MAXN")
        return free[:k]

    def _spawn_adults(self, k, randomise=False, asaia=None):
        if k <= 0: return np.array([], int)
        i = self._slots(k)
        self.alive[i] = True
        self.sex[i] = self.rng.integers(0, 2, k)
        self.age_h[i] = self.rng.exponential(
            -24.0 / math.log(self.cfg.daily_survival), k) if randomise else 0.0
        self.mated[i] = False; self.fed[i] = False
        self.gono_h[i] = 0.0; self.block_h[i] = 0.0
        self.asaia[i] = False if asaia is None else asaia
        self.sterile[i] = False
        self.mate_sterile[i] = False
        if asaia is not None:
            self._sterilise_developmental(i)
        self.n = max(self.n, int(i.max()) + 1)
        return i

    def _sterilise_developmental(self, idx):
        """Applied AT EMERGENCE to adults that carried Asaia through the pupa.

        Both sexes: [Yang2020] Fig S2d found 100% of mutant males with no
        testes, alongside 0/48 mutant females laying. A sterile male still
        swarms, mates and transmits Asaia venereally - [Yang2020] report
        mutants with normal lifespan, wing length and feeding propensity - he
        simply fertilises nothing.
        """
        c = self.cfg
        got = idx[self.asaia[idx]]
        if not c.sons_sterile:
            got = got[self.sex[got] == FEMALE]
        if len(got):
            hit = self.rng.random(len(got)) < c.p_sterile_developmental
            self.sterile[got[hit]] = True

    def _sterilise_adult(self, idx):
        """Colonisation of an ADULT. Measured at zero by [Yang2020] Fig S5.

        Kept as a swept parameter rather than deleted, because that paper
        never counted eggs in the dsRNA group - see params.P_STERILE_ADULT.
        """
        c = self.cfg
        if c.p_sterile_adult <= 0.0:
            return
        f = idx[(self.sex[idx] == FEMALE) & self.asaia[idx]]
        if len(f):
            hit = self.rng.random(len(f)) < c.p_sterile_adult
            self.sterile[f[hit]] = True

    # ---------- the finite outside pool (v8) ----------
    @property
    def pool_asaia_fraction(self):
        """Asaia-positive fraction of the exchanging surround."""
        tot = float(self.pool_n.sum())
        return float(self.pool_asaia.sum()) / tot if tot > 0 else 0.0

    def _pool_is_naive(self):
        """True while the pool carries no payload at all. Consumes no RNG.

        While this holds, _pool_draw returns before drawing anything, so a run
        that never colonises anybody - the CONTROL ARM - advances the random
        stream exactly as v6 did and its trajectory is bit-identical.
        """
        return (self.pool_asaia.sum() <= 0.0 and self.pool_sterile.sum() <= 0.0
                and self.pool_mate_sterile <= 0.0)

    def _pool_deposit(self, idx):
        """Emigrants hand their state to the pool. No RNG."""
        if not self.pool_on or not len(idx):
            return
        fem = self.sex[idx] == FEMALE
        for s, sel in ((MALE, idx[~fem]), (FEMALE, idx[fem])):
            if not len(sel):
                continue
            a = float(self.asaia[sel].sum())
            self.pool_asaia[s] += a
            self.pool_sterile[s] += float(self.sterile[sel].sum())
            self.pool_in_asaia += a
        f = idx[fem]
        if len(f):
            self.pool_mate_sterile += float(self.mate_sterile[f].sum())
        self.emigrated_asaia += int(self.asaia[idx].sum())

    def _pool_draw(self, idx):
        """Give immigrants the pool's actual composition, and debit the pool.

        Returns immediately - before touching the RNG - while the pool is
        naive, which is what keeps the control arm bit-identical to v6.
        """
        if not self.pool_on or not len(idx) or self._pool_is_naive():
            return
        fem = self.sex[idx] == FEMALE
        for s, sel in ((MALE, idx[~fem]), (FEMALE, idx[fem])):
            if not len(sel):
                continue
            n_s = float(self.pool_n[s])
            if n_s <= 0.0:
                continue
            p_a = min(self.pool_asaia[s] / n_s, 1.0)
            hit = sel[self.rng.random(len(sel)) < p_a]
            if len(hit):
                self.asaia[hit] = True
                self.immigrated_asaia += int(len(hit))
                self.pool_asaia[s] = max(self.pool_asaia[s] - len(hit), 0.0)
                self.pool_out_asaia += float(len(hit))
                # sterility travels WITH the symbiont: in this model every
                # sterile adult is Asaia-positive (both routes act on carriers),
                # so condition on carriage rather than drawing it independently.
                p_s = min(self.pool_sterile[s] / max(self.pool_asaia[s] + len(hit),
                                                     1e-12), 1.0)
                st = hit[self.rng.random(len(hit)) < p_s]
                if len(st):
                    self.sterile[st] = True
                    self.pool_sterile[s] = max(self.pool_sterile[s] - len(st), 0.0)
        f = idx[fem]
        n_f = float(self.pool_n[FEMALE])
        if len(f) and n_f > 0.0 and self.pool_mate_sterile > 0.0:
            # An immigrant female has already mated (see the caller). If her
            # mate outside was a developmentally sterile male she is spent.
            p_m = min(self.pool_mate_sterile / n_f, 1.0)
            ms = f[self.rng.random(len(f)) < p_m]
            if len(ms):
                self.mate_sterile[ms] = True
                self.pool_mate_sterile = max(self.pool_mate_sterile - len(ms), 0.0)

    def _pool_decay(self):
        """Pool carriers die at the adult mortality rate. No RNG.

        Head count is held fixed, so a dead carrier is replaced by a naive
        locally-emerged adult and the pool's payload fractions relax to zero
        with the adult lifespan. This is the only sink besides immigration.
        """
        if not self.pool_on or self._pool_is_naive():
            return
        s_h = self.cfg.daily_survival ** (1.0 / 24.0)
        self.pool_died_asaia += float(self.pool_asaia.sum()) * (1.0 - s_h)
        self.pool_asaia *= s_h
        self.pool_sterile *= s_h
        self.pool_mate_sterile *= s_h

    # ---------- one hour ----------
    def step(self):
        c = self.cfg
        h = self.hour % 24

        # --- aquatic: density-dependent survival, [Muriu2012] fit ---
        L = self.aq_n.sum() / max(c.habitat_m2, 1e-9)
        # total larval survival = density-independent field mortality (PHI)
        # x density-dependent competition as measured by [Muriu2012]
        S_lv = self.phi * muriu_survival(c, L)
        s_h_lv = S_lv ** (1.0 / (c.larval_to_pupa_days * 24.0))
        s_h_pu = math.exp(-c.pupal_mortality / 24.0)
        pupa_start = int(c.larval_to_pupa_days * 24)
        surv = np.where(np.arange(len(self.aq_n)) < pupa_start, s_h_lv, s_h_pu)
        self.aq_n *= surv; self.aq_a *= surv

        emerge_n, emerge_a = self.aq_n[-1], self.aq_a[-1]
        self.aq_n[1:] = self.aq_n[:-1]; self.aq_a[1:] = self.aq_a[:-1]
        self.aq_n[0] = 0.0; self.aq_a[0] = 0.0

        k = self.rng.poisson(emerge_n)
        if k:
            na = min(k, self.rng.poisson(emerge_a) if emerge_a > 0 else 0)
            idx = self._spawn_adults(k)
            self.emerged += int(len(idx))
            if na and len(idx):
                sel = self.rng.permutation(idx)[:na]
                self.asaia[sel] = True
                self._sterilise_developmental(sel)

        A = np.flatnonzero(self.alive[:self.n])
        if len(A):
            # --- adult mortality ---
            mu_h = -math.log(c.daily_survival) / 24.0
            die = self.rng.random(len(A)) < (1.0 - math.exp(-mu_h))
            self.alive[A[die]] = False
            self.died += int(die.sum())
            A = A[~die]

        if len(A):
            self.age_h[A] += 1.0
            self.block_h[A] = np.maximum(self.block_h[A] - 1.0, 0.0)
            self._sugar(A, h)
            self._mate(A, h)
            self._repro(A)

        # --- exchange with the untreated surroundings ---------------------
        # Emigration removes a fixed fraction per hour; immigration brings in
        # untreated-density adults at the same per-capita rate. The two balance
        # exactly when inside == outside, so the control arm is undisturbed and
        # the whole term is driven by the DEPLETION the stations create.
        #
        # v8: an emigrant is no longer DELETED. It hands its asaia/sterile state
        # to the finite pool, and immigrants are drawn with the pool's actual
        # composition instead of always naive. The RATES are untouched, and
        # _pool_draw returns before touching the RNG while the pool is naive,
        # so a run that never colonises anybody is bit-identical to v6.
        r_h = c.exchange_per_day / 24.0
        if r_h > 0.0:
            A2 = np.flatnonzero(self.alive[:self.n])
            if len(A2):
                go = self.rng.random(len(A2)) < (1.0 - math.exp(-r_h))
                gi = A2[go]
                self._pool_deposit(gi)
                self.alive[gi] = False
                self.emigrated += int(len(gi))
            lam = r_h * c.outside_density_per_ha * c.area_ha
            m = self.rng.poisson(lam)
            if m:
                idx = self._spawn_adults(int(m), randomise=True)
                # Arrivals come from untreated land. The females are already
                # mated (Anopheles females mate once, and these are drawn from a
                # stationary age distribution), so an immigrant female cannot be
                # sterilised venereally by our own colonised males - only by
                # feeding at a station, or by having been colonised OUTSIDE,
                # which is what the pool now carries.
                self.immigrated += int(m)
                if len(idx):
                    f = idx[self.sex[idx] == FEMALE]
                    self.mated[f] = True
                    self._pool_draw(idx)
            self._pool_decay()

        self._record()
        self.hour += 1

    def _sugar(self, A, h):
        """Diel-driven sugar seeking; a trap meal may deliver Asaia."""
        c = self.cfg
        p_enc = c.p_trap_encounter()
        if p_enc <= 0: return
        male = self.sex[A] == MALE
        want = np.where(male, self.male_rate[h], self.female_rate[h])
        want = np.where((~male) & (self.block_h[A] > 0), 0.0, want)   # [Gary2006] 48 h block
        seek = self.rng.random(len(A)) < want
        at_trap = seek & (self.rng.random(len(A)) < p_enc)

        # --- port capacity, from station_cad/iGEM_Sugar_Trap.step ---
        # Four 27.5 mm ports can only seat so many mosquitoes at once. Arrivals
        # beyond the ceiling leave without a meal this hour.
        ceiling = c.n_traps * c.station_throughput_per_hour
        n_arrivals = int(at_trap.sum())
        if n_arrivals > ceiling:
            self.port_limited_hours += 1
            self.turned_away += n_arrivals - int(ceiling)
            idx = np.flatnonzero(at_trap)
            served = self.rng.permutation(idx)[:int(ceiling)]
            at_trap = np.zeros_like(at_trap)
            at_trap[served] = True

        got = A[at_trap & (self.rng.random(len(A)) < c.p_colonise_per_trap_meal)]
        got = got[~self.asaia[got]]
        if len(got):
            self.asaia[got] = True
            self._sterilise_adult(got)

    def _mate(self, A, h):
        """Swarming at dusk; venereal transmission male -> female."""
        if h != diel.DUSK_HOUR: return
        c = self.cfg
        m = A[self.sex[A] == MALE]
        f = A[(self.sex[A] == FEMALE) & (~self.mated[A])]
        if not len(m) or not len(f): return
        k = min(len(m), len(f))
        m = self.rng.permutation(m)[:k]; f = self.rng.permutation(f)[:k]
        self.mated[f] = True
        pass_on = self.asaia[m] & (self.rng.random(k) < c.venereal_transmission)
        got = f[pass_on & ~self.asaia[f]]
        if len(got):
            self.asaia[got] = True
            self._sterilise_adult(got)
        # v7: a female mated to a developmentally sterile male gets no viable
        # sperm. She mates once, so this is permanent.
        self.mate_sterile[f[self.sterile[m]]] = True

    def _repro(self, A):
        c = self.cfg
        fem = A[(self.sex[A] == FEMALE) & self.mated[A]]
        if not len(fem): return
        hungry = fem[~self.fed[fem]]
        if len(hungry):
            take = hungry[self.rng.random(len(hungry)) < 1.0 / 24.0]
            self.fed[take] = True
            self.block_h[take] = c.post_bloodmeal_block_h
        gest = fem[self.fed[fem]]
        self.gono_h[gest] += 1.0
        lay = gest[self.gono_h[gest] >= c.gono_days * 24.0]
        if not len(lay): return
        self.fed[lay] = False; self.gono_h[lay] = 0.0
        fert = lay[~self.sterile[lay] & ~self.mate_sterile[lay]]
        if not len(fert): return
        eggs = float(self.rng.poisson(c.eggs_per_batch * len(fert)))
        frac_inf = float(self.asaia[fert].mean())
        self.aq_n[0] += eggs
        self.aq_a[0] += eggs * frac_inf * c.vertical_transmission

    def _record(self):
        A = np.flatnonzero(self.alive[:self.n])
        f = A[self.sex[A] == FEMALE]
        self.hist.append((self.hour / 24.0, float(self.aq_n.sum()), len(A), len(f),
                          int(self.asaia[A].sum()), int(self.sterile[f].sum())))

    def run(self):
        for _ in range(self.cfg.days * 24):
            self.step()
        return np.array(self.hist)


def replicate(cfg: Config, seeds):
    return np.stack([Sim(cfg, s).run() for s in seeds])


# ───────────────── self-tests: the v8 exchange boundary ──────────────────
# Gates in the style of effective_attraction_radius.py / station_geometry.py. Every one of them would have
# caught a way the finite-pool term could silently break the model.
def _gate_cfg(**kw):
    """Small, fast, colonisation-producing configuration."""
    c = Config(days=45, area_ha=1.0, treated_area_ha=1.0,
               target_larval_density=2500.0, seed_adults_per_ha=480.0,
               outside_density_per_ha=480.0, n_traps=24)
    for k, v in kw.items():
        setattr(c, k, v)
    return c


def test_control_arm_bit_identical():
    """THE key correctness property: a zero-station run is UNCHANGED.

    With no stations nothing is ever colonised, so the pool never acquires a
    payload, _pool_draw returns before it touches the RNG, and the random
    stream advances exactly as it did in v6. Not "statistically similar" -
    identical, element for element.
    """
    for A in (1.0, 256.0, 16384.0):
        kw = dict(n_traps=0, intervention_on=False, treated_area_ha=A)
        off = Sim(_gate_cfg(exchange_band_m=0.0, **kw), 1234)
        on = Sim(_gate_cfg(exchange_band_m=None, **kw), 1234)
        h_off, h_on = off.run(), on.run()
        assert np.array_equal(h_off, h_on), f"control arm moved at {A} ha"
        assert on.pool_on, "pool not enabled, so the test is vacuous"
        assert on._pool_is_naive(), "control arm somehow colonised the pool"
        assert on.emigrated > 0 and on.immigrated > 0, "exchange never fired"
    return True


def test_control_exchange_balances():
    """Immigration and emigration balance when inside == outside."""
    s = Sim(_gate_cfg(n_traps=0, intervention_on=False), 7)
    s.run()
    r = s.immigrated / max(s.emigrated, 1)
    assert 0.9 < r < 1.1, (s.emigrated, s.immigrated, r)
    return True


def test_block_head_count_conserved():
    """Nothing created or destroyed except by modelled birth, death, exchange."""
    for seed in (1, 2):
        s = Sim(_gate_cfg(), seed)
        s.run()
        alive = int(s.alive[:s.n].sum())
        ledger = s.seeded + s.emerged + s.immigrated - s.died - s.emigrated
        assert alive == ledger, (alive, ledger, seed)
    return True


def test_emigrant_state_is_not_lost():
    """Every colonised emigrant lands in the pool; the pool ledger closes.

    v6 deleted emigrants outright, so this quantity was zero by construction.
    """
    s = Sim(_gate_cfg(), 3)
    s.run()
    assert s.emigrated_asaia > 0, "no colonised emigrants - test is vacuous"
    assert abs(s.pool_in_asaia - s.emigrated_asaia) < 1e-9
    closed = (s.pool_in_asaia - s.pool_out_asaia - s.pool_died_asaia
              - float(s.pool_asaia.sum()))
    assert abs(closed) < 1e-6 * max(s.pool_in_asaia, 1.0), closed
    assert s.immigrated_asaia > 0, "pool never returned a colonised immigrant"
    return True


def test_pool_asaia_monotone_in_stations():
    """More stations -> a more colonised surround. Zero stations -> exactly 0."""
    fracs = []
    for n in (0, 2, 8, 24):
        s = Sim(_gate_cfg(n_traps=n, intervention_on=n > 0), 11)
        s.run()
        fracs.append(s.pool_asaia_fraction)
    assert fracs[0] == 0.0, fracs
    assert fracs == sorted(fracs), fracs
    assert fracs[-1] > fracs[1] > 0.0, fracs
    return True


def test_infinite_pool_reduces_to_v6():
    """W -> inf dilutes the payload to nothing and recovers the old model.

    Statistical, not bit-for-bit: a vanishing draw probability still consumes
    the random stream, so the trajectories decouple even though the modelled
    behaviour is the same.
    """
    off = Sim(_gate_cfg(exchange_band_m=0.0), 21)
    big = Sim(_gate_cfg(exchange_band_m=1e7), 21)
    h_off, h_big = off.run(), big.run()
    assert big.pool_on and big.pool_asaia_fraction < 1e-6, big.pool_asaia_fraction
    assert big.immigrated_asaia == 0, big.immigrated_asaia
    a_off, a_big = h_off[-240:, 2].mean(), h_big[-240:, 2].mean()
    assert abs(a_big - a_off) / a_off < 0.05, (a_off, a_big)
    return True


def test_pool_ratio_shrinks_with_block_size():
    """The pool matters on small blocks and not on large ones."""
    rs = [_gate_cfg(treated_area_ha=A).outside_pool_ratio
          for A in (1, 16, 256, 1024, 16384)]
    assert rs == sorted(rs, reverse=True), rs
    assert rs[0] > 10.0 and rs[-1] < 1.0, rs
    return True


def run_self_tests():
    for t in (test_control_arm_bit_identical, test_control_exchange_balances,
              test_block_head_count_conserved, test_emigrant_state_is_not_lost,
              test_pool_asaia_monotone_in_stations,
              test_infinite_pool_reduces_to_v6,
              test_pool_ratio_shrinks_with_block_size):
        t(); print(f"  PASS  {t.__name__}")
    return True


def assert_control_stationary(hist, tol=2.0, burn=0.5):
    ad = hist[int(len(hist) * burn):, 2]
    half = len(ad) // 2
    a, b = ad[:half].mean(), ad[half:].mean()
    if a <= 0: raise SanityError("control arm extinct with no intervention")
    r = b / a
    if not (1 / tol <= r <= tol):
        raise SanityError(f"untreated population changed {r:.2f}x after burn-in; "
                          "density dependence is wrong")
    return r
