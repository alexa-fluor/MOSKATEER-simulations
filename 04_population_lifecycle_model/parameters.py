"""
MOSKATEER sugar-trap model v5 — parameter registry.

Every value carries provenance. Status is one of:
  EXACT        mathematical/defined constant
  SOURCED      from a named paper, with the quoted figure and where it came from
  DERIVED      computed from SOURCED values (derivation stated)
  NEEDS_SOURCE still unfilled; value is None; the model refuses headline numbers

Papers used (the papers themselves are not included in this repository):
  [White2011]   White MT et al. 2011. Modelling the impact of vector control
                interventions on Anopheles gambiae population dynamics.
                Parasites & Vectors 4:153. Table 1 POSTERIOR estimates; Bayesian
                MCMC fit to adult catch + rainfall, 8 villages, Garki, Nigeria.
  [Muriu2012]   Muriu SM, Coulson T, Mbogo CM, Godfray HCJ. 2012. Larval density
                dependence in Anopheles gambiae s.s. J Anim Ecol.
                Semi-natural clay-pot habitats, coastal Kenya.
  [Gimnig2002]  Gimnig JE et al. 2002. Density-dependent development of Anopheles
                gambiae larvae in artificial habitats. J Med Entomol 39(1):162-172.
  [Gary2006]    Gary RE Jr & Foster WA. 2006. Diel timing and frequency of sugar
                feeding in Anopheles gambiae. Med Vet Entomol 20(3):308-316.
  [Ndenga2011]  Ndenga BA et al. 2011. Productivity of malaria vectors from
                different habitat types in the western Kenya highlands.
                PLoS ONE 6(4):e19473.
  [Ashton2026]  Ashton RA et al. 2026. Outdoor ATSB Phase III trials in Kenya,
                Mali and Zambia: an individual participant data meta-analysis.
                medRxiv 2026.05.06.26352614.
  [Schmied2008] Schmied WH et al. 2008. Evaluation of two counterflow traps ...
                Anopheles gambiae s.s. under semi-field conditions in Tanzania.
                Malar J 7:230. (fetched online)
  [Favia2007]   Favia G et al. 2007. Bacteria of the genus Asaia stably associate
                with Anopheles stephensi, an Asian malarial mosquito vector.
                PNAS 104(21):9047-9051.
  [Mancini2016] Mancini MV et al. 2016. Paratransgenesis to control malaria
                vectors: a semi-field pilot study. Parasites & Vectors 9:140.
                Large-cage An. gambiae and An. stephensi, Asaia-gfp, spread by
                released paratransgenic males AND by sugar feeding stations.
                THE closest published analogue to MOSKATEER.
  [Yang2020]    Yang J et al. 2020. Disruption of mosGILT in Anopheles gambiae
                impairs ovarian development and Plasmodium infection.
                J Exp Med 217(1):e20190682.
"""
from dataclasses import dataclass
from typing import Optional
import os, sys
_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
_GEO_DIR = os.path.join(_ROOT, "01_station_geometry")
if _GEO_DIR not in sys.path:
    sys.path.insert(0, _GEO_DIR)

import station_geometry as _geom
import math

STATUS = ("EXACT", "SOURCED", "DERIVED", "NEEDS_SOURCE")


@dataclass
class P:
    value: Optional[float]
    units: str
    status: str
    source: str
    note: str = ""
    lo: Optional[float] = None
    hi: Optional[float] = None

    def __post_init__(self):
        assert self.status in STATUS, self.status
        if self.status == "NEEDS_SOURCE":
            assert self.value is None

    def sample(self, rng):
        if self.lo is not None and self.hi is not None:
            return math.exp(rng.uniform(math.log(self.lo), math.log(self.hi)))
        if self.value is None:
            raise ValueError("unfilled parameter")
        return self.value


# ─────────────────────────── adult demography ───────────────────────────
ADULT_MORTALITY = P(
    0.096, "1/day", "SOURCED",
    "[White2011] Table 1, posterior mu_M = 0.096 (0.087-0.101) /day",
    lo=0.087, hi=0.101)

DAILY_SURVIVAL = P(
    math.exp(-0.096), "fraction/day", "DERIVED",
    "exp(-ADULT_MORTALITY) = exp(-0.096) = 0.9085",
    note="Old moskateer.cpp used 0.008/hour -> 0.825/day, unattributed.")

GONOTROPHIC_CYCLE = P(
    3.0, "days", "SOURCED",
    "[White2011] Table 1, delta = 3 days",
    note="Old code used 2 days.")

EGGS_PER_BATCH = P(
    63.6, "eggs", "DERIVED",
    "[White2011] beta = 21.19 eggs/mosquito/day (11.57-25.31) x 3-day cycle = 63.6, "
    "under the stated cap eps_max = 93.6",
    note="Old code used 5-10, i.e. ~10x too low.",
    lo=34.7, hi=75.9)


# ─────────────────────────── aquatic stage ───────────────────────────
AQUATIC_DURATION = P(
    11.0, "days", "SOURCED",
    "[White2011] d_E 6.64 + d_L 3.72 + d_P 0.64 = 11.0 days",
    lo=6.9, hi=15.6)

LARVAL_TO_PUPA_DAYS = P(
    10.36, "days", "DERIVED",
    "[White2011] d_E 6.64 + d_L 3.72 (early + late larval instars, excludes pupae)",
    note="d_E in [White2011] Table 1 is 'development time of EARLY LARVAL INSTARS', "
         "not an egg stage; their model has no separate egg compartment. v3 "
         "labelled this 'egg-to-pupation', which is wrong. The number is unchanged; "
         "the aquatic pipeline is larva-to-pupa and oviposition enters at instar 1.")

# Muriu et al. 2012, Experiment 2: probability of pupation at three larval
# densities in 35 cm diameter clay pots (surface area pi*0.175^2 = 0.0962 m2).
#     32  larvae/pot =  333 /m2  ->  P(pupate) = 0.43 (SE 0.38-0.49)
#    128  larvae/pot = 1330 /m2  ->  P(pupate) = 0.32 (SE 0.29-0.34)
#    512  larvae/pot = 5322 /m2  ->  P(pupate) = 0.09 (SE 0.08-0.10)
# Least-squares fit of S(L) = S0 * exp(-L/K) gives R^2 = 0.9997 on 2 parameters.
# (A 3-parameter Hill form fits 3 points exactly and so is not preferred.)
LARVAL_S0 = P(
    0.479, "fraction", "DERIVED",
    "[Muriu2012] Exp 2 pupation probabilities, fitted S(L)=S0*exp(-L/K); S0=0.479",
    note="Density-independent egg-to-pupa survival. Old code had ZERO aquatic "
         "mortality - the `continue` skipped the death check, so 100% of eggs "
         "became adults.",
    lo=0.42, hi=0.54)

LARVAL_K = P(
    3229.0, "larvae/m2", "DERIVED",
    "[Muriu2012] same fit; K = 3229 larvae/m2 (R^2 = 0.9997)",
    note="THE carrying-capacity parameter. Without it the untreated population "
         "grows exponentially and any intervention looks miraculous - which is "
         "exactly what the original model did (500 -> ~15,000 in 192 days).",
    lo=2200.0, hi=4600.0)

PUPAL_MORTALITY = P(
    0.25, "1/day", "SOURCED",
    "[White2011] Table 1, mu_P = 0.25 (0.18-0.32) /day",
    lo=0.18, hi=0.32)


# ─────── density-INDEPENDENT field larval mortality (the missing factor) ───────
# [Muriu2012] used clay pots: no predators, no desiccation, no flushing, no
# competitors. By design it isolates density-DEPENDENT competition and excludes
# everything else. Treating S_Muriu(L) as total egg-to-adult survival was the
# error in v3: White's demography needs ~1.2% survival, [Muriu2012]'s lowest
# MEASURED value is 9%, so the only way to reconcile them was to extrapolate the
# curve to 11,200 larvae/m2 - more than twice the highest density ever measured.
# That extrapolated region is where the two candidate curve shapes diverge, and
# it is the only region in which the sign of the trap effect flips.
#
#     S_field(L) = PHI * S_Muriu(L)
#
# PHI is everything the pots excluded. It is NOT measured here and NOT guessed:
# it is pinned by the requirement that the model operate inside the range where
# [Muriu2012] actually has data (see EQUILIBRIUM_LARVAL_DENSITY below).
MURIU_MEASURED_DENSITY_RANGE = (333.0, 5322.0)   # larvae/m2, EXACT from their design
# 32 / 128 / 512 larvae per 35 cm pot, area pi*0.175^2 = 0.0962 m2.

LARVAL_FIELD_SURVIVAL = P(
    None, "fraction", "NEEDS_SOURCE",
    "NEEDED: density-independent larval survival in the field - predation "
    "(notonectids, dytiscids, tadpoles), habitat desiccation, and rain flushing. "
    "[Muriu2012]'s pot design excludes all three. A field cohort study, or paired "
    "predator-exclusion vs open habitats at matched larval density, would measure it.",
    note="DERIVED CONSTRAINT: requiring the model's equilibrium to lie inside "
         "MURIU_MEASURED_DENSITY_RANGE forces PHI into roughly 0.03-0.16, i.e. "
         "84-97% density-independent larval mortality. That is the admissible "
         "range, not a measurement. Results are reported across all of it.",
    lo=0.03, hi=0.16)

EQUILIBRIUM_LARVAL_DENSITY = P(
    None, "larvae/m2", "NEEDS_SOURCE",
    "NEEDED: standing larval density in productive habitat at the deployment site. "
    "This is the model's operating point on the density-dependence curve and it is "
    "directly measurable: dip-count larvae per unit water surface in occupied habitat.",
    note="CONSTRAINED, not free: must lie inside MURIU_MEASURED_DENSITY_RANGE or "
         "the density-dependence curve is being extrapolated. Swept across that "
         "range; PHI is then derived from it.",
    lo=MURIU_MEASURED_DENSITY_RANGE[0], hi=MURIU_MEASURED_DENSITY_RANGE[1])


# ─────────────── larval habitat area available per hectare ───────────────
HABITAT_PRODUCTIVITY = P(
    1.8, "An. gambiae s.l. adults/m2/week", "SOURCED",
    "[Ndenga2011] Abstract: mean adult productivity of An. gambiae s.l. in puddles "
    "1.8/m2, 11-900x higher than other habitat types",
    note="Puddles held water on 43% of sampling occasions and were 5% of mapped "
         "habitats; open drains were 72%. Use to scale habitat area per hectare.")

HABITAT_AREA_PER_HA = P(
    None, "m2 habitat / hectare", "NEEDS_SOURCE",
    "NEEDED: total larval habitat surface area per hectare at the deployment site. "
    "[Ndenga2011] gives productivity per m2 of habitat but not habitat area per "
    "hectare of landscape. Sweep this; it sets the absolute population scale.",
    lo=1.0, hi=100.0)


# ─────────────── sugar feeding: the delivery route ───────────────
SUGAR_MEALS_MALE = P(
    2.02, "meals/day", "SOURCED",
    "[Gary2006] Table 1: males 2.02 +/- 0.11 meals/day (n=15, 130 nights observed)",
    lo=1.80, hi=2.24)

SUGAR_MEALS_FEMALE = P(
    0.25, "meals/day", "SOURCED",
    "[Gary2006] females with daily access to both blood and an oviposition site "
    "'fed on sugar only about once every 4 days'",
    note="Males feed ~8x more often than females. This is why a male-targeted, "
         "venereal-transmission strategy is the sensible one.",
    lo=0.2, hi=0.33)

POST_BLOODMEAL_BLOCK = P(
    48.0, "hours", "SOURCED",
    "[Gary2006] 'For at least 48 h after a bloodmeal, inseminated females ceased "
    "flight activity and almost never fed on sugar.' Out of 32 females over 98 "
    "gonotrophic cycles, sugar feeding was observed after blood feeding only twice.",
    note="Gravid females are effectively unreachable by the trap for 2 days per "
         "cycle. The old model had no such window.")

PHOTOPERIOD_LD = (13.0, 11.0)
# [Gary2006] colony conditions LD 13:11 h with 75-min gradual crepuscular
# transitions. Sugar feeding and flight were "virtually absent during photophase".

# Hourly weights for sugar-feeding activity, built in diel_feeding_schedule.py from [Gary2006]:
#  males   - "strong dusk peak late in the crepuscular period, prior to scotophase",
#            where "almost half the males visited the sugar feeder in one 30-min
#            interval", followed by "a drop to about a third of that value, which
#            continued throughout scotophase and ended at dawn".
#  females - "late-dusk peak ... followed by a slight decline for the first few
#            hours of scotophase, then renewed sugar feeding at peak levels for the
#            remainder of the night, and finally an abrupt decline before dawn".


# ─────────────── attraction: Byers effective attraction radius ───────────────
# The threshold/active-space approach used in the two PDFs is abandoned. Published
# mosquito olfaction reports stimulus LOADING (e.g. Costantini et al. 2001 give a
# threshold of "10^-6 g"), not air concentration, so C_th in g/m3 is not an
# obtainable quantity. Byers proposed EAR precisely because active-space plumes
# "have proven exceedingly difficult to quantify in nature".
#
#   EAR = r_trap * sqrt(C_baited / C_unbaited)
#
# ---- lure registry -------------------------------------------------------
# One catch ratio per candidate lure. ONLY human foot odour has a published
# figure; it is retained as a POSITIVE CONTROL - the thing a working experiment
# must reproduce - and NOT as a stand-in for the MOSKATEER blend.
#
# All [Schmied2008] figures are FEMALE An. gambiae s.s. Sex-specific ratios are
# unfilled: the strategy is male-first (males sugar-feed 8x more often than
# females and are the venereal-transmission vector), and the host-odour
# literature is almost entirely female host-seeking work.
CATCH_RATIO_FOOT_ODOUR = P(
    12.6, "dimensionless", "SOURCED",
    "[Schmied2008] MM-X trap, semi-field Tanzania, An. gambiae s.s.: 63 +/- 17 "
    "mosquitoes/night with worn-sock foot odour vs 5 +/- 3 with a clean sock. "
    "BG-Sentinel in the same study: 150 +/- 22 vs 26 +/- 9 = 5.8x.",
    note="POSITIVE CONTROL ONLY. Human foot odour, female mosquitoes, 9.6 x 21 m "
         "semi-field enclosure, 200 females released. The enclosure matters less "
         "than it sounds for EAR because a baited/unbaited RATIO measured in the "
         "same enclosure cancels most of the confinement; the absolute catch does "
         "not transfer, the ratio largely does. Use this to validate the assay, "
         "then measure your own blend against the same unbaited control.",
    lo=5.8, hi=12.6)

# Kept as the name abm.Config reads; defaults to the positive control so every
# headline number is explicitly labelled as a foot-odour upper bound.
TRAP_CATCH_RATIO = CATCH_RATIO_FOOT_ODOUR

CATCH_RATIO_ACETOIN_SULCATONE = P(
    None, "dimensionless", "NEEDS_SOURCE",
    "NEEDED: baited/unbaited catch ratio for YOUR acetoin+sulcatone sugar station. "
    "No published value found for this blend as a sugar-station lure. This is the "
    "single highest-value trap measurement: station vs identical unbaited station "
    "of known capture-opening dimensions, same nights, positions swapped, "
    "mosquitoes counted BY SEX.",
    note="Do not substitute the foot-odour ratio. Foot odour is a host cue for "
         "host-seeking females; acetoin is a microbial fermentation product and is "
         "the sugar-congruent cue. They address different sexes in different "
         "motivational states.",
    lo=1.5, hi=12.6)

CATCH_RATIO_ISOVALERIC_ACID = P(
    None, "dimensionless", "NEEDS_SOURCE",
    "NEEDED if evaluated: baited/unbaited catch ratio for isovaleric acid as a "
    "sugar-station lure, by sex. No value is asserted here.",
    note="Isovaleric acid is a genuine foot-odour component and a documented "
         "host-seeking attractant, but it is the WRONG TARGET for this strategy: "
         "it cues host-seeking FEMALES, while delivery depends on males sugar-"
         "feeding (2.02/day vs 0.25/day) and on venereal transmission. It also "
         "advertises blood while the station delivers sugar, so approach need not "
         "produce feeding, and a human-mimicking lure near dwellings risks "
         "diverting host-seeking females toward people. Evaluate only with "
         "sex-separated catch data.",
    lo=1.5, hi=20.0)

SEX_SPECIFIC_CATCH_RATIO = P(
    None, "dimensionless", "NEEDS_SOURCE",
    "NEEDED: male-specific catch ratio for any candidate lure. The model is "
    "sex-structured (separate diel feeding schedules) and can take two EARs "
    "directly, but every published ratio located here is female-only.",
    lo=1.0, hi=12.6)

# ─────────────── station geometry: now read off the CAD ───────────────
# v4 carried TRAP_RADIUS as NEEDS_SOURCE with a swept 0.05-0.25 m range and a
# silent 0.15 m default in abm.Config. The team's STEP files close that gap:
# station_geometry.py extracts the dimensions and verify() re-derives them from the
# CAD on every run, so this is DERIVED, not estimated.
#
# The CAD also changes what the parameter MEANS. The device is a four-port
# landing-and-feeding station under a 260 mm canopy, not a suction trap, so
# "capture-opening radius" has no single reading. Three are defensible and all
# three are swept in run_population_model.py:
#
#   port_equivalent  27.50 mm   must enter one of four 27.5 mm bores
#   feeder_array     46.25 mm   must reach the four-tube feeder head  (default)
#   silhouette      130.00 mm   anywhere under the canopy overhang
#
# The old 0.15 m default lies ABOVE all three: nothing on this device is that
# big. On the default the EAR, and so every encounter probability, falls 3.2x.
TRAP_RADIUS = P(
    _geom.R_TRAP_DEFAULT, "m", "DERIVED",
    "station_cad/iGEM_Sugar_Trap.step: four feeding tubes, CYLINDRICAL_SURFACE r 16.25 mm "
    "(OD) / r 13.75 mm (ID), axes at (+-30, 0) and (0, +-30) mm from the stem "
    "axis. Feeder-array radius = 30 + 16.25 = 46.25 mm. Lower bound is the "
    "area-equivalent single bore, sqrt(4) * 13.75 = 27.50 mm; upper bound is the "
    "canopy silhouette, CIRCLE r 130 mm in station_cad/iGEM_Trap_Roof.step.",
    note="Swept across all three readings, not fixed at the default. Which one "
         "is right is an EXPERIMENTAL question: it is set by how close a "
         "mosquito must come before the station is 'encountered', which the "
         "baited/unbaited assay that measures CATCH_RATIO_ACETOIN_SULCATONE "
         "should be designed to answer at the same time.",
    lo=_geom.R_TRAP_LO, hi=_geom.R_TRAP_HI)

STATION_RESERVOIR = P(
    _geom.RESERVOIR_ML, "mL", "DERIVED",
    "station_cad/iGEM_Sugar_Trap.step: four tubes of ID 27.5 mm x 100 mm tall = "
    "4 * pi * 13.75^2 * 100 mm3 = 237.6 mL. The 28.9 mL stem bore is NOT "
    "counted: the CAD fuses the tube walls to the stem wall but leaves the "
    "lumens separate (30 - 13.75 = 16.25 mm > the 15 mm stem OD).",
    note="Sets the service interval together with BAIT_EVAPORATION_RATE. If the "
         "stem bore is meant to feed the tubes, the CAD needs cross-holes; as "
         "drawn it is a mast channel.")

STATION_OPEN_AREA = P(
    _geom.PORT_OPEN_AREA, "m2", "DERIVED",
    "station_cad/iGEM_Sugar_Trap.step: 4 * pi * (13.75 mm)^2 = 23.76 cm2 of free bait "
    "surface, which is both the feeding area and the evaporating area.")

STATION_CANOPY_OVERHANG = P(
    _geom.CANOPY_OVERHANG, "m", "DERIVED",
    "station_cad/iGEM_Trap_Roof.step: canopy CIRCLE r 130 mm vs flower head r 100.4 mm "
    "in the body file, so the roof oversails the feeding ports by 29.6 mm at a "
    "33.2 deg slope (CONICAL_SURFACE semi-angle 0.991722 rad).",
    note="The ports sit at 30 mm radius, well inside the 130 mm canopy, so they "
         "are shaded and rain-sheltered. That is the design reason to expect "
         "the LOW end of BAIT_EVAPORATION_RATE.")

MAX_CONCURRENT_FEEDERS = P(
    float(_geom.MAX_CONCURRENT_FEEDERS), "mosquitoes", "DERIVED",
    "station_cad/iGEM_Sugar_Trap.step: port rim annulus 4 * pi * (16.25^2 - 13.75^2) = "
    "942 mm2, divided by a 25 mm2 settled-mosquito footprint = 37 perches.",
    note="The 25 mm2 footprint is a geometric assumption, not a measurement. "
         "This is a CEILING on meals per station-hour; see abm.Config."
         "station_throughput_per_hour for whether it ever binds.")

BAIT_EVAPORATION_RATE = P(
    None, "mL/day per station", "NEEDS_SOURCE",
    "NEEDED: evaporative loss from 23.76 cm2 of exposed sugar solution under "
    "the canopy, at field temperature and humidity. With STATION_RESERVOIR = "
    "237.6 mL this is what sets the refill interval, and refill labour is the "
    "main running cost of a station network.",
    note="Mosquito consumption is negligible beside it: a sugar meal is about "
         "1 uL, so even 1000 meals/day is 1 mL/day. Shaded free water loses "
         "roughly 1-5 mm/day of depth, which over 23.76 cm2 is 2.4-12 mL/day; "
         "that bracket is the lo/hi here and implies a 20-100 day interval, but "
         "it is an engineering estimate and must be measured on the real part.",
    lo=2.4, hi=12.0)

FLIGHT_PER_ACTIVE_HOUR = P(
    None, "m/hour", "NEEDS_SOURCE",
    "NEEDED: path length flown per active hour (NOT net displacement). Encounter "
    "rate in the Byers EAR framework scales with path length. Mark-release-recapture "
    "gives NET displacement (mean 136 m, max 623 m per the Gambia study; 350-650 "
    "m/day elsewhere), which is a lower bound on path length.",
    lo=50.0, hi=600.0)


# ─────────────── THE STERILITY CASCADE ───────────────
# This is the core of the intervention and the least-sourced part of the model.
# A station meal only matters if it ends in a female that lays no eggs. The chain:
#
#   station meal -> Asaia colonises -> (female) sterile
#                                   -> (male) mates -> female colonised -> sterile
#                                                   -> offspring colonised (vertical)
#
# All three conditional probabilities below were SILENT DEFAULTS in v4 (0.5 / 0.8
# / 0.5) living in abm.Config, outside this registry and outside the sweep. Every
# headline number depended on them. Across plausible values the predicted
# reduction at 24 stations/ha spans 8% to 96% - wider than every other
# uncertainty in the model combined. They are registered here so they can no
# longer be used without being declared.

P_COLONISE_PER_STATION_MEAL = P(
    0.65, "probability", "SOURCED",
    "[Favia2007] p.9049: 140 adult An. stephensi from three cages fed Asaia "
    "SF2.1(Gfp) in sucrose or blood; fluorescent cells and microcolonies in 65% "
    "of guts (91 examined), 72% of whole bodies (140 examined), 58% of male "
    "reproductive systems (55 examined), 32% of salivary glands (59 females). "
    "The gut figure, 0.65, is used: it is the lowest of the three body-wide "
    "readings and the one the venereal and vertical routes both depend on.",
    note="CROSS-CHECK, [Mancini2016] Fig 3b, An. gambiae large cages with "
         "Asaia-gfp sugar feeding stations, 12 days post-release: 91% positive "
         "in the females-only cage, 95% males-only, 79% mixed. Those are "
         "CUMULATIVE over many meals, so they back-derive a PER-MEAL value "
         "using [Gary2006] meal rates: females 0.25 meals/day x 12 d = 3 meals, "
         "1-(1-p)^3 = 0.91 -> p = 0.55; males 2.02 meals/day x 12 d = 24.2 "
         "meals, 1-(1-p)^24.2 = 0.95 -> p = 0.12. The female route agrees with "
         "[Favia2007] to within 20%; the male per-meal figure is 5x lower but "
         "males take 8x more meals, so the delivered dose per day is similar. "
         "0.65 is therefore at the TOP of a 0.12-0.65 bracket and is swept. "
         "Remaining gap to the field: both papers are cage work at controlled "
         "dose, in An. stephensi ([Favia2007]) or with wild-type Asaia-gfp "
         "rather than an amiRNA-bearing construct.",
    lo=0.12, hi=0.72)

# v7: THIS PARAMETER SPLIT IN TWO, because [Yang2020] measured the adult case.
#
# The v6 cascade sterilised the ADULT female a colonised male mated with.
# [Yang2020] Fig S5 ran that experiment: dsRNA into 2-d-old adults - which is
# the mating window, An. gambiae females mate on about the second night after
# emergence - 87.4% knockdown confirmed by RT-qPCR, and vitellogenin did not
# move (5.9 -> 7.1, ns). mosGILT is required to BUILD the ovary, not to run it:
# mutant ovaries are "completely devoid of follicles", and every ovariole
# already carries a primary follicle at emergence. By the time she mates, that
# construction is finished and silencing the gene cannot undo it.
#
# So sterility runs through the OFFSPRING instead, and the model now applies it
# at emergence to individuals that carried Asaia through the pupal window.

P_STERILE_ADULT = P(
    0.0, "probability", "SOURCED",
    "[Yang2020] Fig S5: mosGILT dsRNA into 2-d-old adult An. gambiae, knockdown "
    "validated by RT-qPCR at 87.4% (0.755 -> 0.095 rel. rps7, P < 0.01). "
    "Vitellogenin in the fat body 5.9 -> 7.1, NOT SIGNIFICANT. Fig S2b: the "
    "adult ovary carries 0.030 vs 0.480 in salivary gland, 6.2%. An adult "
    "female that is colonised after mating is not sterilised.",
    note="SWEPT 0-0.2 RATHER THAN PINNED, for one reason: [Yang2020] measured "
         "vitellogenin, oocyst number and infection prevalence on the dsRNA "
         "group, but never counted EGGS LAID. The inference 'normal Vg -> she "
         "lays normally' is strong - normal ovaries making 20E is what produces "
         "normal Vg - but it is an inference. Knocking mosGILT down in newly "
         "emerged females and counting eggs would close it. Also note the "
         "knockdown was validated in salivary-gland cells, not ovary.",
    lo=0.0, hi=0.2)

P_STERILE_DEVELOPMENTAL = P(
    None, "probability", "NEEDS_SOURCE",
    "NEEDED: P(a female that carried Asaia through her own larval and pupal "
    "development emerges unable to lay). This is where [Yang2020]'s ceiling of "
    "1.0 actually applies - complete loss of mosGILT gives complete sterility, "
    "0 of 48 mutant females laid eggs - because the mutants were disrupted from "
    "the embryo onward, which is the same exposure window.",
    note="Bounded above by the CONTROL FECUNDITY, not by 1.0: [Yang2020] Fig "
         "S1a, only 35/46 = 0.761 of wild-type females laid eggs under the same "
         "assay, so a female who was never going to lay cannot be sterilised by "
         "us. The v6 design target of 0.8 was ABOVE the measured control rate. "
         "delivery_model.py derives this from the delivery chain and gets a much lower "
         "figure, but that calculation is dominated by two unmeasured terms "
         "(f_cyto and the gut-to-gonad barrier), so the ABM sweeps it instead "
         "of adopting one value. See P_STERILE_DEVELOPMENTAL_TARGET.",
    lo=0.0, hi=0.761)
P_STERILE_DEVELOPMENTAL_TARGET = 0.761   # the measured ceiling, [Yang2020] Fig S1a
CONTROL_FECUNDITY = 35.0 / 46.0          # [Yang2020] Fig S1a, 0.761


VENEREAL_TRANSMISSION = P(
    0.50, "probability", "SOURCED",
    "[Favia2007] p.9049: 16 virgin An. stephensi females caged with 24 males "
    "previously fed Asaia SF2.1(Gfp); 8 of the 16 females showed fluorescent "
    "Asaia cells and microcolonies in the spermatheca and gut. 8/16 = 0.50.",
    note="LOWER BOUND, and small. The authors state the figure 'could be biased "
         "by a low mating rate due to a nonoptimal male-to-female ratio in the "
         "cage', so it is a cage-wide proportion over the experiment rather than "
         "a per-mating probability, with n=16. The mechanism is well founded: "
         "[Favia2007] Fig 3 shows Asaia massively colonising the male gonoducts "
         "and testes 48 h after a sugar meal, 58% of 55 males. [Mancini2016] "
         "shows the population-level consequence - releasing just 12 "
         "paratransgenic An. gambiae males drove 98% Asaia-gfp positivity in the "
         "recipient population within 12 days, with no significant difference "
         "between the sexes - which is not reachable at a venereal rate much "
         "below 0.5. Swept regardless.",
    lo=0.25, hi=0.95)


VERTICAL_TRANSMISSION = P(
    0.44, "probability", "SOURCED",
    "[Mancini2016] p.6 and Fig 4a: offspring of An. gambiae females colonised in "
    "large cages via paratransgenic males. Asaia-gfp detected in 78% of 4th "
    "instar LARVAE but only 44% on average of the NEWLY EMERGED ADULTS "
    "(G = 235.78, 1 d.f., P < 2.2e-16). The feeding-station arm of the same "
    "study gives 40-50% of 4th instars and 59-66% of adults.",
    note="RESOLVED IN v6, AND IT LOWERED THE NUMBER. v5 used 0.915 from a "
         "Cameroon field study of wild-type Asaia in An. funestus with no "
         "Asaia-negative parent controls, flagged there as an upper bound. "
         "[Mancini2016] is the right species (An. gambiae), the right strain "
         "(engineered Asaia-gfp) and - decisive here - the right LIFE STAGE: "
         "this model only cares about carriage in the emerging adult, and "
         "carriage drops from 78% in L4 to 44% at emergence, so the larval "
         "figure would overstate it by 1.8x. 0.44 is the value used; 0.915 is "
         "kept as the top of the sweep.",
    lo=0.40, hi=0.915)
VERTICAL_TRANSMISSION_DEFAULT = 0.44


# ─────────────── landscape: exchange with untreated surroundings ───────────────
# v5 modelled this as a CONSTANT 2 adults/ha/day trickling into a closed box,
# independent of treated area and of how depleted the inside was. That is the
# wrong shape twice over: a treated block loses its advantage through its
# PERIMETER, and the inflow is driven by the density DIFFERENCE across that
# perimeter, which only appears once the intervention starts working.
#
# v6 replaces it with the mean-chord exchange model. For a convex region the
# mean chord length is L = 4 x Area / Perimeter (Cauchy's formula); for a square
# block of A hectares, L = 100 x sqrt(A) metres. An adult whose net displacement
# is DELTA metres per day crosses a region of mean chord L in L/DELTA days, so
# the daily exchange rate with the surroundings is
#
#     lambda = DELTA / L = DELTA / (100 x sqrt(A))        [1/day]
#
# Immigration = lambda x (outside density) x area, emigration = lambda x (inside
# population). The two balance exactly when inside = outside, so the untreated
# control is unaffected and stays stationary - which the old constant-inflow
# term could not guarantee. The 1/sqrt(A) scaling is the whole point: it is why
# a 1 ha plot is swamped and a 10 km2 block is not, and it is why the
# deployment calculator now takes treated AREA as its primary input.
DAILY_DISPLACEMENT = P(
    100.0, "m/day", "DERIVED",
    "RMS NET displacement per day, converted from the mark-release-recapture "
    "means collected in SOURCES.md section 6. Gambia landscape MRR: mean "
    "displacement 136 m (max 623 m; males 149 m, females 112 m). Kenyan coast "
    "MRR: max flight 661 m. Gambia: 40-549 m over 7 days. For a random walk "
    "net displacement grows as sqrt(t), so a mean of ~136 m accumulated over a "
    "3-7 day recapture window implies delta = 136/sqrt(3..7) = 51-79 m/day. "
    "100 m/day is used as the central scenario - deliberately above that "
    "conversion, because MRR means are biased DOWN by recapture effort falling "
    "off with distance.",
    note="DISTINGUISH FROM PATH LENGTH. SOURCES.md section 6 also quotes "
         "'350-650 m/day mean distance moved'. That is distance TRAVELLED along "
         "a tortuous path, which is the same quantity as this model's "
         "flight_path_m_per_hour (300 m/h), and it is NOT what the exchange "
         "term needs - crossing a boundary and coming straight back is not "
         "emigration. Only net displacement moves a mosquito out of the treated "
         "block. Sweep 50-200 m/day; the 1/sqrt(area) SHAPE of the result is a "
         "geometric identity and does not depend on this number, but the "
         "break-even block size scales linearly with it. The primary MRR papers "
         "are cited in SOURCES.md but have not been read directly here - verify "
         "before quoting a specific break-even area in a submission.",
    lo=50.0, hi=200.0)
DAILY_DISPLACEMENT_DEFAULT = 100.0


# ─────────── the exchange POOL: how much untreated land is in play ───────────
# v6 made the surroundings an infinite, undepletable naive reservoir: every
# emigrant was deleted outright (payload and all) and every immigrant was drawn
# NEVER COLONISED, NEVER STERILE from a fixed outside density. At 1 ha with 24
# stations/ha that exported ~16,500 colonised adults a year (90% of them male)
# and imported ~175,000 naive ones, against a standing crop near 450/ha. The
# bias is largest on small blocks - exactly where the suppression curve bottoms
# out - so the small-block numbers were a lower bound, not a prediction.
#
# v8 gives the block a FINITE surround that exchanges with it and remembers what
# it was handed. The surround that can actually exchange is not the whole
# landscape: it is the band around the block from which a mosquito has a
# non-negligible chance of reaching the block within its life. For a random walk
# of net step DELTA per day over a mean adult life of 1/mu days, the RMS net
# displacement over a lifetime is
#
#     W = DELTA * sqrt(1/mu) = 100 * sqrt(10.4) = 323 m
#
# so the exchanging surround is a band of order a few hundred metres - not the
# district. A band of width W around a square block of side L = 100*sqrt(A)
# metres has area (L + 2W)^2 - L^2, hence
#
#     pool area / treated area = ((L + 2W)^2 - L^2) / L^2
#
# which is ~48 at 1 ha and ~0.10 at 16,384 ha. The whole small-block correction
# rides on this ratio, which is why W is registered here as NEEDS_SOURCE and
# swept rather than buried in abm.Config.
EXCHANGE_BAND_WIDTH = P(
    None, "m", "NEEDS_SOURCE",
    "UNSOURCED. The central value is a random-walk closure on two numbers that "
    "ARE sourced - DAILY_DISPLACEMENT (delta = 100 m/day, itself DERIVED) and "
    "ADULT_MORTALITY ([White2011] mu = 0.096/day, mean life 10.4 d) - giving "
    "W = delta*sqrt(1/mu) = 323 m. That closure is an assumption, not a "
    "measurement: it treats dispersal as an unbiased random walk on "
    "featureless ground, with no wind, no larval-habitat clustering and no "
    "village-scale attraction, all of which are known to make real An. gambiae "
    "dispersal anisotropic and habitat-tethered.",
    note="HOW TO MEASURE IT: from a mark-release-recapture recapture-distance "
         "distribution at long lag, W is the distance within which ~68% of "
         "surviving dispersers are still found - i.e. the RMS net displacement "
         "over a full adult lifespan, not the mean displacement at a 3-7 day "
         "recapture window that SOURCES.md section 6 quotes. Equivalently, "
         "release at a known distance d from a treated block and measure the "
         "probability of recapture INSIDE the block before death; W is the d at "
         "which that probability falls to ~1/e of its at-the-edge value. "
         "BRACKET: 160-650 m, which is the same closure run at the sourced "
         "sweep ends of DAILY_DISPLACEMENT (50-200 m/day): "
         "50*sqrt(10.4) = 161 m, 200*sqrt(10.4) = 645 m. The two unknowns are "
         "therefore NOT independent - delta enters the exchange RATE as 1/L and "
         "the pool SIZE as W^2 - so they must be swept together, and abm.Config "
         "derives the default band from its own daily_displacement_m for that "
         "reason. W = 0 disables the pool and recovers v6 exactly; W -> infinity "
         "also recovers v6, by dilution.",
    lo=160.0, hi=650.0)


def exchange_band_width_m(daily_displacement_m=None, daily_survival=None):
    """Random-walk closure for the exchanging band width W [m].

    W = delta * sqrt(mean adult life in days). Both inputs are sourced; the
    closure is not - see EXCHANGE_BAND_WIDTH.
    """
    d = DAILY_DISPLACEMENT_DEFAULT if daily_displacement_m is None \
        else daily_displacement_m
    s = DAILY_SURVIVAL.value if daily_survival is None else daily_survival
    mean_life = -1.0 / math.log(s)
    return d * math.sqrt(mean_life)


EXCHANGE_BAND_WIDTH_DEFAULT = exchange_band_width_m()


def exchange_pool_ratio(treated_area_ha, band_width_m=None):
    """Exchanging-surround area / treated area, square block with a band of W.

    ((L + 2W)^2 - L^2) / L^2 with L = 100*sqrt(A) the block side.
    Returns 0.0 for W = 0 (pool disabled) and inf for W = inf.
    """
    w = EXCHANGE_BAND_WIDTH_DEFAULT if band_width_m is None else band_width_m
    if w <= 0.0:
        return 0.0
    if math.isinf(w):
        return math.inf
    L = 100.0 * math.sqrt(max(treated_area_ha, 1e-9))
    return ((L + 2.0 * w) ** 2 - L ** 2) / (L ** 2)


def exchange_rate_per_day(treated_area_ha, daily_displacement_m=None):
    """Daily exchange fraction with untreated surroundings, square block.

    lambda = DELTA / L,  L = 4A/P = 100*sqrt(A) m   (Cauchy mean chord)
    """
    d = DAILY_DISPLACEMENT_DEFAULT if daily_displacement_m is None \
        else daily_displacement_m
    return d / (100.0 * math.sqrt(max(treated_area_ha, 1e-9)))


# ─────────────── validation target ───────────────
# [Ashton2026] Table 1, median cluster-level ATSB density per hectare at deployment
# across the three Phase III trials (IQR): 7.9 (6.0-9.7), 23.6 (18.1-41.3),
# 1.1 (0.4-3.5). Coverage-adjusted: 7.5, 19.3, 1.0. Median LOCAL density:
# 12.0 (8.0-18.0), 45.0 (25.9-69.1), 9.8 (6.0-14.7).
ATSB_DENSITIES_PER_HA = (1.1, 7.9, 23.6)
ATSB_EFFECT_PER_10_PER_HA = 0.81     # IRR, 95% CI 0.74-0.89, p<0.001
ATSB_EFFECT_CI = (0.74, 0.89)
# [Ashton2026] abstract: "19% reduction in clinical malaria incidence for every 10
# bait stations per hectare increase observed in spatial density (IRR 0.81, 95% CI
# 0.74-0.89, p<0.001), PROVIDED THAT THE ATSB WERE IN GOOD CONDITION", and
# "There were no statistically significant differences between arms in any of the
# epidemiological or entomological outcomes", and "threshold spatial densities
# could not be determined from available data".
# So this is an observational within-trial gradient on a CLINICAL endpoint, not a
# randomised entomological dose-response. Use as a plausibility check only.


def _all():
    """Registry of parameters. Aliases (same object under two names) appear once."""
    import sys
    out, seen = {}, set()
    for n, v in vars(sys.modules[__name__]).items():
        if isinstance(v, P) and id(v) not in seen:
            seen.add(id(v)); out[n] = v
    return out


def missing():
    return {n: p for n, p in _all().items() if p.status == "NEEDS_SOURCE"}


def require_complete():
    m = missing()
    if m:
        raise RuntimeError(f"{len(m)} parameters unfilled: {', '.join(sorted(m))}")


def report():
    a = _all()
    print("=" * 78); print("MOSKATEER sugar-trap model v5 — parameters"); print("=" * 78)
    for s in STATUS:
        rows = sorted((n, p) for n, p in a.items() if p.status == s)
        if not rows: continue
        print(f"\n[{s}]  {len(rows)}")
        for n, p in rows:
            v = "UNFILLED" if p.value is None else f"{p.value:.4g}"
            r = f"  [{p.lo:g}..{p.hi:g}]" if p.lo and p.hi else ""
            print(f"  {n:24s} {v:>10s} {p.units:<34s}{r}")
            print(f"      {p.source}")
    print(f"\n{len(missing())} parameters still need a source.")


if __name__ == "__main__":
    report()
