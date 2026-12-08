"""
MOSKATEER reproductive-tract / sterility model  v1
==================================================

Purpose: replace `P_STERILE_GIVEN_COLONISED` — the one NEEDS_SOURCE parameter
left in parameters.py's cascade, silently pinned at the 0.8 "design target" — with
a mechanistic derivation from the amiRNA delivery chain.

THE HEADLINE IS A NEGATIVE RESULT, AND IT IS SOURCED.

  The cascade in parameters.py / agent_based_model.py sterilises the ADULT female that a
  colonised male mates with. [Yang2020] Fig. S5 tested exactly that
  intervention and it does nothing: 87% mosGILT knockdown in adult females,
  no change in vitellogenin, no change in infection. The adult route is not
  uncertain, it is falsified.

  mosGILT is required to BUILD the ovary, during the pupal stage. Silencing
  it in an adult whose follicles already exist cannot work. The route that
  can work is the DEVELOPMENTAL one: Asaia carried into the egg, through the
  larva, into the pupa, delivering amiRNA while the ovary is being made.

  That is a one-generation lag, and it makes VERTICAL_TRANSMISSION (0.44)
  the rate-limiting step rather than an amplifier.

Papers added in this module (papers not included in this repository):
  [Yang2020]     Yang J et al. 2020. J Exp Med 217(1):e20190682.
                 
                 Figs S1, S2, S5 are the load-bearing panels here.
  [Arora2024]    Arora G et al. 2024. mosGILT controls innate immunity and germ
                 cell development in Anopheles gambiae. BMC Genomics 25:42.
                 s12864-023-09887-0.pdf
  [Kamel2025]    Kamel-Urmia M et al. 2025. Environmental persistence and
                 transmission dynamics of Serratia AS1 in mosquito habitats.
                 Appl Environ Microbiol 91(12). CFU-by-tissue and transstadial
                 series — the only quantitative delivery-dose data that exists
                 for a paratransgenic symbiont.
  [Ding2023]     Ding J et al. 2023. Engineered gut symbiotic bacterium-mediated
                 RNAi for effective control of Anopheles mosquito larvae.
                 Microbiol Spectr. 
                 The closest published analogue to MOSKATEER's delivery route.
  [Taieb2025]    Taieb F, David L et al. 2025. OMVs from bacteria expressing the
                 HlyF/CprA family are more efficient at delivering cargo into
                 host cells. bioRxiv 2025.03.27.645671. 
  [Favia2007]    as parameters.py
  [Mancini2016]  as parameters.py

Run:  python delivery_model.py
"""
from dataclasses import dataclass
import math, os, sys

_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
for _d in ("01_station_geometry", "04_population_lifecycle_model"):
    _p = os.path.join(_ROOT, _d)
    if _p not in sys.path:
        sys.path.insert(0, _p)

import numpy as np

import parameters as prm
from parameters import P


# ════════════════════════════════════════════════════════════════════════════
# [A]  WHAT [Yang2020] ACTUALLY MEASURED
#      Digitised from the supplement. These are the anchors; everything else
#      in this module is inference on top of them.
# ════════════════════════════════════════════════════════════════════════════

# ── Fig. S2c: mosGILT transcript through development, relative to rps7 ──
# THE WINDOW. Expression collapses through the larval instars and then spikes
# in the pupa, highest in the female pupa — exactly when the ovary is built.
MOSGILT_DEVELOPMENTAL_PROFILE = {
    "larva_D2":    0.110,
    "larva_D5":    0.032,
    "larva_D8":    0.025,
    "larva_D11":   0.030,
    "pupa_male":   0.175,
    "pupa_female": 0.285,
}

# ── Fig. S2b: mosGILT in ADULT female tissues, relative to rps7 ──
# The adult ovary carries 6% of the salivary-gland level. There is very little
# there to silence, which is the mechanistic reason Fig. S5 is null.
MOSGILT_ADULT_TISSUE = {
    "salivary_gland": 0.480,
    "midgut":         0.002,
    "ovary":          0.030,
    "fat_body":       0.006,
}

# ── Fig. S5a/b: the adult-route experiment, and its negative result ──
YANG_S5_ADULT_KD_CONTROL = 0.755   # dsluc,       relative mosGILT mRNA
YANG_S5_ADULT_KD_TREATED = 0.095   # dsmosGILT,   relative mosGILT mRNA
YANG_S5_ADULT_KNOCKDOWN = 1.0 - YANG_S5_ADULT_KD_TREATED / YANG_S5_ADULT_KD_CONTROL
YANG_S5_VG_CONTROL = 5.9           # AgVg in fat body, dsluc
YANG_S5_VG_TREATED = 7.1           # AgVg in fat body, dsmosGILT  (ns)

# ── Fig. S1a: the fecundity assay, and its CONTROL rate ──
# The control is 76%, not 100%. Sterility can only ever be scored against this.
YANG_S1_CONTROL_LAID = 35
YANG_S1_CONTROL_N = 46
YANG_S1_MUTANT_LAID = 0
YANG_S1_MUTANT_N = 48

CONTROL_FECUNDITY = YANG_S1_CONTROL_LAID / YANG_S1_CONTROL_N        # 0.761
MAX_ACHIEVABLE_STERILITY = CONTROL_FECUNDITY                        # 0.761


# ════════════════════════════════════════════════════════════════════════════
# [B]  DELIVERY DOSE — the bacterial load actually present, by stage
#      [Kamel2025] is Serratia AS1, not Asaia. It is used for the SHAPE of the
#      transstadial curve; the Asaia scale is swept against [Favia2007].
# ════════════════════════════════════════════════════════════════════════════

# [Kamel2025] Results, transstadial series (mean +/- SEM, surface-sterilised)
SERRATIA_TRANSSTADIAL = {
    "larva_L2":   (1117.17, 274.99, "11 pools"),
    "larva_L4":   ( 182.49,  32.70, "11 pools"),
    "pupa":       (  13.40,   5.20, "12 individuals"),   # <-- THE BOTTLENECK
    "adult_male": (1145.55, 282.97, "4 pools"),
    "adult_female": (3067.59, 1587.48, "19 pools"),
}

# [Kamel2025] venereal-transmission arm: CFU per dissected tissue, 3 d post-mating
SERRATIA_VENEREAL = {
    "ovary":      (13.4, 0.4, 21),
    "spermatheca": (6.6, 0.2, 20),
    "midgut":    (402.6, 6.4, 27),
}

PUPAL_BACTERIAL_LOAD = P(
    13.4, "CFU/pupa", "SOURCED",
    "[Kamel2025] transstadial series, surface-sterilised pupae, 13.4 +/- 5.2 "
    "CFU/pupa (n = 12 individuals). The minimum of the whole life cycle: "
    "1117 CFU at L2, 182 at L4, 13.4 at pupa, then 1146-3068 in the adult. "
    "Metamorphosis purges the gut and the symbiont population crashes with it.",
    note="THE CENTRAL CONSTRAINT OF THIS MODEL. The delivery window "
         "([Yang2020] Fig S2c: mosGILT peaks in the female pupa at 0.285, "
         "~10x the L8 trough) coincides exactly with the bacterial-load MINIMUM. "
         "Roughly a dozen cells must silence an entire developing ovary. "
         "Serratia AS1, not Asaia - swept 2-100 to cover the species difference "
         "and the known undercounting of CFU recovery from dissected tissue.",
    lo=2.0, hi=100.0)

SPERMATHECAL_LOAD = P(
    6.6, "CFU/spermatheca", "SOURCED",
    "[Kamel2025] venereal arm, 6.6 +/- 0.2 CFU (n = 20), against 13.4 in the "
    "ovary (n = 21) and 402.6 in the midgut (n = 27).",
    note="Only relevant to the ADULT route, which [Yang2020] Fig S5 falsifies. "
         "Retained because it bounds any future adult-acting payload.",
    lo=1.0, hi=50.0)

ASAIA_WHOLE_BODY_LOAD = P(
    9.8e5, "CFU/female", "SOURCED",
    "[Favia2007]: Asaia at up to 9.8e5 CFU per female and 9.8e4 per male, "
    "whole body, culture-based.",
    note="Whole body, so dominated by the gut. Sets the SCALE difference between "
         "Asaia and Serratia; not a tissue-level figure.",
    lo=1e4, hi=1e6)


# ════════════════════════════════════════════════════════════════════════════
# [C]  THE OMV CHAIN — unsourced, swept, and the honest output of this module
#      is how big these have to be rather than what they are.
# ════════════════════════════════════════════════════════════════════════════

# ─────────────────────── VESICLE CLASS: ONLY OIMVs COUNT ───────────────────────
# The team's design document (MOSKATEER_HlyF_BdpA_fusion_design, section 6) sets
# the metric this module uses:
#
#     total delivered RNA = (particles/mL) x f_cyto x (copies per cargo-positive
#                                                      vesicle)
#
# The cargo is CYTOPLASMIC. tdMCP-2xMTS anchors it to the cytoplasmic face of the
# inner membrane via a MinD amphipathic helix. A conventional bleb OMV buds from
# the OUTER membrane and its lumen is PERIPLASM - it cannot contain the circRNA,
# because no transporter moves a ~150-nt polyanion across the inner membrane.
# Only vesicles that capture cytoplasmic content (OIMVs) can carry the payload.
#
# f_cyto is therefore a hard multiplier on everything, and it is small.

F_CYTO = P(
    None, "fraction", "NEEDS_SOURCE",
    "Fraction of vesicles that contain cytoplasmic content, i.e. the OIMV "
    "fraction. 0.1% is the team's own working figure, stated by the user. "
    "FLAGGED: no primary source for 0.1% has been located in the team's "
    "design documents, which define f_cyto and say it 'may be small' but give "
    "no number. The 0.1% needs its citation "
    "attached before this module is quoted.",
    note="A ~1000x MULTIPLIER ON THE WHOLE DELIVERY CHAIN, and the single "
         "largest term in the budget. The design doc's own first experiment is "
         "the measurement: two-colour "
         "Asaia (cytoplasmic FP + OM-displayed FP), purify vesicles, "
         "single-vesicle imaging or nano-flow cytometry, count double-positives. "
         "'If it's ~0 the OMV route is dead regardless of any protein module.' "
         "Swept 1e-4 to 1e-2 around the stated 0.1%.",
    lo=1e-4, hi=1e-2)
F_CYTO_TEAM_STATED = 0.001   # the 0.1% figure, pending its citation

TOTAL_VESICLES_PER_CELL_PER_HOUR = P(
    None, "vesicles/cell/hour", "NEEDS_SOURCE",
    "NEEDED: TOTAL vesicle production rate of HlyF-expressing Asaia, all "
    "classes. [Taieb2025] shows HlyF/CprA-family enzymes make OMVs MORE "
    "EFFICIENT AT DELIVERING CARGO, but normalises every comparison by OMV "
    "protein content and doses host cells with equal OMV numbers - so it "
    "reports no per-cell yield at all. MEASURE: NTA particle count per OD600 "
    "per hour, +/- HlyF, in Asaia.",
    note="Multiply by F_CYTO to get the cargo-competent (OIMV) subset. Note "
         "that HlyF is a bleb-OMV tool: there is no evidence it raises the "
         "OIMV fraction specifically, so it may boost the term that does not "
         "matter. [Taieb2025]'s own result is about cargo DELIVERY efficiency "
         "into host cells, which acts on the barrier term, not on f_cyto.",
    lo=0.1, hi=100.0)

CIRCRNA_PER_CARGO_VESICLE = P(
    None, "copies/cargo-positive vesicle", "NEEDS_SOURCE",
    "NEEDED: circular amiRNA copies per CARGO-POSITIVE (OIMV) vesicle. Note "
    "the denominator: copies per OIMV, not per total vesicle - the f_cyto term "
    "already removed the blebs, so counting them twice would double-penalise. "
    "The construct gives 2 MS2 loops per circRNA and a tandem-dimer MCP. No "
    "published value for any MS2/MCP-directed OMV loading system; "
    "electroporation studies report 10-30% encapsulation EFFICIENCY, which is "
    "not a copy count.",
    note="The MTS anchor's real job, per MOSKATEER_OMV_analysis: not to ferry "
         "RNA across a membrane but to CONCENTRATE it at the inner-membrane "
         "face so captured cytoplasm is enriched for cargo. That makes this "
         "parameter the one the fusion design actually controls. "
         "MEASURE: ddPCR against the circRNA on NTA-counted vesicles.",
    lo=1.0, hi=100.0)

F_REACH_GONAD = P(
    None, "fraction", "NEEDS_SOURCE",
    "NEEDED: fraction of OMVs produced in the pupal gut that reach a cell of "
    "the developing gonad. Must cross the gut epithelium, the haemocoel and "
    "the gonadal basal lamina. Nothing published for OMV or nanoparticle "
    "traversal into an insect gonad.",
    note="THE BARRIER TERM. Swept over four orders of magnitude because that "
         "is the honest state of knowledge. [Ding2023] is the existence proof "
         "that SOMETHING systemic gets through from a gut symbiont: "
         "Serratia-delivered dsRNA gave significant knockdown and 57.5-65% "
         "larval mortality, i.e. f_reach is not ~0 for a developmental target.",
    lo=1e-6, hi=1e-2)

GONAD_PRIMORDIUM_CELLS = P(
    None, "cells", "NEEDS_SOURCE",
    "NEEDED: number of cells in the An. gambiae pupal gonad primordium that "
    "must be silenced. An. gambiae females carry roughly 60-120 ovarioles in "
    "total, each from a small founder population.",
    note="MEASURE: DAPI count on dissected pupal gonads. Affects the answer "
         "linearly, so it matters as much as the barrier term.",
    lo=1e3, hi=1e5)

MOSGILT_MRNA_PER_CELL = P(
    None, "copies/cell", "NEEDS_SOURCE",
    "NEEDED: absolute mosGILT transcript copies per gonadal cell during the "
    "pupal peak. [Yang2020] Fig S2 is relative to rps7 throughout.",
    note="MEASURE: ddPCR with a spike-in standard. Bracket is the usual range "
         "for a moderately expressed insect transcript.",
    lo=5.0, hi=500.0)

GUIDE_PER_MRNA_FOR_HALF_KD = P(
    None, "ratio", "NEEDS_SOURCE",
    "NEEDED: guide:target stoichiometry giving 50% knockdown in mosquito cells. "
    "Ago-mediated cleavage is catalytic, so this is well below 1:1, but insects "
    "have no RdRP amplification (unlike C. elegans), so there is no secondary "
    "siRNA boost either.",
    note="MEASURE: transfection series with known guide copy number.",
    lo=0.01, hi=1.0)

PUPAL_WINDOW_HOURS = P(
    15.4, "hours", "DERIVED",
    "[White2011] d_P = 0.64 d = 15.4 h. The interval during which delivery "
    "must happen, set by the pupal stage duration already in parameters.py.",
    note="[Yang2020] Fig S2c shows mosGILT rising into the pupa, so some of "
         "the commitment may happen in the late L4; treating the window as "
         "pupa-only is the conservative reading.",
    lo=10.0, hi=36.0)

LARVAL_WINDOW_HOURS = P(
    248.6, "hours", "DERIVED",
    "params.LARVAL_TO_PUPA_DAYS = 10.36 d = 248.6 h. The interval over which "
    "a gut symbiont is present at 100-1000x the pupal load and the larva is "
    "feeding continuously.",
    note="This is the window [Ding2023] actually exploits: Serratia in the "
         "larval gut, dsRNA delivered across the whole larval stage, giving "
         "significant knockdown and 57.5-65% mortality.",
    lo=165.0, hi=375.0)

GUIDE_HALF_LIFE_HOURS = P(
    None, "hours", "NEEDS_SOURCE",
    "NEEDED: functional half-life of the Ago-loaded guide in mosquito tissue. "
    "Sets whether amiRNA delivered during the larval stage is still present at "
    "the pupal mosGILT peak, which is the difference between the two delivery "
    "scenarios below.",
    note="DECISIVE FOR THE DESIGN. Insects have no RdRP amplification, so the "
         "guide pool only decays. A circular Tornado-derived payload is "
         "exonuclease-resistant, which is an argument for the top of this "
         "bracket, but the mature 21-nt guide excised from it is not. "
         "MEASURE: small-RNA northern or stem-loop qPCR at intervals after a "
         "single dose. Bracket spans hours to a fortnight.",
    lo=6.0, hi=336.0)


# ════════════════════════════════════════════════════════════════════════════
# [D]  KNOCKDOWN -> STERILITY
# ════════════════════════════════════════════════════════════════════════════

STERILITY_KD50 = P(
    None, "fraction knockdown", "NEEDS_SOURCE",
    "NEEDED: the mosGILT knockdown at which half of developing females fail to "
    "build follicles. Anchored at one end only: COMPLETE loss gives COMPLETE "
    "sterility ([Yang2020], 0/48 laid eggs). No graded developmental knockdown "
    "has been published.",
    note="NOTE WHAT DOES *NOT* BOUND THIS. [Yang2020] Fig S5's 87% knockdown "
         "with no phenotype was in ADULTS, the wrong stage, so it says nothing "
         "about the developmental curve. The mosaic CRISPR mutants are also "
         "uninformative about dose: mosaicism varies the FRACTION OF CELLS "
         "mutated, not the per-cell transcript level, and they were scored as "
         "uniformly sterile anyway. Swept high because a gene that builds an "
         "organ plausibly needs near-complete loss before morphogenesis fails.",
    lo=0.5, hi=0.98)

STERILITY_HILL_N = P(
    None, "dimensionless", "NEEDS_SOURCE",
    "NEEDED: steepness of the knockdown->sterility response. n=1 is graded, "
    "n>=4 is effectively a threshold.",
    note="Developmental fate decisions are usually switch-like, so the bracket "
         "is weighted to steep. Sensitivity reports how much this matters.",
    lo=1.0, hi=8.0)


# ════════════════════════════════════════════════════════════════════════════
# [E]  THE MODEL
# ════════════════════════════════════════════════════════════════════════════

@dataclass
class TractDraw:
    """One Monte Carlo draw of the unsourced delivery chain."""
    n_bact: float
    omv_rate: float        # TOTAL vesicles/cell/hour, all classes
    f_cyto: float          # fraction that carry cytoplasmic content (OIMVs)
    cargo: float           # circRNA copies per CARGO-POSITIVE vesicle
    f_reach: float
    n_cells: float
    mrna: float
    half_kd_ratio: float
    window_h: float
    kd50: float
    hill_n: float
    larval_window_h: float
    guide_half_life_h: float

    @classmethod
    def sample(cls, rng):
        return cls(
            n_bact=PUPAL_BACTERIAL_LOAD.sample(rng),
            omv_rate=TOTAL_VESICLES_PER_CELL_PER_HOUR.sample(rng),
            f_cyto=F_CYTO.sample(rng),
            cargo=CIRCRNA_PER_CARGO_VESICLE.sample(rng),
            f_reach=F_REACH_GONAD.sample(rng),
            n_cells=GONAD_PRIMORDIUM_CELLS.sample(rng),
            mrna=MOSGILT_MRNA_PER_CELL.sample(rng),
            half_kd_ratio=GUIDE_PER_MRNA_FOR_HALF_KD.sample(rng),
            window_h=PUPAL_WINDOW_HOURS.sample(rng),
            kd50=STERILITY_KD50.sample(rng),
            hill_n=STERILITY_HILL_N.sample(rng),
            larval_window_h=LARVAL_WINDOW_HOURS.sample(rng),
            guide_half_life_h=GUIDE_HALF_LIFE_HOURS.sample(rng),
        )


# ── bacterial load through the larval stage ──
# Log-linear through the three measured points of [Kamel2025]: L2 1117 CFU at
# ~15% of the larval stage, L4 182 at ~85%, pupa 13.4 at the end. Integrating
# this is the whole difference between the two scenarios.
_L2_FRAC, _L4_FRAC = 0.15, 0.85
_L2_CFU = SERRATIA_TRANSSTADIAL["larva_L2"][0]
_L4_CFU = SERRATIA_TRANSSTADIAL["larva_L4"][0]
_PUPA_CFU = SERRATIA_TRANSSTADIAL["pupa"][0]


def larval_load_at(frac: float, scale: float) -> float:
    """CFU at fractional position `frac` through the larval stage.

    `scale` rescales the whole curve by the pupal load actually drawn, so the
    species/undercount sweep on PUPAL_BACTERIAL_LOAD propagates to the larva.
    """
    f = min(max(frac, 0.0), 1.0)
    if f <= _L2_FRAC:
        cfu = _L2_CFU
    elif f <= _L4_FRAC:
        t = (f - _L2_FRAC) / (_L4_FRAC - _L2_FRAC)
        cfu = math.exp(math.log(_L2_CFU) * (1 - t) + math.log(_L4_CFU) * t)
    else:
        t = (f - _L4_FRAC) / (1.0 - _L4_FRAC)
        cfu = math.exp(math.log(_L4_CFU) * (1 - t) + math.log(_PUPA_CFU) * t)
    return cfu * scale


def oimv_rate(d: TractDraw) -> float:
    """Cargo-competent vesicles per cell per hour, for pMOSK1 as annotated.

    Total vesicle yield x F_CYTO. Only vesicles carrying cytoplasmic content
    can hold the circRNA, because tdMCP-2xMTS anchors it to the cytoplasmic
    face of the inner membrane and a bleb OMV's lumen is periplasm.
    """
    return d.omv_rate * d.f_cyto


def guides_per_gonad_cell(d: TractDraw) -> float:
    """SCENARIO 1 - pupal delivery only.

    The conservative reading: only amiRNA delivered during the pupal window
    itself counts, because that is when mosGILT peaks.
    """
    oimvs = d.n_bact * oimv_rate(d) * d.window_h
    return oimvs * d.cargo * d.f_reach / d.n_cells


def guides_per_gonad_cell_preload(d: TractDraw, steps: int = 200) -> float:
    """SCENARIO 2 - larval pre-loading, evaluated at the pupal mosGILT peak.

    amiRNA accumulates across the whole larval stage, where the symbiont load
    is 10-100x higher, and decays with GUIDE_HALF_LIFE_HOURS. The surviving
    pool is what is present when mosGILT peaks in the pupa. This is the
    mechanism [Ding2023] actually demonstrates.
    """
    scale = d.n_bact / _PUPA_CFU
    lam = math.log(2.0) / d.guide_half_life_h
    dt = d.larval_window_h / steps
    pool = 0.0
    for i in range(steps):
        frac = (i + 0.5) / steps
        load = larval_load_at(frac, scale)
        made = load * oimv_rate(d) * d.cargo * d.f_reach * dt
        age = d.larval_window_h - (i + 0.5) * dt          # time left to pupation
        pool += made * math.exp(-lam * age)
    # plus whatever the pupal-stage bacteria add during the window itself
    pool += d.n_bact * oimv_rate(d) * d.cargo * d.f_reach * d.window_h
    return pool / d.n_cells


def _kd_from_guides(guides: float, d: TractDraw) -> float:
    ratio = guides / d.mrna
    return ratio / (ratio + d.half_kd_ratio)


def knockdown(d: TractDraw) -> float:
    """Fractional mosGILT knockdown, SCENARIO 1 (pupal delivery only).

    Saturating (Michaelis-Menten) in the guide:mRNA ratio. No RdRP
    amplification term: insects do not have one.
    """
    return _kd_from_guides(guides_per_gonad_cell(d), d)


def knockdown_preload(d: TractDraw) -> float:
    """Fractional mosGILT knockdown, SCENARIO 2 (larval pre-load)."""
    return _kd_from_guides(guides_per_gonad_cell_preload(d), d)


def sterility_given_knockdown(kd: float, d: TractDraw) -> float:
    """Hill map from knockdown to P(female builds no follicles).

    Capped at the measured control fecundity: a female that was never going to
    lay cannot be sterilised by us.
    """
    if kd <= 0.0:
        return 0.0
    h = kd ** d.hill_n / (kd ** d.hill_n + d.kd50 ** d.hill_n)
    return h * MAX_ACHIEVABLE_STERILITY


def p_sterile_developmental(d: TractDraw) -> float:
    """SCENARIO 1 - pupal delivery only."""
    return sterility_given_knockdown(knockdown(d), d)


def p_sterile_preload(d: TractDraw) -> float:
    """SCENARIO 2 - larval pre-load carried into the pupal window."""
    return sterility_given_knockdown(knockdown_preload(d), d)


def p_sterile_adult() -> float:
    """The route the current ABM models. Falsified by [Yang2020] Fig S5.

    87% knockdown in adult females produced Vg 5.9 -> 7.1 (ns). There is no
    dose at which the adult route works, because the ovary is already built.
    """
    return 0.0


def required_f_reach(target_kd: float, d: TractDraw) -> float:
    """Inverse problem: the barrier-crossing fraction needed for target_kd.

    This is the honest headline while f_reach and the OMV rate are unmeasured —
    it turns the model into a design requirement instead of a prediction.
    """
    if not 0.0 < target_kd < 1.0:
        raise ValueError("target_kd must be in (0,1)")
    ratio_needed = d.half_kd_ratio * target_kd / (1.0 - target_kd)
    guides_needed = ratio_needed * d.mrna * d.n_cells
    produced = d.n_bact * oimv_rate(d) * d.window_h * d.cargo
    return guides_needed / produced


# ════════════════════════════════════════════════════════════════════════════
# [F]  MONTE CARLO + SENSITIVITY
# ════════════════════════════════════════════════════════════════════════════

FIELDS = ("n_bact", "omv_rate", "f_cyto", "cargo", "f_reach", "n_cells", "mrna",
          "half_kd_ratio", "window_h", "kd50", "hill_n",
          "larval_window_h", "guide_half_life_h")


def monte_carlo(n=40_000, seed=0):
    rng = np.random.default_rng(seed)
    draws = [TractDraw.sample(rng) for _ in range(n)]
    kd1 = np.array([knockdown(d) for d in draws])
    kd2 = np.array([knockdown_preload(d) for d in draws])
    p1 = np.array([sterility_given_knockdown(k, d) for k, d in zip(kd1, draws)])
    p2 = np.array([sterility_given_knockdown(k, d) for k, d in zip(kd2, draws)])
    req = np.array([required_f_reach(0.9, d) for d in draws])
    return draws, kd1, kd2, p1, p2, req


def sensitivity(draws, out):
    """Spearman rank correlation of each input against the output."""
    from scipy.stats import spearmanr
    res = {}
    for f in FIELDS:
        x = np.array([getattr(d, f) for d in draws])
        res[f] = spearmanr(x, out).statistic
    return dict(sorted(res.items(), key=lambda kv: -abs(kv[1])))


# ════════════════════════════════════════════════════════════════════════════
# [G]  GATES — the model must refuse to be optimistic in known-wrong ways
# ════════════════════════════════════════════════════════════════════════════

def test_adult_route_is_dead():
    assert p_sterile_adult() == 0.0
    kd = YANG_S5_ADULT_KNOCKDOWN
    assert 0.85 < kd < 0.90, kd
    assert YANG_S5_VG_TREATED >= YANG_S5_VG_CONTROL, "Vg did not fall in Fig S5"


def test_sterility_capped_by_control_fecundity():
    rng = np.random.default_rng(1)
    for _ in range(2000):
        d = TractDraw.sample(rng)
        assert 0.0 <= p_sterile_developmental(d) <= MAX_ACHIEVABLE_STERILITY + 1e-12


def test_zero_dose_zero_sterility():
    rng = np.random.default_rng(2)
    d = TractDraw.sample(rng)
    d.n_bact = 0.0
    assert knockdown(d) == 0.0
    assert p_sterile_developmental(d) == 0.0


def test_monotone_in_dose():
    rng = np.random.default_rng(3)
    for _ in range(500):
        d = TractDraw.sample(rng)
        lo = p_sterile_developmental(d)
        d.n_bact *= 10.0
        assert p_sterile_developmental(d) >= lo - 1e-12


def test_window_is_the_pupa():
    """The delivery window must coincide with the mosGILT peak, not the trough."""
    prof = MOSGILT_DEVELOPMENTAL_PROFILE
    assert prof["pupa_female"] == max(prof.values())
    assert prof["pupa_female"] > 5 * prof["larva_D8"]


def test_pupa_is_the_bacterial_bottleneck():
    loads = {k: v[0] for k, v in SERRATIA_TRANSSTADIAL.items()}
    assert loads["pupa"] == min(loads.values())
    assert loads["pupa"] < 0.1 * loads["larva_L4"]


def test_adult_ovary_expression_is_low():
    t = MOSGILT_ADULT_TISSUE
    assert t["ovary"] < 0.1 * t["salivary_gland"]


def test_preload_dominates_pupal_only():
    """Larval pre-loading can only add guide, never remove it."""
    rng = np.random.default_rng(5)
    for _ in range(500):
        d = TractDraw.sample(rng)
        assert knockdown_preload(d) >= knockdown(d) - 1e-12


def test_preload_collapses_to_pupal_when_guide_is_unstable():
    """With a very short guide half-life, nothing survives to the pupa."""
    rng = np.random.default_rng(6)
    for _ in range(200):
        d = TractDraw.sample(rng)
        d.guide_half_life_h = 1e-3
        assert abs(knockdown_preload(d) - knockdown(d)) < 1e-9


def test_cargo_rides_only_cytoplasmic_vesicles():
    """Delivery must scale with f_cyto, not with total vesicle yield.

    Cutting f_cyto by 10x must cut the delivered guide by 10x. If this ever
    passes trivially, someone has reintroduced total vesicle yield as the
    delivery term, which would overstate delivery by ~1/f_cyto.
    """
    rng = np.random.default_rng(7)
    for _ in range(300):
        d = TractDraw.sample(rng)
        hi = guides_per_gonad_cell_preload(d)
        d.f_cyto /= 10.0
        lo = guides_per_gonad_cell_preload(d)
        assert abs(lo * 10.0 - hi) / hi < 1e-9, (lo, hi)


def test_required_f_reach_inverts_knockdown():
    rng = np.random.default_rng(4)
    for _ in range(500):
        d = TractDraw.sample(rng)
        d.f_reach = required_f_reach(0.9, d)
        assert abs(knockdown(d) - 0.9) < 1e-9


GATES = [
    ("adult route is dead [Yang2020] Fig S5", test_adult_route_is_dead),
    ("sterility capped by control fecundity", test_sterility_capped_by_control_fecundity),
    ("zero dose -> zero sterility", test_zero_dose_zero_sterility),
    ("monotone in bacterial dose", test_monotone_in_dose),
    ("window is the pupal mosGILT peak", test_window_is_the_pupa),
    ("pupa is the bacterial bottleneck", test_pupa_is_the_bacterial_bottleneck),
    ("adult ovary expression is low", test_adult_ovary_expression_is_low),
    ("cargo rides only OIMVs, not blebs", test_cargo_rides_only_cytoplasmic_vesicles),
    ("larval pre-load >= pupal-only", test_preload_dominates_pupal_only),
    ("pre-load collapses if guide unstable", test_preload_collapses_to_pupal_when_guide_is_unstable),
    ("required f_reach inverts knockdown", test_required_f_reach_inverts_knockdown),
]


# ════════════════════════════════════════════════════════════════════════════
# [H]  REPORT
# ════════════════════════════════════════════════════════════════════════════

def _pct(x):
    return f"{100 * x:.1f}%"


def main():
    line = "=" * 78
    print(line)
    print("MOSKATEER reproductive-tract / sterility model v1")
    print(line)

    print("\n[1] gates")
    for name, fn in GATES:
        try:
            fn()
            print(f"  PASS  {name}")
        except AssertionError as e:
            print(f"  FAIL  {name}: {e}")
            raise

    print("\n[2] the adult route, as currently modelled in agent_based_model.py")
    print(f"  [Yang2020] Fig S5a  adult mosGILT knockdown   {_pct(YANG_S5_ADULT_KNOCKDOWN)}"
          f"  ({YANG_S5_ADULT_KD_CONTROL} -> {YANG_S5_ADULT_KD_TREATED} rel. rps7)")
    print(f"  [Yang2020] Fig S5b  Vg in fat body            "
          f"{YANG_S5_VG_CONTROL} -> {YANG_S5_VG_TREATED}  NOT SIGNIFICANT")
    print(f"  [Yang2020] Fig S2b  mosGILT in adult ovary    "
          f"{MOSGILT_ADULT_TISSUE['ovary']} vs {MOSGILT_ADULT_TISSUE['salivary_gland']} in SG"
          f"  ({_pct(MOSGILT_ADULT_TISSUE['ovary'] / MOSGILT_ADULT_TISSUE['salivary_gland'])})")
    print()
    print("  87% knockdown is BETTER than symbiont delivery achieves "
          "([Ding2023]: 83-87% by")
    print("  injection, less when delivered by the bacterium), and it did nothing. "
          "The adult")
    print("  route is not uncertain, it is falsified.   P_sterile_adult = 0.00")
    print()
    print("  CAVEAT, stated plainly: Fig S5a validated knockdown in SALIVARY GLAND "
          "cells,")
    print("  not in the ovary. The dsRNA was injected into the haemocoel, which "
          "bathes the")
    print("  ovary, and the adult ovary carries only 6% of SG mosGILT - so the "
          "inference is")
    print("  strong, but an ovary-specific qPCR would close it.")

    print("\n[3] the developmental window, and why it is hard")
    print("  [Yang2020] Fig S2c, mosGILT relative to rps7:")
    for k, v in MOSGILT_DEVELOPMENTAL_PROFILE.items():
        bar = "#" * int(round(v / 0.005))
        print(f"    {k:<13} {v:5.3f}  {bar}")
    print()
    print("  [Kamel2025] transstadial bacterial load (Serratia AS1, CFU):")
    for k, (m, s, n) in SERRATIA_TRANSSTADIAL.items():
        print(f"    {k:<14} {m:9.2f} +/- {s:7.2f}   ({n})")
    print()
    print("  THE COINCIDENCE THAT DEFINES THE PROBLEM: mosGILT peaks in the female")
    print("  pupa (0.285, ~11x the L8 trough) at exactly the stage where the "
          "symbiont")
    print("  population is at its life-cycle minimum (13.4 CFU, ~1.2% of the L2 "
          "load).")
    print("  About a dozen bacteria must silence an entire developing ovary.")

    print("\n[4] what sterility can mean at most")
    print(f"  [Yang2020] Fig S1a controls   {YANG_S1_CONTROL_LAID}/{YANG_S1_CONTROL_N} "
          f"WT females laid eggs = {_pct(CONTROL_FECUNDITY)}")
    print(f"  [Yang2020] Fig S1a mutants    {YANG_S1_MUTANT_LAID}/{YANG_S1_MUTANT_N} "
          f"mutant females laid eggs")
    print(f"  So the ceiling on any P_sterile scored this way is "
          f"{MAX_ACHIEVABLE_STERILITY:.3f}, not 1.0.")
    print("  parameters.py's 0.8 design target is ABOVE the measured control rate.")

    print("\n[5] unsourced parameters in the delivery chain (swept log-uniform)")
    for nm, p in [("PUPAL_BACTERIAL_LOAD", PUPAL_BACTERIAL_LOAD),
                  ("TOTAL_VESICLES_PER_CELL_PER_HOUR", TOTAL_VESICLES_PER_CELL_PER_HOUR),
                  ("F_CYTO  (OIMV fraction)", F_CYTO),
                  ("CIRCRNA_PER_CARGO_VESICLE", CIRCRNA_PER_CARGO_VESICLE),
                  ("F_REACH_GONAD", F_REACH_GONAD),
                  ("GONAD_PRIMORDIUM_CELLS", GONAD_PRIMORDIUM_CELLS),
                  ("MOSGILT_MRNA_PER_CELL", MOSGILT_MRNA_PER_CELL),
                  ("GUIDE_PER_MRNA_FOR_HALF_KD", GUIDE_PER_MRNA_FOR_HALF_KD),
                  ("STERILITY_KD50", STERILITY_KD50),
                  ("STERILITY_HILL_N", STERILITY_HILL_N),
                  ("GUIDE_HALF_LIFE_HOURS", GUIDE_HALF_LIFE_HOURS)]:
        print(f"  {nm:<28} [{p.lo:g}, {p.hi:g}] {p.units:<20} {p.status}")

    print("\n[6] Monte Carlo over the admissible space (40k draws, two scenarios)")
    print("  S1  pupal delivery only        - only the 15 h pupal window counts")
    print("  S2  larval pre-load            - amiRNA accumulates across the whole")
    print("                                   larval stage at 10-100x the load and")
    print("                                   decays into the pupal window")
    draws, kd1, kd2, p1, p2, reqs = monte_carlo()
    qs = [5, 25, 50, 75, 95]
    print()
    print("          quantile:  " + "".join(f"{q:>10}%" for q in qs))
    print("    S1  mosGILT KD:  " + "".join(f"{np.percentile(kd1, q):>10.3f}" for q in qs))
    print("    S2  mosGILT KD:  " + "".join(f"{np.percentile(kd2, q):>10.3f}" for q in qs))
    print("    S1   P_sterile:  " + "".join(f"{np.percentile(p1, q):>10.3f}" for q in qs))
    print("    S2   P_sterile:  " + "".join(f"{np.percentile(p2, q):>10.3f}" for q in qs))
    print()
    print(f"  mean P_sterile      S1 {p1.mean():.3f}      S2 {p2.mean():.3f}")
    print(f"  P(P_sterile > 0.5)  S1 {_pct((p1 > 0.5).mean()):>6}      "
          f"S2 {_pct((p2 > 0.5).mean()):>6}")
    print(f"  P(P_sterile < 0.05) S1 {_pct((p1 < 0.05).mean()):>6}      "
          f"S2 {_pct((p2 < 0.05).mean()):>6}")
    print()
    print("  SCENARIO 1 IS ESSENTIALLY A DEAD END and that is the useful finding:")
    print("  a dozen bacteria in a 15 h window cannot silence an ovary under any")
    print("  admissible parameterisation. If the payload only acts during the")
    print("  pupal stage, the device does not work.")
    print()
    print("  S2 IS pMOSK1 AS ANNOTATED, and it does not clear the bar: mean")
    print("  P_sterile 0.001, with 99.7% of draws below 0.05. The construct as")
    print("  drawn - HlyF, tdMCP-2xMTS, Tornado cassette - cannot deliver enough")
    print("  amiRNA to a developing ovary under any admissible parameterisation")
    print("  in this module.")
    print()
    print("  Both scenarios need the guide made during larval feeding and still")
    print("  present at the pupal mosGILT peak, which is what GUIDE_HALF_LIFE")
    print("  controls - the parameter the circular Tornado payload protects.")
    print()
    print("  CAUTION ON BOTH NUMBERS: the barrier term F_REACH_GONAD is")
    print("  swept 1e-6 to 1e-2, and that bracket is MY estimate, not data -")
    print("  nothing published measures OMV traversal into an insect gonad. It")
    print("  costs ~5 orders of magnitude at the median and it is the largest")
    print("  single contributor to these numbers after f_cyto. Treat the")
    print("  absolute P_sterile values as soft; the RANKING of the scenarios,")
    print("  and the f_cyto fork, are robust to it because it is common to all.")

    print("\n[7] scenario 2 conditioned on guide stability")
    hl = np.array([d.guide_half_life_h for d in draws])
    bands = [(6, 24, "<1 day"), (24, 72, "1-3 days"),
             (72, 168, "3-7 days"), (168, 336, "7-14 days")]
    print("    guide half-life    median KD   P(sterile>0.5)   mean P_sterile")
    for lo, hi, lbl in bands:
        m = (hl >= lo) & (hl < hi)
        if m.sum() == 0:
            continue
        print(f"    {lbl:<16} {np.median(kd2[m]):>10.3f}   "
              f"{_pct((p2[m] > 0.5).mean()):>13}   {p2[m].mean():>14.3f}")
    print()
    print("  The design question in one line: does the guide survive ~10 days from")
    print("  larval delivery to the pupal window? Everything turns on it.")

    print("\n[8] the inverse problem - what the device must achieve")
    print("  Barrier-crossing fraction f_reach needed for 90% mosGILT knockdown")
    print("  under SCENARIO 1 (pupal delivery only):")
    for q in qs:
        v = np.percentile(reqs, q)
        flag = "  <- physically impossible (>1)" if v > 1.0 else ""
        print(f"    {q:>3}th percentile   {v:.3e}{flag}")
    print(f"\n  Draws needing f_reach > 1 (i.e. more OMVs delivered than produced): "
          f"{_pct((reqs > 1.0).mean())}")
    print("  That is the quantitative statement of why scenario 1 fails.")

    print("\n[8b] where the orders of magnitude go  (median draw, scenario 2)")
    med = draws[int(np.argsort(p2)[len(p2) // 2])]
    scale = med.n_bact / _PUPA_CFU
    cells_hours = sum(
        larval_load_at((i + 0.5) / 200, scale) * (med.larval_window_h / 200)
        for i in range(200))
    vesicles = cells_hours * med.omv_rate
    oimvs = vesicles * med.f_cyto
    cargo_total = oimvs * med.cargo
    arrived = cargo_total * med.f_reach
    per_cell = arrived / med.n_cells
    steps = [
        ("bacterium-hours across the larval stage", cells_hours),
        ("x total vesicle yield   (NEEDS_SOURCE)", vesicles),
        ("x f_cyto, the OIMV frac (NEEDS_SOURCE)", oimvs),
        ("x circRNA per OIMV      (NEEDS_SOURCE)", cargo_total),
        ("x barrier crossing      (NEEDS_SOURCE)", arrived),
        ("/ gonad cells           (NEEDS_SOURCE)", per_cell),
    ]
    for lbl, v in steps:
        print(f"    {lbl:<42} {v:>12.3e}")
    print(f"    target mosGILT mRNA per cell               {med.mrna:>12.3e}")
    print(f"    => guide:target ratio                      "
          f"{per_cell / med.mrna:>12.3e}   (need ~{med.half_kd_ratio:.3f} for 50% KD)")
    print()
    print("  Every multiplier in that chain except the first is NEEDS_SOURCE, so")
    print("  the budget is a statement about what must be measured, not a verdict.")

    print("\n[8c] the OIMV route versus simply secreting the RNA")
    print("  [Ding2023] got significant knockdown and 57.5-65% larval mortality from")
    print("  a gut symbiont - with NO vesicle step. Their Serratia is an rnc- strain")
    print("  carrying a T5 promoter that secretes free dsRNA continuously into the")
    print("  gut lumen, which the larva takes up orally.")
    print()
    print("  MOSKATEER's OIMV chain inserts three multiplicative terms that oral")
    print("  dsRNA does not pay: total vesicle yield, the OIMV fraction f_cyto,")
    print("  and cargo copies per cargo-positive vesicle. On the median draw:")
    print(f"      vesicle yield x cargo        {med.omv_rate * med.cargo:>12.3g}x")
    print(f"      f_cyto                       {med.f_cyto:>12.3g}x   <-- the penalty")
    print(f"      net                          "
          f"{med.omv_rate * med.f_cyto * med.cargo:>12.3g}x")
    print(f"      barrier term, for scale      {med.f_reach:>12.3g}x")
    print()
    print("  f_cyto is the term the design cannot engineer away with a better")
    print("  fusion protein, because it is a property of vesicle BIOGENESIS, not")
    print("  of cargo capture. HlyF raises bleb OMVs - the class that cannot")
    print("  carry cytoplasmic cargo at all. On the stated 0.1% it is a 1000x")
    print("  penalty applied before any other term.")
    print()
    print("  What the OMV route buys is real - nuclease protection and a plausible")
    print("  uptake mechanism across the gut epithelium, neither of which free")
    print("  dsRNA has, and both of which act on the barrier term that actually")
    print("  dominates. The model cannot score that trade until OMV yield and")
    print("  f_reach are measured for both routes.")
    print()
    print("  CONCRETE SUGGESTION: keep the Tornado/MS2/OMV design as the primary")
    print("  arm, and run a secreted-dsRNA arm alongside it. [Ding2023] shows the")
    print("  simpler route clears the bar in the same host at the same life stage,")
    print("  so it is a cheap, informative control - and if OMV yield comes in at")
    print("  the low end of its bracket, it is the device.")

    print("\n[9] sensitivity (Spearman rank correlation with P_sterile, scenario 2)")
    for f, r in sensitivity(draws, p2).items():
        bar = "#" * int(round(abs(r) * 40))
        print(f"  {f:<20} {r:+.3f}  {bar}")

    print("\n[10] what this means for agent_based_model.py")
    print("  agent_based_model.py:418 sets self.sterile when an ADULT female is colonised, via")
    print("  venereal transfer or a station meal. That mechanism is the one Fig S5")
    print("  rules out. The cascade should become:")
    print()
    print("    station meal -> male colonised -> mates -> female carries Asaia")
    print("                 -> VERTICAL transfer into her eggs  [0.44, Mancini2016]")
    print("                 -> symbiont persists to the pupa     [13.4 CFU, Kamel2025]")
    print("                 -> amiRNA silences mosGILT in the pupal gonad")
    print("                 -> HER DAUGHTERS emerge sterile")
    print()
    print("  Consequences the headline numbers will have to absorb:")
    print("    - a ONE-GENERATION LAG before any effect on the adult population")
    print("    - VERTICAL_TRANSMISSION (0.44) becomes rate-limiting, not an amplifier")
    print("    - the 365-day horizon now covers ~12 generations, not ~36 cycles, so")
    print("      the approach to the new equilibrium is much slower")
    print("    - sons are affected too: [Yang2020] Fig S2d, 100% of mutant males had")
    print("      NO testes (siblings 57.1%/31.4%/11.5% with 0/1/2 Te), so the")
    print("      developmental route hits both sexes - partly offsetting the lag")
    print()
    print("  This module does not touch agent_based_model.py. Rewiring the cascade changes every")
    print("  headline number in README.md and all five HTML pages, and should be")
    print("  done deliberately.")

    print("\n" + line)
    print("BOTTOM LINE")
    print(line)
    print("  P_STERILE_GIVEN_COLONISED cannot be replaced by a single number, "
          "because")
    print("  the parameter as defined - P(a colonised ADULT female lays no eggs) - "
          "is")
    print("  measured at ZERO, not 0.8. [Yang2020] ran that exact experiment.")
    print()
    print("  The construct can still work, through the DEVELOPMENTAL route, and")
    print("  [Ding2023] is the existence proof that a gut symbiont can drive a")
    print("  developmental RNAi phenotype in Anopheles larvae. The cascade just")
    print("  has to be rewired to go through the egg, with a one-generation lag.")
    print()
    print("  Three structural findings, all falsifiable:")
    print("    - ONLY OIMVs CAN CARRY THE CARGO. tdMCP-2xMTS anchors a cytoplasmic")
    print("      circRNA to the inner-membrane cytoplasmic face; a bleb OMV's lumen")
    print("      is periplasm. On the stated f_cyto = 0.1% that is a 1000x penalty")
    print("      applied before every other term, and HlyF raises the WRONG class.")
    print("    - delivery CANNOT be pupal-only. 99.9% of draws need more OIMVs")
    print("      delivered than the pupal bacteria can physically produce. The")
    print("      guide has to be built up during larval feeding and survive to")
    print("      the pupal mosGILT peak, which makes GUIDE_HALF_LIFE_HOURS a")
    print("      design requirement rather than a nuisance parameter.")
    print("    - the OIMV RATE, not the cargo chemistry, is the lever. The")
    print("      fusion protein controls copies per cargo-positive vesicle; it")
    print("      does not control how many cargo-competent vesicles exist. No")
    print("      improvement to tdMCP-2xMTS moves f_cyto, and HlyF raises the")
    print("      bleb class that cannot carry the payload at all.")
    print()
    print("  Measurements that collapse the range, in priority order:")
    print("    0. WHERE DOES 0.1% COME FROM? It is not in either design")
    print("       document. Everything below is scaled by it.")
    print("    1. f_cyto in Asaia                     (two-colour FP + nano-flow;")
    print("       the design doc already specs this, and it GATES the whole route)")
    print("    2. total vesicle yield, +/- HlyF       (NTA per OD600 per hour)")
    print("    3. functional guide half-life in vivo  (stem-loop qPCR time course)")
    print("    4. circRNA copies per cargo+ vesicle   (ddPCR on NTA counts)")
    print("    5. Asaia CFU in surface-sterilised pupae  (plate it - [Kamel2025]'s")
    print("       protocol transfers directly, and it is YOUR species)")
    print()
    print("  (1) and (2) are the same experiment and should be run together.")
    print("  (5) is a week of work, needs no new technique, and replaces the one")
    print("  SOURCED number in this module that is borrowed from the wrong")
    print("  bacterium - see the note on PUPAL_BACTERIAL_LOAD.")
    print()
    print("  NOTHING IN agent_based_model.py OR parameters.py HAS BEEN CHANGED. Rewiring the cascade")
    print("  moves every headline number in README.md and all five HTML pages.")
    print(line)


if __name__ == "__main__":
    main()
