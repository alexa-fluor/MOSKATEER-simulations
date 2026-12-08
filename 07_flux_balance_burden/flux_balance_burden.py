"""
pMOSK1 metabolic burden analysis by flux balance analysis.

MOSKATEER -- iGEM dry lab.

CHASSIS NOTE
------------
The deployed chassis is Asaia sp. (Acetobacteraceae), for which no curated
genome-scale model exists. We deliberately use the E. coli iJO1366 model as a
proxy and report everything as *relative* burden (% loss of baseline growth),
not as absolute Asaia growth rates. Conclusions about the RANKING of burden
sources transfer; absolute magnitudes do not. iJO1366 defaults are used:
aerobic, glucose-limited minimal medium (10 mmol glucose/gDW/h). Minimal medium
is the conservative (worst-case) choice -- in a sugar-meal-like rich medium the
amino-acid drain would be partly offset by uptake.

WHAT IS AND IS NOT MODELLED
---------------------------
Modelled:  precursor and energy cost of transcribing the Ptac polycistron,
           translating HlyF and the tdMCP-2xMTS fusion, and the envelope
           (LPS + phospholipid + murein + protein) lost to HlyF-driven
           hypervesiculation as OMVs and OIMVs.
Not modelled: ribosome/RNAP sequestration (a proteome-allocation cost that is
           invisible to purely stoichiometric FBA) and AmpR/lacIq expression.
           Plasmid DNA replication was checked and is negligible (~0.003 mmol
           nt/gDW/h, ~3% of the chromosome).

SOURCES FOR THE VESICULATION PARAMETERS
---------------------------------------
Murase K et al. (2016) J Infect Dis 213:856-65, "HlyF produced by
  extraintestinal pathogenic Escherichia coli is a virulence factor that
  regulates outer membrane vesicle biogenesis."
  Figure 2B, OMVs per high-power field: IHE3034_GST 48 -> IHE3034_GST-HlyF 585
  (12.2x) and SP15dhlyF 42 -> SP15dhlyF_GST-HlyF 530 (12.6x). Both are
  plasmid-borne overexpression, which is what pMOSK1 does, so 12.2x is used.
  The chromosomal comparison (SP15 120 vs SP15dhlyF 42 = 2.9x) is the
  native-expression figure and is reported for contrast.
  Figure 2C: size distribution unchanged by HlyF; ~60% of vesicles 0-20 nm,
  ~35% 21-40 nm, ~5% 41-60 nm.
Perez-Cruz C et al. (2013) Appl Environ Microbiol 79:1874-81, "New type of
  outer membrane vesicle produced by the Gram-negative bacterium Shewanella
  vesiculosa M7T." Conventional OMVs 25-200 nm, single bilayer; O-IMVs
  100-250 nm, double bilayer with entrapped cytoplasmic content; OIMVs are
  0.1% of total vesicles by cryo-TEM count (n = 9000).
Toyofuku M, Nomura N, Eberl L (2019) Nat Rev Microbiol 17:13-24, "Types and
  origins of bacterial membrane vesicles." MV diameters 20-400 nm; the OIMV
  fraction is "highly variable, ranging from 0.1% of total MVs in S.
  vesiculosa M7 to 49% in Pseudoalteromonas marina".

The one parameter NOT taken from these papers is the wild-type absolute
shedding rate -- none of them report vesicles per cell per generation, only
relative counts. It is therefore swept rather than assumed (see
WT_ENVELOPE_SHED_PER_GEN below).
"""

import os
import warnings
from collections import Counter, defaultdict

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from Bio import SeqIO, BiopythonParserWarning
import cobra
from cobra.util.solver import linear_reaction_coefficients

warnings.simplefilter("ignore", BiopythonParserWarning)
# The vesicle pseudo-metabolites carry fractional element counts by design:
# one unit of flux is a whole cell envelope, not one molecule.
warnings.filterwarnings("ignore", message=r".*is not an integer.*", category=UserWarning)

HERE = os.path.dirname(os.path.abspath(__file__))
GENBANK_FILE = os.path.join(HERE, "pMOSK1_annotated.gb")
MODEL_ID = "iJO1366"

HLYF_LABEL = "HlyF"
FUSION_LABEL = "fusion tdMCP-2xMTS"
PROMOTER_LABEL = "Ptac"
TERMINATOR_LABEL = "rrnB T1"
TWISTER5_LABEL = "twister-1 ribozyme"
TWISTER3_LABEL = "twister-2 ribozyme"

CODON_TABLE = 11

# --- Translation energetics -------------------------------------------------
# 2 ATP-equivalents per residue for aminoacyl-tRNA charging + 2 GTP for
# EF-Tu delivery and EF-G translocation = 4 ATP-eq/residue (textbook ~4.3).
# Initiation/termination and proofreading are not resolved.
ATP_EQUIVALENTS_PER_AA = 2
GTP_HYDROLYSES_PER_AA = 2

# --- Transcription rate, derived rather than assumed ------------------------
# pMOSK1 carries ColE1/pBR322 ori + rop -> medium copy.
PLASMID_COPY_NUMBER = 20          # copies per cell
TX_INIT_PER_PLASMID_PER_S = 0.1   # fully induced Ptac, ~1 initiation / 10 s
GDW_PER_CELL = 3e-13              # g dry weight per E. coli cell
AVOGADRO = 6.02214076e23

MAX_TX_RATE = (
    PLASMID_COPY_NUMBER * TX_INIT_PER_PLASMID_PER_S * 3600.0
    / (AVOGADRO * GDW_PER_CELL) * 1e3
)                                  # mmol transcript / gDW / h

N_GRID = 6
MAX_PROTEIN_SHARE = 0.10           # fraction of the reference biomass AA flux

# --- Hypervesiculation ------------------------------------------------------
# Fraction of the cell envelope shed as vesicles per generation in the absence
# of HlyF. NOT available in the cited papers (they report relative counts
# only), so it is swept over a plausible range and the headline numbers are
# reported for each anchor rather than for one assumed value.
WT_ENVELOPE_SHED_PER_GEN = 0.005          # 0.5%, the mid anchor
WT_SHED_ANCHORS = (0.001, 0.005, 0.010)   # 0.1%, 0.5%, 1% per generation
MAX_ENVELOPE_SHED = 0.08                  # sweep ceiling

HLYF_OMV_FOLD = 12.2        # Murase 2016 Fig 2B, plasmid overexpression
HLYF_OMV_FOLD_NATIVE = 2.9  # Murase 2016 Fig 2B, chromosomal hlyF

# Size distributions. OMVs: Murase Fig 2C bin midpoints and frequencies.
# OIMVs: Perez-Cruz 2013, 100-250 nm, taken as uniform over that interval.
OMV_SIZE_BINS_NM = ((10.0, 0.60), (30.0, 0.35), (50.0, 0.05))
OIMV_DIAM_RANGE_NM = (100.0, 250.0)

# OIMV number fractions: the two ends of the range in Toyofuku 2019.
OIMV_NUMBER_FRACTIONS = (0.001, 0.49)

# An OIMV carries three phospholipid leaflets (OM inner leaflet + both IM
# leaflets) against one for an OMV, plus a peptidoglycan layer.
PL_LEAFLETS_OMV = 1
PL_LEAFLETS_OIMV = 3

# Fraction of total cell protein that is envelope-associated (OM + periplasm)
# and therefore lost with the vesicle. This is an order-of-magnitude estimate,
# not a value from the cited papers.
ENVELOPE_PROTEIN_FRACTION = 0.20

# Envelope components as iJO1366's own biomass reaction defines them.
PL_METS = ("pe160_c", "pe161_c", "pe160_p", "pe161_p")
LPS_MET = "kdo2lipid4_e"
MUREIN_MET = "murein5px4p_p"


# ============================================================================
# 1. SEQUENCES
# ============================================================================
print("=" * 72)
print("1. LOADING GENBANK FILE & EXTRACTING SEQUENCES")
print("=" * 72)

record = SeqIO.read(GENBANK_FILE, "genbank")
dna = record.seq.upper()
print(f"-> Record ID            : {record.id}")
print(f"-> Total DNA length     : {len(dna)} bp")


def get_feature(label):
    """Find exactly one feature by its label, or fail loudly."""
    hits = [f for f in record.features if label in f.qualifiers.get("label", [])]
    if len(hits) != 1:
        raise ValueError(f"Expected exactly 1 feature for '{label}', found {len(hits)}")
    return hits[0]


def extract_coding_sequence(feature, name):
    """Extract and translate a CDS, enforcing start codon, frame and stop."""
    loc = feature.location
    start, end, strand = int(loc.start), int(loc.end), (loc.strand or +1)
    seq = dna[start:end]
    if strand == -1:
        seq = seq.reverse_complement()
    try:
        return str(seq.translate(table=CODON_TABLE, cds=True))
    except Exception as e:
        raise ValueError(f"{name} translation failed: {e}")


AA_TO_MET = {
    "A": "ala__L_c", "R": "arg__L_c", "N": "asn__L_c", "D": "asp__L_c",
    "C": "cys__L_c", "Q": "gln__L_c", "E": "glu__L_c", "G": "gly_c",
    "H": "his__L_c", "I": "ile__L_c", "L": "leu__L_c", "K": "lys__L_c",
    "M": "met__L_c", "F": "phe__L_c", "P": "pro__L_c", "S": "ser__L_c",
    "T": "thr__L_c", "W": "trp__L_c", "Y": "tyr__L_c", "V": "val__L_c",
}
NTP = {"A": "atp_c", "C": "ctp_c", "G": "gtp_c", "U": "utp_c"}
NMP = {"A": "amp_c", "C": "cmp_c", "G": "gmp_c", "U": "ump_c"}

hlyf_aa = Counter(extract_coding_sequence(get_feature(HLYF_LABEL), HLYF_LABEL))
fusion_aa = Counter(extract_coding_sequence(get_feature(FUSION_LABEL), FUSION_LABEL))
print(f"-> HlyF                 : {sum(hlyf_aa.values())} aa")
print(f"-> tdMCP-2xMTS fusion   : {sum(fusion_aa.values())} aa")

# The primary transcript runs from the Ptac -10 through the rrnB T1 terminator.
# The twister ribozymes cleave AFTER polymerisation, so the cell pays for the
# full precursor even though only the circularised payload survives.
tx_start = int(get_feature(PROMOTER_LABEL).location.end)
tx_end = int(get_feature(TERMINATOR_LABEL).location.end)
tx_counts = Counter(str(dna[tx_start:tx_end]).replace("T", "U"))
n_tx = sum(tx_counts.values())

# The segment between the two twisters is the circRNA that is exported in
# vesicles. Those nucleotides leave the cell and are never recycled.
circ_start = int(get_feature(TWISTER5_LABEL).location.end)
circ_end = int(get_feature(TWISTER3_LABEL).location.start)
circ_counts = Counter(str(dna[circ_start:circ_end]).replace("T", "U"))
n_circ = sum(circ_counts.values())

# Everything else is mRNA / ribozyme debris, degraded back to NMP in minutes.
mrna_counts = Counter({b: tx_counts[b] - circ_counts.get(b, 0) for b in tx_counts})
n_mrna = sum(mrna_counts.values())

print(f"-> Primary transcript   : {n_tx} nt")
print(f"   exported circRNA     : {n_circ} nt  (sequestered -- leaves the cell)")
print(f"   mRNA + debris        : {n_mrna} nt  (turned over, NMP recycled)")


# ============================================================================
# 2. MODEL + BURDEN REACTIONS
# ============================================================================
print("\n" + "=" * 72)
print("2. INITIALISING E. COLI iJO1366 MODEL (proxy chassis -- see module docstring)")
print("=" * 72)

model = cobra.io.load_model(MODEL_ID)
mu0 = model.slim_optimize(error_value=np.nan)
if np.isnan(mu0) or mu0 <= 0:
    raise RuntimeError("Baseline model has no positive growth rate.")
print(f"-> Baseline growth rate (mu0)     : {mu0:.5f} 1/h")

biomass_rxn = next(iter(linear_reaction_coefficients(model)))
REF_AA_FLUX = mu0 * sum(
    -coef for met_obj, coef in biomass_rxn.metabolites.items()
    if met_obj.id in AA_TO_MET.values() and coef < 0
)
print(f"-> Reference amino-acid flux      : {REF_AA_FLUX:.3f} mmol aa/gDW/h")

# Total cellular RNA synthesis flux, used below to sanity-check MAX_TX_RATE.
_rna_cgu = sum(
    -coef for met_obj, coef in biomass_rxn.metabolites.items()
    if met_obj.id in ("ctp_c", "gtp_c", "utp_c") and coef < 0
)
REF_NT_FLUX = mu0 * _rna_cgu / 0.75   # scale C+G+U up to all four bases
print(f"-> Reference RNA synthesis flux   : {REF_NT_FLUX:.3f} mmol nt/gDW/h")


def _closing_pseudo_metabolite(met_id, name, stoich):
    """
    Build the polymer metabolite whose formula and charge exactly close `stoich`.

    This matters. A polymerisation reaction written only in terms of soluble
    metabolites CANNOT be mass-balanced -- the residues end up in the polymer.
    If such a reaction balances, the monomers were silently handed back to the
    network and nothing was actually synthesised. Making the polymer explicit
    turns check_mass_balance() into a real test instead of a trap.
    """
    elements = defaultdict(float)
    charge = 0.0
    for mid, coef in stoich.items():
        met = model.metabolites.get_by_id(mid)
        for el, cnt in met.elements.items():
            elements[el] += coef * cnt
        charge += coef * met.charge
    # Counts stay fractional for the vesicle reactions, where a unit of flux is
    # a whole envelope rather than one molecule. cobra carries float formulas.
    formula = "".join(
        f"{el}{-amt:.6f}".rstrip("0").rstrip(".") for el, amt in sorted(elements.items())
        if abs(amt) > 1e-9
    )
    return cobra.Metabolite(met_id, formula=formula, name=name,
                            charge=-charge, compartment="c")


def _register(rxn_id, name, stoich, polymer=None):
    """Add a burden reaction (plus a demand sink for its polymer product)."""
    rxn = cobra.Reaction(rxn_id, name=name)
    rxn.bounds = (0.0, 0.0)
    mets = {model.metabolites.get_by_id(mid): v for mid, v in stoich.items()}
    if polymer is not None:
        model.add_metabolites([polymer])
        mets[polymer] = 1.0
    model.add_reactions([rxn])
    rxn.add_metabolites(mets)
    if polymer is not None:
        sink = cobra.Reaction(f"DM_{polymer.id}", name=f"{name} (drain)",
                              lower_bound=0.0, upper_bound=1000.0)
        model.add_reactions([sink])
        sink.add_metabolites({polymer: -1.0})
    imbalance = {k: v for k, v in rxn.check_mass_balance().items() if abs(v) > 1e-6}
    if imbalance:
        raise AssertionError(f"{rxn_id} is not balanced: {imbalance}")
    return rxn


def make_translation_reaction(rxn_id, name, aa_counts, polymer_id):
    n = sum(aa_counts.values())
    atp_cost = n * ATP_EQUIVALENTS_PER_AA
    gtp_cost = n * GTP_HYDROLYSES_PER_AA

    stoich = {AA_TO_MET[aa]: -count for aa, count in aa_counts.items()}
    stoich["atp_c"] = -atp_cost
    stoich["adp_c"] = atp_cost
    stoich["gtp_c"] = -gtp_cost
    stoich["gdp_c"] = gtp_cost
    stoich["pi_c"] = atp_cost + gtp_cost
    stoich["h_c"] = atp_cost + gtp_cost
    # Water for the nucleotide hydrolyses, less the (n-1) released by peptide
    # bond formation.
    stoich["h2o_c"] = -(atp_cost + gtp_cost) + (n - 1)

    polymer = _closing_pseudo_metabolite(polymer_id, f"{name} product", stoich)
    rxn = _register(rxn_id, name, stoich, polymer)
    print(f"   {name:28s} {n:4d} aa -> {polymer.formula_weight / 1000:6.1f} kDa")
    return rxn


def make_transcription_reaction(rxn_id, name, recycled, sequestered, polymer_id):
    """
    Transcription with two fates for the nucleotides.

    `recycled`    -- nucleotides in RNA that turns over in minutes. The net
                     steady-state cost is the pyrophosphate bond only, so these
                     are returned to the pool as NMP.
    `sequestered` -- nucleotides in the exported circRNA. These leave the cell,
                     so they are polymerised into an explicit product that is
                     drained by a demand reaction.
    """
    stoich = defaultdict(float)
    for nt, count in recycled.items():
        stoich[NTP[nt]] -= count
        stoich[NMP[nt]] += count
    for nt, count in sequestered.items():
        stoich[NTP[nt]] -= count
    n_rec, n_seq = sum(recycled.values()), sum(sequestered.values())
    stoich["ppi_c"] += n_rec + n_seq
    stoich["h2o_c"] -= n_rec
    stoich["h_c"] += n_rec
    stoich = dict(stoich)

    polymer = None
    if n_seq:
        polymer = _closing_pseudo_metabolite(polymer_id, f"{name} product", stoich)
    rxn = _register(rxn_id, name, stoich, polymer)
    mw = f"{polymer.formula_weight / 1000:6.1f} kDa" if polymer else "   -- (fully recycled)"
    print(f"   {name:28s} {n_rec + n_seq:4d} nt -> {mw}")
    return rxn


print("\n-> Adding burden reactions (each asserted mass- and charge-balanced):")
rxn_h = make_translation_reaction("PMOSK1_HLYF", "HlyF translation", hlyf_aa, "prot_hlyf_c")
rxn_f = make_translation_reaction("PMOSK1_FUSION", "Fusion translation", fusion_aa, "prot_fusion_c")

# Nominal model: mRNA recycled, exported circRNA sequestered.
rxn_tx = make_transcription_reaction(
    "PMOSK1_TX", "Transcription (nominal)", mrna_counts, circ_counts, "rna_circ_c")
# Bounding cases for the sensitivity analysis.
rxn_tx_lo = make_transcription_reaction(
    "PMOSK1_TX_LO", "Transcription (all recycled)", tx_counts, Counter(), None)
rxn_tx_hi = make_transcription_reaction(
    "PMOSK1_TX_HI", "Transcription (all retained)", Counter(), tx_counts, "rna_full_c")


# --- Hypervesiculation drain ------------------------------------------------
# A vesicle is a patch of envelope that leaves the cell. Its cost is therefore
# a fraction of the envelope the cell had to build, and iJO1366's own biomass
# reaction already states that budget. Working from the model's numbers rather
# than from assumed lipid areas keeps the accounting internally consistent.
_bm = {m.id: -c for m, c in biomass_rxn.metabolites.items() if c < 0}
PL_TOT = sum(_bm[m] for m in PL_METS)      # mmol phospholipid / gDW
LPS_TOT = _bm[LPS_MET]                     # mmol KDO2-lipid IV(A) / gDW
MUR_TOT = _bm[MUREIN_MET]                  # mmol murein dimer / gDW
AA_TOT = sum(_bm[m] for m in AA_TO_MET.values())

# Cross-check against per-cell counts: E. coli holds ~2e7 phospholipids and
# ~1-2e6 LPS. Printing this is cheap and catches a wrong compartment or a
# misread biomass coefficient immediately.
_per_cell = GDW_PER_CELL * AVOGADRO * 1e-3
print(f"\n-> Envelope budget from the iJO1366 biomass reaction:")
print(f"   phospholipid {PL_TOT:.4f} mmol/gDW = {PL_TOT * _per_cell:.2e} molecules/cell")
print(f"   LPS          {LPS_TOT:.4f} mmol/gDW = {LPS_TOT * _per_cell:.2e} molecules/cell")
print(f"   murein       {MUR_TOT:.4f} mmol/gDW = {MUR_TOT * _per_cell:.2e} units/cell")

CELL_SURFACE_NM2 = np.pi * 500.0 * 2000.0 + 2 * np.pi * 250.0 ** 2   # 0.5 x 2 um rod

_omv_mean_d2 = sum(freq * d ** 2 for d, freq in OMV_SIZE_BINS_NM)
AREA_OMV_NM2 = np.pi * _omv_mean_d2
_lo, _hi = OIMV_DIAM_RANGE_NM
AREA_OIMV_NM2 = np.pi * (_hi ** 3 - _lo ** 3) / (3 * (_hi - _lo))    # <d^2>, uniform


def vesicle_mix(oimv_number_fraction):
    """Area-weighted properties of a vesicle population."""
    phi = oimv_number_fraction
    a_oimv = phi * AREA_OIMV_NM2
    a_omv = (1 - phi) * AREA_OMV_NM2
    area_frac_oimv = a_oimv / (a_oimv + a_omv)
    mean_leaflets = (area_frac_oimv * PL_LEAFLETS_OIMV
                     + (1 - area_frac_oimv) * PL_LEAFLETS_OMV)
    mean_area = phi * AREA_OIMV_NM2 + (1 - phi) * AREA_OMV_NM2
    return area_frac_oimv, mean_leaflets, mean_area


def make_omv_reaction(rxn_id, name, oimv_number_fraction):
    """
    Envelope lost to vesiculation, per gDW-equivalent of cell envelope.

    One unit of flux sheds a whole cell envelope, so the flux that corresponds
    to shedding a fraction f per generation is f * mu0 (same mu0 reference
    convention as the protein shares above).
    """
    area_frac_oimv, mean_leaflets, _ = vesicle_mix(oimv_number_fraction)
    pl_factor = mean_leaflets / PL_LEAFLETS_OIMV   # 3 leaflets = whole envelope

    stoich = {m: -_bm[m] * pl_factor for m in PL_METS}
    stoich[LPS_MET] = -LPS_TOT
    stoich[MUREIN_MET] = -MUR_TOT * area_frac_oimv
    for aa_met in AA_TO_MET.values():
        stoich[aa_met] = stoich.get(aa_met, 0.0) - _bm[aa_met] * ENVELOPE_PROTEIN_FRACTION

    polymer = _closing_pseudo_metabolite(rxn_id.lower() + "_c", f"{name} product", stoich)
    return _register(rxn_id, name, stoich, polymer)


print("\n-> Vesicle geometry:")
print(f"   mean OMV  area {AREA_OMV_NM2:9.0f} nm^2  (Murase Fig 2C size distribution)")
print(f"   mean OIMV area {AREA_OIMV_NM2:9.0f} nm^2  (Perez-Cruz 100-250 nm)")
print(f"   cell surface   {CELL_SURFACE_NM2:9.0f} nm^2  (0.5 x 2 um rod)")
for phi in OIMV_NUMBER_FRACTIONS:
    af, ml, _ = vesicle_mix(phi)
    print(f"   OIMV {100 * phi:5.1f}% by number -> {100 * af:5.1f}% of shed area, "
          f"{ml:.2f} phospholipid leaflets per unit area")

omv_rxns = {phi: make_omv_reaction(f"PMOSK1_OMV_{i}", f"Vesiculation (OIMV {100 * phi:.1f}%)", phi)
            for i, phi in enumerate(OIMV_NUMBER_FRACTIONS)}

print(f"\n-> Derived max transcription rate : {MAX_TX_RATE:.3e} mmol transcript/gDW/h")
print(f"   ({PLASMID_COPY_NUMBER} copies x {TX_INIT_PER_PLASMID_PER_S}/s initiation)")
_frac = MAX_TX_RATE * n_tx / REF_NT_FLUX
print(f"   = {MAX_TX_RATE * n_tx:.4f} mmol nt/gDW/h, {100 * _frac:.1f}% of total RNA synthesis")
if _frac > 0.25:
    print("   !! WARNING: implausibly large share of cellular RNA synthesis.")


# ============================================================================
# 3. SWEEP
# ============================================================================
FLUX_H_PER_SHARE = REF_AA_FLUX / sum(hlyf_aa.values())
FLUX_F_PER_SHARE = REF_AA_FLUX / sum(fusion_aa.values())


def evaluate(v_tx, share_h, share_f, tx_reaction=None, shed=0.0, oimv_phi=None):
    """Growth rate under a given burden. `shed` is the fraction of the cell
    envelope lost to vesicles per generation."""
    tx_reaction = tx_reaction if tx_reaction is not None else rxn_tx
    with model:
        tx_reaction.bounds = (v_tx, v_tx)
        rxn_h.bounds = (share_h * FLUX_H_PER_SHARE,) * 2
        rxn_f.bounds = (share_f * FLUX_F_PER_SHARE,) * 2
        if shed:
            phi = OIMV_NUMBER_FRACTIONS[0] if oimv_phi is None else oimv_phi
            omv_rxns[phi].bounds = (shed * mu0,) * 2
        return model.slim_optimize(error_value=np.nan)


def loss(*a, **k):
    return 100 * (mu0 - evaluate(*a, **k)) / mu0


tx_axis = np.linspace(0, MAX_TX_RATE, N_GRID)
h_axis = np.linspace(0, MAX_PROTEIN_SHARE, N_GRID)
f_axis = np.linspace(0, MAX_PROTEIN_SHARE, N_GRID)

growth = np.full((N_GRID, N_GRID, N_GRID), np.nan)
for i, v_tx in enumerate(tx_axis):
    for j, sh in enumerate(h_axis):
        for k, sf in enumerate(f_axis):
            growth[i, j, k] = evaluate(v_tx, sh, sf)
growth_loss = 100.0 * (mu0 - growth) / mu0

rows = []
for i, v_tx in enumerate(tx_axis):
    for j, sh in enumerate(h_axis):
        for k, sf in enumerate(f_axis):
            g = growth[i, j, k]
            # Nominal share is defined against mu0; the share actually realised
            # at the optimum is larger because mu has dropped.
            realised = (sh + sf) * mu0 / g if g and not np.isnan(g) else np.nan
            rows.append((v_tx, sh, sf, sh * FLUX_H_PER_SHARE,
                         sf * FLUX_F_PER_SHARE, g, growth_loss[i, j, k], realised))

np.savetxt(
    os.path.join(HERE, "growth_burden_scan.csv"), np.array(rows, dtype=float), delimiter=",",
    header=("tx_rate_mmol_gDW_h,hlyf_share_nominal,fusion_share_nominal,"
            "hlyf_flux_mmol_gDW_h,fusion_flux_mmol_gDW_h,growth_1_per_h,"
            "growth_loss_pct,total_protein_share_realised"),
    comments="",
)

g_tx = evaluate(MAX_TX_RATE, 0, 0)
g_h = evaluate(0, MAX_PROTEIN_SHARE, 0)
g_f = evaluate(0, 0, MAX_PROTEIN_SHARE)
loss_tx = 100 * (mu0 - g_tx) / mu0
loss_h = 100 * (mu0 - g_h) / mu0
loss_f = 100 * (mu0 - g_f) / mu0

scenarios = [
    ("mRNA recycled, circRNA exported", rxn_tx),
    ("all nucleotides recycled", rxn_tx_lo),
    ("all nucleotides retained", rxn_tx_hi),
]
tx_envelope = {
    label: np.array([100 * (mu0 - evaluate(v, 0, 0, r)) / mu0 for v in tx_axis])
    for label, r in scenarios
}

# --- Vesiculation analysis --------------------------------------------------
shed_axis = np.linspace(0, MAX_ENVELOPE_SHED, 25)
shed_curves = {phi: np.array([loss(0, 0, 0, shed=f, oimv_phi=phi) for f in shed_axis])
               for phi in OIMV_NUMBER_FRACTIONS}

ves_table = []
for wt in WT_SHED_ANCHORS:
    induced = wt * HLYF_OMV_FOLD
    row = {"wt": wt, "induced": induced}
    for phi in OIMV_NUMBER_FRACTIONS:
        row[("wt", phi)] = loss(0, 0, 0, shed=wt, oimv_phi=phi)
        row[("ind", phi)] = loss(0, 0, 0, shed=induced, oimv_phi=phi)
    ves_table.append(row)

# The whole construct at once, at the mid anchor.
_wt = WT_ENVELOPE_SHED_PER_GEN
_ind = _wt * HLYF_OMV_FOLD
full_construct = {
    phi: loss(MAX_TX_RATE, MAX_PROTEIN_SHARE, MAX_PROTEIN_SHARE, shed=_ind, oimv_phi=phi)
    for phi in OIMV_NUMBER_FRACTIONS
}
synthesis_only = loss(MAX_TX_RATE, MAX_PROTEIN_SHARE, MAX_PROTEIN_SHARE)


def vesicles_per_cell_per_h(shed, phi):
    _, _, mean_area = vesicle_mix(phi)
    return shed * CELL_SURFACE_NM2 / mean_area * mu0


print("\n" + "=" * 72)
print("3. RESULTS")
print("=" * 72)
print(f"-> Baseline growth rate (mu0)     : {mu0:.5f} 1/h")
print(f"-> Grid points evaluated          : {growth.size}  (infeasible: {int(np.isnan(growth).sum())})")
print(f"-> Maximum growth loss in sweep   : {np.nanmax(growth_loss):.3f}%")

print("\n--- Single-component growth penalties at scan maximum ---")
print(f"   Transcription   ({MAX_TX_RATE:.2e} mmol/gDW/h) -> {loss_tx:6.3f}%")
print(f"   HlyF            ({MAX_PROTEIN_SHARE:.0%} of ref AA flux)   -> {loss_h:6.3f}%")
print(f"   Fusion          ({MAX_PROTEIN_SHARE:.0%} of ref AA flux)   -> {loss_f:6.3f}%")

print("\n--- Sensitivity to RNA fate (transcription alone, at scan maximum) ---")
for label, _ in scenarios:
    print(f"   {label:34s} -> {tx_envelope[label][-1]:6.3f}%")
print("   The 'all recycled' row is what you get if the polymerisation reaction")
print("   returns NMP to the pool; it is the floor, not the answer.")

print("\n--- Hypervesiculation (HlyF-driven), growth loss % ---")
print("   HlyF raises OMV output 12.2x (Murase 2016 Fig 2B, plasmid overexpression).")
print("   The wild-type shedding rate is not in the literature, so it is anchored")
print("   at three values rather than assumed.")
hdr = "   WT shed/gen   induced/gen "
for phi in OIMV_NUMBER_FRACTIONS:
    hdr += f"| OIMV {100 * phi:4.1f}%: WT -> HlyF "
print(hdr)
for row in ves_table:
    line = f"   {100 * row['wt']:8.1f}%   {100 * row['induced']:8.1f}%  "
    for phi in OIMV_NUMBER_FRACTIONS:
        line += f"|   {row[('wt', phi)]:5.2f}% -> {row[('ind', phi)]:6.2f}%  "
    print(line)
print(f"\n   At the {100 * WT_ENVELOPE_SHED_PER_GEN:.1f}% anchor that is "
      f"{vesicles_per_cell_per_h(_ind, OIMV_NUMBER_FRACTIONS[0]):.0f} vesicles/cell/h induced "
      f"vs {vesicles_per_cell_per_h(_wt, OIMV_NUMBER_FRACTIONS[0]):.0f} uninduced.")
print("   OIMVs are ~8x the diameter of an OMV and carry three phospholipid")
print("   leaflets instead of one, so they dominate the envelope cost long")
print("   before they dominate the vesicle count: at 0.1% by number they are")
print("   already 6.1% of shed membrane area, and at 49% they are 98.4%.")

print("\n--- Complete pMOSK1 construct at scan maximum ---")
print(f"   transcription + both proteins, no vesiculation : {synthesis_only:6.2f}%")
for phi in OIMV_NUMBER_FRACTIONS:
    print(f"   + HlyF-induced vesiculation, OIMV {100 * phi:4.1f}%      : "
          f"{full_construct[phi]:6.2f}%")
print("\n-> Data written to growth_burden_scan.csv")


# ============================================================================
# 4. FIGURE
# ============================================================================
SURFACE = "#fcfcfb"
INK = "#0b0b0b"
INK_MUTED = "#52514e"
GRID = "#e4e3df"
SERIES = ["#2a78d6", "#eb6834", "#1baf7a"]          # blue, orange, aqua
SEQ = ["#cde2fb", "#9ec5f4", "#6da7ec", "#3987e5", "#256abf", "#184f95", "#0d366b"]
BLUES = LinearSegmentedColormap.from_list("mosk_blue", SEQ)

plt.rcParams.update({
    "figure.facecolor": SURFACE, "axes.facecolor": SURFACE,
    "savefig.facecolor": SURFACE, "text.color": INK,
    "axes.labelcolor": INK_MUTED, "xtick.color": INK_MUTED,
    "ytick.color": INK_MUTED, "axes.edgecolor": GRID,
    "font.size": 10, "axes.titlesize": 11, "axes.titleweight": "bold",
    "axes.titlelocation": "left", "axes.titlepad": 10,
})

fig, axes = plt.subplots(2, 2, figsize=(13.6, 10.2))
axes = axes.ravel()
for ax in axes:
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)

# --- Panel A: joint protein burden at maximum transcription -----------------
ax = axes[0]
pane = growth_loss[-1]
im = ax.imshow(pane, origin="lower", cmap=BLUES, aspect="auto",
               extent=(-0.5, N_GRID - 0.5, -0.5, N_GRID - 0.5))
# Direct value labels: the relief required by the contrast check, and they let
# the panel be read without the colourbar.
hi = np.nanmax(pane)
for j in range(N_GRID):
    for k in range(N_GRID):
        ax.text(k, j, f"{pane[j, k]:.1f}", ha="center", va="center", fontsize=8.5,
                color="#ffffff" if pane[j, k] > 0.55 * hi else INK)
ax.set_xticks(range(N_GRID), [f"{100 * v:.0f}" for v in f_axis])
ax.set_yticks(range(N_GRID), [f"{100 * v:.0f}" for v in h_axis])
ax.set_xlabel("Fusion protein share of reference AA flux (%)")
ax.set_ylabel("HlyF share of reference AA flux (%)")
ax.set_title("Growth loss (%) from combined protein burden\nat maximum transcription rate")
ax.tick_params(length=0)
cb = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.03)
cb.set_label("Growth loss (%)", color=INK_MUTED)
cb.outline.set_visible(False)

# --- Panel B: single-component growth curves --------------------------------
ax = axes[1]
ax.grid(axis="y", color=GRID, linewidth=1, zorder=0)
ax.set_axisbelow(True)
curves = [
    ("HlyF translation", growth[0, :, 0], SERIES[0], "o"),
    ("Fusion translation", growth[0, 0, :], SERIES[1], "s"),
    ("Transcription", growth[:, 0, 0], SERIES[2], "^"),
]
x = 100 * np.linspace(0, 1, N_GRID)
for label, y, colour, marker in curves:
    ax.plot(x, y, color=colour, linewidth=2, marker=marker, markersize=8,
            markeredgecolor=SURFACE, markeredgewidth=2, label=label, zorder=3)
    ax.annotate(f"{y[-1]:.3f}", (x[-1], y[-1]), textcoords="offset points",
                xytext=(8, 0), va="center", fontsize=9, color=INK)
ax.axhline(mu0, color=INK_MUTED, linewidth=1, linestyle=(0, (4, 3)), zorder=2)
ax.annotate(f"baseline {mu0:.3f}", (x[-1], mu0), textcoords="offset points",
            xytext=(-2, 6), ha="right", fontsize=9, color=INK_MUTED)
ax.set_xlim(-4, 118)
ax.set_xlabel("Fraction of scan maximum (%)")
ax.set_ylabel("Growth rate (1/h)")
ax.set_title("Growth rate vs. each burden component\nin isolation")
ax.legend(frameon=False, loc="lower left", labelcolor=INK)

# --- Panel C: how the RNA fate assumption changes the answer ----------------
ax = axes[2]
ax.grid(axis="y", color=GRID, linewidth=1, zorder=0)
ax.set_axisbelow(True)
for (label, _), colour, marker in zip(scenarios, SERIES, ["o", "s", "^"]):
    y = tx_envelope[label]
    ax.plot(1e3 * tx_axis, y, color=colour, linewidth=2, marker=marker, markersize=8,
            markeredgecolor=SURFACE, markeredgewidth=2, label=label, zorder=3)
    ax.annotate(f"{y[-1]:.2f}%", (1e3 * tx_axis[-1], y[-1]), textcoords="offset points",
                xytext=(8, 0), va="center", fontsize=9, color=INK)
ax.set_xlim(-0.002, 1e3 * MAX_TX_RATE * 1.22)
ax.set_ylim(top=1.08 * max(v.max() for v in tx_envelope.values()) + 0.55)
ax.set_xlabel("Transcription rate (µmol transcript / gDW / h)")
ax.set_ylabel("Growth loss (%)")
ax.set_title("Transcription burden depends on what\nhappens to the nucleotides")
ax.legend(frameon=False, loc="upper left", labelcolor=INK, title="Nucleotide fate")
ax.get_legend().get_title().set_color(INK_MUTED)


# --- Panel D: the hypervesiculation drain -----------------------------------
ax = axes[3]
ax.grid(axis="y", color=GRID, linewidth=1, zorder=0)
ax.set_axisbelow(True)
for (phi, y), colour, marker in zip(shed_curves.items(), SERIES, ["o", "s"]):
    ax.plot(100 * shed_axis, y, color=colour, linewidth=2, marker=marker, markersize=8,
            markevery=4, markeredgecolor=SURFACE, markeredgewidth=2,
            label=f"OIMV {100 * phi:.1f}% of vesicles", zorder=3)
    ax.annotate(f"{y[-1]:.1f}%", (100 * shed_axis[-1], y[-1]), textcoords="offset points",
                xytext=(8, 0), va="center", fontsize=9, color=INK)
for frac, tag in ((_wt, "uninduced"), (_ind, f"HlyF, {HLYF_OMV_FOLD}x")):
    ax.axvline(100 * frac, color=INK_MUTED, linewidth=1, linestyle=(0, (4, 3)), zorder=2)
    ax.annotate(tag, (100 * frac, 0), textcoords="offset points",
                xytext=(4, 4), fontsize=9, color=INK_MUTED)
ax.set_xlim(-0.3, 100 * MAX_ENVELOPE_SHED * 1.16)
ax.set_xlabel("Cell envelope shed as vesicles (% per generation)")
ax.set_ylabel("Growth loss (%)")
ax.set_title("Hypervesiculation drain\n(dashed lines: %.1f%% wild-type anchor)" % (100 * _wt))
ax.legend(frameon=False, loc="upper left", labelcolor=INK)

fig.suptitle("pMOSK1 metabolic burden (iJO1366 as E. coli proxy chassis, glucose minimal medium)",
             x=0.5, y=0.995, fontsize=12.5, fontweight="bold", color=INK)
fig.tight_layout(rect=(0, 0, 1, 0.975))
fig.savefig(os.path.join(HERE, "growth_burden_scan.png"), dpi=200)
print("-> Figure written to growth_burden_scan.png")
