# 7. Flux-Balance Analysis of Construct Metabolic Burden

**Code:** [`flux_balance_analysis/flux_balance_burden.py`](../flux_balance_analysis/flux_balance_burden.py), [`flux_balance_analysis/pMOSK1_annotated.gb`](../flux_balance_analysis/pMOSK1_annotated.gb)  
**Outputs:** [`flux_balance_analysis/growth_burden_scan.csv`](../flux_balance_analysis/growth_burden_scan.csv), [`outputs/fba_data.json`](../outputs/fba_data.json)  
**Related figures:** [`flux_balance_analysis/growth_burden_scan.png`](../flux_balance_analysis/growth_burden_scan.png), [`figures/fba-burden.png`](../figures/fba-burden.png)

## Why we did this

Roughly 43% of wild *Anopheles gambiae* already carry natural, wild-type *Asaia* in their guts. If our engineered plasmid **pMOSK1** slows bacterial growth down by 20% or 30%, our strain will quickly get outcompeted by native *Asaia* and washed out of the mosquito before it can spread.

`flux_balance_burden.py` uses **Flux Balance Analysis (FBA)** to estimate how much growth pMOSK1 costs the cell in terms of raw metabolic precursors (amino acids, nucleotides, ATP/GTP, and cell-envelope lipids).

## How the model is set up

### The proxy chassis caveat

No curated genome-scale metabolic model exists for *Asaia* sp. Instead, we use the standard *E. coli* genome-scale model **`iJO1366`** in aerobic, glucose-limited minimal medium (`10 mmol glucose/gDW/h`, baseline growth rate `mu0 = 0.982 /h`).

Because *E. coli* is a stand-in, we report **relative growth loss (% drop from baseline)** rather than absolute *Asaia* growth rates. Ranking which parts of the construct cost the most transfers well across Gram-negative bacteria, and minimal medium is a conservative (worst-case) test: inside a mosquito taking sugar meals, extra nutrients would partly offset the amino-acid synthesis cost.

### Three burden drains built from the actual plasmid sequence

The script reads [`pMOSK1_annotated.gb`](../flux_balance_analysis/pMOSK1_annotated.gb) directly, translates the coding sequences, and adds explicit mass- and charge-balanced reactions to `iJO1366` (using closing polymer pseudo-metabolites so COBRApy's `check_mass_balance()` verifies that no atoms are silently recycled):

1. **Transcription (`Ptac` to `rrnB T1`):** Derived from 20 plasmid copies (ColE1/pBR322 + *rop* medium copy) firing at 0.1 initiations/s (`max rate = 0.040 umol transcript/gDW/h`). The script splits the transcript by real nucleotide fate: the **circular amiRNA** between the two twister ribozymes leaves the cell in vesicles (nucleotides permanently lost), while the **mRNA and ribozyme debris** turn over in minutes and recycle back to NMPs (costing only the pyrophosphate energy). Two bounding cases (all nucleotides recycled vs all nucleotides retained) are also run.
2. **Protein translation (`HlyF` and `tdMCP-2xMTS`):** Exact amino-acid compositions of **HlyF (369 aa)** and the **tdMCP-2xMTS fusion (327 aa)**, each paying 2 ATP + 2 GTP per peptide bond (4 ATP-equivalents per residue). Each protein is swept from 0% to 10% of the cell's baseline amino-acid synthesis flux.
3. **Hypervesiculation envelope drain:** Shedding vesicles strips phospholipids, LPS (`kdo2lipid4_e`), peptidoglycan (murein), and envelope-associated protein (estimated at 20% of cell protein) directly from the cell. Using iJO1366's own envelope biomass stoichiometry, the script models **HlyF plasmid overexpression raising vesicle output 12.2x** (Murase et al. 2016, Fig 2B; chromosomal native expression is 2.9x). Because wild-type absolute shedding rates are not published, the script anchors uninduced shedding at 0.1%, 0.5%, and 1.0% of cell envelope per generation (swept up to 8%) and tests both ends of the published OIMV fraction range: **0.1%** (Perez-Cruz et al. 2013) and **49%** (Toyofuku et al. 2019).

## What the numbers show

### 1. Transcription is nearly free

At the maximum derived transcription rate (`0.040 umol/gDW/h`), the nominal transcription penalty (mRNA recycled, circRNA exported) is only **0.16%** growth loss (`0.982 -> 0.981 /h`).
- Floor (if all nucleotides were recycled): **0.05%** growth loss.
- Upper bound (if every nucleotide in the entire transcript were permanently lost): **1.82%** growth loss.

### 2. Protein translation is the main cost, and it is still mild

At realistic expression levels (2% to 4% of baseline amino-acid flux per protein), growth loss is small:

| Expression scenario (at nominal transcription) | Growth rate (`1/h`) | Growth loss (%) |
|---|---|---|
| Baseline (no construct) | 0.982 | 0.00% |
| Fusion alone at 2% AA flux | 0.972 | 1.08% |
| HlyF alone at 2% AA flux | 0.971 | 1.19% |
| Both proteins at 2% AA flux (no tx / max tx) | 0.960 / 0.959 | 2.27% / 2.42% |
| Fusion alone at 4% AA flux | 0.961 | 2.16% |
| Both proteins at 4% AA flux (max tx) | 0.936 | 4.69% |
| HlyF alone at 10% AA flux | 0.924 | 5.93% |
| Fusion alone at 10% AA flux | 0.929 | 5.40% |
| **Scan maximum** (max tx + 10% HlyF + 10% fusion) | **0.870** | **11.48%** |

### 3. Vesicle shedding adds only ~1% to 2%

Because OIMVs (100-250 nm, 3 phospholipid leaflets plus peptidoglycan) are roughly 8 times wider than conventional bleb OMVs (10-50 nm, 1 leaflet), OIMVs dominate the membrane cost long before they dominate the particle count: at just **0.1% by number**, OIMVs already account for **6.1%** of shed membrane area (and at 49% by number, they account for **98.4%**).

Even so, at the 0.5% wild-type envelope-shedding anchor, 12.2x HlyF induction sheds **6.1% of the cell envelope per generation**, which costs roughly **1.1% growth loss** (at 0.1% OIMVs) to **1.6% growth loss** (at 49% OIMVs). At the top of the sweep (8% envelope shed per generation), the drain is still only **1.4% to 2.1%**.

## What is not modelled here

Purely stoichiometric FBA only counts raw material and ATP/GTP costs. It does **not** model:
- **Ribosome and RNA-polymerase sequestration** (proteome-allocation competition, which can add extra growth drag at very high expression).
- **Backbone maintenance genes** (`AmpR` and `lacIq` expression).
- **Plasmid DNA replication** (checked separately and negligible at ~0.003 mmol nt/gDW/h, roughly 3% of chromosomal DNA synthesis).
- **Physiological envelope stress** from overexpressing HlyF in *Asaia* (which has to be checked by a wet-lab growth curve).

## The cross-model takeaway

Reading this FBA result alongside the delivery model ([06_in_mosquito_delivery_model.md](06_in_mosquito_delivery_model.md)) gives one of the most useful conclusions in the project:

- **FBA says the cell can easily afford pMOSK1** (~1% to 2.5% growth loss at realistic expression). Metabolic capacity is not limiting the bacterium.
- **The delivery model says the RNA still arrives ~9 orders of magnitude short** of silencing *mosGILT* in the pupal ovary.

Put together, those two findings mean we should **not** spend lab time optimising promoter strength or plasmid copy number to squeeze more expression out of the cell. The constraint is vesicle biogenesis (`f_cyto`) and transport across the gut barrier, not bacterial metabolism.
