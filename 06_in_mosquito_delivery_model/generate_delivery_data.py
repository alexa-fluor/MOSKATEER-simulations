"""
Build outputs/delivery_model.json — the Monte Carlo output of delivery_model.py
that the wiki's Modelling page quotes.

    python generate_delivery_data.py     # ~2 min
"""
import os
import sys
import json

_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
_HERE = os.path.dirname(os.path.abspath(__file__))
for _p in (_HERE, os.path.join(_ROOT, "01_station_geometry"), os.path.join(_ROOT, "04_population_lifecycle_model")):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import numpy as np

import delivery_model as T

N_DRAWS = 40_000
SEED = 0
QS = [5, 25, 50, 75, 95]


def main():
    draws, kd1, kd2, p1, p2, reqs = T.monte_carlo(n=N_DRAWS, seed=SEED)

    # ── the median-P_sterile draw, for the delivery budget ──
    med = draws[int(np.argsort(p2)[len(p2) // 2])]
    scale = med.n_bact / T._PUPA_CFU
    cell_hours = sum(
        T.larval_load_at((i + 0.5) / 200, scale) * (med.larval_window_h / 200)
        for i in range(200))
    vesicles = cell_hours * med.omv_rate
    oimvs = vesicles * med.f_cyto
    cargo_total = oimvs * med.cargo
    arrived = cargo_total * med.f_reach
    per_cell = arrived / med.n_cells

    budget = [
        ["bacterium-hours across the larval stage", cell_hours, None],
        ["x total vesicle yield", vesicles, med.omv_rate],
        ["x f_cyto, the OIMV fraction", oimvs, med.f_cyto],
        ["x circRNA per cargo-positive vesicle", cargo_total, med.cargo],
        ["x barrier crossing into the gonad", arrived, med.f_reach],
        ["/ cells in the gonad primordium", per_cell, med.n_cells],
    ]

    # ── sterility conditioned on guide half-life ──
    hl = np.array([d.guide_half_life_h for d in draws])
    bands = [(6, 24, "under 1 day"), (24, 72, "1–3 days"),
             (72, 168, "3–7 days"), (168, 336, "7–14 days")]
    by_halflife = []
    for lo, hi, lbl in bands:
        m = (hl >= lo) & (hl < hi)
        by_halflife.append({
            "label": lbl,
            "median_kd": float(np.median(kd2[m])),
            "p_gt_half": float((p2[m] > 0.5).mean()),
            "mean_sterile": float(p2[m].mean()),
        })

    data = {
        "n_draws": N_DRAWS,
        "seed": SEED,
        "quantiles": QS,

        # ── [Yang2020], the anchors ──
        "yang": {
            "adult_knockdown": T.YANG_S5_ADULT_KNOCKDOWN,
            "adult_kd_control": T.YANG_S5_ADULT_KD_CONTROL,
            "adult_kd_treated": T.YANG_S5_ADULT_KD_TREATED,
            "vg_control": T.YANG_S5_VG_CONTROL,
            "vg_treated": T.YANG_S5_VG_TREATED,
            "control_laid": T.YANG_S1_CONTROL_LAID,
            "control_n": T.YANG_S1_CONTROL_N,
            "mutant_laid": T.YANG_S1_MUTANT_LAID,
            "mutant_n": T.YANG_S1_MUTANT_N,
            "control_fecundity": T.CONTROL_FECUNDITY,
            "max_sterility": T.MAX_ACHIEVABLE_STERILITY,
            "developmental_profile": T.MOSGILT_DEVELOPMENTAL_PROFILE,
            "adult_tissue": T.MOSGILT_ADULT_TISSUE,
        },

        # ── [Kamel2025], the dose ──
        "transstadial": {k: list(v) for k, v in T.SERRATIA_TRANSSTADIAL.items()},
        "venereal": {k: list(v) for k, v in T.SERRATIA_VENEREAL.items()},

        # ── scenarios ──
        "scenarios": {
            "S1": {
                "kd": [float(np.percentile(kd1, q)) for q in QS],
                "sterile": [float(np.percentile(p1, q)) for q in QS],
                "mean": float(p1.mean()),
                "p_gt_half": float((p1 > 0.5).mean()),
                "p_lt_5pct": float((p1 < 0.05).mean()),
            },
            "S2": {
                "kd": [float(np.percentile(kd2, q)) for q in QS],
                "sterile": [float(np.percentile(p2, q)) for q in QS],
                "mean": float(p2.mean()),
                "p_gt_half": float((p2 > 0.5).mean()),
                "p_lt_5pct": float((p2 < 0.05).mean()),
            },
        },
        "by_halflife": by_halflife,

        # ── the inverse problem ──
        "required_f_reach": {
            "quantiles": [float(np.percentile(reqs, q)) for q in QS],
            "frac_impossible": float((reqs > 1.0).mean()),
        },

        # ── budget, sensitivity, parameters ──
        "budget": budget,
        "budget_mrna": med.mrna,
        "budget_ratio": per_cell / med.mrna,
        "budget_needed": med.half_kd_ratio,
        "sensitivity": T.sensitivity(draws, p2),
        "params": [
            {"name": n, "lo": p.lo, "hi": p.hi, "units": p.units,
             "status": p.status}
            for n, p in [
                ("PUPAL_BACTERIAL_LOAD", T.PUPAL_BACTERIAL_LOAD),
                ("TOTAL_VESICLES_PER_CELL_PER_HOUR",
                 T.TOTAL_VESICLES_PER_CELL_PER_HOUR),
                ("F_CYTO", T.F_CYTO),
                ("CIRCRNA_PER_CARGO_VESICLE", T.CIRCRNA_PER_CARGO_VESICLE),
                ("F_REACH_GONAD", T.F_REACH_GONAD),
                ("GONAD_PRIMORDIUM_CELLS", T.GONAD_PRIMORDIUM_CELLS),
                ("MOSGILT_MRNA_PER_CELL", T.MOSGILT_MRNA_PER_CELL),
                ("GUIDE_PER_MRNA_FOR_HALF_KD", T.GUIDE_PER_MRNA_FOR_HALF_KD),
                ("GUIDE_HALF_LIFE_HOURS", T.GUIDE_HALF_LIFE_HOURS),
                ("STERILITY_KD50", T.STERILITY_KD50),
                ("STERILITY_HILL_N", T.STERILITY_HILL_N),
            ]],
        "f_cyto_stated": T.F_CYTO_TEAM_STATED,
    }

    with open(os.path.join(_ROOT, "outputs", "delivery_model.json"), "w") as f:
        json.dump(data, f, indent=1)
    print(f"outputs/delivery_model.json written  ({N_DRAWS} draws)")
    print(f"  S1 mean P_sterile  {data['scenarios']['S1']['mean']:.4f}")
    print(f"  S2 mean P_sterile  {data['scenarios']['S2']['mean']:.4f}")
    print(f"  required f_reach > 1 in "
          f"{100 * data['required_f_reach']['frac_impossible']:.1f}% of draws")


if __name__ == "__main__":
    main()
