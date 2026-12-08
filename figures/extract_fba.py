"""Condense the flux-balance burden scan into data/fba_data.json.

    python3 tools/model/extract_fba.py /path/to/pmosk1_burden_v4.csv > src/contents/modelling/data/fba_data.json
"""
import csv, json, sys
rows = [{"tx": float(r["tx_rate_mmol_gDW_h"]), "hlyf": round(float(r["hlyf_share_nominal"]), 3),
         "fusion": round(float(r["fusion_share_nominal"]), 3), "loss_pct": float(r["growth_loss_pct"]),
         "growth": float(r["growth_1_per_h"])} for r in csv.DictReader(open(sys.argv[1]))]
json.dump({"rows": rows}, sys.stdout)
