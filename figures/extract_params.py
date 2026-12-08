"""Dump model_v2/params.py's tagged entries to params.json for the wiki's parameter ledger.

    python3 tools/model/extract_params.py /path/to/model_v2 > src/contents/modelling/data/params.json

EXCHANGE_BAND_WIDTH is left out on purpose: it belongs to unfinished boundary work that is not
on the wiki. TRAP_CATCH_RATIO duplicates CATCH_RATIO_FOOT_ODOUR and is left out for the same
reason (one row per quantity).
"""
import json, sys
sys.path.insert(0, sys.argv[1])
import params
from params import P

SKIP = {"EXCHANGE_BAND_WIDTH", "TRAP_CATCH_RATIO"}
out = []
for name, v in vars(params).items():
    if isinstance(v, P) and name not in SKIP:
        out.append(dict(name=name, value=v.value, units=v.units, status=v.status,
                        source=v.source, note=v.note, lo=v.lo, hi=v.hi))
json.dump(out, sys.stdout, indent=1)
