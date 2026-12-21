"""Paper B development analyses (papers/B/DEVELOPMENT_PLAN.md, analyses A and C): extra NFHS variables.

Reads caseid, bidx and the variables below from the raw NFHS-4 and NFHS-5 children's recode files and writes them
in the row order of kr_harmonised.parquet, which is row-aligned with analysis_child.parquet (checked again on the R
side, as for hw57 and mother's height).

    v705   husband/partner's occupation (grouped); agricultural = 6 in NFHS-5 (code checked per round below)
    v717   respondent's occupation (grouped); 0 = not working
    v745b  respondent owns land alone or jointly (0 = does not own)
    v445   respondent's body mass index x 100 (at interview)
    v213   currently pregnant (BMI is not valid for pregnant women)
    m14    number of antenatal visits (asked for the most recent birth)
    m15    place of delivery
    sv005 (NFHS-4) / sweight (NFHS-5)  state-module women's sample weight (occupation and land ownership are asked
           only in the state module, a random subsample of households); written as state_weight

Output: data/external/nfhs_subset/development_vars.parquet (controlled data, git-ignored, never committed).
Prints completeness by round only (aggregate counts).

Run from <repo>:  python -I models/B/py/development_vars.py
"""
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT))

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from pipeline.nfhs import extract as ex  # noqa: E402
from pipeline.paths import EXTERNAL  # noqa: E402

SUBSET = EXTERNAL / "nfhs_subset"
KR = SUBSET / "kr_harmonised.parquet"
OUT = SUBSET / "development_vars.parquet"
VARS = ["v705", "v717", "v745b", "v445", "v213", "m14", "m15"]
STATE_WEIGHT = {"nfhs4": "sv005", "nfhs5": "sweight"}


def agri_code(rnd: str, var: str) -> int:
    labels = ex._value_labels(rnd, var)  # noqa: SLF001
    codes = [k for k, v in labels.items() if v.strip().lower().startswith("agricult")]
    if len(codes) != 1:
        raise SystemExit(f"{rnd} {var}: expected one 'agricultural' code, found {codes} in {labels}")
    return codes[0]


def main() -> None:
    keys = pd.read_parquet(KR, columns=["round", "caseid", "v001", "bidx", "b3"])
    keys["caseid"] = keys["caseid"].astype(str)
    parts = []
    for rnd in sorted(keys["round"].unique()):
        raw = ex.read_kr(rnd, ["caseid", "bidx", STATE_WEIGHT[rnd]] + VARS, ex.KR_SOURCES[rnd][0])
        raw["state_weight"] = pd.to_numeric(raw[STATE_WEIGHT[rnd]], errors="coerce") / 1e6
        raw["round"] = rnd
        raw["caseid"] = raw["caseid"].astype(str)
        a705, a717 = agri_code(rnd, "v705"), agri_code(rnd, "v717")
        num = {v: pd.to_numeric(raw[v], errors="coerce") for v in VARS}
        raw["partner_agri"] = np.where(num["v705"].isna() | (num["v705"] >= 98), np.nan, (num["v705"] == a705) * 1.0)
        raw["mother_agri"] = np.where(num["v717"].isna() | (num["v717"] >= 98), np.nan, (num["v717"] == a717) * 1.0)
        raw["owns_land"] = np.where(num["v745b"].isin([0, 1, 2, 3]), (num["v745b"] > 0) * 1.0, np.nan)
        bmi = num["v445"] / 100.0
        raw["mother_bmi"] = np.where((bmi >= 12) & (bmi <= 60) & (num["v213"] != 1), bmi, np.nan)
        raw["anc_visits"] = np.where(num["m14"].between(0, 20), num["m14"], np.nan)
        m15 = num["m15"]
        raw["facility_delivery"] = np.where(m15.isna() | (m15 >= 96), np.nan, ((m15 >= 20) & (m15 < 40)) * 1.0)
        parts.append(raw[["round", "caseid", "bidx", "partner_agri", "mother_agri", "owns_land", "mother_bmi",
                          "anc_visits", "facility_delivery", "state_weight"]])
    h = pd.concat(parts, ignore_index=True)
    if h.duplicated(["round", "caseid", "bidx"]).any():
        raise SystemExit("raw KR: (round, caseid, bidx) is not unique")
    m = keys.merge(h, on=["round", "caseid", "bidx"], how="left", validate="one_to_one", indicator=True)
    if len(m) != len(keys) or (m["_merge"] != "both").any():
        raise SystemExit(f"{(m['_merge'] != 'both').sum()} kr_harmonised rows not found in the raw KR")
    m = m.drop(columns="_merge")
    m.to_parquet(OUT, index=False)
    cols = ["partner_agri", "mother_agri", "owns_land", "mother_bmi", "anc_visits", "facility_delivery", "state_weight"]
    print(f"wrote {OUT.name}: {len(m):,} rows")
    for rnd, g in m.groupby("round"):
        print(rnd, {c: f"{100 * g[c].notna().mean():.1f}% present, mean {g[c].mean():.3f}" for c in cols})


if __name__ == "__main__":
    main()
