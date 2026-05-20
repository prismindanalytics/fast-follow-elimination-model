"""Extract experiment outputs into a single JSON blob for the web page."""
from __future__ import annotations
import json
import sys
from pathlib import Path
import numpy as np

OUT_DIR = Path(__file__).resolve().parent.parent / "outputs"
DATA_PATH = Path(__file__).resolve().parent / "public" / "data.json"


def jsonable(o):
    if isinstance(o, np.ndarray):
        return o.tolist()
    if isinstance(o, (np.integer, np.floating)):
        return o.item()
    if isinstance(o, dict):
        return {k: jsonable(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [jsonable(v) for v in o]
    return o


def main():
    if not OUT_DIR.exists():
        sys.exit(f"missing {OUT_DIR}; run the experiments first")

    # exp1 — phase diagram arrays
    exp1_arr = np.load(OUT_DIR / "exp1_arrays.npz")
    exp1 = {
        "lambdas": exp1_arr["lambdas"].tolist(),
        "taus": exp1_arr["taus"].tolist(),
        "p_elim": exp1_arr["p_elim"].tolist(),
        "mean_cases": exp1_arr["mean_cases"].tolist(),
        "mean_cost": exp1_arr["mean_cost"].tolist(),
    }

    # exp2 — sensitivity sweeps
    exp2_raw = json.loads((OUT_DIR / "exp2.json").read_text())
    exp2 = {
        "sweeps": {name: {"values": d["values"], "time_to_elim": d["time_to_elim"]}
                    for name, d in exp2_raw["results"].items()},
        "elasticities": exp2_raw["elasticities"],
    }

    # exp3 — head-to-head architecture comparison
    exp3_arr = np.load(OUT_DIR / "exp3_arrays.npz")
    exp3_summary = json.loads((OUT_DIR / "exp3.json").read_text())
    exp3 = {
        "bu_cases": exp3_arr["bu_cases"].tolist(),
        "td_cases": exp3_arr["td_cases"].tolist(),
        "bu_cost": exp3_arr["bu_cost"].tolist(),
        "td_cost": exp3_arr["td_cost"].tolist(),
        "bu_sustained": exp3_arr["bu_sustained"].astype(int).tolist(),
        "td_sustained": exp3_arr["td_sustained"].astype(int).tolist(),
        "summary": exp3_summary,
    }

    # exp4 — stress test
    exp4 = json.loads((OUT_DIR / "exp4.json").read_text())

    # exp5 — hybrid
    exp5 = json.loads((OUT_DIR / "exp5.json").read_text())

    # calibration
    calib = json.loads((OUT_DIR / "calibration.json").read_text())

    metadata = json.loads((OUT_DIR / "run_metadata.json").read_text()) if (OUT_DIR / "run_metadata.json").exists() else {}

    payload = jsonable({
        "exp1": exp1,
        "exp2": exp2,
        "exp3": exp3,
        "exp4": exp4,
        "exp5": exp5,
        "calibration": calib,
        "metadata": metadata,
    })
    DATA_PATH.write_text(json.dumps(payload))
    print(f"wrote {DATA_PATH} ({DATA_PATH.stat().st_size:,} bytes)")


if __name__ == "__main__":
    main()
