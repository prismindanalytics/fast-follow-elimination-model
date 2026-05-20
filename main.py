"""CLI for the fast-follow elimination model.

Usage:
    python main.py --self-test
    python main.py --experiment calibrate
    python main.py --experiment 1
    python main.py --experiment all
"""
from __future__ import annotations
import argparse
import json
import time
from pathlib import Path
import numpy as np

import experiments as E
import viz as V


OUTPUT_DIR = Path(__file__).parent / "outputs"
DEFAULT_SEED = 20260519


def _save_json(path: Path, payload: dict) -> None:
    def to_native(o):
        if isinstance(o, np.ndarray):
            return o.tolist()
        if isinstance(o, (np.integer, np.floating)):
            return o.item()
        if isinstance(o, dict):
            return {k: to_native(v) for k, v in o.items()}
        if isinstance(o, (list, tuple)):
            return [to_native(v) for v in o]
        return o
    path.write_text(json.dumps(to_native(payload), indent=2))


def _root_rng(seed: int) -> np.random.Generator:
    # SeedSequence makes spawn() available; default_rng(int) also works on numpy 2+ but be explicit.
    return np.random.default_rng(np.random.SeedSequence(seed))


def cmd_self_test(args):
    rng = _root_rng(args.seed)
    t0 = time.time()
    res = E.self_test(rng)
    dt = time.time() - t0
    print(f"self-tests ({dt:.1f}s):")
    for k, v in res.items():
        ok = v if isinstance(v, bool) else None
        prefix = "PASS" if ok else ("FAIL" if ok is False else "INFO")
        print(f"  [{prefix}] {k}: {v}")
    return res


def cmd_calibrate(args):
    rng = _root_rng(args.seed)
    print("running calibration sweep...")
    t0 = time.time()
    calib = E.calibrate_importation(rng, n_reps=args.calib_reps)
    print(f"calibration done ({time.time()-t0:.1f}s). selected importation = "
          f"{calib['selected_importation']:.4f}")
    for d in calib["sweep"]:
        print(f"  importation={d['importation_rate']:.4f}  P(elim yr3)={d['p_elim_yr3']:.2f}  "
              f"mean_cases={d['mean_cases']:.0f}")
    _save_json(OUTPUT_DIR / "calibration.json", calib)
    V.plot_calibration(calib, str(OUTPUT_DIR / "calibration.png"))
    return calib


def _get_importation(args) -> float:
    if args.importation is not None:
        return args.importation
    calib_path = OUTPUT_DIR / "calibration.json"
    if calib_path.exists():
        return float(json.loads(calib_path.read_text())["selected_importation"])
    print("no calibration found; running it first...")
    calib = cmd_calibrate(args)
    return float(calib["selected_importation"])


def run_experiment(num: str, args):
    rng = _root_rng(args.seed + int(num) * 31)
    importation = _get_importation(args)
    print(f"experiment {num}: importation_rate = {importation:.4f}")
    t0 = time.time()
    if num == "1":
        res = E.experiment_1_phase(rng, importation, grid_n=args.grid, reps=args.reps)
        print(f"  done ({time.time()-t0:.1f}s)")
        _save_json(OUTPUT_DIR / "exp1.json", {k: v for k, v in res.items()
                                               if k not in ("p_elim",)})
        V.plot_phase_diagram(res, str(OUTPUT_DIR / "exp1_phase.png"),
                              mark_archs=[("bottom-up", 0.4, 45.0, "#d95f02"),
                                           ("top-down", 0.15, 7.0, "#1b9e77")])
        # save full arrays separately for the money plot
        np.savez(OUTPUT_DIR / "exp1_arrays.npz",
                 lambdas=res["lambdas"], taus=res["taus"],
                 p_elim=res["p_elim"], mean_cases=res["mean_cases"],
                 mean_cost=res["mean_cost"])
        return res
    elif num == "2":
        res = E.experiment_2_sensitivity(rng, importation, reps=args.reps_small)
        print(f"  done ({time.time()-t0:.1f}s). elasticities: {res['elasticities']}")
        V.plot_sensitivity(res, str(OUTPUT_DIR / "exp2_sensitivity.png"))
        _save_json(OUTPUT_DIR / "exp2.json", res)
        return res
    elif num == "3":
        res = E.experiment_3_cost_equivalent(rng, importation, reps=args.reps_big)
        print(f"  done ({time.time()-t0:.1f}s). "
              f"BU cases={res['mean_bu_cases']:.0f} cost={res['mean_bu_cost']:.0f}; "
              f"TD cases={res['mean_td_cases']:.0f} cost={res['mean_td_cost']:.0f}; "
              f"ICER={res['mean_icer']:.2f}")
        V.plot_cost_equivalent(res, str(OUTPUT_DIR / "exp3_cost_equivalent.png"))
        summary = {
            "mean_bu_cases": res["mean_bu_cases"],
            "mean_td_cases": res["mean_td_cases"],
            "mean_bu_cost": res["mean_bu_cost"],
            "mean_td_cost": res["mean_td_cost"],
            "mean_icer": res["mean_icer"],
            "bottom_up": {k: (float(np.nanmean(v)) if isinstance(v, np.ndarray) else v)
                          for k, v in res["bottom_up"].items()
                          if k in ("time_to_elim", "total_cases", "total_cost",
                                    "elim_by_yr3", "sustained", "cost_per_case")},
            "top_down": {k: (float(np.nanmean(v)) if isinstance(v, np.ndarray) else v)
                         for k, v in res["top_down"].items()
                         if k in ("time_to_elim", "total_cases", "total_cost",
                                   "elim_by_yr3", "sustained", "cost_per_case")},
        }
        _save_json(OUTPUT_DIR / "exp3.json", summary)
        np.savez(OUTPUT_DIR / "exp3_arrays.npz",
                 bu_cases=res["bottom_up"]["total_cases"],
                 td_cases=res["top_down"]["total_cases"],
                 bu_cost=res["bottom_up"]["total_cost"],
                 td_cost=res["top_down"]["total_cost"],
                 bu_sustained=res["bottom_up"]["sustained"],
                 td_sustained=res["top_down"]["sustained"],
                 icer_per_rank=res["icer_per_rank"])
        return res
    elif num == "4":
        res = E.experiment_4_stress(rng, importation, reps=args.reps_small)
        print(f"  done ({time.time()-t0:.1f}s). "
              f"break: BU={res['bottom_up']['break_rate']:.4f}, "
              f"TD={res['top_down']['break_rate']:.4f}")
        V.plot_stress(res, str(OUTPUT_DIR / "exp4_stress.png"))
        _save_json(OUTPUT_DIR / "exp4.json", res)
        return res
    elif num == "5":
        res = E.experiment_5_hybrid(rng, importation, reps=args.reps_medium)
        print(f"  done ({time.time()-t0:.1f}s).")
        V.plot_hybrid(res, str(OUTPUT_DIR / "exp5_hybrid.png"))
        summary = {name: {k: (float(np.nanmean(v)) if isinstance(v, np.ndarray) else v)
                          for k, v in d.items()
                          if k in ("time_to_elim", "total_cases", "total_cost",
                                    "elim_by_yr3", "sustained")}
                    for name, d in res.items()}
        _save_json(OUTPUT_DIR / "exp5.json", summary)
        return res


def cmd_all(args):
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    metadata = {"seed": args.seed, "grid": args.grid,
                 "reps_phase": args.reps,
                 "reps_big": args.reps_big,
                 "reps_medium": args.reps_medium,
                 "reps_small": args.reps_small}
    cmd_calibrate(args)
    res1 = run_experiment("1", args)
    res2 = run_experiment("2", args)
    res3 = run_experiment("3", args)
    res4 = run_experiment("4", args)
    res5 = run_experiment("5", args)
    V.plot_money(res1, res3, str(OUTPUT_DIR / "money_plot.png"))
    _save_json(OUTPUT_DIR / "run_metadata.json", metadata)
    print("\nall done. outputs in", OUTPUT_DIR)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--experiment", choices=["1", "2", "3", "4", "5", "all",
                                              "calibrate"], default="all")
    p.add_argument("--seed", type=int, default=DEFAULT_SEED)
    p.add_argument("--grid", type=int, default=8, help="exp1 grid size")
    p.add_argument("--reps", type=int, default=25, help="exp1 reps per cell")
    p.add_argument("--reps_small", type=int, default=40, help="exp2/4 reps")
    p.add_argument("--reps_medium", type=int, default=80, help="exp5 reps")
    p.add_argument("--reps_big", type=int, default=150, help="exp3 reps")
    p.add_argument("--calib-reps", dest="calib_reps", type=int, default=20)
    p.add_argument("--importation", type=float, default=None,
                    help="override importation rate (skips calibration lookup)")
    p.add_argument("--self-test", action="store_true")
    args = p.parse_args()

    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

    if args.self_test:
        cmd_self_test(args)
        return
    if args.experiment == "calibrate":
        cmd_calibrate(args)
        return
    if args.experiment == "all":
        cmd_all(args)
        return
    run_experiment(args.experiment, args)


if __name__ == "__main__":
    main()
