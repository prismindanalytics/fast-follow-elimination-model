"""The five experiments from the modeling memo, plus the importation calibration."""
from __future__ import annotations
from dataclasses import replace
import json
import time
import numpy as np

from model import SimConfig, SignalLayer, run
import architectures as arch


# ---------------------------------------------------------------------------
# Calibration: find an importation_rate where the best-case arch eliminates
# in ~80% of replicates by year 3. Use 0.5x that as the operational default.
# ---------------------------------------------------------------------------

def calibrate_importation(rng: np.random.Generator, n_reps: int = 40) -> dict:
    """Sweep importation_rate; pick informative default.

    The informative default is: 0.5x the highest rate at which the best-case
    architecture (perfect surveillance & response) still achieves >=80%
    elimination. This puts the experiments squarely in the regime where
    architecture choice matters — neither trivially easy nor unwinnable.
    """
    best = arch.single_layer(lambda_=0.5, tau=1.0, rho=1.0)
    rates = [0.0001, 0.0003, 0.001, 0.003, 0.01]
    results = []
    for r in rates:
        cfg = replace(best, importation_rate=r)
        sub = rng.spawn(1)[0]
        out = run(cfg, n_reps=n_reps, rng=sub)
        p_elim = float(out["elim_by_yr3"].mean())
        results.append({"importation_rate": r, "p_elim_yr3": p_elim,
                         "mean_cases": float(out["total_cases"].mean())})

    # Pick the rate whose best-case elimination prob is closest to 0.65 — the
    # cliff edge where architecture choice is most informative. Rates where
    # best-case is ~1.0 are trivial; rates where it's ~0 are unwinnable.
    target_p = 0.65
    finite_results = [d for d in results if 0.05 <= d["p_elim_yr3"] <= 0.95]
    if finite_results:
        chosen_d = min(finite_results, key=lambda d: abs(d["p_elim_yr3"] - target_p))
        chosen = chosen_d["importation_rate"]
        target_rate = chosen
    else:
        # extrapolate: linear-log interpolate between the two bracketing rates
        sorted_r = sorted(results, key=lambda d: d["importation_rate"])
        bracket = None
        for i in range(len(sorted_r) - 1):
            hi, lo = sorted_r[i]["p_elim_yr3"], sorted_r[i+1]["p_elim_yr3"]
            if hi >= target_p >= lo:
                bracket = (sorted_r[i], sorted_r[i+1])
                break
        if bracket:
            a, b = bracket
            frac = (a["p_elim_yr3"] - target_p) / max(a["p_elim_yr3"] - b["p_elim_yr3"], 1e-9)
            chosen = float(np.exp(np.log(a["importation_rate"]) +
                                   frac * (np.log(b["importation_rate"]) -
                                           np.log(a["importation_rate"]))))
            target_rate = chosen
        else:
            target_rate = None
            chosen = 0.0005
    return {"sweep": results, "selected_importation": float(chosen),
            "selected_target_rate": float(target_rate) if target_rate else None}


# ---------------------------------------------------------------------------
# Experiment 1: (lambda, tau) phase diagram
# ---------------------------------------------------------------------------

def experiment_1_phase(rng: np.random.Generator, importation: float,
                       grid_n: int = 8, reps: int = 25, T_total: int = 1825) -> dict:
    lambdas = np.geomspace(0.01, 0.5, grid_n)
    taus = np.geomspace(1.0, 90.0, grid_n)
    p_elim = np.zeros((grid_n, grid_n))
    mean_cases = np.zeros((grid_n, grid_n))
    mean_cost = np.zeros((grid_n, grid_n))

    sub_rngs = rng.spawn(grid_n * grid_n)
    k = 0
    for i, lam in enumerate(lambdas):
        for j, tau in enumerate(taus):
            cfg = arch.single_layer(lambda_=float(lam), tau=float(tau), rho=0.8,
                                    importation_rate=importation, T_total=T_total)
            out = run(cfg, n_reps=reps, rng=sub_rngs[k])
            p_elim[i, j] = float(out["elim_by_yr3"].mean())
            mean_cases[i, j] = float(out["total_cases"].mean())
            mean_cost[i, j] = float(out["total_cost"].mean())
            k += 1
    return {"lambdas": lambdas, "taus": taus,
            "p_elim": p_elim, "mean_cases": mean_cases, "mean_cost": mean_cost,
            "reps": reps, "grid_n": grid_n}


# ---------------------------------------------------------------------------
# Experiment 2: OFAT sensitivity around defaults
# ---------------------------------------------------------------------------

def experiment_2_sensitivity(rng: np.random.Generator, importation: float,
                              reps: int = 40, T_total: int = 1825) -> dict:
    # default operating point
    default_layer = SignalLayer(lambda_=0.2, tau=14.0)
    base = SimConfig(rho=0.8, layers=(default_layer,), importation_rate=importation,
                     T_total=T_total)

    sweeps = {
        "lambda": np.geomspace(0.02, 0.5, 7),
        "tau":    np.geomspace(2.0, 60.0, 7),
        "rho":    np.linspace(0.3, 1.0, 7),
        "importation_rate": np.geomspace(max(0.0005, importation/5), importation*5, 7),
        "migration_mu": np.geomspace(0.001, 0.05, 7),
    }
    results = {}
    sub = rng.spawn(len(sweeps) * 7)
    idx = 0
    for name, values in sweeps.items():
        ttes = []
        for v in values:
            if name == "lambda":
                cfg = replace(base, layers=(SignalLayer(lambda_=float(v),
                                                       tau=default_layer.tau),))
            elif name == "tau":
                cfg = replace(base, layers=(SignalLayer(lambda_=default_layer.lambda_,
                                                       tau=float(v)),))
            elif name == "rho":
                cfg = replace(base, rho=float(v))
            elif name == "importation_rate":
                cfg = replace(base, importation_rate=float(v))
            elif name == "migration_mu":
                cfg = replace(base, migration_mu=float(v))
            out = run(cfg, n_reps=reps, rng=sub[idx])
            ttes.append(float(out["time_to_elim"].mean()))
            idx += 1
        results[name] = {"values": values, "time_to_elim": np.array(ttes)}

    # normalized elasticities at midpoint (finite-difference around the central index)
    elast = {}
    for name, d in results.items():
        v = d["values"]
        y = d["time_to_elim"]
        mid = len(v) // 2
        # avoid divide-by-zero at any endpoint
        try:
            dlogy = (np.log(max(y[mid+1], 1.0)) - np.log(max(y[mid-1], 1.0)))
            dlogx = (np.log(v[mid+1]) - np.log(v[mid-1]))
            elast[name] = float(dlogy / dlogx) if dlogx != 0 else float("nan")
        except Exception:
            elast[name] = float("nan")
    return {"results": results, "elasticities": elast}


# ---------------------------------------------------------------------------
# Experiment 3: cost-equivalent architectures
# ---------------------------------------------------------------------------

def _summarize_arch(name: str, cfg: SimConfig, rng: np.random.Generator, reps: int) -> dict:
    out = run(cfg, n_reps=reps, rng=rng)
    cases_no_response_proxy = out["total_cases"] + out["total_cost"] * 0  # placeholder
    # cases averted: use the worst-case archetype as a reference within the experiment
    return {
        "name": name,
        "time_to_elim": out["time_to_elim"],
        "total_cases": out["total_cases"],
        "total_cost": out["total_cost"],
        "elim_by_yr3": out["elim_by_yr3"],
        "sustained": out["sustained"],
        "deploys_by_layer": out["deploys_by_layer"],
    }


def experiment_3_cost_equivalent(rng: np.random.Generator, importation: float,
                                  reps: int = 150) -> dict:
    """Compare bottom-up and top-down architectures head-to-head.

    Cost-effectiveness framing: we report total cases and total cost for each
    architecture, plus per-replicate cost-per-case (resources used per case
    that actually occurred under that program). The incremental
    cost-effectiveness ratio (ICER) between BU and TD captures "extra cost
    per extra case averted" when moving to the more aggressive architecture.

    We deliberately avoid a "no response" baseline because this model has no
    carrying capacity — R>1 patches would generate unbounded outbreaks,
    making cases-averted-vs-baseline a meaningless infinity.
    """
    cfg_bu = arch.bottom_up(importation_rate=importation)
    cfg_td = arch.top_down(importation_rate=importation)
    rngs = rng.spawn(2)
    bu = _summarize_arch("bottom_up", cfg_bu, rngs[0], reps)
    td = _summarize_arch("top_down", cfg_td, rngs[1], reps)

    for d in (bu, td):
        cases = np.maximum(d["total_cases"], 1)
        d["cost_per_case"] = d["total_cost"] / cases

    # ICER: extra cost per extra case averted (TD vs BU, paired by rank).
    # Sort cases descending in each arch; pair best-to-best, worst-to-worst.
    # This gives a distribution of pairwise improvements rather than relying
    # on means alone.
    bu_cases_sorted = np.sort(bu["total_cases"])
    td_cases_sorted = np.sort(td["total_cases"])
    bu_cost_sorted = np.sort(bu["total_cost"])
    td_cost_sorted = np.sort(td["total_cost"])
    extra_cost = td_cost_sorted - bu_cost_sorted
    cases_averted = bu_cases_sorted - td_cases_sorted
    valid = cases_averted > 0
    icer_per_rank = np.where(valid, extra_cost / np.maximum(cases_averted, 1), np.nan)
    return {
        "bottom_up": bu,
        "top_down": td,
        "icer_per_rank": icer_per_rank,
        "mean_icer": float(np.nanmean(icer_per_rank)),
        "mean_bu_cases": float(bu["total_cases"].mean()),
        "mean_td_cases": float(td["total_cases"].mean()),
        "mean_bu_cost": float(bu["total_cost"].mean()),
        "mean_td_cost": float(td["total_cost"].mean()),
    }


# ---------------------------------------------------------------------------
# Experiment 4: importation stress test
# ---------------------------------------------------------------------------

def experiment_4_stress(rng: np.random.Generator, importation_center: float,
                         reps: int = 40) -> dict:
    # sweep around the calibrated default, log-spaced both directions
    low = max(0.0005, importation_center / 10)
    high = importation_center * 10
    rates = np.geomspace(low, high, 8)
    results = {"rates": rates}
    sub = rng.spawn(len(rates) * 2)
    idx = 0
    for arch_name, builder in [("bottom_up", arch.bottom_up),
                                 ("top_down", arch.top_down)]:
        p_elim = []
        mean_cases = []
        for r in rates:
            cfg = builder(importation_rate=float(r))
            out = run(cfg, n_reps=reps, rng=sub[idx])
            p_elim.append(float(out["elim_by_yr3"].mean()))
            mean_cases.append(float(out["total_cases"].mean()))
            idx += 1
        # break point: first rate where p_elim drops below 0.8
        bp_idx = next((i for i, p in enumerate(p_elim) if p < 0.8), None)
        results[arch_name] = {
            "p_elim": np.array(p_elim),
            "mean_cases": np.array(mean_cases),
            "break_rate": float(rates[bp_idx]) if bp_idx is not None else float("inf"),
        }
    return results


# ---------------------------------------------------------------------------
# Experiment 5: hybrid layering
# ---------------------------------------------------------------------------

def experiment_5_hybrid(rng: np.random.Generator, importation: float,
                         reps: int = 80) -> dict:
    cfg_bu = arch.bottom_up(importation_rate=importation)
    cfg_td = arch.top_down(importation_rate=importation)
    cfg_hy = arch.hybrid(importation_rate=importation)
    rngs = rng.spawn(3)
    bu = _summarize_arch("bottom_up", cfg_bu, rngs[0], reps)
    td = _summarize_arch("top_down", cfg_td, rngs[1], reps)
    hy = _summarize_arch("hybrid", cfg_hy, rngs[2], reps)
    return {"bottom_up": bu, "top_down": td, "hybrid": hy}


# ---------------------------------------------------------------------------
# Self-tests: structural sanity checks
# ---------------------------------------------------------------------------

def self_test(rng: np.random.Generator) -> dict:
    rngs = rng.spawn(3)
    out = {}

    # 1. lambda=0 -> no detections, no cost
    cfg = arch.single_layer(lambda_=0.0, tau=14.0, rho=0.8,
                            importation_rate=0.005, T_total=400)
    r = run(cfg, n_reps=10, rng=rngs[0])
    out["no_detection_cost_zero"] = int(r["total_cost"].max()) == 0

    # 2. zero seed + zero importation -> stays at zero
    cfg = SimConfig(importation_rate=0.0, init_seed_prob=0.0, T_total=300,
                    layers=(SignalLayer(lambda_=0.2, tau=14.0),))
    r = run(cfg, n_reps=5, rng=rngs[1])
    out["zero_seed_stays_zero"] = int(r["total_cases"].sum()) == 0

    # 3. perfect surveillance & response -> high elimination rate
    cfg = arch.single_layer(lambda_=0.8, tau=1.0, rho=1.0,
                            importation_rate=0.002, T_total=730)
    r = run(cfg, n_reps=20, rng=rngs[2])
    out["perfect_arch_eliminates"] = float(r["elim_by_yr3"].mean()) >= 0.8
    out["perfect_arch_p_elim"] = float(r["elim_by_yr3"].mean())
    return out
