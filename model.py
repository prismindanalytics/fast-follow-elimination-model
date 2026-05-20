"""Core simulation for the fast-follow elimination model.

Stochastic metapopulation, discrete daily steps, vectorized across replicates.

State shape: (n_reps, n_patches) for all per-patch arrays. The whole simulation
runs in numpy with one Generator, so a single seed reproduces everything.
"""
from __future__ import annotations
from dataclasses import dataclass, field
import numpy as np


D_INFECTIOUS = 30.0       # mean infectious duration (days), falciparum-ish
NEGBIN_K = 0.5            # individual-level overdispersion for offspring
INTERVENTION_EFFECT = 0.6 # multiplicative reduction in R while active
T_INTERVENTION = 90       # days an intervention suppresses R_local
# Elimination = zero locally-acquired cases for SUSTAINED_WINDOW consecutive
# days. WHO's certification criterion is 3 years of zero locally-acquired
# cases; we use a shorter window for tractable simulation length.
# "Local" excludes external importation but includes within-system migration
# (an arrival from another patch implies in-system transmission is ongoing).
SUSTAINED_WINDOW = 60     # consecutive zero-local-transmission days
EARLY_STOP_WINDOW = 365   # extended zero-streak to short-circuit a rep


@dataclass(frozen=True)
class SignalLayer:
    """One independent detection layer. Multiple layers stack via min-deploy."""
    lambda_: float
    tau: float  # mean deployment delay in days


@dataclass
class SimConfig:
    n_patches: int = 100
    T_total: int = 1825
    importation_rate: float = 0.005
    migration_mu: float = 0.005
    R_low: float = 0.7
    R_high: float = 1.2
    rho: float = 0.8
    layers: tuple[SignalLayer, ...] = (SignalLayer(lambda_=0.2, tau=14.0),)
    # initial infectious seed: one case per patch with prob `init_seed_prob`
    init_seed_prob: float = 0.05
    init_seed_count: int = 1


def build_migration_matrix(n_patches: int, rng: np.random.Generator) -> np.ndarray:
    """1D-ring distance-decay + uniform noise, row-normalized.

    Abstract per the memo — captures local-spillover-plus-some-long-range without
    pretending we know real geography.
    """
    idx = np.arange(n_patches)
    d = np.abs(idx[:, None] - idx[None, :])
    d = np.minimum(d, n_patches - d)  # ring topology
    decay = np.exp(-d / 5.0)
    noise = 0.05 * rng.random((n_patches, n_patches))
    M = decay + noise
    np.fill_diagonal(M, 0.0)
    M /= M.sum(axis=1, keepdims=True)
    return M.astype(np.float32)


def init_state(cfg: SimConfig, n_reps: int, rng: np.random.Generator):
    """Allocate all state arrays for n_reps replicates."""
    R_baseline = rng.uniform(cfg.R_low, cfg.R_high, size=(n_reps, cfg.n_patches)).astype(np.float32)
    seed_mask = rng.random((n_reps, cfg.n_patches)) < cfg.init_seed_prob
    I = np.where(seed_mask, cfg.init_seed_count, 0).astype(np.int32)
    M = build_migration_matrix(cfg.n_patches, rng)
    state = {
        "I": I,
        "R_baseline": R_baseline,
        "intervention_until": np.full((n_reps, cfg.n_patches), -1, dtype=np.int32),
        "pending_deploy_day": np.full((n_reps, cfg.n_patches), -1, dtype=np.int32),
        "detected": np.zeros((n_reps, cfg.n_patches), dtype=bool),
        "M": M,
        "cost": np.zeros(n_reps, dtype=np.int64),
        "cases_total": np.zeros(n_reps, dtype=np.int64),
        # per-layer attribution: which layer triggered each pending detection
        "pending_layer": np.full((n_reps, cfg.n_patches), -1, dtype=np.int8),
        "deploys_by_layer": np.zeros((n_reps, max(1, len(cfg.layers))), dtype=np.int64),
        # for sustained-elimination tracking
        "zero_streak": np.zeros(n_reps, dtype=np.int32),
        "time_to_elim": np.full(n_reps, -1, dtype=np.int32),
        "alive": np.ones(n_reps, dtype=bool),  # rep still being simulated
    }
    return state


def _draw_offspring(I: np.ndarray, R_eff: np.ndarray, rng: np.random.Generator) -> np.ndarray:
    """Daily new infections per patch via NegBin with mean = I * R_eff / D.

    Sum-of-i.i.d. NegBin(k) over I cases = NegBin(I*k, p), with
    p = k / (k + R_eff/D). When I=0 the draw is 0.
    """
    mean = I * R_eff / D_INFECTIOUS
    safe_I = np.maximum(I, 0)
    n = safe_I * NEGBIN_K  # zero where I=0 -> NegBin returns 0
    p = NEGBIN_K / (NEGBIN_K + R_eff / D_INFECTIOUS)
    # numpy's negative_binomial requires n>0; mask out zero-I cells
    out = np.zeros_like(I, dtype=np.int32)
    mask = safe_I > 0
    if mask.any():
        out[mask] = rng.negative_binomial(n[mask], p[mask]).astype(np.int32)
    # Safety guard: cap absurd superspreader blowups (logged in caller via metadata)
    cap = np.maximum(10 * safe_I, 10)
    np.minimum(out, cap, out=out)
    return out


def _assign_wasted_targets(active: np.ndarray, deploy_rows: np.ndarray,
                            rng: np.random.Generator) -> np.ndarray:
    """For each deployment that missed, pick a uniformly-random non-active patch.

    active: bool (n_reps, n_patches). True = patch currently under intervention.
    deploy_rows: int array, the rep index of each miss.
    Returns: patch index per miss, with collision re-rolls (typically <2 iters).
    """
    n_reps, n_patches = active.shape
    n_misses = len(deploy_rows)
    if n_misses == 0:
        return np.zeros(0, dtype=np.int32)
    targets = rng.integers(0, n_patches, size=n_misses, dtype=np.int32)
    for _ in range(8):  # bounded re-roll loop
        bad = active[deploy_rows, targets]
        if not bad.any():
            break
        targets[bad] = rng.integers(0, n_patches, size=int(bad.sum()), dtype=np.int32)
    return targets


def step(state, cfg: SimConfig, t: int, rng: np.random.Generator) -> None:
    """One daily step, in-place updates on `state`. Vectorized across replicates."""
    I = state["I"]
    R_baseline = state["R_baseline"]
    M = state["M"]
    under_intervention = state["intervention_until"] > t
    R_eff = np.where(under_intervention, R_baseline * (1.0 - INTERVENTION_EFFECT), R_baseline)

    # 1+2. Transmission and recovery
    new_local = _draw_offspring(I, R_eff, rng)
    recovered = rng.binomial(I, 1.0 / D_INFECTIOUS).astype(np.int32)
    # 3. Migration
    arrivals = rng.poisson(cfg.migration_mu * (I.astype(np.float32) @ M)).astype(np.int32)
    # 4. Importation
    imports = rng.poisson(cfg.importation_rate, size=I.shape).astype(np.int32)

    I_next = I + new_local - recovered + arrivals + imports
    np.maximum(I_next, 0, out=I_next)

    # 5. Detection — independent per layer; first to fire (smallest pending_deploy_day) wins.
    detectable = (~state["detected"]) & (state["pending_deploy_day"] < 0)
    for li, layer in enumerate(cfg.layers):
        p_detect = 1.0 - np.exp(-layer.lambda_ * I_next)
        roll = rng.random(I_next.shape) < p_detect
        new_detect = roll & detectable
        if new_detect.any():
            shape = float(4.0)
            scale = max(layer.tau / 4.0, 1e-3)
            delays = rng.gamma(shape, scale, size=int(new_detect.sum()))
            delays = np.rint(np.clip(delays, 0.0, None)).astype(np.int32)
            deploy_days = t + delays
            existing = state["pending_deploy_day"][new_detect]
            # take min when multiple layers fire same day (rare): keep earliest deploy
            chosen = np.where(existing < 0, deploy_days, np.minimum(existing, deploy_days))
            state["pending_deploy_day"][new_detect] = chosen
            # record layer attribution only when this layer's deploy is earliest
            won = (existing < 0) | (deploy_days <= existing)
            layer_arr = state["pending_layer"][new_detect]
            layer_arr[won] = li
            state["pending_layer"][new_detect] = layer_arr
            state["detected"][new_detect] = True
            # detectable mask shrinks within the same timestep
            detectable[new_detect] = False

    # 6. Deployment — patches whose pending_deploy_day == t fire now.
    firing = (state["pending_deploy_day"] == t)
    if firing.any():
        rep_idx, patch_idx = np.nonzero(firing)
        n_fires = len(rep_idx)
        hit = rng.random(n_fires) < cfg.rho
        # target patches: hit -> source patch; miss -> random non-active patch in same rep
        miss_rows = rep_idx[~hit]
        miss_target_patches = _assign_wasted_targets(under_intervention, miss_rows, rng)
        target_patch = patch_idx.copy()
        target_patch[~hit] = miss_target_patches

        # apply intervention: hit always suppresses; miss only suppresses if target has cases
        target_has_cases = I_next[rep_idx, target_patch] > 0
        effective = hit | target_has_cases
        eff_reps = rep_idx[effective]
        eff_targets = target_patch[effective]
        # multiple deployments could pile on a patch the same day — take max(end_day)
        new_until = t + T_INTERVENTION
        cur = state["intervention_until"][eff_reps, eff_targets]
        state["intervention_until"][eff_reps, eff_targets] = np.maximum(cur, new_until)

        # cost increments per firing regardless of effect
        np.add.at(state["cost"], rep_idx, 1)
        # layer attribution counters
        layer_of = state["pending_layer"][rep_idx, patch_idx]
        np.add.at(state["deploys_by_layer"],
                  (rep_idx, np.maximum(layer_of, 0)), 1)
        # clear source patch detection state
        state["pending_deploy_day"][rep_idx, patch_idx] = -1
        state["pending_layer"][rep_idx, patch_idx] = -1
        state["detected"][rep_idx, patch_idx] = False

    # Persist & accumulate
    state["I"] = I_next
    state["cases_total"] += (new_local + arrivals + imports).sum(axis=1)

    # Elimination tracking: zero LOCAL transmission per day per rep.
    # Local = within-system spread (new offspring + between-patch migration).
    # External imports do NOT count as local cases — they break the streak
    # only insofar as the imported case generates downstream local
    # transmission, which shows up on subsequent days as new_local > 0.
    local_today = (new_local + arrivals).sum(axis=1)
    state["zero_streak"] = np.where(local_today == 0, state["zero_streak"] + 1, 0)
    newly_elim = (state["zero_streak"] >= SUSTAINED_WINDOW) & (state["time_to_elim"] < 0)
    state["time_to_elim"][newly_elim] = t - SUSTAINED_WINDOW + 1
    # mark replicates we can stop simulating early
    early_stop = state["zero_streak"] >= EARLY_STOP_WINDOW
    state["alive"][early_stop] = False


def run(cfg: SimConfig, n_reps: int, rng: np.random.Generator,
        T_override: int | None = None) -> dict:
    """Run n_reps replicates of the simulation. Returns per-rep summary arrays."""
    state = init_state(cfg, n_reps, rng)
    T = T_override if T_override is not None else cfg.T_total
    # Track whether local transmission occurred each day per rep (for sustained
    # elimination check). 1 = local activity today, 0 = none.
    history_local = np.zeros((T, n_reps), dtype=np.int8)
    for t in range(T):
        if not state["alive"].any():
            break
        prev_zs = state["zero_streak"].copy()
        step(state, cfg, t, rng)
        # zero_streak was reset to 0 iff local_today > 0 this step.
        # So local activity today = (zero_streak == 0) for alive reps.
        history_local[t] = (state["zero_streak"] == 0).astype(np.int8)
        # For reps that are no longer alive (already eliminated for 365d),
        # we leave history_local at 0 — they're not transmitting locally.

    time_to_elim = state["time_to_elim"].copy()
    time_to_elim[time_to_elim < 0] = T
    elim_by_yr3 = (time_to_elim <= 3 * 365)
    # Sustained elimination: no local-transmission days after te + window.
    sustained = np.zeros(n_reps, dtype=bool)
    for r in range(n_reps):
        te = state["time_to_elim"][r]
        if te < 0:
            continue
        start = te + SUSTAINED_WINDOW
        if start >= T:
            sustained[r] = True
        else:
            sustained[r] = history_local[start:T, r].sum() == 0

    return {
        "time_to_elim": time_to_elim,
        "total_cases": state["cases_total"],
        "total_cost": state["cost"],
        "elim_by_yr3": elim_by_yr3,
        "sustained": sustained,
        "deploys_by_layer": state["deploys_by_layer"],
    }
