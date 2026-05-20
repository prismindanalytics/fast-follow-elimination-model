# Fast-Follow Elimination Model

A small, interpretable stochastic metapopulation model of late-stage
malaria elimination under constant low-level importation. The question
under test: when transmission is already low and you're chasing residual
foci, does it pay more to invest in **peripheral signal sensitivity** (λ —
more CHWs, denser passive surveillance) or in **fast, precise response**
to whatever signal you have (low τ, high ρ)?

This is a reasoning tool, not a forecast.

**Live dashboard:** [malaria-elimination-model.prismindanalytics.workers.dev](https://malaria-elimination-model.prismindanalytics.workers.dev)

## Headline finding

At the operational cliff (importation = 0.001 cases/patch/day, where the
best-case architecture eliminates ~80% of the time), the **top-down**
architecture (λ=0.15, τ=7d, ρ=0.9) achieves **47% elimination probability
by year 3 and 516 mean cases** over 5 years versus **9% and 1,373 cases**
for a **bottom-up** architecture (λ=0.4, τ=45d, ρ=0.6) at 52% more cost.
Elasticities of time-to-elimination are **−0.69 for ρ, +0.36 for τ, and
−0.15 for λ** — precision dominates, latency follows, peripheral
sensitivity matters least in this regime.

![money plot](outputs/money_plot.png)

Left: probability of elimination by year 3 across the (λ, τ) grid at
ρ=0.8. Top-down sits in a substantially better region than bottom-up
despite one-third the signal sensitivity. Right: per-replicate
(cost, cases) cloud — top-down clusters tightly at low cases, bottom-up
sits at much higher case counts despite costing less.

## Model setup

| Parameter | Value | Notes |
|---|---|---|
| Patches | 100 | coupled by a distance-decay migration matrix on a 1D ring (μ = 0.005) |
| Horizon | 1,825 days (5 years) | discrete daily timesteps |
| Baseline R | Uniform(0.7, 1.2) | heterogeneous per patch, fixed within replicate |
| Offspring | NegBin(k = 0.5) | individual-level overdispersion; per-day rate R/D |
| Infectious duration | 30 days mean | geometric, recovery probability 1/D per day per case |
| Initial seeding | ~5 of 100 patches | each replicate starts with 1 case in roughly 5 patches |
| Intervention | 60% R reduction for 90 days | R<sub>local</sub> drops to 0.4 × R<sub>baseline</sub> while active |
| Importation | 0.001 cases/patch/day | auto-calibrated to the cliff edge |
| Elimination criterion | 60 consecutive days | of zero locally-acquired transmission (WHO-style) |

### Dynamics

Detection is independent per layer per timestep with probability
`1 − exp(−λ·I)` per patch. Deployment delay is drawn from a Gamma
distribution with mean τ (shape = 4, CV = 0.5). When a deployment fires,
with probability ρ it hits the detected patch; with probability (1−ρ)
it lands on a uniformly-random non-active patch — a wasted dose that
costs the program 1 unit but only suppresses transmission if cases
happen to be there.

Imports that arrive and recover without spawning offspring do not break
the elimination streak. The criterion matches the WHO definition: zero
*local transmission*, not zero detected cases. For computational
efficiency, replicates that reach 365 consecutive days of zero local
transmission terminate early — they still count as eliminated under the
60-day criterion, and the horizon is the same 1,825 days for everyone.

### Importation calibration

The importation rate is auto-calibrated rather than fixed. We sweep a
best-case architecture (λ=0.5, τ=1d, ρ=1.0) across rates {0.0001, 0.0003,
0.001, 0.003, 0.01} and select the rate where P(elim by yr3) is closest
to 65% — the cliff edge where architectural choice is most informative.
For the canonical run this resolves to **0.001 cases/patch/day**, logged
in `outputs/calibration.json`. Below this rate elimination is trivially
achievable; above it, even perfect response cannot keep up with imports.

## Experiments

### Experiment 1 — (λ, τ) phase diagram

10×10 grid (log-spaced λ ∈ [0.01, 0.5], τ ∈ [1, 90] days) at fixed ρ=0.8,
25 replicates per cell — 2,500 simulations total.

![phase diagram](outputs/exp1_phase.png)

The phase boundary is diagonal but not symmetric: τ controls the steeper
gradient. Below λ ≈ 0.05 (bottom two rows) elimination is essentially
impossible regardless of τ — a sensitivity floor below which the system
doesn't see enough activity to fire a useful response. Above that floor,
elimination probability is dominated by τ.

### Experiment 2 — sensitivity decomposition

Sweep each of 5 parameters across 7 log-spaced levels around the default
operating point (λ=0.2, τ=14d, ρ=0.8), 40 replicates per level.
Elasticities computed by centered finite difference in log-log space at
the midpoint.

![sensitivity](outputs/exp2_sensitivity.png)

| Parameter | Elasticity | Interpretation |
|---|---|---|
| **ρ (precision)** | **−0.69** | Largest. 10% better targeting → ~7% faster elimination. |
| τ (latency) | +0.36 | 10% slower response → ~3.6% slower elimination. |
| importation | +0.36 | External stress acts symmetrically to latency. |
| migration μ | +0.33 | Within-system mixing accelerates spread. |
| **λ (sensitivity)** | **−0.15** | Smallest. 10% more sensitive surveillance → ~1.5% faster elimination. |

ρ has 4.6× the magnitude of λ; τ has 2.4×. The ordering directly supports
the top-down hypothesis.

### Experiment 3 — head-to-head architectures

150 replicates each, identical importation rate.

| Architecture | mean cases (5y) | mean cost | P(elim yr 3) | P(sustained) |
|---|---|---|---|---|
| bottom-up (λ=0.4, τ=45, ρ=0.6) | 1,373 | 568 | 9% | 1% |
| top-down (λ=0.15, τ=7, ρ=0.9) | 516 | 863 | 47% | 1% |

![cost-equivalent](outputs/exp3_cost_equivalent.png)

Going from bottom-up to top-down spends 295 additional cost units to
avert 857 cases — an incremental cost-effectiveness ratio of **0.36 doses
per additional case averted**. Top-down's cost-per-case ratio is higher
(≈1.7 vs ≈0.4) only because the cost is spread across many fewer cases;
the absolute investment is comparable but spent on faster, sharper
responses to fewer events.

### Experiment 4 — reintroduction stress

8 log-spaced importation rates from 0.0005 to 0.01 cases/patch/day,
40 replicates per architecture per level.

![stress](outputs/exp4_stress.png)

| Architecture | Break rate (where P(elim) drops below 80%) |
|---|---|
| bottom-up | 0.0005 cases/patch/day |
| top-down | 0.00077 cases/patch/day |

Top-down tolerates roughly 55% higher importation before failure. Both
architectures break below the calibrated operating point (0.001) — by
importation = 0.003, no architecture in this study eliminates within
5 years.

### Experiment 5 — hybrid layering

80 replicates each of three architectures. The hybrid layers a fast
low-sensitivity ento sentinel (λ=0.05, τ=5d) on a slow moderate-sensitivity
facility layer (λ=0.3, τ=30d), with ρ=0.85.

![hybrid](outputs/exp5_hybrid.png)

| Architecture | mean cases | P(elim yr 3) |
|---|---|---|
| bottom-up only (slow facility) | 1,371 | 13% |
| hybrid (ento + facility) | 711 | 26% |
| top-down only (single fast layer) | 513 | 46% |

The hybrid dominates bottom-up at essentially the same cost (594 vs
564 doses) — adding a low-sensitivity fast sentinel to a slow facility
system roughly halves total cases. But the hybrid does not match a
single sharp top-down layer.

**Practical reading:** if you cannot rebuild the facility layer, adding
a fast ento sentinel is a high-leverage retrofit. Greenfield, build a
single sharp top-down architecture instead.

## Where the hypothesis breaks

There is a peripheral-sensitivity floor at roughly λ ≈ 0.05 below which
no response speed rescues the system. In the phase diagram, the bottom
two rows show near-zero elimination probability regardless of τ. The
top-down architecture's λ=0.15 sits comfortably above this floor.

**Practical reading:** the hypothesis holds above a minimum surveillance
adequacy threshold, not universally. The top-down architecture is not
"no CHWs / no peripheral signal"; it is "minimally adequate signal +
sharp response." If a program is debating whether to invest in
surveillance vs response infrastructure, the answer is:

1. Get just enough surveillance to clear the floor (~λ ≥ 0.1 in this model).
2. Spend everything else on latency and precision.

## Limitations

- **No seasonality** — transmission is stationary year-round; annual cycles ignored.
- **No insecticide or drug resistance** — intervention effect stays constant at 60% R reduction over the full 5 years.
- **Geometric infectious duration** with mean 30 days, fatter-tailed than the real falciparum infection curve (conservative for the elimination question).
- **Abstract migration** on a 1D ring with distance-decay + noise — no real geography or network structure.
- **Deterministic intervention effect** per deployment (no patch-level variability in effectiveness).
- **No carrying capacity** — the susceptible pool is infinite; only realistic in the small-I elimination regime this model targets.
- **Monte Carlo uncertainty** ≈ ±4 percentage points on P(elim) at 150 replicates, ±6 points at 80 reps, ±10 points at 25 reps.

## Code structure

```
fast_follow_model/
├── model.py          # core simulation, state, step function
├── architectures.py  # named configs (default, bottom_up, top_down, hybrid)
├── experiments.py    # 5 experiments + calibration + self-tests
├── viz.py            # heatmaps, distributions, money plot
├── main.py           # CLI: --experiment {1..5,all,calibrate} | --self-test
├── outputs/          # PNGs + JSON summaries (populated by main.py)
├── site/             # Cloudflare Workers dashboard (Plotly + static HTML)
└── README.md
```

Total ~1,100 lines across the five Python files. Python 3.11+, numpy /
scipy / matplotlib only — no ABM frameworks, kept transparent and
modifiable.

## How to run

```bash
# self-tests (<1s)
python main.py --self-test

# calibrate + all 5 experiments + money plot (~110s total)
python main.py --experiment all

# one experiment with custom rep count
python main.py --experiment 3 --reps_big 200

# override the calibrated importation rate
python main.py --experiment 1 --importation 0.0005
```

Reproducibility: identical seed → byte-identical outputs. Default seed
is `20260519`; override with `--seed`. Sub-streams per experiment are
derived via `Generator.spawn()` from a single root SeedSequence.

## Self-tests

```
[PASS] no_detection_cost_zero      (λ=0 → zero cost)
[PASS] zero_seed_stays_zero        (no seed + no importation → no cases)
[PASS] perfect_arch_eliminates     (λ=0.8, τ=1, ρ=1.0 → 100% elim)
```

## Dashboard

The interactive dashboard at
[malaria-elimination-model.prismindanalytics.workers.dev](https://malaria-elimination-model.prismindanalytics.workers.dev)
reads `site/public/data.json` (regenerated by `python3 site/extract_data.py`)
and renders the five experiments using Plotly.js, deployed via Cloudflare
Workers Static Assets. To redeploy after a re-run:

```bash
cd site
python3 extract_data.py
wrangler deploy
```
