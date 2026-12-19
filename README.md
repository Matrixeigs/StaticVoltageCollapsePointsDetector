# Direct SNB-CPF Solver — Reproduction Code

Companion code for the paper *"Scalable Direct Solver for Detecting Static
Voltage Collapse Points via Nash-Game Extended Functionals"*.

The repository contains the direct saddle-node bifurcation (SNB) solver
proposed in the paper, all baselines used in the comparisons, and the
scripts that regenerate every figure and table reported in the manuscript.

## Repository layout

```
.
├── run_all_validation.m   # main entry: rebuilds ALL results, figures, tables
├── setup.m                # adds src/ to the MATLAB path (for interactive use)
├── src/                   # solver, baselines, and figure scripts
├── data/                  # generated .mat results (fixed RNG seed)
├── figures/               # generated figure PDFs
└── requirements.txt       # Python deps for the four-bus figure
```

## Requirements

- **MATLAB** (R2020b or newer recommended) with
  - [MATPOWER](https://matpower.org/) (v7/v8; `runcpf`, `mips`, and the
    benchmark cases `case18` … `case3375wp` are used)
  - Optimization Toolbox (`fmincon`)
  - Statistics and Machine Learning Toolbox (`fitrensemble`, used in the
    method-family comparison)
- **Python 3** (only for `src/gen_fig_four_bus_regimes.py`): see
  `requirements.txt` (`numpy`, `scipy`, `matplotlib`).

## Quick start

### 1. Rebuild all numerical results, figures, and LaTeX tables

```matlab
% from this directory
run_all_validation('MatpowerPath', '/path/to/matpower');
```

This regenerates, with a fixed RNG seed (default `20260531`):

- all `.mat` result files in `data/`,
- all figure PDFs in `figures/`,
- all LaTeX tables in `validation_tables/`.

After generation, the script automatically checks that the generated tables
are numerically consistent with the saved results and that the manuscript
(`../main_v3.tex`) inputs the generated table files.

Individual stages can be switched off via name-value arguments, e.g.
`run_all_validation('RunRobustness', false)`. See the header of
`run_all_validation.m` for the full list of options.

#### Adaptive initial loading in the Q-limited Direct solver

All benchmarks start with the same requested loading target `lambda0 = 1`.
The smooth Nash solver caps the first trial using the tangent predictor,
ramps and bisects the loading, and selects a Newton seed using the Nash
residual. If augmented Newton fails, the solver restarts from the solved
base PF with the next eligible target in this descending sequence.

```matlab
opts.lambda0_factors = [1 .5 .2 .1 .05 .03 .02 .01 .005];  % multiplied by opts.lambda0
```

Targets that would repeat the same capped first trial are skipped. If the
first ramp trial failed, the solver leaves room for a 1.5-fold increase
below that failed trial when the sequence permits. The first converged
smooth fold ends the search. Neither a reference loading nor the hard
event label selects the target. The existing gamma fallback is tried at
most once after all eligible targets fail. Fixed-model runs, PF-only
initialization and explicit seeds bypass loading retries. Set
`opts.adaptive_lambda0 = false` in `direct_nose_point` to disable them.

The MAT results store the trials in `direct_lambda0_attempts`. The CSV
records the requested and final targets, the path (`direct_lambda0_path`),
and total Direct time and Newton updates including failed attempts.
The separate hard-event candidate screen uses 3% of the reactive range
on SP-2736 and 2% elsewhere. It is applied only after smooth convergence.

### 2. Regenerate a single figure from saved results

```matlab
setup                      % once per session: adds src/ to the path
gen_fig_scalability        % figures/fig_scalability.pdf
gen_fig_lambda0            % figures/fig_lambda0.pdf
gen_fig_pv_curve           % figures/fig_pv_curve.pdf
plot_robustness_heatmap    % figures/robustness_heatmap.pdf
```

### 3. Four-bus illustrative figure (Python)

```bash
pip install -r requirements.txt
python src/gen_fig_four_bus_regimes.py   # writes figures/ and ../figs/
```

### 4. Quick smoke test of the smooth direct solver

```matlab
setup
smoke_test_smooth_cpf
```

## File map (`src/`)

### Core solver

| File | Role |
|---|---|
| `runcpf_game.m` | Unified entry point; `solver` option selects `'direct'` (default), `'smooth'`, or `'legacy'` mode |
| `direct_nose_point.m` | Proposed direct KKT/Newton SNB solver (single-shot nose-point computation) |
| `build_smooth_pf_model.m` | Smooth C² quintic PV→PQ switching model |
| `classify_smooth_fold.m` | Fold-type classification (SNB vs. limit-induced bifurcation) |
| `eval_smooth_pf_model.m`, `smooth_q_control.m` | Smooth model evaluation and Q-limit control |
| `prepare_pv_q_limits.m` | PV-bus reactive-limit preparation |
| `runcpf_game_legacy.m`, `gen_player_best_response.m` | Legacy Nash best-response iteration (baseline, via MATPOWER `runcpf`) |

### Baselines and reproductions

| File | Role |
|---|---|
| `solve_opf_dm.m` | OPF-based direct method (OPF-DM, Avalos et al. 2009) via MATPOWER MIPS |
| `reproduce_base1_compare.m` | Reproduction of the Lu et al. direct-method baseline |
| `reproduce_song2024_vsc_opf.m` | Reproduction of the Song 2024 VSC-OPF baseline |
| `reproduce_su2021_bt_elm.m` | Reproduction of the Su 2021 BT-ELM data-driven baseline |
| `validate_nash_warm_start.m` | Warm-start ablation study |
| `run_extended_scalability.m` | Standalone scalability sweep (also part of `run_all_validation`) |
| `smoke_test_smooth_cpf.m` | Fast self-check of the smooth direct solver |

### Figures

`gen_fig_*.m`, `plot_robustness_heatmap.m` (MATLAB) and
`gen_fig_four_bus_regimes.py` (Python) produce the paper figures from the
saved results in `data/`. `academic_style.m` holds shared plot styling.

## Reproducibility notes

- All randomized experiments use the fixed seed `20260531` (configurable via
  the `'Seed'` option), so a full rebuild reproduces the reported numbers up
  to platform floating-point differences.
- `run_all_validation` fails with an assertion error if any generated table
  drifts from the saved numerical results, or if the manuscript no longer
  inputs the generated tables.

## Legacy code

`legacy/` contains early experimental implementations (predictor–corrector
bifurcation searches, min–max formulations, epigraph NLP helpers) that are
**not** part of the paper reproduction pipeline. They are kept for
historical reference only and are not required to reproduce any result in
the manuscript.
