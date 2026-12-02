# Results

Per-instance results reported in the paper. Instance names follow
`SN-<layout>-n<n>-<k>_<family>_b<budget>` (see the main README).
Objective values are QKP objective values (maximisation). All gaps are in
percent: `100 · (ref − value) / ref`.

DDE: 30 independent runs per instance, time limit `T = max(2, 15 n / 1000)`
seconds per run.

## Files

| File | Rows | Contents |
|---|---|---|
| `dde_sensor_results.csv` | 630 | DDE on every instance |
| `HiGHS/highs_n<n>.csv` | 530 | HiGHS on the linearised MILP (n = 50–2000) |
| `highs_vs_dde.csv` | 530 | DDE compared with HiGHS |
| `compare_BRKGA.csv` | 630 | DDE compared with BRKGA |
| `compare_DMRL.csv` | 450 | DDE compared with BRKGA-DM-RL |
| `covilp.csv` | 150 | Coverage, redundancy and interference of the solutions of DDE (families O and I), a coverage greedy and a coverage ILP |
| `connectivity.csv` | 1710 | Connectivity of the active sensors of the DDE, BRKGA and BRKGA-DM-RL solutions |

## Columns

### `dde_sensor_results.csv`

| Column | Meaning |
|---|---|
| `instance`, `n`, `layout`, `family`, `budget` | instance and its class |
| `runs` | number of runs (30) |
| `best`, `average`, `stdev` | best, mean and standard deviation of the final objective over the runs |
| `rel_sd_pct` | `100 · stdev / average` |
| `hits_best` | runs that reached `best` |
| `T` | time limit per run (s) |
| `avg_time`, `avg_ttb` | mean run time and mean time to reach the run's best value (s) |
| `ttb_frac_T` | `avg_ttb / T` |
| `ckpt_avg`, `ckpt_gain_pct` | mean objective at `T/5`, and the percentage gained from `T/5` to `T` |
| `active`, `budget_used_pct` | active sensors and budget used by the best solution |
| `wcov_pct`, `cov_pct`, `redund_pct` | weighted coverage, share of targets covered, share of targets covered two or more times (best solution, %) |
| `feasible` | best solution respects the budget |

### `HiGHS/highs_n<n>.csv`

| Column | Meaning |
|---|---|
| `status` | `Optimal` or `Time limit reached` |
| `objective`, `bound` | best solution found and upper bound |
| `gap_pct` | `100 · (bound − objective) / objective` as reported by HiGHS |
| `optimal` | `True` if optimality was proved |
| `time_s`, `nodes` | solve time (s) and branch-and-bound nodes |
| `selection` | selected sensors (0-based indices) |

### `highs_vs_dde.csv`

| Column | Meaning |
|---|---|
| `highs_optimal`, `highs_obj`, `highs_bound`, `highs_time` | HiGHS result |
| `dde_best`, `dde_avg`, `dde_T` | DDE best and mean over 30 runs, time limit |
| `best_gap_pct`, `avg_gap_pct` | gap of DDE to the HiGHS bound; equals the optimality gap when HiGHS proved optimality, otherwise an upper limit on it |
| `best_vs_highs_pct`, `avg_vs_highs_pct` | `100 · (DDE − highs_obj) / highs_obj`; positive = DDE better |
| `dde_hits_opt` | DDE best equals the proven optimum |
| `dde_above_bound` | sanity check; always `False` |

### `compare_BRKGA.csv`, `compare_DMRL.csv`

In both files the columns `brkga_*` hold the competitor: BRKGA in
`compare_BRKGA.csv`, BRKGA-DM-RL in `compare_DMRL.csv`.

| Column | Meaning |
|---|---|
| `ref` | reference value: the proven HiGHS optimum if available, otherwise the best value found by HiGHS, DDE or the competitor |
| `ref_is_opt` | `True` if `ref` is a proven optimum |
| `brkga_best`, `brkga_avg` | competitor's best and mean |
| `dde_best`, `dde_avg` | DDE's best and mean |
| `*_gap_best`, `*_gap_avg` | gaps to `ref` |

### `covilp.csv`

One row per geometry and budget (n = 50–500). Prefixes: `ilp` = exact
weighted-coverage maximisation (HiGHS), `cgreedy` = coverage greedy,
`ddeO` / `ddeI` = best DDE solution of family O / I.

| Suffix | Meaning |
|---|---|
| `_active` | active sensors |
| `_cov` | weighted coverage (% of total target importance) |
| `_red` | share of targets covered two or more times (%) |
| `_interf` | total interference `Σ I_ij` over active pairs |
| `ilp_status`, `ilp_time` | ILP solver status and time (s) |

### `connectivity.csv`

Connectivity of the active sensors in the communication graph (range R_c = 32).

| Column | Meaning |
|---|---|
| `method` | `DDE`, `BRKGA` or `DMRL` (BRKGA-DM-RL) |
| `active` | active sensors |
| `components` | connected components |
| `connected` | 1 if a single component |
| `largest_share` | fraction of active sensors in the largest component |

## Reproducing

```bash
python3 highs_vs_dde.py HiGHS dde_sensor_results.csv     # writes highs_vs_dde.csv
```
