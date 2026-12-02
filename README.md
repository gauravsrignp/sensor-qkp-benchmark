# Sensor-Derived QKP Benchmark

This repository contains a generator, an evaluator and an LP writer for **sensor-activation instances of the Quadratic Knapsack Problem (QKP)**, together with the 630 instances used in the accompanying paper.

> *Energy-Constrained Sensor Activation Under Coverage Overlap and Radio Interference: A Discrete Differential Evolution Approach*, under submission.

The optimisation model is the classical QKP:

```
max  sum_i q_i x_i + sum_{i<j} q_ij x_i x_j
s.t. sum_i w_i x_i <= W,   x_i in {0,1}
```

Unlike classical random QKP instances, every coefficient here is computed from a simulated monitoring field with targets, sensors and radios.

---

## Requirements

- Python >= 3.8
- NumPy

```bash
pip install numpy
```

## Getting the instances

The 630 instances are provided as compressed archives in the
[Releases](../../releases) section of this repository:

- `qkp_instances.tar.gz` (standard QKP format, 630 files)
- `edgelist_instances.tar.gz` (edge-list format, 210 files)

Extract them into `sensor_qkp_instances/`:

```bash
tar xzf qkp_instances.tar.gz -C sensor_qkp_instances
tar xzf edgelist_instances.tar.gz -C sensor_qkp_instances
```

The metadata files (`sensor_qkp_instances/meta/`) and the instance summary
are included in the repository. The archived files are the reference
version of the benchmark; regenerating them (below) with a different NumPy
version may give slightly different instances.

## Quick start

Regenerate the full benchmark (630 instances):

```bash
python sensor_qkp_gen.py generate --sizes 50 100 200 300 500 1000 2000
```

> 
Generation is deterministic: the same parameters and base seed give identical files.

---

## The model behind the coefficients

| Element | Meaning | Default |
|---|---|---|
| Field | square of side `L = sqrt(100 n)` (constant site density) | — |
| Targets | `M = 4n` points, uniform | — |
| Target importance | `v_t` in {1..5}, higher near hotspots (one per 5000 units², σ = 10) | — |
| Candidate sites | layout **U**: uniform; layout **C**: clustered (one centre per 1000 units², Gaussian spread σ = 10, clipped to the field) | — |
| Sensor types | three types with sensing radii 8, 12, 16 (equal probability) | — |
| Coverage | disc model: target t is covered by sensor i if it lies within radius `r_i` | — |
| Cost `w_i` | `round(10 + 0.25 r_i² u_i)`, `u_i ~ U(0.9, 1.1)` | — |
| Budget `W` | 5, 10 or 20 % of the total cost | `--budgets 5 10 20` |
| Linear value `q_i` | total importance of targets covered by sensor i | — |
| Overlap `O_ij` | total importance of targets covered by both i and j | — |
| Interference `I_ij` | `round(2 · max(0, 1 − d_ij / R_I))`, `R_I = 2 R_c = 64`, so I_ij ∈ {2, 1, 0} | — |

### Interaction families

| Family | Pairwise term | Sign | Interpretation |
|---|---|---|---|
| **S** | `round(0.5 · κ_ij · O_ij)`, κ = 1 (different types), 0.5 (same type) | ≥ 0 | fusion gain on jointly observed targets |
| **O** | `−O_ij` | ≤ 0 | redundant coverage |
| **I** | `−O_ij − I_ij` | ≤ 0 | redundant coverage + radio contention |

All three families share the same geometry, linear values, costs and budgets.

### Instance set

7 sizes (n = 50, 100, 200, 300, 500, 1000, 2000) × 2 layouts (U, C)
× 3 families (S, O, I) × 3 budgets (5, 10, 20 %) × 5 geometries
= **630 instances**.

---

## Output

```
sensor_qkp_instances/
├── qkp/                    630 files, standard QKP format (one per budget)
├── edgelist/               210 files, edge-list format (all three budgets)
├── meta/                    70 JSON files, one per geometry
└── instances_summary.csv   one row per instance with its characteristics
```

### Naming

```
SN-<layout>-n<n>-<k>_<family>_b<budget>
e.g.  SN-C-n500-03_I_b10
```

`<layout>` ∈ {U, C}, `<k>` = geometry index 01–05,
`<family>` ∈ {S, O, I}, `<budget>` ∈ {5, 10, 20}.

### Standard QKP format (`qkp/`)

The format of Billionnet and Soutif, readable by most QKP codes:

```
<name>
<n>
q_1 q_2 ... q_n                 linear values
q_12 q_13 ... q_1n              upper triangle, row i holds q_ij for j > i
q_23 ... q_2n
...
q_(n-1)n
                                (blank line)
0
<W>                             capacity
w_1 w_2 ... w_n                 weights
```

### Edge-list format (`edgelist/`)

The QKBP format of Hochbaum et al.; 0-based indices, only nonzero terms:

```
<n> <m> int
i i q_i                         linear value of sensor i
i j q_ij                        each pair once, i < j
...
w_0 w_1 ... w_(n-1)             weights
W_5 W_10 W_20                   the three budgets
```

### Metadata (`meta/*.json`)

Everything needed to evaluate coverage: generator version, seed, all parameters, sensor positions, types, radii, costs, linear values, target positions and importances, hotspots and cluster centres.

---

## Evaluating a solution

```bash
python sensor_qkp_gen.py evaluate \
    --meta sensor_qkp_instances/meta/SN-U-n200-01.json \
    --family I --budget-pct 10 --solution my_solution.txt
```

The solution file may contain:

- a list of selected sensor indices (0-based; add `--one-based` for 1-based),
- a 0/1 vector of length n, or
- a solver solution file with `x<i> <value>` lines (Gurobi `.sol`, HiGHS raw
  output) or CPLEX XML `.sol`.

Output (add `--json` for machine-readable output):

| Field | Meaning |
|---|---|
| `objective` | QKP objective value |
| `feasible`, `weight_used`, `budget`, `budget_used_pct` | budget check |
| `active_sensors` | number of selected sensors |
| `covered_targets_pct` | share of targets covered at least once |
| `weighted_coverage`, `weighted_coverage_pct` | covered importance |
| `redundant_targets_pct` | share of targets covered two or more times |
| `mean_cover_degree_of_covered` | average number of sensors per covered target |

The evaluator rebuilds all coefficients from the stored geometry and stops if they do not match the metadata, so results do not depend on the random number generator.

---

## Writing an exact MILP model

```bash
python sensor_qkp_gen.py lp \
    --meta sensor_qkp_instances/meta/SN-U-n200-01.json \
    --family O --budget-pct 5 --out SN-U-n200-01_O_b5.lp
```

This writes a standard linearisation in CPLEX LP format, readable by CPLEX, Gurobi and HiGHS:

- `q_ij > 0`: `y_ij <= x_i`, `y_ij <= x_j`
- `q_ij < 0`: `y_ij >= x_i + x_j − 1`
- `0 <= y_ij <= 1`, `x` binary

---

## Command reference

```
python sensor_qkp_gen.py generate [--out DIR] [--sizes N ...] [--layouts U C]
                                  [--families S O I] [--instances K]
                                  [--budgets P ...] [--formats qkp edgelist]
                                  [--base-seed SEED]
python sensor_qkp_gen.py evaluate --meta FILE --family {S,O,I}
                                  --budget-pct P --solution FILE
                                  [--one-based] [--json]
python sensor_qkp_gen.py lp       --meta FILE --family {S,O,I}
                                  --budget-pct P [--out FILE]
```

Run `python sensor_qkp_gen.py <command> -h` for details.

---

