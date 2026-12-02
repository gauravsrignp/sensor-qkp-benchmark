#!/usr/bin/env python3
"""
sensor_qkp_gen.py  --  Generator of sensor-selection instances for the
Quadratic Knapsack Problem (QKP), plus a solution evaluator and an LP writer
for exact solvers.

Model (identical to the classical QKP, Gallo et al. 1980):
    max  sum_i q_i x_i + sum_{i<j} q_ij x_i x_j
    s.t. sum_i w_i x_i <= W,   x_i in {0,1}

Coefficients are derived from a simulated sensing field (see the
accompanying document for the full description):
    q_i   = total importance of the targets inside sensor i's disc
    q_ij  = family S (synergy):  round(alpha * kappa_ij * O_ij)  >= 0
            family O (overlap):  -O_ij                           <= 0
            family I (overlap+interference): -O_ij - I_ij               <= 0
            where O_ij = total importance of targets covered by both i and j
                  I_ij = round(gamma * max(0, 1 - d_ij / R_I)), d_ij = distance
                         between sensors i and j, R_I = interference range
    w_i   = energy cost, increasing with sensing radius
    W     = a fixed percentage of sum_i w_i

Sub-commands
    generate   create the instance set (both file formats + metadata)
    evaluate   evaluate a solution: objective, feasibility, coverage metrics
    lp         write a linearised MILP (.lp) for CPLEX / Gurobi / HiGHS

Requires: Python >= 3.8 and NumPy.  Run  python sensor_qkp_gen.py -h
"""

import argparse
import csv
import json
import os
import re
import sys
import time

import numpy as np

GENERATOR_VERSION = "2.0"

# --------------------------------------------------------------------------
# Default parameters (all recorded in each instance's metadata file)
# --------------------------------------------------------------------------
DEFAULTS = {
    "base_seed": 20261025,
    "area_per_sensor": 100.0,       # field side L = sqrt(n * area_per_sensor)
    "targets_per_sensor": 4,        # M = targets_per_sensor * n
    "radii": [8.0, 12.0, 16.0],     # sensing radius of the three sensor types
    "type_probs": [1/3, 1/3, 1/3],  # probability of each type
    "cost_base": 10.0,              # w_i = round(cost_base + cost_coef*r^2*U)
    "cost_coef": 0.25,
    "cost_noise": 0.10,             # U ~ Uniform(1-noise, 1+noise)
    "hotspot_area": 5000.0,         # one hotspot per this many area units
    "hotspot_sigma": 10.0,          # spatial spread of a hotspot
    "value_max": 5,                 # target importance in {1,...,value_max}
    "cluster_area": 1000.0,         # clustered layout: one cluster per area
    "cluster_sigma": 10.0,          # std. dev. of sensor positions in cluster
    "alpha": 0.5,                   # synergy scale (family S)
    "kappa_same": 0.5,              # compatibility, same sensor type
    "kappa_diff": 1.0,              # compatibility, different sensor types
    "budget_pcts": [5, 10, 20],     # W as % of total weight
    "comm_range": 32.0,             # radio range R_c = 2 * max sensing radius
    "interf_factor": 2.0,           # interference range R_I = factor * R_c
    "gamma": 2.0,                   # interference penalty scale (family I)
}

LAYOUTS = {"U": 0, "C": 1}          # uniform / clustered candidate sites
FAMILIES = ("S", "O", "I")          # synergy (>=0) / overlap (<=0) /
                                    # overlap + radio interference (<=0)


def round_half_up(x):
    """Deterministic rounding (0.5 -> 1), unlike numpy's round-half-even."""
    return np.floor(np.asarray(x, dtype=float) + 0.5).astype(np.int64)


# --------------------------------------------------------------------------
# Geometry
# --------------------------------------------------------------------------
def build_geometry(n, layout, k, p):
    """Return a dict with every random quantity of one instance."""
    seq = np.random.SeedSequence([p["base_seed"], n, LAYOUTS[layout], k])
    rng = np.random.Generator(np.random.PCG64(seq))

    L = float(np.sqrt(n * p["area_per_sensor"]))
    M = int(p["targets_per_sensor"] * n)

    # Targets and importance (hotspot model)
    targets = rng.uniform(0.0, L, size=(M, 2))
    H = max(2, int(round(L * L / p["hotspot_area"])))
    hotspots = rng.uniform(0.0, L, size=(H, 2))
    d2 = ((targets[:, None, :] - hotspots[None, :, :]) ** 2).sum(axis=2)
    intensity = np.exp(-d2 / (2.0 * p["hotspot_sigma"] ** 2)).max(axis=1)
    values = 1 + round_half_up((p["value_max"] - 1) * intensity)

    # Candidate sensor sites
    if layout == "U":
        sensors = rng.uniform(0.0, L, size=(n, 2))
        centres = np.zeros((0, 2))
    else:
        C = max(3, int(round(L * L / p["cluster_area"])))
        centres = rng.uniform(0.0, L, size=(C, 2))
        lab = rng.integers(0, C, size=n)
        sensors = centres[lab] + rng.normal(0.0, p["cluster_sigma"], size=(n, 2))
        sensors = np.clip(sensors, 0.0, L)

    # Sensor types, radii and energy costs
    types = rng.choice(len(p["radii"]), size=n, p=np.array(p["type_probs"]))
    radii = np.array(p["radii"])[types]
    noise = rng.uniform(1.0 - p["cost_noise"], 1.0 + p["cost_noise"], size=n)
    weights = round_half_up(p["cost_base"] + p["cost_coef"] * radii ** 2 * noise)

    return {"L": L, "M": M, "targets": targets, "values": values,
            "hotspots": hotspots, "centres": centres, "sensors": sensors,
            "types": types, "radii": radii, "weights": weights}


def coverage_matrix(sensors, radii, targets, chunk=512):
    """Boolean n x M matrix: A[i,t] = target t lies in sensor i's disc."""
    n, M = len(sensors), len(targets)
    A = np.zeros((n, M), dtype=bool)
    for s in range(0, n, chunk):
        e = min(n, s + chunk)
        d2 = ((sensors[s:e, None, :] - targets[None, :, :]) ** 2).sum(axis=2)
        A[s:e] = d2 <= (radii[s:e, None] ** 2)
    return A


def coefficients(geo, p):
    """Linear values q, overlap matrix O, and pair matrices for S and O."""
    A = coverage_matrix(geo["sensors"], geo["radii"], geo["targets"])
    v = geo["values"].astype(float)
    q = (A * v).sum(axis=1).astype(np.int64)
    Af = A.astype(float)
    O = np.rint((Af * v) @ Af.T).astype(np.int64)      # exact integers
    np.fill_diagonal(O, 0)
    t = geo["types"]
    kappa = np.where(t[:, None] == t[None, :], p["kappa_same"], p["kappa_diff"])
    QS = round_half_up(p["alpha"] * kappa * O)
    QO = -O
    # Radio interference between simultaneously active nodes (protocol model):
    # pairs closer than R_I contend for the channel; penalty decays linearly
    # with distance and vanishes at R_I.
    xy = geo["sensors"]
    D = np.sqrt(((xy[:, None, :] - xy[None, :, :]) ** 2).sum(axis=2))
    RI = p["interf_factor"] * p["comm_range"]
    I = round_half_up(p["gamma"] * np.clip(1.0 - D / RI, 0.0, None))
    np.fill_diagonal(I, 0)
    QI = QO - I
    return A, q, O, {"S": QS, "O": QO, "I": QI}


# --------------------------------------------------------------------------
# Writers
# --------------------------------------------------------------------------
def write_standard_qkp(path, name, q, Q, w, W):
    """Billionnet-Soutif QKP format: name, n, linear profits, upper triangle
    (row i holds q_i,j for j>i), blank line, 0, capacity, weights."""
    n = len(q)
    with open(path, "w", newline="\n") as f:
        f.write(f"{name}\n{n}\n")
        f.write(" ".join(map(str, q.tolist())) + "\n")
        for i in range(n - 1):
            f.write(" ".join(map(str, Q[i, i + 1:].tolist())) + "\n")
        f.write("\n0\n")
        f.write(f"{int(W)}\n")
        f.write(" ".join(map(str, w.tolist())) + "\n")


def write_edgelist(path, q, Q, w, budgets):
    """QKBP format (Hochbaum et al. 2025): 'n m int', then m lines 'i j u'
    with 0-based ids (singleton utility as 'i i q_i', each pair once),
    then one line of weights and one line of budgets."""
    n = len(q)
    iu, ju = np.triu_indices(n, k=1)
    vals = Q[iu, ju]
    nz = vals != 0
    iu, ju, vals = iu[nz], ju[nz], vals[nz]
    lin = np.nonzero(q != 0)[0]
    m = len(lin) + len(vals)
    with open(path, "w", newline="\n") as f:
        f.write(f"{n} {m} int\n")
        for i in lin:
            f.write(f"{i} {i} {q[i]}\n")
        f.write("".join(f"{a} {b} {c}\n" for a, b, c in
                        zip(iu.tolist(), ju.tolist(), vals.tolist())))
        f.write(" ".join(map(str, w.tolist())) + "\n")
        f.write(" ".join(map(str, budgets)) + "\n")


# --------------------------------------------------------------------------
# generate
# --------------------------------------------------------------------------
def instance_id(layout, n, k):
    return f"SN-{layout}-n{n}-{k:02d}"


def cmd_generate(a):
    p = dict(DEFAULTS)
    p["base_seed"] = a.base_seed
    p["budget_pcts"] = a.budgets
    os.makedirs(a.out, exist_ok=True)
    for sub in ("qkp", "edgelist", "meta"):
        os.makedirs(os.path.join(a.out, sub), exist_ok=True)

    rows = []
    t0 = time.time()
    for n in a.sizes:
        for layout in a.layouts:
            for k in range(1, a.instances + 1):
                iid = instance_id(layout, n, k)
                geo = build_geometry(n, layout, k, p)
                A, q, O, Qf = coefficients(geo, p)
                w = geo["weights"]
                total_w = int(w.sum())
                budgets = [int(total_w * b // 100) for b in p["budget_pcts"]]
                covered_any = A.any(axis=0)
                n_pairs = n * (n - 1) // 2

                for fam in a.families:
                    Q = Qf[fam]
                    if "edgelist" in a.formats:
                        write_edgelist(os.path.join(a.out, "edgelist",
                                                    f"{iid}_{fam}.txt"),
                                       q, Q, w, budgets)
                    if "qkp" in a.formats:
                        for pct, W in zip(p["budget_pcts"], budgets):
                            name = f"{iid}_{fam}_b{pct}"
                            write_standard_qkp(os.path.join(a.out, "qkp",
                                                            name + ".txt"),
                                               name, q, Q, w, W)
                    tri = Q[np.triu_indices(n, k=1)]
                    nzq = tri[tri != 0]
                    for pct, W in zip(p["budget_pcts"], budgets):
                        rows.append({
                            "instance": f"{iid}_{fam}_b{pct}",
                            "geometry": iid, "family": fam, "layout": layout,
                            "n": n, "targets": geo["M"],
                            "field_side": round(geo["L"], 3),
                            "nonzero_pairs": int(len(nzq)),
                            "pair_density_pct": round(100 * len(nzq) / n_pairs, 3),
                            "mean_neighbours": round(2 * len(nzq) / n, 2),
                            "q_lin_min": int(q.min()), "q_lin_mean": round(float(q.mean()), 2),
                            "q_lin_max": int(q.max()),
                            "q_pair_min": int(nzq.min()) if len(nzq) else 0,
                            "q_pair_max": int(nzq.max()) if len(nzq) else 0,
                            "w_min": int(w.min()), "w_max": int(w.max()),
                            "w_total": total_w, "budget_pct": pct, "W": W,
                            "targets_coverable_pct": round(100 * covered_any.mean(), 2),
                        })

                meta = {
                    "id": iid, "generator_version": GENERATOR_VERSION,
                    "numpy_version": np.__version__,
                    "seed_entropy": [p["base_seed"], n, LAYOUTS[layout], k],
                    "params": p, "n": n, "layout": layout, "index": k,
                    "field_side": geo["L"], "num_targets": geo["M"],
                    "budget_pcts": p["budget_pcts"], "budgets": budgets,
                    "total_weight": total_w,
                    "sensors_xy": geo["sensors"].round(6).tolist(),
                    "sensor_type": geo["types"].tolist(),
                    "sensor_radius": geo["radii"].tolist(),
                    "weights": w.tolist(),
                    "q_linear": q.tolist(),
                    "targets_xy": geo["targets"].round(6).tolist(),
                    "target_value": geo["values"].tolist(),
                    "hotspots_xy": geo["hotspots"].round(6).tolist(),
                    "cluster_centres_xy": geo["centres"].round(6).tolist(),
                }
                with open(os.path.join(a.out, "meta", iid + ".json"), "w") as f:
                    json.dump(meta, f)
                print(f"[{time.time() - t0:7.1f}s] {iid}", flush=True)

    with open(os.path.join(a.out, "instances_summary.csv"), "w", newline="") as f:
        wr = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        wr.writeheader()
        wr.writerows(rows)
    print(f"Done: {len(rows)} instances in {a.out}  ({time.time() - t0:.1f}s)")


# --------------------------------------------------------------------------
# evaluate
# --------------------------------------------------------------------------
def load_meta_and_rebuild(meta_path):
    """Rebuild coverage and coefficients from the stored geometry, so the
    evaluation never depends on the random generator."""
    with open(meta_path) as f:
        meta = json.load(f)
    p = meta["params"]
    geo = {"sensors": np.array(meta["sensors_xy"]),
           "radii": np.array(meta["sensor_radius"]),
           "targets": np.array(meta["targets_xy"]),
           "values": np.array(meta["target_value"], dtype=np.int64),
           "types": np.array(meta["sensor_type"]),
           "weights": np.array(meta["weights"], dtype=np.int64)}
    A, q, O, Qf = coefficients(geo, p)
    if not np.array_equal(q, np.array(meta["q_linear"])):
        sys.exit("Error: recomputed linear values differ from metadata.")
    return meta, geo, A, q, Qf


def read_solution(path, n, one_based):
    with open(path) as f:
        text = f.read()
    # Solver solution files:
    #   Gurobi .sol / HiGHS raw / CPLEX 'display' output: lines "x12 1"
    #   CPLEX .sol (XML): <variable name="x12" index=".." value="1"/>
    pairs = re.findall(r"(?m)^\s*x(\d+)\s+([-+0-9.eE]+)", text)
    if not pairs:
        pairs = re.findall(r'name="x(\d+)"[^>]*?value="([-+0-9.eE]+)"', text)
    if pairs:
        x = np.zeros(n, dtype=bool)
        for i, val in pairs:
            if int(i) >= n:
                sys.exit("Error: variable index out of range.")
            x[int(i)] = float(val) > 0.5
        return x
    toks = text.replace(",", " ").split()
    try:
        nums = [int(float(t)) for t in toks]
    except ValueError:
        sys.exit("Error: unrecognised solution file. Use sensor indices, a 0/1 "
                 "vector, or 'x<i> <value>' lines (HiGHS: raw format).")
    if len(nums) == n and set(nums) <= {0, 1}:
        x = np.array(nums, dtype=bool)                  # 0/1 vector
    else:
        idx = np.array(nums, dtype=int) - (1 if one_based else 0)
        if idx.size and (idx.min() < 0 or idx.max() >= n):
            sys.exit("Error: sensor index out of range (check --one-based).")
        x = np.zeros(n, dtype=bool)
        x[idx] = True
    return x


def evaluate(x, q, Q, w, W, A, v):
    S = np.nonzero(x)[0]
    obj = int(q[S].sum() + np.triu(Q[np.ix_(S, S)], k=1).sum())
    weight = int(w[S].sum())
    cnt = A[S].sum(axis=0)                     # sensors covering each target
    vtot = int(v.sum())
    return {
        "active_sensors": int(len(S)),
        "objective": obj,
        "weight_used": weight, "budget": int(W),
        "budget_used_pct": round(100 * weight / W, 2),
        "feasible": weight <= W,
        "covered_targets_pct": round(100 * float((cnt >= 1).mean()), 2),
        "weighted_coverage": int(v[cnt >= 1].sum()),
        "weighted_coverage_pct": round(100 * v[cnt >= 1].sum() / vtot, 2),
        "redundant_targets_pct": round(100 * float((cnt >= 2).mean()), 2),
        "mean_cover_degree_of_covered": round(float(cnt[cnt >= 1].mean()), 3) if (cnt >= 1).any() else 0.0,
    }


def cmd_evaluate(a):
    meta, geo, A, q, Qf = load_meta_and_rebuild(a.meta)
    n = meta["n"]
    if a.budget_pct not in meta["budget_pcts"]:
        sys.exit(f"Error: budget_pct must be one of {meta['budget_pcts']}")
    W = meta["budgets"][meta["budget_pcts"].index(a.budget_pct)]
    x = read_solution(a.solution, n, a.one_based)
    res = evaluate(x, q, Qf[a.family], geo["weights"], W, A, geo["values"])
    res = {"instance": f"{meta['id']}_{a.family}_b{a.budget_pct}", **res}
    if a.json:
        print(json.dumps(res))
    else:
        for k_, v_ in res.items():
            print(f"{k_:32s} {v_}")


# --------------------------------------------------------------------------
# lp  (linearised exact model)
# --------------------------------------------------------------------------
def write_lp(path, q, Q, w, W, name):
    """max sum q_i x_i + sum q_ij y_ij with
       q_ij > 0 : y_ij <= x_i, y_ij <= x_j
       q_ij < 0 : y_ij >= x_i + x_j - 1
       0 <= y_ij <= 1, x binary.  Exact for binary x."""
    n = len(q)
    iu, ju = np.triu_indices(n, k=1)
    vals = Q[iu, ju]
    nz = vals != 0
    iu, ju, vals = iu[nz].tolist(), ju[nz].tolist(), vals[nz].tolist()

    def terms(pairs):
        out, line = [], []
        for c, var in pairs:
            line.append(f"{'+' if c >= 0 else '-'} {abs(c)} {var}")
            if len(line) == 8:
                out.append(" ".join(line)); line = []
        if line:
            out.append(" ".join(line))
        return "\n ".join(out) if out else "0 x0"

    obj = [(int(q[i]), f"x{i}") for i in range(n) if q[i] != 0]
    obj += [(int(c), f"y{i}_{j}") for i, j, c in zip(iu, ju, vals)]
    with open(path, "w", newline="\n") as f:
        f.write(f"\\ {name}: linearised QKP (sensor_qkp_gen.py)\n")
        f.write("Maximize\n obj: " + terms(obj) + "\n")
        f.write("Subject To\n cap: " +
                terms([(int(w[i]), f"x{i}") for i in range(n)]) + f" <= {int(W)}\n")
        for i, j, c in zip(iu, ju, vals):
            if c > 0:
                f.write(f" a{i}_{j}: y{i}_{j} - x{i} <= 0\n")
                f.write(f" b{i}_{j}: y{i}_{j} - x{j} <= 0\n")
            else:
                f.write(f" c{i}_{j}: y{i}_{j} - x{i} - x{j} >= -1\n")
        f.write("Bounds\n")
        for i, j in zip(iu, ju):
            f.write(f" 0 <= y{i}_{j} <= 1\n")
        f.write("Binaries\n")
        for s in range(0, n, 10):
            f.write(" " + " ".join(f"x{i}" for i in range(s, min(n, s + 10))) + "\n")
        f.write("End\n")


def cmd_lp(a):
    meta, geo, A, q, Qf = load_meta_and_rebuild(a.meta)
    if a.budget_pct not in meta["budget_pcts"]:
        sys.exit(f"Error: budget_pct must be one of {meta['budget_pcts']}")
    W = meta["budgets"][meta["budget_pcts"].index(a.budget_pct)]
    name = f"{meta['id']}_{a.family}_b{a.budget_pct}"
    out = a.out or name + ".lp"
    write_lp(out, q, Qf[a.family], geo["weights"], W, name)
    print(f"Wrote {out}")


# --------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    sp = ap.add_subparsers(dest="cmd", required=True)

    g = sp.add_parser("generate", help="create the instance set")
    g.add_argument("--out", default="sensor_qkp_instances")
    g.add_argument("--sizes", type=int, nargs="+",
                   default=[50, 100, 200, 300, 500, 1000, 2000])
    g.add_argument("--layouts", nargs="+", choices=list(LAYOUTS), default=["U", "C"])
    g.add_argument("--families", nargs="+", choices=FAMILIES, default=list(FAMILIES),
                   help="S synergy, O overlap, I overlap + interference")
    g.add_argument("--instances", type=int, default=5, help="instances per class")
    g.add_argument("--budgets", type=int, nargs="+", default=DEFAULTS["budget_pcts"],
                   help="budget percentages of total weight")
    g.add_argument("--formats", nargs="+", choices=["qkp", "edgelist"],
                   default=["qkp", "edgelist"])
    g.add_argument("--base-seed", type=int, default=DEFAULTS["base_seed"])
    g.set_defaults(func=cmd_generate)

    e = sp.add_parser("evaluate", help="evaluate a solution")
    e.add_argument("--meta", required=True, help="meta/<id>.json")
    e.add_argument("--family", required=True, choices=FAMILIES)
    e.add_argument("--budget-pct", type=int, required=True)
    e.add_argument("--solution", required=True,
                   help="selected sensor indices, a 0/1 vector of length n, or a solver solution file (x<i> <value> lines)")
    e.add_argument("--one-based", action="store_true",
                   help="indices in the solution file start at 1")
    e.add_argument("--json", action="store_true")
    e.set_defaults(func=cmd_evaluate)

    l = sp.add_parser("lp", help="write linearised MILP for an exact solver")
    l.add_argument("--meta", required=True)
    l.add_argument("--family", required=True, choices=FAMILIES)
    l.add_argument("--budget-pct", type=int, required=True)
    l.add_argument("--out")
    l.set_defaults(func=cmd_lp)

    a = ap.parse_args()
    a.func(a)


if __name__ == "__main__":
    main()
