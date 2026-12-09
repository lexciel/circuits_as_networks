"""Synthesized digital circuits as complex networks: every analysis in the project.

    python3 project_run.py                 # all five stages, in order
    python3 project_run.py survey core     # only the stages named
    python3 project_run.py --fresh core    # ignore cached results for the stages named

Stages (each writes a CSV into results/; per-circuit results are cached in results/cache/):
  survey       all 50 circuits: the wire graph's clustering C and path length L against the
               2001 paper's random-graph formulas and against a degree-preserving null model.
  core         12 circuits in depth: the clique graph against its own null model, and power-law
               fits (Clauset, Shalizi & Newman 2009) to the fanout and the wire-graph degree, with
               a fit test and comparisons against a cutoff and a lognormal.
  rq2          SERV only: Leiden communities on three graphs, scored against the designer's
               10 modules, at resolution 1 and across a sweep of resolutions.
  sensitivity  settings moved (clique cap, swaps); sampled vs exact path length; the fit test's power.
  compare      our numbers next to the numbers the 2001 paper reports.

Inputs: data/iscas89/*.bench (ISCAS'89 gate netlists), data/epfl/*.json.gz and data/serv/serv.json.gz
(Yosys JSON written by synth.sh).
Needs: pip3 install python-igraph powerlaw leidenalg scikit-learn numpy scipy
"""
import csv
import glob
import gzip
import json
import os
import random
import re
import sys
import warnings
import zlib
from collections import defaultdict
from itertools import combinations
from multiprocessing import Pool

import igraph as ig
import numpy as np
from scipy import special, stats

# ---------------------------------------------------------------------- settings
SEED = 4430
CAP = 50                         # nets touching more cells than this stay out of the clique graph
GLOBAL_PORTS = {"clk", "i_rst"}  # SERV's clock and reset, left out of every graph
SWAPS_PER_EDGE = 10              # null model: 10 x E edge swaps (Maslov & Sneppen 2002)
EXACT_L_MAX = 6000               # exact path length up to this many nodes ...
L_SOURCES = 400                  # ... above it, the average over 400 random start nodes
P_REJECT = 0.1                   # fit-test p below this rejects the power law (CSN 2009)
N_SETS = 500                     # synthetic data sets per fit test
N_SETS_MORE = 2000               # extra sets when p is not clearly below 0.1 (500 + 2000 = 2500)
P_CLEAR = 0.05                   # "clearly below 0.1"
MIN_TAIL = 50                    # fewer points than this above x_min: too few to judge
LEIDEN_SEEDS = 10
RESOLUTIONS = [0.05, 0.1, 0.2, 0.3, 0.5, 0.7, 1.0, 1.5, 2.0, 3.0, 5.0]
JOBS = 2                         # circuits processed in parallel

CORE = ["s27", "s1423", "serv", "adder", "i2c", "sin", "voter", "s35932", "s38584", "s38417",
        "multiplier", "mem_ctrl"]
PAPER_2001 = {"circuits": 51, "C_above_random": 25, "C_below_random": 26, "C_zero": 17,
              "mean_degree": 3.65, "gamma_large": 3.0, "cutoff_large": 100}

warnings.filterwarnings("ignore")   # powerlaw warns when a fit sits on a parameter bound


# ====================================================================== 1. reading netlists
# Both readers return the same four things:
#   cells      list of cell (gate or flip-flop) names
#   drivers    net -> the cell that drives it (absent when a primary input drives it)
#   sinks      net -> list of cells that read it, one entry per input pin
#   port_name  net -> name of the primary input that drives it

def inputs():
    """Every input file, by circuit name, and the family it belongs to."""
    found = {}
    for path in sorted(glob.glob("data/iscas89/*.bench")):
        found[os.path.basename(path)[:-len(".bench")]] = (path, "ISCAS'89")
    for path in sorted(glob.glob("data/epfl/*.json.gz")):
        found[os.path.basename(path)[:-len(".json.gz")]] = (path, "EPFL")
    found["serv"] = ("data/serv/serv.json.gz", "SERV")
    return found


def load_json(path):
    with (gzip.open(path, "rt") if path.endswith(".gz") else open(path)) as fh:
        d = json.load(fh)
    mod = next(m for m in d["modules"].values() if "top" in m["attributes"])
    cells = [n for n, c in mod["cells"].items() if c["type"] != "$scopeinfo"]
    drivers, sinks = {}, defaultdict(list)
    for cname in cells:
        c = mod["cells"][cname]
        for port, bits in c["connections"].items():
            out = c["port_directions"][port] == "output"
            for b in bits:
                if isinstance(b, str):          # a constant "0"/"1"/"x", not a wire
                    continue
                if out:
                    drivers[b] = cname
                else:
                    sinks[b].append(cname)
    port_name = {}
    for pname, p in mod["ports"].items():
        if p["direction"] == "input":
            for b in p["bits"]:
                if not isinstance(b, str):
                    port_name[b] = pname
    return cells, drivers, sinks, port_name


def load_bench(path):
    """ISCAS'89 format: INPUT(x), OUTPUT(x), and  y = GATE(a, b, ...), with DFF as a gate."""
    inputs_, cells = [], []
    drivers, sinks = {}, defaultdict(list)
    for line in open(path):
        line = line.split("#", 1)[0].strip()
        if not line:
            continue
        m = re.match(r"INPUT\((.+)\)$", line, re.I)
        if m:
            inputs_.append(m.group(1).strip())
            continue
        m = re.match(r"(\S+)\s*=\s*\w+\((.*)\)$", line)
        if m:
            out, args = m.group(1), [a.strip() for a in m.group(2).split(",") if a.strip()]
            cells.append(out)                   # a gate is named after the signal it drives
            drivers[out] = out
            for a in args:
                sinks[a].append(out)
    port_name = {x: x for x in inputs_}
    return cells, drivers, sinks, port_name


def load(path):
    return load_bench(path) if path.endswith(".bench") else load_json(path)


def module_of(cell_name):
    """The designer's module a flattened Yosys cell came from, read from its name:
    '$flatten\\alu.$abc$2341$...' -> 'alu'. Cells written directly in the top module -> '(top)'."""
    if not cell_name.startswith("$flatten"):
        return "(top)"
    path = cell_name[len("$flatten"):].split(".$", 1)[0]
    return path.replace("\\", "").strip(".").split(".")[0] or "(top)"


def kept_nets(drivers, sinks, port_name):
    """Every net, minus the global clock and reset. Sorted, because Python's set order for
    string names (ISCAS'89 nets) changes from run to run, and the order decides node numbers."""
    return sorted((b for b in set(sinks) | set(drivers) if port_name.get(b) not in GLOBAL_PORTS), key=str)


# ====================================================================== 2. measures
def clustering(g):
    """Watts-Strogatz clustering: the average over nodes of (links among neighbours) /
    (possible links among neighbours). Nodes with fewer than two neighbours count as 0."""
    return g.transitivity_avglocal_undirected(mode="zero")


def path_length(g, rng):
    """Mean shortest-path length inside the giant component."""
    gc = g.connected_components().giant()
    n = gc.vcount()
    if n <= EXACT_L_MAX:
        return gc.average_path_length(directed=False)
    src = rng.choice(n, size=L_SOURCES, replace=False).tolist()
    d = np.array(gc.distances(source=src), dtype=float)
    return d.sum() / (d.size - len(src))     # leave out each source's distance to itself


def random_graph_values(g):
    """The 2001 paper's random-graph formulas (its Eqs. 4 and 5): C = <k>/N, L = ln N / ln <k>."""
    n = g.vcount()
    k = 2 * g.ecount() / n
    return k / n, np.log(n) / np.log(k)


def rewired(pairs, n_nodes, swaps_per_edge=SWAPS_PER_EDGE):
    """Degree-preserving null model of a list of directed (a, b) pairs: repeatedly pick two pairs
    (a, b), (c, d) and swap their ends to (a, d), (c, b). Every a keeps its out-count, every b its
    in-count. Used on (driver, sink) pairs and on (cell, net) pairs."""
    h = ig.Graph(n=n_nodes, edges=pairs, directed=True)
    h.rewire(n=int(swaps_per_edge * h.ecount()))
    return h.get_edgelist()


def seeded(name, stage):
    """Random streams that depend only on the circuit and the stage, not on the order of the run."""
    key = zlib.crc32(f"{stage}:{name}".encode())
    random.seed(SEED + key)
    ig.set_random_number_generator(random)    # igraph's rewire draws from Python's random
    return np.random.default_rng([SEED, key])


# ====================================================================== 3. wire graph
def wire_pairs(cells, drivers, sinks, port_name):
    """(driver, sink) pairs: one link from each net's driver to each cell that reads it.
    A primary input becomes a node of its own. Returns the pairs and the number of nodes."""
    idx = {c: i for i, c in enumerate(cells)}
    n = len(cells)
    pairs, pi_nodes = set(), {}
    for b in kept_nets(drivers, sinks, port_name):
        if not sinks[b]:
            continue
        if b in drivers:
            d = idx[drivers[b]]
        else:
            d = pi_nodes.setdefault(b, n + len(pi_nodes))
        for s in sinks[b]:
            if d != idx[s]:                       # a cell feeding itself is not a link
                pairs.add((d, idx[s]))
    return sorted(pairs), n + len(pi_nodes)


def undirected(pairs, n_nodes):
    g = ig.Graph(n=n_nodes, edges=pairs)
    g.simplify()                                  # a->b and b->a become one link
    return g


def survey_part(name, family, path):
    rng = seeded(name, "survey")
    cells, drivers, sinks, port_name = load(path)
    pairs, n_nodes = wire_pairs(cells, drivers, sinks, port_name)
    g = undirected(pairs, n_nodes)
    C, L = clustering(g), path_length(g, rng)
    C_rand, L_rand = random_graph_values(g)
    reps = 10 if n_nodes < 5000 else 3
    shuffled = [undirected(rewired(pairs, n_nodes), n_nodes) for _ in range(reps)]
    Cs = [clustering(h) for h in shuffled]
    Ls = [path_length(h, rng) for h in shuffled]
    k = 2 * g.ecount() / n_nodes
    return {"design": name, "family": family, "cells": len(cells), "nodes": n_nodes,
            "edges": g.ecount(), "mean_degree": k, "max_degree": max(g.degree()),
            "giant_share": g.connected_components().giant().vcount() / n_nodes,
            "C": C, "C_random": C_rand, "C_null": float(np.mean(Cs)), "C_null_sd": float(np.std(Cs)),
            "L": L, "L_random": L_rand, "L_null": float(np.mean(Ls)), "null_reps": reps,
            "C_over_k": C / k, "L_ln_k": L * np.log(k)}     # the axes of the 2001 paper's Fig. 4


# ====================================================================== 4. clique graph
def clique_part(cells, drivers, sinks, port_name, rng, reps, cap=CAP, swaps_per_edge=SWAPS_PER_EDGE):
    """Every pair of cells on a net linked (nets of 2..cap cells). Null model: the cell-net
    membership list rewired, so every net keeps its size and every cell its number of nets."""
    idx = {c: i for i, c in enumerate(cells)}
    n = len(cells)
    member_pairs, net_id = [], 0
    for b in kept_nets(drivers, sinks, port_name):
        members = set(sinks[b])
        if b in drivers:
            members.add(drivers[b])
        if 2 <= len(members) <= cap:
            member_pairs += [(idx[c], n + net_id) for c in members]
            net_id += 1

    def expand(pairs):
        groups = defaultdict(list)
        for c, net in pairs:
            groups[net].append(c)
        g = ig.Graph(n=n, edges=[e for m in groups.values() for e in combinations(m, 2)])
        g.simplify()
        return g

    g = expand(member_pairs)
    C = clustering(g)
    C_rand, _ = random_graph_values(g)
    Cs = [clustering(expand(rewired(member_pairs, n + net_id, swaps_per_edge))) for _ in range(reps)]
    return {"nodes": n, "edges": g.ecount(), "C": C, "C_random": C_rand,
            "C_null": float(np.mean(Cs)), "C_null_sd": float(np.std(Cs))}


# ====================================================================== 5. distributions
def fit(data, xmin=None):
    """Clauset-Shalizi-Newman fit through the powerlaw package: for each candidate x_min, the
    maximum-likelihood alpha of a discrete power law on the data >= x_min; keep the x_min whose
    fit is closest to the data (smallest Kolmogorov-Smirnov distance D)."""
    import powerlaw
    return powerlaw.Fit(data, discrete=True, estimate_discrete=False, xmin=xmin,
                        parameter_ranges={"alpha": [1.0001, 30]}, verbose=False)


def sample_power_law(alpha, xmin, size, rng):
    """Exact discrete power-law draws: P(X >= k) = zeta(alpha, k) / zeta(alpha, xmin);
    draw u uniform in (0, 1) and return the largest k with P(X >= k) >= u."""
    k = np.arange(xmin, xmin + 200000, dtype=float)
    surv = special.zeta(alpha, k) / special.zeta(alpha, xmin)
    i = np.searchsorted(-surv, -rng.random(size), side="right") - 1
    return (xmin + np.clip(i, 0, len(k) - 1)).astype(int)


def count_worse(data, f, rng, sets):
    """How many of `sets` synthetic data sets fit their own power law worse than the real data.
    Each set: the same size as the data; a binomial share of it drawn from the fitted power law,
    the rest resampled from the real values below x_min; then refitted from scratch."""
    xmin, alpha, D = int(f.xmin), f.alpha, f.D
    body = data[data < xmin]
    n, p_tail = len(data), (data >= xmin).mean()
    worse = 0
    for _ in range(sets):
        nt = rng.binomial(n, p_tail)
        syn = np.concatenate([sample_power_law(alpha, xmin, nt, rng),
                              rng.choice(body, size=n - nt) if len(body) else np.empty(0, int)])
        worse += fit(syn).D >= D
    return worse


def fit_test_p(data, f, rng):
    """CSN fit test: p = share of synthetic sets that fit worse. 500 sets; 2,500 when p >= 0.05."""
    worse, sets = count_worse(data, f, rng, N_SETS), N_SETS
    if worse / sets >= P_CLEAR:
        worse, sets = worse + count_worse(data, f, rng, N_SETS_MORE), N_SETS + N_SETS_MORE
    return worse / sets, sets


def octave_slope(data, kmin=4):
    """The 2001 paper's way: histogram in octave bins [2^j, 2^(j+1)), divide by bin width, and
    fit a straight line to log P(k) against log k by least squares (bins from kmin up)."""
    data = data[data >= 1]
    edges = 2 ** np.arange(0, int(np.log2(data.max())) + 2)
    counts, _ = np.histogram(data, bins=edges)
    dens = counts / (len(data) * np.diff(edges))
    mids = np.sqrt(edges[:-1] * (edges[1:] - 1).clip(min=edges[:-1]))   # geometric bin centre
    use = (edges[:-1] >= kmin) & (counts > 0)
    if use.sum() < 3:
        return None, int(use.sum())
    slope = np.polyfit(np.log10(mids[use]), np.log10(dens[use]), 1)[0]
    return -slope, int(use.sum())


def xmin_profile(data, xmins=(2, 3, 4, 5, 6, 8, 10, 15, 20, 30)):
    """alpha when x_min is fixed instead of chosen: shows how the exponent depends on where the
    tail is taken to start."""
    out = []
    for x in xmins:
        n_tail = int((data >= x).sum())
        if n_tail < MIN_TAIL:
            break
        f = fit(data, xmin=x)
        out.append({"xmin": x, "alpha": f.power_law.alpha, "D": f.power_law.D, "tail": n_tail})
    return out


def tail_part(data, rng):
    """Fit, test, compare. The comparisons are likelihood ratios R (negative: the alternative
    fits better) with a p-value for whether the sign of R can be trusted (Vuong 1989)."""
    row = {"count": len(data), "max": int(data.max()), "mean": float(data.mean())}
    g_oct, bins = octave_slope(data)
    row.update({"gamma_octave": g_oct, "octave_bins": bins})
    if len(np.unique(data)) <= 3:
        row["reading"] = "no tail to fit"
        return row, []
    f = fit(data)
    n_tail = int((data >= f.xmin).sum())
    row.update({"xmin": int(f.xmin), "alpha": f.alpha, "alpha_se": f.power_law.standard_err,   # (alpha-1)/sqrt(n)
                "D": f.D, "tail": n_tail})
    if n_tail < MIN_TAIL:
        row["reading"] = "tail too small to judge"
        return row, xmin_profile(data)
    row["p_fit"], row["sets"] = fit_test_p(data, f, rng)
    for alt, key, nested in (("truncated_power_law", "cutoff", True), ("lognormal", "lognormal", False)):
        R, p = f.distribution_compare("power_law", alt, nested=nested)
        row[f"R_{key}"], row[f"p_{key}"] = R, p
    row["cutoff_rate"] = f.truncated_power_law.Lambda         # exp(-rate * k): 1/rate ~ cutoff
    better = [k for k in ("cutoff", "lognormal") if row[f"R_{k}"] < 0 and row[f"p_{k}"] < P_REJECT]
    if row["p_fit"] >= P_REJECT and not better:
        row["reading"] = "power law not rejected"
    elif better:
        row["reading"] = "power law rejected; " + " and ".join(better) + " fits better"
    else:
        row["reading"] = "power law rejected; no alternative clearly better"
    return row, xmin_profile(data)


def core_part(name, family, path):
    rng = seeded(name, "core")
    cells, drivers, sinks, port_name = load(path)
    reps = 10 if len(cells) < 5000 else 3
    clique = clique_part(cells, drivers, sinks, port_name, rng, reps)
    pairs, n_nodes = wire_pairs(cells, drivers, sinks, port_name)
    degree = np.array(undirected(pairs, n_nodes).degree())
    fanout = np.array([len(sinks[b]) for b in kept_nets(drivers, sinks, port_name) if len(sinks[b]) >= 1])
    out = {"design": name, "family": family, "clique": clique, "fits": [], "profiles": []}
    for what, data in (("fanout", fanout), ("degree", degree[degree >= 1])):
        row, prof = tail_part(data, rng)
        out["fits"].append({"design": name, "quantity": what, **row})
        out["profiles"] += [{"design": name, "quantity": what, **p} for p in prof]
        np.save(f"results/cache/data_{what}_{name}.npy", data)     # for the figures
    return out


# ====================================================================== 6. RQ2: modules
def rq2_graphs(cells, drivers, sinks, port_name):
    """Three graphs on the cells only (no primary-input nodes): clique (nets of 2..CAP cells),
    weighted clique (every net; each pair on a net gets 1/(size-1), summed over nets), wire."""
    idx = {c: i for i, c in enumerate(cells)}
    n = len(cells)
    clique, weighted, wire = set(), defaultdict(float), set()
    for b in kept_nets(drivers, sinks, port_name):
        members = set(sinks[b])
        if b in drivers:
            members.add(drivers[b])
            d = idx[drivers[b]]
            wire.update((min(d, idx[s]), max(d, idx[s])) for s in sinks[b] if idx[s] != d)
        if len(members) < 2:
            continue
        ids = sorted(idx[c] for c in members)
        for e in combinations(ids, 2):
            weighted[e] += 1 / (len(ids) - 1)
            if len(ids) <= CAP:
                clique.add(e)
    gw = ig.Graph(n=n, edges=list(weighted))
    gw.es["weight"] = list(weighted.values())
    return {"clique": (ig.Graph(n=n, edges=sorted(clique)), None),
            "weighted clique": (gw, "weight"),
            "wire": (ig.Graph(n=n, edges=sorted(wire)), None)}


def best_match_f1(t, m):
    """For each module, the community that overlaps it best, scored by F1
    (harmonic mean of the share of the module it covers and the share of it that is the module)."""
    out = {}
    for mod in sorted(set(t)):
        inside = m[t == mod]
        best = 0.0
        for c in np.unique(inside):
            overlap = (inside == c).sum()
            rec, prec = overlap / len(inside), overlap / (m == c).sum()
            best = max(best, 2 * rec * prec / (rec + prec))
        out[mod] = (len(inside), best)
    return out


def leiden_runs(g, w, mask, t, resolution):
    """Leiden (Traag et al. 2019) maximising modularity with a resolution parameter
    (RB configuration model), LEIDEN_SEEDS seeds, each scored against the modules."""
    import leidenalg as la
    from sklearn.metrics import adjusted_mutual_info_score as ami, adjusted_rand_score as ari, \
        normalized_mutual_info_score as nmi
    runs = []
    for seed in range(LEIDEN_SEEDS):
        part = la.find_partition(g, la.RBConfigurationVertexPartition, weights=w,
                                 resolution_parameter=resolution, seed=seed, n_iterations=10)
        full = np.array(part.membership)
        m = full[mask]
        runs.append({"quality": part.quality(), "full": full, "m": m, "AMI": ami(t, m), "NMI": nmi(t, m),
                     "ARI": ari(t, m), "communities": len(np.unique(m))})
    return runs


def rq2_part(name, family, path):
    from sklearn.metrics import normalized_mutual_info_score as nmi
    rng = seeded(name, "rq2")
    cells, drivers, sinks, port_name = load(path)
    labels = np.array([module_of(c) for c in cells])
    mask = labels != "(top)"                        # cells written in the top module: not scored
    t = labels[mask]
    rows, f1_rows, sweep = [], [], []
    for gname, (g, wkey) in rq2_graphs(cells, drivers, sinks, port_name).items():
        w = g.es[wkey] if wkey else None
        for res in RESOLUTIONS:
            runs = leiden_runs(g, w, mask, t, res)
            sweep.append({"design": name, "graph": gname, "resolution": res,
                          **{k: float(np.mean([r[k] for r in runs])) for k in ("AMI", "NMI", "ARI", "communities")},
                          "AMI_sd": float(np.std([r["AMI"] for r in runs]))})
            if res != 1.0:
                continue
            top = max(runs, key=lambda r: r["quality"])                # the highest-quality run
            best = top["m"]
            codes = {x: i for i, x in enumerate(dict.fromkeys(labels))}
            rows.append({"design": name, "graph": gname, "cells_scored": int(mask.sum()),
                         "modules": len(set(t)), "edges": g.ecount(),
                         **{k: float(np.mean([r[k] for r in runs])) for k in ("AMI", "NMI", "ARI", "communities")},
                         "NMI_shuffled": float(np.mean([nmi(rng.permutation(t), best) for _ in range(200)])),
                         "Q_modules": g.modularity([codes[x] for x in labels], weights=w),
                         "Q_found": g.modularity(top["full"].tolist(), weights=w)})
            for mod, (size, f1) in best_match_f1(t, best).items():
                f1_rows.append({"design": name, "graph": gname, "module": mod, "cells": int(size), "F1": f1})
    return {"design": name, "rows": rows, "f1": f1_rows, "sweep": sweep}


# ====================================================================== 7. sensitivity
SENS_DESIGNS = ["s1423", "serv", "adder", "i2c", "sin", "voter"]


def sensitivity_part(name, family, path):
    """Rerun two measurements with the setting moved: the clique cap, and the number of swaps."""
    rng = seeded(name, "sensitivity")
    cells, drivers, sinks, port_name = load(path)
    rows = []
    for cap in (10, 20, 50, 100, 10 ** 9):
        c = clique_part(cells, drivers, sinks, port_name, rng, reps=5, cap=cap)
        rows.append({"design": name, "setting": "clique cap", "value": cap if cap < 10 ** 9 else "none",
                     "ratio": c["C"] / c["C_null"], "C": c["C"], "C_null": c["C_null"]})
    pairs, n_nodes = wire_pairs(cells, drivers, sinks, port_name)
    C = clustering(undirected(pairs, n_nodes))
    for s in (0.1, 0.5, 1, 2, 10, 50):
        Cs = [clustering(undirected(rewired(pairs, n_nodes, s), n_nodes)) for _ in range(5)]
        rows.append({"design": name, "setting": "swaps per edge (wire)", "value": s,
                     "ratio": C / np.mean(Cs) if np.mean(Cs) > 0 else None, "C": C, "C_null": float(np.mean(Cs))})
    return {"design": name, "rows": rows}


PATH_CHECK = ["voter", "s13207", "s15850", "arbiter", "div", "square", "sqrt", "s35932", "multiplier",
              "s38584", "log2", "s38417"]     # sampled in the survey, small enough to also do exactly
POWER_SOURCE = "s38417"                       # its fanout: rejected decisively with all 23,737 nets
POWER_SIZES = [50, 120, 200, 650]             # near the tails of the three fanouts that pass the test
POWER_REPS, POWER_SETS = 50, 100


def path_check_part(name, family, path):
    """The survey's sampled path length against the exact one. Same seed and stage as the survey,
    so the sample uses the same 400 start nodes as the value reported in survey.csv."""
    rng = seeded(name, "survey")
    cells, drivers, sinks, port_name = load(path)
    g = undirected(*wire_pairs(cells, drivers, sinks, port_name))
    sampled = path_length(g, rng)
    exact = g.connected_components().giant().average_path_length(directed=False)
    return {"design": name, "nodes": g.vcount(), "L_sampled": sampled, "L_exact": exact,
            "relative_error": (sampled - exact) / exact}


def power_part(name, family, path):
    """How often the fit test rejects a distribution known not to be a power law when it sees only
    n points: POWER_REPS random samples of n fanouts from POWER_SOURCE, each tested with POWER_SETS sets."""
    n = int(name[1:])                         # name is "n120" and so on
    rng = seeded(name, "power")
    cells, drivers, sinks, port_name = load(path)
    data = np.array([len(sinks[b]) for b in kept_nets(drivers, sinks, port_name) if len(sinks[b]) >= 1])
    rejected, unfittable, tails = 0, 0, []
    for _ in range(POWER_REPS):
        x = rng.choice(data, size=n, replace=False)
        f = fit(x)
        if not np.isfinite(f.xmin):           # too few distinct values to fit at all: cannot be rejected
            unfittable += 1
            continue
        tails.append(int((x >= f.xmin).sum()))
        rejected += count_worse(x, f, rng, POWER_SETS) / POWER_SETS < P_REJECT
    return {"design": name, "source": POWER_SOURCE, "sample_size": n, "mean_tail": float(np.mean(tails)),
            "samples": POWER_REPS, "unfittable": unfittable, "rejected": int(rejected),
            "share_rejected": rejected / POWER_REPS}


# ====================================================================== 8. side by side with 2001
def compare(survey):
    def block(rows):
        ratio = [r["C"] / r["C_random"] for r in rows]
        big = [r for r in rows if r["C"] > 0]
        rho = stats.spearmanr([r["nodes"] for r in big], [r["C"] / r["C_random"] for r in big])[0]
        return {"circuits": len(rows),
                "C_above_random": sum(x > 1 for x in ratio),
                "C_below_random": sum(x < 1 for x in ratio),
                "C_zero": sum(r["C"] == 0 for r in rows),
                "mean_degree": float(np.mean([r["mean_degree"] for r in rows])),
                "L_over_random_median": float(np.median([r["L"] / r["L_random"] for r in rows])),
                "L_over_random_max": float(np.max([r["L"] / r["L_random"] for r in rows])),
                "spearman_size_vs_C_ratio": float(rho)}
    iscas = [r for r in survey if r["family"] == "ISCAS'89"]
    other = [r for r in survey if r["family"] != "ISCAS'89"]
    ours_i, ours_o = block(iscas), block(other)
    rows = []
    for key in ours_i:
        rows.append({"measure": key, "paper_2001": PAPER_2001.get(key, ""),
                     "ISCAS89": ours_i[key], "EPFL_and_SERV": ours_o[key]})
    return rows


# ====================================================================== running
def cached(stage, name, func, family, path, fresh):
    os.makedirs(f"results/cache/{stage}", exist_ok=True)
    fn = f"results/cache/{stage}/{name}.json"
    if os.path.exists(fn) and not fresh:
        return json.load(open(fn))
    out = func(name, family, path)
    json.dump(out, open(fn, "w"), default=float)
    print(f"  {stage:<12} {name}", flush=True)
    return out


def run_stage(stage, func, names, fresh):
    found = inputs()
    names = sorted(names, key=lambda n: -os.path.getsize(found[n][0]))   # biggest first
    jobs = [(stage, n, func, found[n][1], found[n][0], fresh) for n in names]
    with Pool(JOBS) as pool:
        out = pool.starmap(cached, jobs)
    return sorted(out, key=lambda r: names.index(r["design"]))[::-1]      # smallest first


def write_csv(path, rows):
    keys = list(dict.fromkeys(k for row in rows for k in row))
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=keys)
        w.writeheader()
        w.writerows(rows)
    print(f"wrote {path} ({len(rows)} rows)")


def show(rows, cols, title):
    """Print a table: cols is a list of (header, key or function, format)."""
    print(f"\n{title}")
    print("  ".join(f"{h:>{max(len(h), 8)}}" for h, _, _ in cols))
    for r in rows:
        cells = []
        for h, key, fm in cols:
            v = key(r) if callable(key) else r.get(key)
            cells.append(f"{'' if v is None else format(v, fm):>{max(len(h), 8)}}")
        print("  ".join(cells))


if __name__ == "__main__":
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    fresh = "--fresh" in sys.argv
    stages = args or ["survey", "core", "rq2", "sensitivity", "compare"]
    os.makedirs("results/cache", exist_ok=True)
    everything = list(inputs())

    if "survey" in stages or "compare" in stages:
        survey = run_stage("survey", survey_part, everything, fresh and "survey" in stages)
        write_csv("results/survey.csv", survey)
        show(survey, [("design", "design", ""), ("family", "family", ""), ("nodes", "nodes", ",d"),
                      ("<k>", "mean_degree", ".2f"), ("C", "C", ".4f"),
                      ("C/rand", lambda r: r["C"] / r["C_random"], ".1f"),
                      ("C/null", lambda r: r["C"] / r["C_null"] if r["C_null"] > 0 else None, ".1f"),
                      ("L", "L", ".2f"), ("L/rand", lambda r: r["L"] / r["L_random"], ".2f"),
                      ("L/null", lambda r: r["L"] / r["L_null"], ".2f")],
             "Survey: wire graph against the random-graph formulas and the degree-preserving null model")

    if "core" in stages:
        core = run_stage("core", core_part, CORE, fresh)
        write_csv("results/clique.csv", [{"design": r["design"], **r["clique"]} for r in core])
        fits = [f for r in core for f in r["fits"]]
        write_csv("results/fits.csv", fits)
        write_csv("results/xmin_profile.csv", [p for r in core for p in r["profiles"]])
        show([{"design": r["design"], **r["clique"]} for r in core],
             [("design", "design", ""), ("nodes", "nodes", ",d"), ("edges", "edges", ",d"), ("C", "C", ".4f"),
              ("C/rand", lambda r: r["C"] / r["C_random"], ".0f"), ("C/null", lambda r: r["C"] / r["C_null"], ".2f")],
             "Clique graph: clustering against the random formula and the net-level null model")
        for q in ("fanout", "degree"):
            show([f for f in fits if f["quantity"] == q],
                 [("design", "design", ""), ("count", "count", ",d"), ("max", "max", "d"),
                  ("xmin", "xmin", "d"), ("alpha", "alpha", ".2f"), ("tail", "tail", ",d"),
                  ("p", "p_fit", ".3f"), ("sets", "sets", "d"), ("R cut", "R_cutoff", ".2f"),
                  ("p cut", "p_cutoff", ".2f"), ("R LN", "R_lognormal", ".2f"), ("p LN", "p_lognormal", ".2f"),
                  ("γ oct", "gamma_octave", ".2f"), ("reading", "reading", "")],
                 f"Power-law fits: {q}")

    if "rq2" in stages:
        rq2 = run_stage("rq2", rq2_part, ["serv"], fresh)
        write_csv("results/rq2.csv", [x for r in rq2 for x in r["rows"]])
        write_csv("results/rq2_modules.csv", [x for r in rq2 for x in r["f1"]])
        write_csv("results/rq2_sweep.csv", [x for r in rq2 for x in r["sweep"]])
        show([x for r in rq2 for x in r["rows"]],
             [("graph", "graph", ""), ("found", "communities", ".1f"), ("AMI", "AMI", ".3f"), ("NMI", "NMI", ".3f"),
              ("ARI", "ARI", ".3f"), ("NMI shuffled", "NMI_shuffled", ".3f"), ("Q modules", "Q_modules", ".3f"),
              ("Q found", "Q_found", ".3f")], "RQ2: Leiden at resolution 1 against SERV's modules")

    if "sensitivity" in stages:
        sens = run_stage("sensitivity", sensitivity_part, SENS_DESIGNS, fresh)
        rows = [x for r in sens for x in r["rows"]]
        write_csv("results/sensitivity.csv", rows)
        show(rows, [("design", "design", ""), ("setting", "setting", ""), ("value", lambda r: str(r["value"]), ""),
                    ("C/null", "ratio", ".2f")], "Sensitivity")
        paths = run_stage("paths", path_check_part, PATH_CHECK, fresh)
        write_csv("results/path_check.csv", paths)
        show(paths, [("design", "design", ""), ("nodes", "nodes", ",d"), ("L sampled", "L_sampled", ".3f"),
                     ("L exact", "L_exact", ".3f"), ("error", lambda r: 100 * r["relative_error"], "+.2f")],
             "Sampled path length (400 start nodes) against exact, in %")
        source = inputs()[POWER_SOURCE][0]
        with Pool(JOBS) as pool:
            power = pool.starmap(cached, [("power", f"n{n}", power_part, "check", source, fresh)
                                          for n in sorted(POWER_SIZES, reverse=True)])
        power = sorted(power, key=lambda r: r["sample_size"])
        write_csv("results/power_check.csv", power)
        show(power, [("points", "sample_size", "d"), ("mean tail", "mean_tail", ".0f"),
                     ("unfittable", "unfittable", "d"), ("rejected", "rejected", "d"), ("of", "samples", "d")],
             f"How often the fit test rejects {POWER_SOURCE}'s fanout (not a power law) from a small sample")

    if "compare" in stages:
        rows = compare(survey)
        write_csv("results/compare_2001.csv", rows)
        show(rows, [("measure", "measure", ""), ("2001 paper", lambda r: str(r["paper_2001"]), ""),
                    ("ISCAS'89 (ours)", "ISCAS89", ".3g"), ("EPFL + SERV (ours)", "EPFL_and_SERV", ".3g")],
             "Side by side with the 2001 paper (wire graph)")
