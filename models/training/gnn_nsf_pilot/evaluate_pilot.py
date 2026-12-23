#!/usr/bin/env python3
"""Compare matched-budget tabular NSF and graph-conditioned NSF pilot fits."""
import argparse
import csv
import importlib.util
import json
from pathlib import Path

import numpy as np
import torch


def load_module(path, name):
    spec = importlib.util.spec_from_file_location(name, Path(path).resolve())
    if spec is None or spec.loader is None:
        raise SystemExit(f"cannot load Python file: {path}")
    module = importlib.util.module_from_spec(spec); spec.loader.exec_module(module)
    return module


def read_scaler(folder, name, n):
    a = np.fromfile(Path(folder) / f"{name}.bin", dtype="<f4")
    if len(a) != n:
        raise SystemExit(f"bad {name}.bin in {folder}: found {len(a)}, expected {n}")
    return a


def load_tabular(folder, NSF, device):
    folder = Path(folder)
    lines = (folder / "member0" / "manifest.txt").read_text().splitlines()
    meta = {}
    rows = []
    for line in lines:
        parts = line.split()
        if not parts:
            continue
        if parts[0].startswith("flow"):
            rows.append((parts[0], int(parts[1]), int(parts[2])))
        elif len(parts) == 2:
            meta[parts[0]] = parts[1]
    net = NSF(int(meta["NINPUT"]), int(meta["D"]), int(meta["NFLOW"]), int(meta["WIDTH"]),
              int(meta["DEPTH"]), int(meta["K"]), float(meta["BOUND"])).to(device)
    f = open(folder / "member0" / "weights.bin", "rb")
    with torch.no_grad():
        for name, nout, nin in rows:
            if not name.startswith("flow"):
                raise SystemExit(f"bad layer name in manifest: {name}")
            bits = name.split("_"); fi = int(bits[0][4:]); flow = net.layers[fi]
            if bits[1].startswith("body"):
                linear = flow.body[int(bits[1][4:])]
            else:
                linear = flow.head
            w = np.fromfile(f, dtype="<f4", count=nout * nin).reshape(nout, nin)
            b = np.fromfile(f, dtype="<f4", count=nout)
            if w.shape != tuple(linear.weight.shape) or b.shape != tuple(linear.bias.shape):
                raise SystemExit(f"weight shape mismatch for {name}: {w.shape}, expected {tuple(linear.weight.shape)}")
            linear.weight.copy_(torch.from_numpy(w.copy()).to(device)); linear.bias.copy_(torch.from_numpy(b.copy()).to(device))
    if f.read(1):
        f.close()
        raise SystemExit("unexpected trailing bytes in tabular NSF weights.bin")
    f.close()
    net.eval()
    scale = {name: read_scaler(folder, name, net.layers[0].body[0].in_features - len(net.layers[0].passive))
             for name in ("x_mean", "x_sd")}
    scale["z_mean"] = read_scaler(folder, "z_mean", int(meta["D"]))
    scale["z_sd"] = read_scaler(folder, "z_sd", int(meta["D"]))
    return net, scale


def load_hybrid(folder, HybridNSF, NSF, device):
    state = torch.load(Path(folder) / "model.pt", map_location=device, weights_only=False)
    cfg = state["config"]
    net = HybridNSF(NSF, 70, 7, cfg["nflows"], cfg["width"], cfg["depth"], cfg["bins"], cfg["bound"],
                    cfg["hidden"], cfg["embedding"], cfg["gnn_layers"]).to(device)
    net.load_state_dict(state["state_dict"]); net.eval()
    scale = {name: np.asarray(state[name], dtype=np.float32) for name in ("x_mean", "x_sd", "z_mean", "z_sd")}
    return net, scale


def sample_flow(flow, condition, draws):
    b = len(condition); cond = condition.repeat_interleave(draws, dim=0)
    z = torch.randn((b * draws, 7), device=condition.device)
    with torch.no_grad():
        for layer in flow.layers:
            z, _ = layer.apply(z, cond, inverse=False)
    return z.reshape(b, draws, 7)


def settle(draws, tips, lower, upper):
    out = draws.copy()
    finite = np.isfinite(out).all(axis=1)
    inside = finite & ((out >= lower).all(axis=1)) & ((out <= upper).all(axis=1))
    lo_k = np.log(max(int(tips) - 1, 1))
    near = inside & (out[:, 6] < lo_k) & (out[:, 6] >= lo_k - 1.0)
    out[near, 6] = 2 * lo_k - out[near, 6]
    ok = inside & (out[:, 6] >= lo_k) & (out[:, 6] <= upper[6])
    return out, ok


def constrained_draws_batch(flow, condition, z_mean, z_sd, extant, n_draws, lower, upper):
    # Match BDR's lognormal-prior support handling. Generate candidates in batches,
    # then discard outside the 8-SD prior box and mirror K near extant - 1.
    n = len(condition)
    kept = [[] for _ in range(n)]
    counts = np.zeros(n, dtype=np.int32)
    candidate_count = n_draws
    for _ in range(10):
        active = np.flatnonzero(counts < n_draws)
        if not len(active):
            break
        with torch.no_grad():
            raw = sample_flow(flow, condition[active], candidate_count).cpu().numpy()
        raw = raw * z_sd[None, None, :] + z_mean[None, None, :]
        accepted_total = 0
        for row, i in enumerate(active):
            adjusted, ok = settle(raw[row], int(extant[i]), lower, upper)
            valid = adjusted[ok]
            accepted_total += len(valid)
            need = n_draws - counts[i]
            if need > 0 and len(valid):
                take = valid[:need]
                kept[i].append(take)
                counts[i] += len(take)
        if np.all(counts >= n_draws):
            return [np.concatenate(parts, axis=0)[:n_draws] for parts in kept]
        acceptance = max(accepted_total / (len(active) * candidate_count), 0.01)
        remaining = int(np.max(n_draws - counts[active]))
        candidate_count = min(max(int(np.ceil(1.2 * remaining / acceptance)), 100), 100 * n_draws)
    missing = int(np.min(counts))
    raise RuntimeError(f"only obtained at least {missing} valid posterior draws per network; requested {n_draws}")

def score_model(kind, model, scale, data, graph_data, test_extant, draw_count, batch_size, device, lower, upper):
    n_all, nin, dim, n_pool = data["dims"]
    Xmm, Zmm = data["X"], data["Z"]
    n_test = n_all - n_pool
    nll, coverage = [], np.zeros(dim, dtype=np.float64)
    rank_counts = np.zeros((dim, 10), dtype=np.int64)
    median_bias = np.zeros(dim, dtype=np.float64)
    for start in range(0, n_test, batch_size):
        local = np.arange(start, min(start + batch_size, n_test), dtype=np.int64)
        global_ids = local + n_pool
        xraw = np.asarray(Xmm[global_ids]).copy()
        zraw = np.asarray(Zmm[global_ids]).copy()
        x = torch.from_numpy(((xraw - scale["x_mean"]) / scale["x_sd"]).astype(np.float32)).to(device)
        z = torch.from_numpy(((zraw - scale["z_mean"]) / scale["z_sd"]).astype(np.float32)).to(device)
        if kind == "hybrid":
            graph = graph_data.batch(global_ids, device)
            condition = model.condition(x, graph)
            flow = model.flow
        else:
            condition = x
            flow = model
        with torch.no_grad():
            logp = flow.log_prob(condition, z).cpu().numpy() - float(np.log(scale["z_sd"]).sum())
        nll.extend((-logp).tolist())
        samples_batch = constrained_draws_batch(flow, condition, scale["z_mean"], scale["z_sd"],
                                                   test_extant[local], draw_count, lower, upper)
        for i, samples in enumerate(samples_batch):
            truth = zraw[i]
            qlo, qhi = np.quantile(samples, [0.05, 0.95], axis=0)
            coverage += ((truth >= qlo) & (truth <= qhi))
            median_bias += np.median(samples, axis=0) - truth
            ranks = (samples < truth[None, :]).sum(axis=0)
            bins = np.minimum((ranks * 10) // (draw_count + 1), 9)
            for j in range(dim):
                rank_counts[j, int(bins[j])] += 1
    return {"n_test": n_test, "mean_nll_natural_z": float(np.mean(nll)),
            "se_nll_natural_z": float(np.std(nll, ddof=1) / np.sqrt(n_test)),
            "_nll_by_network": nll,
            "coverage_90_by_parameter": (coverage / n_test).tolist(),
            "median_bias_by_parameter": (median_bias / n_test).tolist(),
            "rank_histogram_10_bins": rank_counts.tolist(), "posterior_draws_per_network": draw_count}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data", required=True); ap.add_argument("--tabular", required=True); ap.add_argument("--hybrid", required=True)
    ap.add_argument("--nsf-trainer", default=str(Path(__file__).resolve().parent.parent / "nsf_v1" / "train_nsf.py"))
    ap.add_argument("--out", required=True); ap.add_argument("--draws", type=int, default=200)
    ap.add_argument("--batch-size", type=int, default=16); ap.add_argument("--threads", type=int, default=4); ap.add_argument("--seed", type=int, default=20261223)
    args = ap.parse_args(); torch.set_num_threads(args.threads); device = torch.device("cpu")
    data_dir = Path(args.data); dims = [int(x) for x in (data_dir / "dims.txt").read_text().split()]
    n_all, nin, dim, n_pool = dims
    if nin != 70 or dim != 7: raise SystemExit(f"unexpected data dims: {dims}")
    data = {"dims": dims, "X": np.memmap(data_dir / "X.bin", dtype="<f4", mode="r", shape=(n_all, nin)),
            "Z": np.memmap(data_dir / "Z.bin", dtype="<f4", mode="r", shape=(n_all, dim))}
    meta = list(csv.DictReader(open(data_dir / "meta.tsv", newline=""), delimiter="\t"))
    test_extant = np.asarray([int(float(row["extant"])) for row in meta[n_pool:n_all]], dtype=np.int32)
    if len(test_extant) != n_all - n_pool: raise SystemExit("test metadata length does not match dims.txt")
    graph_data = load_module(Path(__file__).with_name("train_hybrid_nsf.py"), "bdr_hybrid_train")
    nsf_mod = load_module(args.nsf_trainer, "bdr_nsf_train")
    tabular, tab_scale = load_tabular(args.tabular, nsf_mod.NSF, device)
    hybrid, hybrid_scale = load_hybrid(args.hybrid, graph_data.HybridNSF, nsf_mod.NSF, device)
    prior_l = np.asarray([0.1, 1, 0.01, 0.01, 0.001, 0.001, 10], dtype=np.float64)
    prior_u = np.asarray([100, 1000, 10, 100, 10, 10, 1000], dtype=np.float64)
    prior_mean = np.log(np.sqrt(prior_l * prior_u)); prior_sd = np.log(prior_u / prior_l) / 3.92
    lower, upper = prior_mean - 8 * prior_sd, prior_mean + 8 * prior_sd
    graph_data_store = graph_data.GraphArrays(data_dir, n_all)
    torch.manual_seed(args.seed)
    tab_metrics = score_model("tabular", tabular, tab_scale, data, graph_data_store, test_extant,
                              args.draws, args.batch_size, device, lower, upper)
    torch.manual_seed(args.seed)
    hybrid_metrics = score_model("hybrid", hybrid, hybrid_scale, data, graph_data_store, test_extant,
                                 args.draws, args.batch_size, device, lower, upper)
    tab_nll = np.asarray(tab_metrics.pop("_nll_by_network"), dtype=np.float64)
    hybrid_nll = np.asarray(hybrid_metrics.pop("_nll_by_network"), dtype=np.float64)
    paired = hybrid_nll - tab_nll
    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    diff_file = Path(args.out).with_name(Path(args.out).stem + "_nll.csv")
    np.savetxt(diff_file, np.column_stack((np.arange(1, len(tab_nll) + 1), tab_nll, hybrid_nll)),
               delimiter=",", header="network,tabular_nll_natural_z,hybrid_nll_natural_z", comments="", fmt=["%d", "%.9g", "%.9g"])
    diff = float(paired.mean())
    result = {"comparison": "matched 100k train rows; fresh held-out simulations; lower NLL is better",
              "tabular_nsf": tab_metrics, "hybrid_gnn_nsf": hybrid_metrics,
              "paired_hybrid_minus_tabular_nll": {"mean": diff, "se": float(paired.std(ddof=1) / np.sqrt(len(paired)))},
              "per_network_nll_file": str(diff_file),
              "note": "The separate score_production_nsf.R script evaluates the current 40M-trained production NSF on these same test networks."}
    Path(args.out).write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result, indent=2), flush=True)


if __name__ == "__main__":
    main()
