#!/usr/bin/env python3
"""Train a graph-encoder + NSF pilot model on BDR graph binary files.

The spline flow is imported from the merged BDR models/training/nsf_v1/train_nsf.py.
This is a research pilot only; it does not export a package model or change BDR's
base-R inference implementation.
"""
import argparse
import copy
import importlib.util
import json
import math
import os
import time
from pathlib import Path

import numpy as np
import torch
import torch.nn as nn
import torch.nn.functional as F


def load_nsf_class(path):
    path = Path(path).resolve()
    spec = importlib.util.spec_from_file_location("bdr_pilot_train_nsf", path)
    if spec is None or spec.loader is None:
        raise SystemExit(f"cannot load the existing NSF trainer: {path}")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module.NSF


class GraphArrays:
    def __init__(self, folder, n_all):
        folder = Path(folder)
        dims = [int(x) for x in (folder / "graph_dims.txt").read_text().split()]
        if len(dims) != 5:
            raise SystemExit(f"bad graph_dims.txt: {dims}")
        n_graph, self.node_dim, self.edge_dim, n_nodes, n_edges = dims
        if n_graph != n_all or self.node_dim != 10 or self.edge_dim != 2:
            raise SystemExit(f"unexpected graph dimensions: {dims}; expected {n_all} graphs, 10 node fields and 2 edge fields")
        self.n_all = n_all
        self.nodes = np.memmap(folder / "nodes.f32", dtype="<f4", mode="r", shape=(n_nodes, self.node_dim))
        self.edges = np.memmap(folder / "edges.i32", dtype="<i4", mode="r", shape=(n_edges, 2))
        self.edge_attr = np.memmap(folder / "edge_attr.f32", dtype="<f4", mode="r", shape=(n_edges, self.edge_dim))
        self.node_ptr = np.fromfile(folder / "node_ptr.i32", dtype="<i4", count=n_all + 1)
        self.edge_ptr = np.fromfile(folder / "edge_ptr.i32", dtype="<i4", count=n_all + 1)
        if len(self.node_ptr) != n_all + 1 or len(self.edge_ptr) != n_all + 1:
            raise SystemExit("graph pointer file length does not match dims.txt")

    def batch(self, ids, device):
        node_parts, edge_parts, attr_parts, graph_parts = [], [], [], []
        node_offset = 0
        for local_id, graph_id in enumerate(ids):
            na, nb = int(self.node_ptr[graph_id]), int(self.node_ptr[graph_id + 1])
            ea, eb = int(self.edge_ptr[graph_id]), int(self.edge_ptr[graph_id + 1])
            node_parts.append(np.asarray(self.nodes[na:nb]))
            if eb > ea:
                edge_parts.append(np.asarray(self.edges[ea:eb], dtype=np.int64) - na + node_offset)
                attr_parts.append(np.asarray(self.edge_attr[ea:eb]))
            graph_parts.append(np.full(nb - na, local_id, dtype=np.int64))
            node_offset += nb - na
        nodes = np.concatenate(node_parts, axis=0).copy()
        graph_id = np.concatenate(graph_parts)
        if edge_parts:
            edge_pairs = np.concatenate(edge_parts, axis=0)
            edge_attr = np.concatenate(attr_parts, axis=0).copy()
            edge_index = edge_pairs.T.copy()
        else:
            edge_index = np.empty((2, 0), dtype=np.int64)
            edge_attr = np.empty((0, self.edge_dim), dtype=np.float32)
        return (torch.from_numpy(nodes).to(device), torch.from_numpy(edge_index).to(device),
                torch.from_numpy(edge_attr).to(device), torch.from_numpy(graph_id).to(device))


class GraphEncoder(nn.Module):
    def __init__(self, node_dim=10, edge_dim=2, hidden=64, embedding=64, layers=2):
        super().__init__()
        self.node_in = nn.Sequential(nn.Linear(node_dim, hidden), nn.SiLU(), nn.LayerNorm(hidden))
        self.in_messages = nn.ModuleList(nn.Sequential(nn.Linear(hidden + edge_dim, hidden), nn.SiLU(), nn.Linear(hidden, hidden)) for _ in range(layers))
        self.out_messages = nn.ModuleList(nn.Sequential(nn.Linear(hidden + edge_dim, hidden), nn.SiLU(), nn.Linear(hidden, hidden)) for _ in range(layers))
        self.updates = nn.ModuleList(nn.Sequential(nn.Linear(3 * hidden, hidden), nn.SiLU(), nn.Linear(hidden, hidden)) for _ in range(layers))
        self.norms = nn.ModuleList(nn.LayerNorm(hidden) for _ in range(layers))
        self.pool = nn.Sequential(nn.Linear(hidden, hidden), nn.SiLU(), nn.Linear(hidden, embedding))
        self.embedding_dim = embedding

    def forward(self, nodes, edge_index, edge_attr, graph_id, n_graphs):
        h = self.node_in(nodes)
        if edge_index.shape[1]:
            src, dst = edge_index[0], edge_index[1]
            for in_net, out_net, update, norm in zip(self.in_messages, self.out_messages, self.updates, self.norms):
                in_msg = in_net(torch.cat((h[src], edge_attr), dim=1))
                out_msg = out_net(torch.cat((h[dst], edge_attr), dim=1))
                agg_in = h.new_zeros(h.shape).index_add(0, dst, in_msg)
                agg_out = h.new_zeros(h.shape).index_add(0, src, out_msg)
                deg_in = torch.bincount(dst, minlength=len(h)).to(h.dtype).clamp_min(1).unsqueeze(1)
                deg_out = torch.bincount(src, minlength=len(h)).to(h.dtype).clamp_min(1).unsqueeze(1)
                h = norm(h + update(torch.cat((h, agg_in / deg_in, agg_out / deg_out), dim=1)))
        pooled = h.new_zeros((n_graphs, h.shape[1])).index_add(0, graph_id, h)
        counts = torch.bincount(graph_id, minlength=n_graphs).to(h.dtype).clamp_min(1).unsqueeze(1)
        return self.pool(pooled / counts)


class HybridNSF(nn.Module):
    def __init__(self, nsf_class, nin, dim, nflows, width, depth, bins, bound, hidden, embedding, gnn_layers):
        super().__init__()
        self.encoder = GraphEncoder(hidden=hidden, embedding=embedding, layers=gnn_layers)
        self.flow = nsf_class(nin + embedding, dim, nflows, width, depth, bins, bound)

    def condition(self, x, graph):
        nodes, edge_index, edge_attr, graph_id = graph
        g = self.encoder(nodes, edge_index, edge_attr, graph_id, len(x))
        return torch.cat((x, g), dim=1)

    def log_prob(self, x, graph, z):
        return self.flow.log_prob(self.condition(x, graph), z)


def column_stats(arr):
    a = np.asarray(arr, dtype=np.float64)
    mean = a.mean(axis=0)
    sd = a.std(axis=0)
    sd[sd < 1e-6] = 1.0
    return mean.astype("<f4"), sd.astype("<f4")


def eval_loss(model, graph_data, X, Z, ids, device, batch_size, graph_offset=0):
    model.eval()
    losses = []
    with torch.no_grad():
        for start in range(0, len(ids), batch_size):
            ix = ids[start:start + batch_size]
            graph = graph_data.batch(ix + graph_offset, device)
            xb = torch.from_numpy(np.asarray(X[ix]).copy()).to(device)
            zb = torch.from_numpy(np.asarray(Z[ix]).copy()).to(device)
            losses.append((-model.log_prob(xb, graph, zb)).cpu().numpy())
    return float(np.concatenate(losses).mean())


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--nsf-trainer", default=str(Path(__file__).resolve().parent.parent / "nsf_v1" / "train_nsf.py"))
    ap.add_argument("--ntrain", type=int, required=True)
    ap.add_argument("--epochs", type=int, default=40)
    ap.add_argument("--patience", type=int, default=10)
    ap.add_argument("--batch-size", type=int, default=128)
    ap.add_argument("--max-val", type=int, default=10000)
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--lr", type=float, default=8e-4)
    ap.add_argument("--width", type=int, default=128)
    ap.add_argument("--depth", type=int, default=2)
    ap.add_argument("--nflows", type=int, default=6)
    ap.add_argument("--bins", type=int, default=8)
    ap.add_argument("--bound", type=float, default=5.0)
    ap.add_argument("--hidden", type=int, default=64)
    ap.add_argument("--embedding", type=int, default=64)
    ap.add_argument("--gnn-layers", type=int, default=2)
    ap.add_argument("--max-minutes", type=float, default=1380)
    ap.add_argument("--resume", action="store_true")
    args = ap.parse_args()

    torch.set_num_threads(args.threads)
    device = torch.device("cpu")
    data = Path(args.data)
    dims = [int(x) for x in (data / "dims.txt").read_text().split()]
    if len(dims) != 4:
        raise SystemExit(f"bad dims.txt: {dims}")
    n_all, nin, dim, n_pool = dims
    if nin != 70 or dim != 7 or n_pool != args.ntrain or n_all <= n_pool:
        raise SystemExit(f"unexpected data dimensions: {dims}; expected 70 inputs, 7 targets, train rows first")
    graph_data = GraphArrays(data, n_all)
    Xmm = np.memmap(data / "X.bin", dtype="<f4", mode="r", shape=(n_all, nin))
    Zmm = np.memmap(data / "Z.bin", dtype="<f4", mode="r", shape=(n_all, dim))
    Xtr = np.asarray(Xmm[:n_pool]).copy(); Ztr = np.asarray(Zmm[:n_pool]).copy()
    Xtest = np.asarray(Xmm[n_pool:]).copy(); Ztest = np.asarray(Zmm[n_pool:]).copy()
    xm, xs = column_stats(Xtr); zm, zs = column_stats(Ztr)
    Xtr = ((Xtr - xm) / xs).astype(np.float32); Ztr = ((Ztr - zm) / zs).astype(np.float32)
    Xtest = ((Xtest - xm) / xs).astype(np.float32); Ztest = ((Ztest - zm) / zs).astype(np.float32)
    nval = min(args.max_val, max(1, args.ntrain // 10))
    seed = args.seed * 1000
    torch.manual_seed(seed)
    rng = np.random.RandomState(seed)
    perm = rng.permutation(args.ntrain)
    val_ids, train_ids = perm[:nval], perm[nval:]
    NSF = load_nsf_class(args.nsf_trainer)
    model = HybridNSF(NSF, nin, dim, args.nflows, args.width, args.depth, args.bins, args.bound,
                      args.hidden, args.embedding, args.gnn_layers).to(device)
    optimizer = torch.optim.Adam(model.parameters(), lr=args.lr)
    out = Path(args.out); out.mkdir(parents=True, exist_ok=True)
    checkpoint = out / "checkpoint.pt"
    history = []; start_epoch = 0; best_loss = float("inf"); best_state = None; bad = 0
    if args.resume and checkpoint.exists():
        state = torch.load(checkpoint, map_location=device, weights_only=False)
        if state.get("ntrain") != args.ntrain or state.get("seed") != seed:
            raise SystemExit(f"checkpoint belongs to another run: {checkpoint}")
        model.load_state_dict(state["model"]); optimizer.load_state_dict(state["optimizer"])
        start_epoch = state["epoch"]; history = state["history"]
        best_loss = state["best_loss"]; best_state = state["best_state"]; bad = state.get("bad", 0)
        torch.set_rng_state(state["torch_rng"]); rng.set_state(state["numpy_rng"])

    t0 = time.time()
    for epoch in range(start_epoch, args.epochs):
        for group in optimizer.param_groups:
            group["lr"] = args.lr * (1 - epoch / args.epochs)
        order = rng.permutation(train_ids)
        model.train(); total = 0.0
        for start in range(0, len(order), args.batch_size):
            ids = order[start:start + args.batch_size]
            graph = graph_data.batch(ids, device)
            xb = torch.from_numpy(Xtr[ids]).to(device)
            zb = torch.from_numpy(Ztr[ids]).to(device)
            loss = -model.log_prob(xb, graph, zb).mean()
            optimizer.zero_grad(set_to_none=True); loss.backward()
            torch.nn.utils.clip_grad_norm_(model.parameters(), 10.0); optimizer.step()
            total += float(loss.detach()) * len(ids)
        vl = eval_loss(model, graph_data, Xtr, Ztr, val_ids, device, args.batch_size)
        train_loss = total / len(train_ids)
        history.append([epoch + 1, train_loss, vl])
        if vl < best_loss - 1e-4:
            best_loss = vl; best_state = copy.deepcopy(model.state_dict()); bad = 0
        else:
            bad += 1
        model.train()
        torch.save({"epoch": epoch + 1, "seed": seed, "ntrain": args.ntrain, "model": model.state_dict(),
                    "optimizer": optimizer.state_dict(), "history": history, "best_loss": best_loss, "bad": bad,
                    "best_state": best_state, "torch_rng": torch.get_rng_state(), "numpy_rng": rng.get_state()},
                   checkpoint.with_suffix(".tmp"))
        os.replace(checkpoint.with_suffix(".tmp"), checkpoint)
        print(f"hybrid epoch {epoch + 1}: train {train_loss:.4f}, validation {vl:.4f}, best {best_loss:.4f}", flush=True)
        if args.max_minutes > 0 and (time.time() - t0) / 60 >= args.max_minutes and epoch + 1 < args.epochs:
            json.dump({"history": history, "finished": False, "paused": True, "best_loss": best_loss},
                      open(out / "history.json", "w"), indent=2)
            raise SystemExit(3)
        if bad >= args.patience:
            break

    if best_state is None:
        raise SystemExit("training produced no finite validation result")
    model.load_state_dict(best_state); model.eval()
    # Save a portable pilot checkpoint. Package export is intentionally deferred
    # until the graph model has demonstrated value and its inference path is designed.
    final = {"state_dict": best_state, "x_mean": xm, "x_sd": xs, "z_mean": zm, "z_sd": zs,
             "ntrain": args.ntrain, "architecture": "BDR_GNN_NSF_PILOT_V1",
             "config": vars(args), "best_validation_nll_standardized": best_loss}
    torch.save(final, out / "model.pt")
    # Xtest/Ztest are local to the test split; graph records follow the train rows.
    test_loss = eval_loss(model, graph_data, Xtest, Ztest, np.arange(len(Xtest)), device,
                          args.batch_size, graph_offset=n_pool)
    # Convert standardized target density to natural log-parameter coordinates.
    test_loss_natural = test_loss + float(np.log(zs).sum())
    result = {"history": history, "best_validation_nll_standardized": best_loss,
              "test_n": int(len(Xtest)), "test_nll_natural_z": test_loss_natural,
              "finished": True, "seed": seed, "architecture": "BDR_GNN_NSF_PILOT_V1",
              "config": vars(args)}
    json.dump(result, open(out / "history.json", "w"), indent=2)
    print(f"hybrid training complete: test NLL natural z {test_loss_natural:.6f}", flush=True)


if __name__ == "__main__":
    main()
