#!/usr/bin/env python3
"""Train a conditional rational-quadratic spline coupling flow for BDR_NN.

Input files use the v4 training format: X.bin (n x 70), Z.bin (n x 7),
and dims.txt. One invocation trains one ensemble member and exports float32
weights for the base-R inference code in BDR/R/bdr_nsf.R.
"""
import argparse
import copy
import json
import math
import os
import sys
import time

import numpy as np
import torch
import torch.nn as nn
import torch.nn.functional as F


def spline(inputs, raw, bins, bound, inverse=False):
    """Elementwise RQS with linear tails; inputs (N,T), raw (N,T,3*bins-1)."""
    min_bin = 1e-3
    min_deriv = 1e-3
    rw, rh = raw[..., :bins], raw[..., bins:2 * bins]
    rd = raw[..., 2 * bins:]
    widths = min_bin + (2 * bound - bins * min_bin) * F.softmax(rw, dim=-1)
    heights = min_bin + (2 * bound - bins * min_bin) * F.softmax(rh, dim=-1)
    cumw = F.pad(torch.cumsum(widths, dim=-1), (1, 0), value=0.0) - bound
    cumh = F.pad(torch.cumsum(heights, dim=-1), (1, 0), value=0.0) - bound
    cumw[..., 0], cumw[..., -1] = -bound, bound
    cumh[..., 0], cumh[..., -1] = -bound, bound
    deriv = torch.cat((torch.ones_like(rd[..., :1]), F.softplus(rd) + min_deriv,
                       torch.ones_like(rd[..., :1])), dim=-1)
    inside = (inputs >= -bound) & (inputs <= bound)
    search = cumh if inverse else cumw
    idx = torch.searchsorted(search[..., 1:-1].contiguous(), inputs.unsqueeze(-1)).squeeze(-1)

    def at(a, j):
        return a.gather(-1, j.unsqueeze(-1)).squeeze(-1)

    x0, x1 = at(cumw, idx), at(cumw, idx + 1)
    y0, y1 = at(cumh, idx), at(cumh, idx + 1)
    w, h = x1 - x0, y1 - y0
    d0, d1 = at(deriv, idx), at(deriv, idx + 1)
    delta = h / w
    if inverse:
        ydiff = inputs - y0
        a = ydiff * (d0 + d1 - 2 * delta) + h * (delta - d0)
        b = h * d0 - ydiff * (d0 + d1 - 2 * delta)
        c = -delta * ydiff
        disc = torch.clamp(b * b - 4 * a * c, min=0.0)
        root = (2 * c) / (-b - torch.sqrt(disc) - 1e-14)
        linear = -c / (b + 1e-14)
        theta = torch.where(torch.abs(a) < 1e-10, linear, root).clamp(0.0, 1.0)
        outputs = x0 + theta * w
    else:
        theta = ((inputs - x0) / w).clamp(0.0, 1.0)
        omt = theta * (1 - theta)
        numerator = h * (delta * theta * theta + d0 * omt)
        denominator = delta + (d0 + d1 - 2 * delta) * omt
        outputs = y0 + numerator / denominator
    omt = theta * (1 - theta)
    denominator = delta + (d0 + d1 - 2 * delta) * omt
    deriv_num = delta * delta * (d1 * theta * theta + 2 * delta * omt + d0 * (1 - theta) ** 2)
    logabsdet = torch.log(torch.clamp(deriv_num, min=1e-30)) - 2 * torch.log(torch.clamp(denominator, min=1e-30))
    if inverse:
        logabsdet = -logabsdet
    return torch.where(inside, outputs, inputs), torch.where(inside, logabsdet, torch.zeros_like(inputs))


class Coupling(nn.Module):
    def __init__(self, nin, dim, flow_id, nflows, width, depth, bins, bound):
        super().__init__()
        self.dim, self.bins, self.bound = dim, bins, bound
        self.active = torch.tensor([j for j in range(dim) if j % 2 == flow_id % 2], dtype=torch.long)
        self.passive = torch.tensor([j for j in range(dim) if j % 2 != flow_id % 2], dtype=torch.long)
        self.param_count = 3 * bins - 1
        sizes = [nin + len(self.passive)] + [width] * depth
        self.body = nn.ModuleList(nn.Linear(sizes[i], sizes[i + 1]) for i in range(depth))
        self.head = nn.Linear(width, len(self.active) * self.param_count)
        nn.init.zeros_(self.head.weight)
        nn.init.zeros_(self.head.bias)
        # Equal widths/heights and unit internal derivatives start at the identity.
        d0 = math.log(math.expm1(1.0 - 1e-3))
        with torch.no_grad():
            self.head.bias.view(len(self.active), self.param_count)[:, 2 * bins:] = d0

    def params(self, x, z):
        h = torch.cat((x, z[:, self.passive]), dim=1)
        for layer in self.body:
            h = F.silu(layer(h))
        return self.head(h).view(len(z), len(self.active), self.param_count)

    def apply(self, z, x, inverse=False):
        p = self.params(x, z)
        values, ld = spline(z[:, self.active], p, self.bins, self.bound, inverse=inverse)
        out = z.clone()
        out[:, self.active] = values
        return out, ld.sum(dim=1)


class NSF(nn.Module):
    def __init__(self, nin, dim, nflows, width, depth, bins, bound):
        super().__init__()
        self.layers = nn.ModuleList(Coupling(nin, dim, i, nflows, width, depth, bins, bound)
                                    for i in range(nflows))
        self.dim, self.bins, self.bound = dim, bins, bound

    def log_prob(self, x, z):
        u, logdet = z, torch.zeros(len(z), device=z.device, dtype=z.dtype)
        for layer in reversed(self.layers):
            u, ld = layer.apply(u, x, inverse=True)
            logdet = logdet + ld
        base = -0.5 * (u * u + math.log(2 * math.pi)).sum(dim=1)
        return base + logdet


def load_rows(mm, a, b):
    return np.asarray(mm[a:b]).copy()


def column_stats(arr, chunk_size=250_000):
    """Compute population means and SDs with bounded temporary memory."""
    n, p = arr.shape
    total = np.zeros(p, dtype=np.float64)
    for start in range(0, n, chunk_size):
        end = min(start + chunk_size, n)
        total += arr[start:end].sum(axis=0, dtype=np.float64)
    mean = total / n
    sumsq = np.zeros(p, dtype=np.float64)
    for start in range(0, n, chunk_size):
        end = min(start + chunk_size, n)
        delta = arr[start:end].astype(np.float64, copy=True)
        delta -= mean
        np.square(delta, out=delta)
        sumsq += delta.sum(axis=0, dtype=np.float64)
    sd = np.sqrt(sumsq / n)
    return mean.astype("<f4"), sd.astype("<f4")


def export_member(net, folder, args, nin, dim):
    os.makedirs(folder, exist_ok=True)
    rows = []
    with open(os.path.join(folder, "weights.bin"), "wb") as out:
        for fi, flow in enumerate(net.layers):
            for bi, layer in enumerate(flow.body):
                w = layer.weight.detach().cpu().numpy().astype("<f4", copy=False)
                b = layer.bias.detach().cpu().numpy().astype("<f4", copy=False)
                out.write(w.tobytes(order="C")); out.write(b.tobytes(order="C"))
                rows.append((f"flow{fi}_body{bi}", w.shape[0], w.shape[1]))
            w = flow.head.weight.detach().cpu().numpy().astype("<f4", copy=False)
            b = flow.head.bias.detach().cpu().numpy().astype("<f4", copy=False)
            out.write(w.tobytes(order="C")); out.write(b.tobytes(order="C"))
            rows.append((f"flow{fi}_head", w.shape[0], w.shape[1]))
    with open(os.path.join(folder, "manifest.txt"), "w") as f:
        f.write(f"ARCH NSF_RQS_COUPLING_V1\nD {dim}\nK {args.bins}\nBOUND {args.bound:.9g}\n")
        f.write(f"NINPUT {nin}\nNFLOW {args.nflows}\nWIDTH {args.width}\nDEPTH {args.depth}\n")
        for name, nout, nin_ in rows:
            f.write(f"{name} {nout} {nin_}\n")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data", required=True); ap.add_argument("--ntrain", type=int, required=True)
    ap.add_argument("--out", required=True); ap.add_argument("--first", type=int, default=0)
    ap.add_argument("--nmembers", type=int, default=1); ap.add_argument("--epochs", type=int, default=60)
    ap.add_argument("--patience", type=int, default=100000); ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--bs", type=int, default=512); ap.add_argument("--lr", type=float, default=8e-4)
    ap.add_argument("--seed", type=int, default=1); ap.add_argument("--width", type=int, default=128)
    ap.add_argument("--depth", type=int, default=2); ap.add_argument("--nflows", type=int, default=6)
    ap.add_argument("--bins", type=int, default=8); ap.add_argument("--bound", type=float, default=5.0)
    ap.add_argument("--max-val", type=int, default=200000); ap.add_argument("--max-minutes", type=float, default=0)
    ap.add_argument("--device", default="cpu"); ap.add_argument("--resume", action="store_true")
    args = ap.parse_args()
    torch.set_num_threads(args.threads)
    dev = torch.device(args.device)
    dims = [int(x) for x in open(os.path.join(args.data, "dims.txt")).read().split()]
    n_all, nin, dim, n_pool = dims
    if nin not in (69, 70) or dim != 7 or args.ntrain > n_pool:
        raise SystemExit(f"unexpected data dimensions: {dims}; expected n x (69 or 70) features and 7 targets")
    Xmm = np.memmap(os.path.join(args.data, "X.bin"), dtype="<f4", mode="r", shape=(n_all, nin))
    Zmm = np.memmap(os.path.join(args.data, "Z.bin"), dtype="<f4", mode="r", shape=(n_all, dim))
    Xtr, Ztr = load_rows(Xmm, 0, args.ntrain), load_rows(Zmm, 0, args.ntrain)
    Xc, Zc = load_rows(Xmm, n_pool, n_all), load_rows(Zmm, n_pool, n_all)
    xm, xs = column_stats(Xtr)
    zm, zs = column_stats(Ztr)
    xs[xs < 1e-6] = 1.0; zs[zs < 1e-6] = 1.0
    # Normalize in place to avoid multiple full-size copies of the production arrays.
    np.subtract(Xtr, xm, out=Xtr)
    np.divide(Xtr, xs, out=Xtr)
    np.subtract(Ztr, zm, out=Ztr)
    np.divide(Ztr, zs, out=Ztr)
    np.subtract(Xc, xm, out=Xc)
    np.divide(Xc, xs, out=Xc)
    np.subtract(Zc, zm, out=Zc)
    np.divide(Zc, zs, out=Zc)
    os.makedirs(args.out, exist_ok=True)
    for name, arr in (("x_mean.bin", xm), ("x_sd.bin", xs), ("z_mean.bin", zm), ("z_sd.bin", zs)):
        tmp = os.path.join(args.out, name + f".{os.getpid()}.tmp")
        arr.tofile(tmp); os.replace(tmp, os.path.join(args.out, name))
    Xt, Zt = torch.from_numpy(Xtr), torch.from_numpy(Ztr)
    Xct, Zct = torch.from_numpy(Xc).to(dev), torch.from_numpy(Zc).to(dev)
    nval = min(args.max_val, max(1, args.ntrain // 10))
    for k in range(args.first, args.first + args.nmembers):
        seed = args.seed * 1000 + k
        torch.manual_seed(seed); rng = np.random.RandomState(seed)
        perm = rng.permutation(args.ntrain); iv, it = perm[:nval], perm[nval:]
        Xv, Zv = Xt[iv].to(dev), Zt[iv].to(dev)
        net = NSF(nin, dim, args.nflows, args.width, args.depth, args.bins, args.bound).to(dev)
        opt = torch.optim.Adam(net.parameters(), lr=args.lr)
        folder = os.path.join(args.out, f"member{k}"); os.makedirs(folder, exist_ok=True)
        ckpt = os.path.join(folder, "checkpoint.pt"); hist = []; start = 0; best_loss = float("inf"); best_state = None
        if args.resume and os.path.exists(ckpt):
            c = torch.load(ckpt, map_location=dev, weights_only=False)
            if c["seed"] != seed or c["ntrain"] != args.ntrain: raise SystemExit(f"checkpoint belongs to another run: {ckpt}")
            net.load_state_dict(c["net"]); opt.load_state_dict(c["opt"]); start = c["epoch"]
            hist, best_loss, best_state = c["hist"], c["best_loss"], c["best_state"]
            torch.set_rng_state(c["rng"]); rng.set_state(c["np_rng"])
        t0 = time.time(); bad = 0; paused = False
        for ep in range(start, args.epochs):
            for group in opt.param_groups: group["lr"] = args.lr * (1 - ep / args.epochs)
            order = rng.permutation(it)
            net.train(); total = 0.0
            for a in range(0, len(order), args.bs):
                ids = order[a:a + args.bs]
                xb, zb = Xt[ids].to(dev), Zt[ids].to(dev)
                loss = -net.log_prob(xb, zb).mean()
                opt.zero_grad(set_to_none=True); loss.backward(); torch.nn.utils.clip_grad_norm_(net.parameters(), 10.0); opt.step()
                total += float(loss.detach()) * len(ids)
            net.eval()
            with torch.no_grad(): vl = float(-torch.cat([net.log_prob(Xv[a:a+4096], Zv[a:a+4096]) for a in range(0, len(Xv), 4096)]).mean())
            hist.append([ep + 1, total / len(it), vl])
            if vl < best_loss - 1e-4:
                best_loss = vl; best_state = copy.deepcopy(net.state_dict()); bad = 0
                export_member(net, folder, args, nin, dim)
            else: bad += 1
            print(f"member {k} epoch {ep+1}: train {total/len(it):.4f}, validation {vl:.4f}, best {best_loss:.4f}", flush=True)
            if args.resume:
                torch.save({"epoch": ep + 1, "seed": seed, "ntrain": args.ntrain, "net": net.state_dict(), "opt": opt.state_dict(),
                            "hist": hist, "best_loss": best_loss, "best_state": best_state, "rng": torch.get_rng_state(),
                            "np_rng": rng.get_state()}, ckpt + ".tmp")
                os.replace(ckpt + ".tmp", ckpt)
            elapsed = (time.time() - t0) / 60
            if args.max_minutes > 0 and elapsed >= args.max_minutes and ep + 1 < args.epochs:
                paused = True; break
            if bad >= args.patience: break
        if paused:
            json.dump({"history": hist, "finished": False, "paused": True}, open(os.path.join(folder, "history.json"), "w"))
            sys.exit(3)
        net.load_state_dict(best_state); net.eval(); export_member(net, folder, args, nin, dim)
        with torch.no_grad(): test_lp = net.log_prob(Xct[:20], Zct[:20]).cpu().numpy()
        np.savetxt(os.path.join(folder, "test_x.txt"), Xct[:20].cpu().numpy(), fmt="%.9g")
        np.savetxt(os.path.join(folder, "test_z.txt"), Zct[:20].cpu().numpy(), fmt="%.9g")
        np.savetxt(os.path.join(folder, "test_logp_torch.txt"), test_lp, fmt="%.9g")
        json.dump({"history": hist, "best_loss": best_loss, "finished": True, "seed": seed,
                   "architecture": "NSF_RQS_COUPLING_V1", "nflows": args.nflows, "bins": args.bins,
                   "width": args.width, "depth": args.depth}, open(os.path.join(folder, "history.json"), "w"))
    print(f"training complete: {args.out}", flush=True)


if __name__ == "__main__":
    main()

