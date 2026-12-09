# Training of the BDR_NN network: a mixture of 8 full-covariance normal distributions on the 7 transformed parameters (z = ln parameter),
# one member of an ensemble per call.
#   python train_mdn.py --data DIR --ntrain 10000000 --out OUTDIR --first K --nmembers 1 [--threads 4] [--max-minutes 330] [--epochs 50] [--patience 10]
#                       [--cols 0,1,2,...] [--no-export] [--seed 1]
# DIR holds X.bin (n x 69, float32, row-major), Z.bin (n x 7, float32) and dims.txt ("n 69 7 n_pool").  The first --ntrain rows are used for training
# (10% of them, at most --max-val, for validation); the rows from n_pool on are the check set and are never used for training.
# OUTDIR gets for every member k: member{k}/weights.bin, manifest.txt, history.json, test points, check_nll.txt and check_marg_nll.txt (see below);
# plus the standardization of inputs and targets.
# Version 3: only logging was added (spikes.txt per member: batches whose mean loss is above --spike-loss, with the worst network of the batch and its largest standardized input);
# the training itself is unchanged from version 2.
# Changes with respect to the training script of the 3-million-network run (BDR_NN_production):
#   * memory: the data are read through a memory map, standardized IN PLACE with statistics computed in float64 in chunks (needed for 10 million rows);
#     at most --max-val (default 200,000) rows are used for validation, the others for training.
#   * --cols: use only these 0-based input columns (of the 69).  Used by the information analysis (leave a family of numbers out, keep only some).
#   * --no-export: do not write the weights (the information analysis only needs the losses).
#   * per member: check_nll.txt (the loss -log q(true z) of every check network, in total) and check_marg_nll.txt (n_check x 7: the loss of each parameter alone,
#     from the marginal density of the mixture), both on the scale of z = ln(parameter).
import numpy as np, torch, torch.nn as nn, torch.nn.functional as F, time, json, os, argparse, copy

ap = argparse.ArgumentParser()
ap.add_argument('--data', required=True); ap.add_argument('--ntrain', type=int, required=True); ap.add_argument('--out', required=True)
ap.add_argument('--nmembers', type=int, default=5); ap.add_argument('--epochs', type=int, default=100); ap.add_argument('--patience', type=int, default=10)
ap.add_argument('--threads', type=int, default=2); ap.add_argument('--bs', type=int, default=1024); ap.add_argument('--lr', type=float, default=1e-3)
ap.add_argument('--seed', type=int, default=1); ap.add_argument('--width', type=int, default=256); ap.add_argument('--layers', type=int, default=4)
ap.add_argument('--ncomp', type=int, default=8); ap.add_argument('--first', type=int, default=0, help='number of the first member; to train the members of an ensemble in separate jobs')
ap.add_argument('--max-minutes', type=float, default=0, help='stop after this many minutes (0 = no limit); the best weights so far are kept')
ap.add_argument('--device', default='cpu', help="cpu (tested) or cuda (NOT TESTED: no GPU where this was written)")
ap.add_argument('--cols', default='', help='comma-separated 0-based input columns to use (default: all)')
ap.add_argument('--max-val', type=int, default=200000, help='at most this many rows for validation')
ap.add_argument('--no-export', action='store_true', help='do not write the weights')
ap.add_argument('--spike-loss', type=float, default=30.0, help='a batch whose mean loss (standardized scale) is above this is written to member<k>/spikes.txt (no effect on the training)')
args = ap.parse_args()
torch.set_num_threads(args.threads); dev = torch.device(args.device)
dims = open(os.path.join(args.data, 'dims.txt')).read().split(); n_all, DIN0, D, n_pool = int(dims[0]), int(dims[1]), int(dims[2]), int(dims[3])
assert args.ntrain <= n_pool, "ntrain is larger than the training part of the data"
CI = list(range(DIN0)) if not args.cols else [int(c) for c in args.cols.split(',')]; DIN = len(CI)
Xmm = np.memmap(os.path.join(args.data, 'X.bin'), dtype='<f4', mode='r', shape=(n_all, DIN0)); Zmm = np.memmap(os.path.join(args.data, 'Z.bin'), dtype='<f4', mode='r', shape=(n_all, D))
CH = 500000


def load(mm, a, b, cols=None):                                        # rows a..b of a memory map, selected columns, as a new float32 array (in chunks)
    nc = mm.shape[1] if cols is None else len(cols); out = np.empty((b - a, nc), dtype=np.float32)
    for i in range(a, b, CH):
        j = min(b, i + CH); blk = np.asarray(mm[i:j]); out[i - a:j - a] = blk if cols is None else blk[:, cols]
    return out


def stats(A):                                                         # mean and sd of every column, float64, in chunks
    s1 = np.zeros(A.shape[1]); s2 = np.zeros(A.shape[1])
    for i in range(0, len(A), CH): b = A[i:i + CH].astype(np.float64); s1 += b.sum(0); s2 += (b * b).sum(0)
    m = s1 / len(A); return m, np.sqrt(np.maximum(s2 / len(A) - m * m, 0.0))


def standardize(A, m32, s32):                                         # in place, in chunks, with the float32 constants that are also written to disk (R uses the same)
    for i in range(0, len(A), CH): A[i:i + CH] -= m32; A[i:i + CH] /= s32


Xtr_all, Ztr_all = load(Xmm, 0, args.ntrain, CI), load(Zmm, 0, args.ntrain)
Xchk, Zchk = load(Xmm, n_pool, n_all, CI), load(Zmm, n_pool, n_all)
xm, xs = stats(Xtr_all); xs[xs < 1e-6] = 1.0; zm, zs = stats(Ztr_all)
xm32, xs32, zm32, zs32 = xm.astype(np.float32), xs.astype(np.float32), zm.astype(np.float32), zs.astype(np.float32)
standardize(Xtr_all, xm32, xs32); standardize(Xchk, xm32, xs32); standardize(Ztr_all, zm32, zs32); standardize(Zchk, zm32, zs32)
Xt_all, Zt_all, Xc, Zc = (torch.from_numpy(A) for A in (Xtr_all, Ztr_all, Xchk, Zchk))
M, H, NL = args.ncomp, args.width, args.layers
TRI = np.tril_indices(D, -1); NOFF = D * (D - 1) // 2
TRI0, TRI1 = torch.tensor(TRI[0], dtype=torch.long, device=dev), torch.tensor(TRI[1], dtype=torch.long, device=dev); IDX = torch.arange(D, device=dev)


class MDN(nn.Module):
    def __init__(s):
        super().__init__()
        dims_ = [DIN] + [H] * NL
        s.body = nn.ModuleList([nn.Linear(dims_[i], dims_[i + 1]) for i in range(NL)])
        s.head = nn.Linear(H, M * (1 + D + D + NOFF))

    def params(s, x):
        for l in s.body: x = F.silu(l(x))
        o = s.head(x); n = x.shape[0]
        logw = o[:, :M]; mu = o[:, M:M + M * D].reshape(n, M, D)
        dg = F.softplus(o[:, M + M * D:M + 2 * M * D].reshape(n, M, D)) + 1e-3
        off = o[:, M + 2 * M * D:].reshape(n, M, NOFF)
        L = torch.zeros(n, M, D, D, device=x.device)
        L[:, :, IDX, IDX] = dg; L[:, :, TRI0, TRI1] = off              # precision Cholesky factor (lower triangular)
        return F.log_softmax(logw, 1), mu, L, dg

    def logp(s, x, z):
        lw, mu, L, dg = s.params(x)
        r = z[:, None, :] - mu
        y = torch.einsum('nmij,nmi->nmj', L, r)                        # L^T r
        lg = -0.5 * D * np.log(2 * np.pi) + torch.log(dg).sum(2) - 0.5 * (y ** 2).sum(2)
        return torch.logsumexp(lw + lg, 1)

    def marg_logp(s, x, z):                                           # n x D: log marginal density of each parameter alone (covariance = (L L^T)^-1)
        lw, mu, L, dg = s.params(x)
        # The covariance is (L L^T)^-1 = L^-T L^-1, so its diagonal is the sum of squares of the columns of L^-1.  L^-1 comes from a triangular solve in double precision.
        # (Version 3 first computed inv(L L^T) in single precision: for a few variants of the information analysis a component had very large off-diagonal elements,
        #  L L^T lost its small eigenvalues in single precision, inv() stopped with "the diagonal element 7 is zero" after all 60 passes, and the variant was lost.)
        Ld = L.double()
        Linv = torch.linalg.solve_triangular(Ld, torch.eye(D, dtype=torch.float64, device=Ld.device).expand_as(Ld), upper=False)       # n x M x D x D
        var = (Linv ** 2).sum(-2)                                                                                                       # n x M x D
        lg = -0.5 * np.log(2 * np.pi) - 0.5 * torch.log(var) - 0.5 * (z[:, None, :].double() - mu.double()) ** 2 / var
        return torch.logsumexp(lw[:, :, None].double() + lg, 1).float()


def chunks(fn, Xa, Za, chunk=20000):                                  # fn(x, z) of every row, in chunks
    with torch.no_grad(): return torch.cat([fn(Xa[i:i + chunk].to(dev), Za[i:i + chunk].to(dev)).cpu() for i in range(0, len(Xa), chunk)])


def export_sd(sd, path):                                              # weights from a state dict: row-major float32 W then b, layer by layer
    os.makedirs(path, exist_ok=True)
    if args.no_export: return
    out = open(os.path.join(path, 'weights.bin'), 'wb'); man = open(os.path.join(path, 'manifest.txt'), 'w')
    for name, key in [(f"body{i}", f"body.{i}") for i in range(NL)] + [("head", "head")]:
        W = sd[key + '.weight'].cpu().numpy().astype('<f4'); b = sd[key + '.bias'].cpu().numpy().astype('<f4'); out.write(W.tobytes()); out.write(b.tobytes())
        man.write(f"{name} {W.shape[0]} {W.shape[1]}\n")
    man.write(f"D {D}\nM {M}\n"); out.close(); man.close()


os.makedirs(args.out, exist_ok=True)
xm32.tofile(os.path.join(args.out, 'x_mean.bin')); xs32.tofile(os.path.join(args.out, 'x_sd.bin')); zm32.tofile(os.path.join(args.out, 'z_mean.bin')); zs32.tofile(os.path.join(args.out, 'z_sd.bin'))
logjac = float(np.log(zs32.astype(np.float64)).sum())                  # q(z) = q'(z') / prod(z_sd), so -log q(z) = -log q'(z') + logjac
nets = []; summary = {'ntrain': args.ntrain, 'n_check': int(len(Xc)), 'ninputs': DIN, 'cols': CI if args.cols else 'all', 'members': []}; T0 = time.time()
print(f"data: {n_all} rows, {args.ntrain} for training, {len(Xc)} check, {DIN} inputs; threads {args.threads}; device {args.device}", flush=True)
for k in range(args.first, args.first + args.nmembers):
    torch.manual_seed(args.seed * 1000 + k); rng = np.random.RandomState(args.seed * 1000 + k)
    perm = rng.permutation(args.ntrain); nval = max(1, min(args.ntrain // 10, args.max_val)); iv, it = perm[:nval], perm[nval:]
    Xt, Zt, Xv, Zv = Xt_all[it].to(dev), Zt_all[it].to(dev), Xt_all[iv], Zt_all[iv]
    net = MDN().to(dev); opt = torch.optim.Adam(net.parameters(), args.lr); best = (1e30, None, 0); hist = []; t0 = time.time(); bad = 0; stopped = 'epochs'
    mp = os.path.join(args.out, f'member{k}'); os.makedirs(mp, exist_ok=True)
    spk = open(os.path.join(mp, 'spikes.txt'), 'w'); nspike = 0                                   # log of the batches with a very high loss (version 3): which network is the culprit?
    spk.write('pass\tbatch\tbatch_loss\tworst_row_loss\tdata_row\tinput_col\tinput_value\tz_ln_parameters(7)\n')
    for ep in range(args.epochs):
        for g in opt.param_groups: g['lr'] = args.lr * (1 - ep / args.epochs)
        net.train(); p = torch.randperm(len(it), device=dev); tot = 0.0
        for i in range(0, len(it), args.bs):
            b = p[i:i + args.bs]; lp = net.logp(Xt[b], Zt[b]); loss = -lp.mean(); opt.zero_grad(); loss.backward()
            torch.nn.utils.clip_grad_norm_(net.parameters(), 10.0); opt.step(); lv = loss.item(); tot += lv * len(b)
            if lv > args.spike_loss:                                                              # logging only: the training is not changed
                nspike += 1
                if nspike <= 5000:
                    j = int(torch.argmin(lp)); xr = Xt[b[j]]; ci = int(torch.argmax(xr.abs())); zr = Zt[b[j]].cpu().numpy() * zs32 + zm32
                    spk.write(f"{ep + 1}\t{i // args.bs}\t{lv:.5g}\t{-float(lp[j]):.5g}\t{int(it[int(b[j])])}\t{CI[ci]}\t{float(xr[ci]):.5g}\t" + ' '.join(f'{v:.4f}' for v in zr) + '\n'); spk.flush()
        net.eval(); vl = float(-chunks(net.logp, Xv, Zv).mean())
        hist.append((ep + 1, tot / len(it), vl))
        if vl < best[0] - 1e-4:
            best = (vl, copy.deepcopy(net.state_dict()), ep + 1); bad = 0; export_sd(best[1], mp)      # the best weights so far are always on disk
        else: bad += 1
        print(f"member {k} pass {ep + 1}: train loss {tot / len(it):.4f}, validation loss {vl:.4f}, best {best[0]:.4f} (pass {best[2]}), {time.time() - t0:.0f} s", flush=True)
        json.dump({'history': hist, 'best_epoch': best[2], 'val_loss': best[0], 'seconds': time.time() - t0, 'finished': False}, open(os.path.join(mp, 'history.json'), 'w'))
        if bad >= args.patience: stopped = 'patience'; break
        if args.max_minutes > 0 and (time.time() - T0) / 60 > args.max_minutes: stopped = 'time limit'; break
    spk.close(); net.load_state_dict(best[1]); net.eval(); nets.append(net)
    lpn = chunks(net.logp, Xc, Zc).numpy().astype(np.float64); lc = float(-lpn.mean()) + logjac
    np.savetxt(os.path.join(mp, 'check_nll.txt'), -lpn + logjac, fmt='%.7g')
    np.savetxt(os.path.join(mp, 'check_marg_nll.txt'), -chunks(net.marg_logp, Xc, Zc).numpy().astype(np.float64) + np.log(zs32.astype(np.float64))[None, :], fmt='%.7g')
    secs = time.time() - t0
    print(f"member {k}: stopped by {stopped} after {len(hist)} passes, best pass {best[2]}, val loss {best[0]:.4f} (z' scale), check-set mean -log q(z) {lc:.4f}, {secs:.0f} s, {nspike} batches with a loss above {args.spike_loss:g}", flush=True)
    export_sd(best[1], mp)
    json.dump({'history': hist, 'best_epoch': best[2], 'val_loss': best[0], 'check_nll_z': lc, 'seconds': secs, 'stopped_by': stopped, 'n_spikes': nspike, 'finished': True}, open(os.path.join(mp, 'history.json'), 'w'))
    with torch.no_grad(): lp = net.logp(Xc[:20].to(dev), Zc[:20].to(dev)).cpu().numpy()       # test points for the equality of R and PyTorch
    np.savetxt(os.path.join(mp, 'test_x.txt'), Xc[:20].numpy(), fmt='%.9g'); np.savetxt(os.path.join(mp, 'test_z.txt'), Zc[:20].numpy(), fmt='%.9g')
    np.savetxt(os.path.join(mp, 'test_logp_torch.txt'), lp, fmt='%.9g')
    summary['members'].append({'k': k, 'epochs': len(hist), 'best_epoch': best[2], 'val_loss': best[0], 'check_nll_z': lc, 'seconds': secs, 'stopped_by': stopped})
if len(nets) > 1:
    lps = torch.stack([chunks(nn_.logp, Xc, Zc) for nn_ in nets], 0)       # members x n
    summary['ensemble_check_nll_z'] = float(-(torch.logsumexp(lps, 0) - np.log(len(nets))).mean()) + logjac
    print(f"ensemble check-set mean -log q(z): {summary['ensemble_check_nll_z']:.4f}", flush=True)
summary['members_mean_check_nll_z'] = float(np.mean([m['check_nll_z'] for m in summary['members']]))
json.dump(summary, open(os.path.join(args.out, 'summary.json' if args.first == 0 else f'summary_first{args.first}.json'), 'w'))
