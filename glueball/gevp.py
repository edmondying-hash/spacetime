#!/usr/bin/env python3
"""
gevp.py -- read su2_spectrum binaries, build C_ij(t), solve the GEVP.

    python3 gevp.py spec.bin [--t0 1] [--nbins 20] [--json out.json]

Output: effective mass m(t)a from the GEVP ground state, jackknife error,
the best single operator for comparison, and Creutz ratios chi(R,T) for the
string tension.
"""
import argparse, json, struct
import numpy as np
from scipy.linalg import cholesky, solve_triangular, LinAlgError


def load(fn):
    with open(fn, "rb") as f:
        hdr = struct.unpack("6i", f.read(24))
        magic, ncfg, NT, NOPS, LS, LT = hdr
        assert magic == 0x53553231, "not a su2_spectrum file"
        beta = struct.unpack("d", f.read(8))[0]
        rec = 1 + NT * NOPS + 16
        raw = np.frombuffer(f.read(), dtype=np.float64)
    navail = raw.size // rec
    raw = raw[: navail * rec].reshape(navail, rec)
    ncfg = navail
    plq = raw[:, 0]
    ops = raw[:, 1:1 + NT * NOPS].reshape(ncfg, NT, NOPS)
    W = raw[:, 1 + NT * NOPS:].reshape(ncfg, 4, 4)
    return dict(beta=beta, NT=NT, NOPS=NOPS, LS=LS, LT=LT,
                plq=plq, ops=ops, W=W, ncfg=ncfg)


def corr(ops, t, mean):
    """C_ij(t) = <O_i(t0+t) O_j(t0)> - <O_i><O_j>, averaged over t0."""
    NT = ops.shape[1]
    F = np.zeros((ops.shape[2], ops.shape[2]))
    for t0 in range(NT):
        F += ops[:, (t0 + t) % NT, :].T @ ops[:, t0, :]
    F /= (ops.shape[0] * NT)
    return F - np.outer(mean, mean)


def posdef(M, floor=1e-3):
    """Clip negative eigenvalues.  With finite statistics the estimated
    correlation matrix is indefinite at the 1e-2 level; clipping at 1e-3 of
    the largest eigenvalue is far below the statistical error."""
    M = 0.5 * (M + M.T)
    w, V = np.linalg.eigh(M)
    w = np.maximum(w, floor * w[-1])
    return V @ np.diag(w) @ V.T


def gevp_levels(C, C0, nl):
    L = cholesky(posdef(C0), lower=True)
    X = solve_triangular(L, C, lower=True)
    X = solve_triangular(L, X.T, lower=True).T
    X = 0.5 * (X + X.T)
    w, v = np.linalg.eigh(X)
    return w[::-1][:nl]


def mass_curve(ops, NT, t0=1, nl=1, nops=None):
    """GEVP with diagonal normalisation, otherwise the matrix is singular to
    machine precision (heavily smeared levels are nearly identical)."""
    mean = ops.mean(axis=(0, 1))
    if nops is not None:
        ops = ops[:, :, :nops]
        mean = mean[:nops]
    C0r = corr(ops, t0, mean)
    d = np.sqrt(np.abs(np.diag(C0r)))
    dn = np.where(d > 0, d, 1.0)
    C0 = C0r / np.outer(dn, dn)
    ms = []
    for t in range(t0 + 1, NT // 2 + 1):
        try:
            l1 = gevp_levels(corr(ops, t, mean) / np.outer(dn, dn), C0, nl)
            l0 = gevp_levels(corr(ops, t + 1, mean) / np.outer(dn, dn), C0, nl)
        except LinAlgError:
            ms.append(np.nan); continue
        if l1 <= 0 or l0 <= 0:
            ms.append(np.nan); continue
        ms.append(float(np.log(l1[0] / l0[0])))
    return np.array(ms)


def creutz(W):
    """W: (4,4) with W[R-1,T-1] = <W(R,T)>."""
    out = {}
    for R in range(2, 5):
        for T in range(2, 5):
            if R > 4 or T > 4:
                continue
            num = W[R - 1, T - 1] * W[R - 2, T - 2]
            den = W[R - 2, T - 1] * W[R - 1, T - 2]
            if numerator_ok(num, den):
                out[(R, T)] = -np.log(num / den)
    return out


def numerator_ok(num, den):
    return num > 0 and den > 0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("file")
    ap.add_argument("--t0", type=int, default=1)
    ap.add_argument("--nbins", type=int, default=20)
    ap.add_argument("--nops", type=int, default=None)
    ap.add_argument("--levels", default=None,
                    help="comma list of smearing levels, e.g. 3,4,5 "
                         "(default: the last three)")
    ap.add_argument("--json", default=None)
    a = ap.parse_args()

    d = load(a.file)
    ops, NT, plq, Wm = d["ops"], d["NT"], d["plq"], d["W"]
    nlev = d["NOPS"] // 3
    if a.levels:
        lv = [int(x) for x in a.levels.split(",")]
    else:
        lv = list(range(max(0, nlev - 3), nlev))
    idx = [i for l in lv for i in (3 * l, 3 * l + 1, 3 * l + 2)]
    ops = ops[:, :, idx]
    print(f"  basis: smearing levels {lv}  ->  {len(idx)} operators")
    print(f"{a.file}: beta={d['beta']:.3f}  L={d['LS']}^3x{d['LT']}  "
          f"ncfg={d['ncfg']}  NOPS={d['NOPS']}  plaq={plq.mean():.5f}")

    m = mass_curve(ops, NT, a.t0, nops=a.nops)
    if not np.isfinite(m).any():
        print("GEVP failed: no finite mass points")
        return

    # jackknife over contiguous bins
    nb = min(a.nbins, d["ncfg"] // 5)
    idx = np.array_split(np.arange(d["ncfg"]), nb)
    jk = []
    for b in idx:
        keep = np.setdiff1d(np.arange(d["ncfg"]), b)
        r = mass_curve(ops[keep], NT, a.t0, nops=a.nops)
        if len(r) == len(m) and np.isfinite(r).all():
            jk.append(r)
    jk = np.array(jk)
    if len(jk) < 2:
        err = np.full(len(m), np.nan)
    else:
        nb = len(jk)
        err = np.sqrt((nb - 1) / nb * ((jk - jk.mean(0)) ** 2).sum(0))

    t_vals = np.arange(a.t0 + 1, a.t0 + 1 + len(m))
    print(f"\n  {'t':>3} {'m(t)a':>9} {'err':>8}")
    for t, mm, e in zip(t_vals, m, err):
        print(f"  {t:3d} {mm:9.4f} {e:8.4f}")

    # plateau: contiguous points, starting at the earliest t, with a usable
    # statistical error.  Beyond that the signal is gone, not flat.
    good = np.isfinite(m) & (err < 0.2)
    mask = np.zeros_like(good)
    for i, g in enumerate(good):
        if not g:
            break
        mask[i] = True
    if mask.any():
        mp, ep = m[mask], err[mask]
        print(f"\n  plateau t={t_vals[mask][0]}..{t_vals[mask][-1]} : "
              f"m a = {mp.mean():.4f} +- {ep.mean()/np.sqrt(len(mp)):.4f}"
              f"   (spread {mp.std():.4f})")
        print(f"  NOTE: beyond t={t_vals[mask][-1]} the correlator is inside its "
              f"error bar -- that is noise, not a plateau.")

    ch = creutz(Wm.mean(axis=0))
    print("\n  Creutz ratios (sigma a^2):")
    for k, v in sorted(ch.items()):
        print(f"    chi{k} = {v:.4f}")

    if a.json:
        json.dump({"beta": d["beta"], "LS": d["LS"], "LT": d["LT"],
                   "ncfg": d["ncfg"], "plaq": float(plq.mean()),
                   "t": t_vals.tolist(), "m": m.tolist(), "err": err.tolist(),
                   "creutz": {str(k): float(v) for k, v in ch.items()}},
                  open(a.json, "w"), indent=1)


if __name__ == "__main__":
    main()
