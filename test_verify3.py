"""Chunked scalar replica of simulate_square: must be BIT-identical to the
vectorised ensemble if the vectorisation is correct."""
import numpy as np
import sys
import os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import lorentz_open as lo

r, L, N, seed = 0.3, 6, 200, 7
ell = 1.0
EPS = 1e-9
TOL = 1e-12

# --- replicate initial conditions ---
rng = np.random.default_rng(seed)
x = np.full(N, np.nan); y = np.full(N, np.nan)
filled = 0
while filled < N:
    batch = 2 * (N - filled) + 16
    cx = rng.random(batch) * L
    cy = rng.random(batch) * L
    i0 = np.clip(np.floor(cx).astype(np.int64), 0, L - 1)
    j0 = np.clip(np.floor(cy).astype(np.int64), 0, L - 1)
    rx = cx - (i0 + 0.5); ry = cy - (j0 + 0.5)
    ok = (rx * rx + ry * ry) > (r + 1e-6) ** 2
    sel = np.nonzero(ok)[0]
    need = N - filled
    take = min(len(sel), need)
    x[filled:filled + take] = cx[sel[:take]]
    y[filled:filled + take] = cy[sel[:take]]
    filled += take
phi = rng.uniform(-np.pi, np.pi, N)

# --- scalar chunked replica (same arithmetic order as the ensemble) ---
di = np.arange(-2, 3)
offs = np.array([[a, b] for a in di for b in di])

def run_one(k, max_chunks=10**6):
    px, py = x[k], y[k]
    pvx, pvy = np.cos(phi[k]), np.sin(phi[k])
    t = 0.0
    ncoll = 0
    last_i, last_j = -99, -99
    nchunk = 0
    while nchunk < max_chunks:
        nchunk += 1
        txp = (L - px) / pvx if pvx > TOL else np.inf
        txm = (0.0 - px) / pvx if pvx < -TOL else np.inf
        typ = (L - py) / pvy if pvy > TOL else np.inf
        tym = (0.0 - py) / pvy if pvy < -TOL else np.inf
        t_ex = min(txp, txm, typ, tym)
        i0 = min(max(int(np.floor(px)), 0), L - 1)
        j0 = min(max(int(np.floor(py)), 0), L - 1)
        best_t = np.inf; bdi = 0; bdj = 0
        for a in di:
            for b in di:
                ci, cj = i0 + a, j0 + b
                if not (0 <= ci <= L - 1 and 0 <= cj <= L - 1):
                    continue
                cx = ci + 0.5
                cy = cj + 0.5
                rx = px - cx; ry = py - cy
                bb = rx * pvx + ry * pvy
                c2 = rx * rx + ry * ry - r * r
                disc = bb * bb - c2
                if disc < 0.0:
                    continue
                sq = np.sqrt(disc)
                r1 = -bb - sq
                r2 = -bb + sq
                th = r1 if r1 > EPS else (r2 if r2 > EPS else np.inf)
                if not np.isfinite(th):
                    continue
                if ci == last_i and cj == last_j and th < 1e-6:
                    continue
                if th < best_t:
                    best_t = th; bdi = a; bdj = b
        finite = np.isfinite(best_t) and best_t > EPS
        do_coll = finite and best_t <= ell and best_t < t_ex
        do_exit = (t_ex <= ell) and not do_coll
        if do_exit:
            t += t_ex
            return t, ncoll
        if do_coll:
            tc = best_t
            xc = px + pvx * tc
            yc = py + pvy * tc
            cxh = (i0 + bdi) + 0.5
            cyh = (j0 + bdj) + 0.5
            nx = xc - cxh; ny = yc - cyh
            nn = np.hypot(nx, ny)
            nx /= nn; ny /= nn
            dot = pvx * nx + pvy * ny
            pvx -= 2.0 * dot * nx
            pvy -= 2.0 * dot * ny
            px = xc + EPS * nx
            py = yc + EPS * ny
            t += tc
            ncoll += 1
            last_i, last_j = i0 + bdi, j0 + bdj
            continue
        px += pvx * ell
        py += pvy * ell
        t += ell
    return np.inf, ncoll

res = lo.simulate_square(r=r, L=L, N=N, seed=seed, max_chunks=10**6)
bit_mism = 0
tol_mism = 0
for k in range(N):
    tr, nr = run_one(k)
    te, ne = res["t_exit"][k], res["ncoll"][k]
    if tr != te or nr != ne:
        d = abs(tr - te) if (tr < np.inf and te < np.inf) else np.inf
        if d < 1e-9:
            tol_mism += 1
        else:
            bit_mism += 1
            if bit_mism <= 6:
                print(f"REPLICA MISMATCH k={k}: scalar(t={tr!r},nc={nr}) "
                      f"ens(t={te!r},nc={ne})")
print(f"bit-identical mismatches: {bit_mism}/{N}; tiny-diff: {tol_mism}/{N}")
print(f"mean t_exit: replica={np.mean([run_one(k)[0] for k in range(N)]):.6f} "
      f"ens={np.mean(res['t_exit']):.6f}")