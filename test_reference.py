"""Exhaustive reference tracer + comparison of all implementations."""
import numpy as np
import sys
import os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import lorentz_open as lo

w, L, N, seed = 0.3, 5, 60, 1
d = 2.0 + w
dx = np.sqrt(3) / 2 * d
X = L * dx

def reference(y0, rows_half=10, tmax=1e6):
    """Exhaustive scalar tracer: ALL columns, particle row +/- rows_half.
    Forward-only earliest root.  Asserts particle never inside a disk."""
    x, y = 0.0, y0
    vx, vy = 1.0, 0.0
    t = 0.0
    n = 0
    while t < tmax and n < 10000:
        # sanity: outside every disk
        i_near = int(np.floor(x / dx - 0.5))
        for ci in range(max(0, i_near - 2), min(L, i_near + 3)):
            cyb = (ci & 1) * d / 2
            cj = int(np.floor((y - cyb) / d))
            for dj in (-1, 0, 1):
                cx = (ci + 0.5) * dx
                cy = (cj + dj) * d + cyb
                if (x - cx) ** 2 + (y - cy) ** 2 < 1.0 - 1e-12:
                    raise RuntimeError(f"particle inside disk ({ci},{cj+ (cj+0)}) at t={t}")
        # exhaustive search
        best = (np.inf, None)
        i0 = int(np.floor(x / dx - 0.5))
        j0 = int(np.floor((y - (i0 & 1) * d / 2) / d))
        for ci in range(0, L):
            cyb = (ci & 1) * d / 2
            for cj in range(j0 - rows_half, j0 + rows_half + 1):
                cx = (ci + 0.5) * dx
                cy = cj * d + cyb
                rx, ry = x - cx, y - cy
                b = rx * vx + ry * vy
                c2 = rx * rx + ry * ry - 1.0
                disc = b * b - c2
                if disc >= 0:
                    th = -b - np.sqrt(disc)
                    if th > 1e-9 and th < best[0]:
                        best = (th, (cx, cy))
        tw = (X - x) / vx if vx > 0 else ((0 - x) / vx if vx < 0 else np.inf)
        if best[1] is None or best[0] >= tw:
            t += tw
            x += vx * tw; y += vy * tw
            return t, (1 if x >= X - 1e-9 else -1), n
        th = best[0]
        x += vx * th; y += vy * th; t += th
        cx, cy = best[1]
        nx, ny = x - cx, y - cy
        m = np.hypot(nx, ny); nx, ny = nx / m, ny / m
        dot = vx * nx + vy * ny
        vx -= 2 * dot * nx; vy -= 2 * dot * ny
        x += 1e-9 * nx; y += 1e-9 * ny
        n += 1
    return np.inf, 0, n

# ensemble injection (replicated exactly)
rng = np.random.default_rng(seed)
y0 = rng.random(N) * d
fb2 = 1.0 - (0.5 * dx) ** 2
if fb2 > 0.0:
    fb = np.sqrt(fb2)
    bad = (y0 < fb) | (y0 > d - fb)
    while bad.any():
        m = int(bad.sum())
        y0[bad] = rng.random(m) * d
        bad = (y0 < fb) | (y0 > d - fb)

res = lo.simulate_slab(w=w, L=L, N=N, injection="normal", seed=seed, max_chunks=10**6)

n_ref_mismatch_ens = 0
n_ref_mismatch_brute = 0
for k in range(N):
    tr, sr, nr = reference(y0[k])
    te, se, ne = res["t_exit"][k], res["side"][k], res["ncoll"][k]
    ok_e = (tr == np.inf and te == np.inf) or (
        tr < np.inf and te < np.inf and abs(tr - te) < 1e-6 * max(1, tr)
        and sr == se and nr == ne)
    if not ok_e:
        n_ref_mismatch_ens += 1
        if n_ref_mismatch_ens <= 6:
            print(f"k={k} y0={y0[k]:.4f}: REF(t={tr:.4f},side={sr},nc={nr}) "
                  f"ENS(t={te:.4f},side={se},nc={ne})")
print(f"reference vs ensemble mismatches: {n_ref_mismatch_ens}/{N}")
T_ref = np.mean([reference(y0[k])[1] == 1 for k in range(N)])
print(f"T reference={T_ref:.4f}  T ensemble={np.mean(res['side']==1):.4f}")