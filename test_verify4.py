"""Statistical check: square-box ensemble vs exhaustive event-driven reference.
Same initial ensemble; individual trajectories decorrelate chaotically, but
mean exit time / mean collisions / P(t) must agree within statistical error."""
import numpy as np
import sys
import os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import lorentz_open as lo

def square_ref(r, L, x0, y0, phi, tmax=1e6):
    x, y = x0, y0
    vx, vy = np.cos(phi), np.sin(phi)
    t = 0.0
    n = 0
    cs = [(i + 0.5, j + 0.5) for i in range(L) for j in range(L)]
    while t < tmax and n < 20000:
        cands = []
        if vx > 1e-12: cands.append((L - x) / vx)
        if vx < -1e-12: cands.append((0 - x) / vx)
        if vy > 1e-12: cands.append((L - y) / vy)
        if vy < -1e-12: cands.append((0 - y) / vy)
        tw = min(cands) if cands else np.inf
        best = (np.inf, None)
        for cx, cy in cs:
            rx, ry = x - cx, y - cy
            b = rx * vx + ry * vy
            c2 = rx * rx + ry * ry - r * r
            disc = b * b - c2
            if disc >= 0:
                th = -b - np.sqrt(disc)
                if th > 1e-9 and th < best[0]:
                    best = (th, (cx, cy))
        if best[1] is None or best[0] >= tw:
            t += tw
            return t, n
        th = best[0]
        x += vx * th; y += vy * th; t += th
        cx, cy = best[1]
        nx, ny = x - cx, y - cy
        m = np.hypot(nx, ny); nx, ny = nx / m, ny / m
        dot = vx * nx + vy * ny
        vx -= 2 * dot * nx; vy -= 2 * dot * ny
        x += 1e-9 * nx; y += 1e-9 * ny
        n += 1
    return np.inf, n

def square_init(r, L, N, seed):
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
    return x, y, phi

r, L, N, seed = 0.3, 6, 1000, 11
x0, y0, phi = square_init(r, L, N, seed)
res = lo.simulate_square(r=r, L=L, N=N, seed=seed, max_chunks=10**6)

t_ref = np.array([square_ref(r, L, x0[k], y0[k], phi[k])[0] for k in range(N)])
n_ref = np.array([square_ref(r, L, x0[k], y0[k], phi[k])[1] for k in range(N)], dtype=float)

for name, a, b in (("t_exit", t_ref, res["t_exit"]), ("ncoll", n_ref, res["ncoll"].astype(float))):
    fa = np.isfinite(a); fb = np.isfinite(b)
    ma, mb = a[fa].mean(), b[fb].mean()
    sa = a[fa].std() / np.sqrt(fa.sum()); sb = b[fb].std() / np.sqrt(fb.sum())
    print(f"{name}: ref={ma:.4f} +- {sa:.4f}   ens={mb:.4f} +- {sb:.4f}   "
          f"diff={mb-ma:+.4f} ({(mb-ma)/np.hypot(sa,sb):+.2f} sigma)")

# P(t) comparison
grid = np.array([1, 2, 5, 10, 20, 40])
for tt in grid:
    pa = np.mean(t_ref > tt); pb = np.mean(res["t_exit"] > tt)
    print(f"P(t>{tt:3d}): ref={pa:.4f}  ens={pb:.4f}  diff={pb-pa:+.4f}")