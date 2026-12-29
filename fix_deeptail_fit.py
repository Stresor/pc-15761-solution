"""Windowed survival-rate fits of the deep-tail probe (slab w=1.5, L=50,
N=4e5, seed 777).  Source of the section 4.1 deep-tail table.

All rates are finite-window observables.  For the open slab (y-periodic,
open vertical channels of width dx-2) the population mean exit time diverges
logarithmically and the t->inf escape rate is 0, so a single "the" escape
rate does not exist; each rate below is specified by its P-window.  Per
window we report both an exponential rate ts (ln P linear in t) and a
power-law exponent theta (ln P linear in ln t), plus the rmse of each, so the
bulk (exponential-like) to corridor (power-law-like) crossover is visible.

Usage:  python fix_deeptail_fit.py     (reads runs/deeptail_w15_L50_N4e5.npz)
"""
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
NPZ = os.path.join(HERE, "runs", "deeptail_w15_L50_N4e5.npz")

d = np.load(NPZ, allow_pickle=True)
t = np.sort(np.asarray(d["t_exit"], dtype=float))
t = t[np.isfinite(t)]
N = len(t)
tau = t.mean()
print(f"N={N}  tau_bar={tau:.1f}  median={np.median(t):.1f}  "
      f"max={t[-1]:.0f} (max/tau_bar={t[-1] / tau:.1f})")

# fine log grid survival curve
grid = np.logspace(np.log10(max(t[0], 1e-9)), np.log10(t[-1]), 2000)
P = 1.0 - np.searchsorted(t, grid, side="left") / N
floor = 1.5 / N  # keep ln P finite

# ascending (lo, hi) P-windows: bulk -> deep tail
WINDOWS = [(0.2, 0.8), (0.05, 0.2), (0.01, 0.05), (0.002, 0.01),
           (4e-4, 2e-3), (8e-5, 4e-4), (1e-5, 8e-5), (2e-6, 1e-5)]

print(f"\n{'P-window':>20} {'grid':>5} {'~exits':>7} {'ts_exp':>9} {'ts/tau':>7} "
      f"{'rmse_exp':>8} {'theta_pow':>9} {'rmse_pow':>8}  winner")
for lo_, hi_ in WINDOWS:
    w = (P >= max(lo_, floor)) & (P <= hi_)
    if w.sum() < 8:
        print(f"  P[{lo_:7.0e},{hi_:7.0e}]  too few grid points")
        continue
    tt, lp = grid[w], np.log(P[w])
    # exponential: ln P = a - t/ts
    A = np.vstack([np.ones_like(tt), tt]).T
    c, *_ = np.linalg.lstsq(A, lp, rcond=None)
    rmse_e = float(np.sqrt(np.mean((A @ c - lp) ** 2)))
    ts = 1.0 / max(-c[1], 1e-12)
    # power law: ln P = a - theta ln t
    B = np.vstack([np.ones_like(tt), np.log(tt)]).T
    cb, *_ = np.linalg.lstsq(B, lp, rcond=None)
    rmse_p = float(np.sqrt(np.mean((B @ cb - lp) ** 2)))
    theta = float(-cb[1])
    win = "pow" if rmse_p < rmse_e else "exp"
    print(f"  P[{lo_:7.0e},{hi_:7.0e}] {int(w.sum()):5d} {N * (hi_ - lo_):7.0f} "
          f"{ts:9.0f} {ts / tau:7.2f} {rmse_e:8.3f} {theta:9.2f} {rmse_p:8.3f}  {win}")

print(f"\nfull-sample mean tau_bar = {tau:.1f} (finite-N; the open-slab "
      f"population mean diverges)")
for frac in (0.90, 0.95, 0.99):
    i0 = int(N * frac)
    tail = t[i0:]
    print(f"  mean of top {100 * (1 - frac):.0f}% tail ({len(tail)} runs): "
          f"{tail.mean():.1f}  carries {tail.sum() / t.sum() * 100:.1f}% of total mass")