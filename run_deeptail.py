"""High-N deep-tail probe: uniform IC, w=1.5, L=50, N=4e5.
Reaches P ~ 1e-5..1e-6 to test whether the asymptotic survival is a single
exponential or develops a slow corridor-trapped tail component.
Saves runs/deeptail_w15_L50_N4e5.npz and prints windowed rate fits.
"""
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import lorentz_open as lo

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "runs")

t0 = time.perf_counter()
r = lo.simulate_slab(1.5, 50, 400000, "uniform", seed=777,
                     max_chunks=10**7)
dt = time.perf_counter() - t0
t = r["t_exit"]
fin = np.isfinite(t)
tf = t[fin]
tau = tf.mean()
print(f"elapsed {dt:.0f}s  censored={r['censored']}  n={len(t)}  "
      f"mean={tau:.1f}  median={np.median(tf):.1f}  max={tf.max():.0f}")

grid = np.logspace(np.log10(max(tf.min(), 1e-9)), np.log10(tf.max()), 600)
P = (tf[:, None] > grid[None, :]).mean(axis=0)
print("\nwindowed exponential rate fits:")
for lo_, hi_ in [(0.8, 0.2), (0.2, 0.05), (0.05, 0.01), (0.01, 0.002),
                 (0.002, 4e-4), (4e-4, 8e-5), (8e-5, 1.6e-5)]:
    w = (P >= lo_) & (P <= hi_)
    if w.sum() < 5:
        print(f"  P in [{lo_:.0e},{hi_:.2f}]: n={w.sum()} (too few)")
        continue
    tt, lp = grid[w], np.log(P[w])
    A = np.vstack([np.ones_like(tt), tt]).T
    c, *_ = np.linalg.lstsq(A, lp, rcond=None)
    rmse = float(np.sqrt(np.mean((A @ c - lp) ** 2)))
    ts = 1.0 / max(-c[1], 1e-12)
    print(f"  P in [{lo_:7.0e},{hi_:7.2f}]: n={w.sum():3d}  ts={ts:8.0f} "
          f"(ts/tau={ts/tau:4.2f})  rmse={rmse:.3f}")

np.savez_compressed(os.path.join(OUT, "deeptail_w15_L50_N4e5.npz"),
                    t_exit=t, side=r["side"],
                    params=np.array([1.5, 50, 400000, 777]))
print("saved runs/deeptail_w15_L50_N4e5.npz")