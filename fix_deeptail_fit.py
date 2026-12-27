"""Windowed exponential-rate fits of the deep-tail run (N=4e5, L=50, w=1.5)."""
import os

import numpy as np

d = np.load(os.path.join(os.path.dirname(os.path.abspath(__file__)), "runs",
                         "deeptail_w15_L50_N4e5.npz"))
t = np.sort(d["t_exit"])
t = t[np.isfinite(t)]
N = len(t)
print(f"N={N}  mean={t.mean():.1f}  median={np.median(t):.1f}  max={t[-1]:.0f}")

# P(t) = fraction with t_exit > t; on the sorted sample, P(t_i) = 1 - i/N
# use the empirical step function at each unique t
print(f"\n{'t':>10}  {'P_emp':>10}  {'n_win':>7}  {'ts_exp':>10}  {'rmse_lnP':>8}")
windows = [(0.8, 0.2), (0.2, 0.05), (0.05, 0.01), (0.01, 0.002),
           (0.002, 4e-4), (4e-4, 8e-5), (8e-5, 1e-5)]
for hi, lo in windows:
    # P at index i is (N-i)/N; window P in [lo, hi]  <=>  i in [N(1-hi), N(1-lo)]
    i0 = int(np.ceil(N * (1 - hi)))
    i1 = int(np.floor(N * (1 - lo)))
    idx = np.arange(i0, i1 + 1)
    if len(idx) < 12:
        print(f"{t[idx[0]] if len(idx) else float('nan'):>10.0f}  "
              f"[{lo},{hi}] n={len(idx)} too few")
        continue
    tw = t[idx]
    Pw = (N - idx) / N
    # log-linear fit: ln P = -t/ts + c
    A = np.vstack([tw, np.ones_like(tw)]).T
    coef, *_ = np.linalg.lstsq(A, np.log(Pw), rcond=None)
    ts = -1.0 / coef[0]
    pred = A @ coef
    rmse = float(np.sqrt(np.mean((np.log(Pw) - pred) ** 2)))
    print(f"{tw[0]:>10.0f}  {Pw[0]:>10.2e}  {len(idx):>7}  {ts:>10.1f}  {rmse:>8.4f}")

# also: rate from mean of tail vs full-sample mean
print(f"\nfull-sample mean tau = {t.mean():.1f}")
for frac in [(0.9, 1.0), (0.95, 1.0), (0.99, 1.0)]:
    i0 = int(N * frac[0])
    print(f"mean of top {100*(1-frac[0]):.0f}% tail: {t[i0:].mean():.1f}  "
          f"(contribution {t[i0:].sum()/t.sum()*100:.1f}% of total mass)")