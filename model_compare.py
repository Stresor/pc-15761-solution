"""Model comparison for the gamma(L) scaling law: 1/L^2 vs ln L/L^2.

Motivation (PC-15761 submission): the single fitted log exponent p=0.90 from
analysis.py (`log_correction_exponent`: linear fit of ln(gamma L^2) against
ln ln L, i.e. gamma ~ L^-2 (ln L)^p with the L-power fixed at -2) indicates
*consistency* with ln L/L^2 but does not *select* it against alternative
scalings.  This script compares candidate models explicitly via log-space
least squares (the same unweighted estimator used by analysis.py) and
AICc (small-n corrected Akaike information criterion).

Models for gamma(L) (gamma = 1/tau, per-L family means from results.json):

  M0: gamma = A L^-2              (k=1; free amplitude only)
  M1: gamma = A L^-2 ln L         (k=1; p fixed at 1)
  M2: gamma = A L^-2 (ln L)^p     (k=2; p free -- analysis.py 'logcorr')
  M3: gamma = A L^-b              (k=2; free power, no log)
  M4: gamma = A L^-b (ln L)^s     (k=3; fully free two-parameter fit)

Fits are linear in log space:  ln gamma = c - b ln L + s ln ln L.
Unweighted least squares, mirroring analysis.py's family fits.

Output: per family, per model: fitted params, log-space RSS, AICc,
Delta-AICc (vs best), and per-L residuals (log space; exp(res)-1 =
relative deviation of the model from the measured gamma).
"""
import json
import math

import numpy as np

RESULTS = "results.json"

MODELS = [
    # (name, z-fixed part builder, free-design builder, k)
    ("M0: A*L^-2",           lambda lx, llx: -2.0 * lx, lambda lx, llx: [], 1),
    ("M1: A*L^-2*lnL",       lambda lx, llx: -2.0 * lx + llx, lambda lx, llx: [], 1),
    ("M2: A*L^-2*(lnL)^p",   lambda lx, llx: -2.0 * lx, lambda lx, llx: [llx], 2),
    ("M3: A*L^-b",           lambda lx, llx: np.zeros_like(lx), lambda lx, llx: [lx], 2),
    ("M4: A*L^-b*(lnL)^s",   lambda lx, llx: np.zeros_like(lx), lambda lx, llx: [lx, llx], 3),
]


def aicc(n, rss, k):
    val = n * math.log(rss / n) + 2 * k
    if n - k - 1 > 0:
        val += 2 * k * (k + 1) / (n - k - 1)
    return val


def fit_one(lx, llx, ly, z, cols):
    """Fit ly = z + X theta by least squares; return theta, residuals, RSS."""
    y = ly - z
    if cols:
        X = np.vstack([np.ones_like(lx)] + cols).T
        theta, *_ = np.linalg.lstsq(X, y, rcond=None)
        resid = y - X @ theta
    else:
        c = float(np.mean(y))
        theta = [c]
        resid = y - c
    return theta, resid, float(np.sum(resid ** 2))


def compare_family(name, fam):
    Ls = np.asarray(fam["L"], float)
    gam = np.asarray(fam["gamma"], float)
    tau = np.asarray(fam.get("tau", []), float)
    lx, llx = np.log(Ls), np.log(np.log(Ls))
    ly = np.log(gam)
    n = len(ly)

    print(f"\n=== {name}  (n={n}, L={Ls.astype(int).tolist()}) ===")
    if tau.size:
        print("  tau:", "  ".join(f"{t:.3f}" for t in tau))
    print("  gamma:", "  ".join(f"{g:.5f}" for g in gam))

    rows = []
    for mname, zfun, cfun, k in MODELS:
        theta, resid, rss = fit_one(lx, llx, ly, zfun(lx, llx), cfun(lx, llx))
        rows.append((mname, k, theta, rss, resid))

    best = min(aicc(n, rss, k) for _, k, _, rss, _ in rows)
    print(f"  {'model':<22} {'k':>1} {'params':<34} {'RSS':>9} {'AICc':>8} {'dAICc':>7}  max|res|")
    for mname, k, theta, rss, resid in rows:
        a = aicc(n, rss, k)
        pstr = " ".join(f"{t:+.3f}" for t in theta)
        print(f"  {mname:<22} {k:>1} {pstr:<34} {rss:>9.4f} {a:>8.2f} {a - best:>+7.2f}  {np.max(np.abs(resid)):.3f}")

    print("  per-L residuals (ln gamma, model - data):")
    for mname, k, theta, rss, resid in rows:
        rstr = "  ".join(f"{r:+.3f}" for r in resid)
        print(f"    {mname:<22} {rstr}")


def main():
    with open(RESULTS, encoding="utf-8") as fh:
        results = json.load(fh)
    fams = results["families"]
    for key in ("square_w0.3", "slab_unif_w1.5"):
        compare_family(key, fams[key])

    # sanity check: M2's free p must reproduce analysis.py's logcorr p
    fam = fams["slab_unif_w1.5"]
    lx = np.log(np.asarray(fam["L"], float))
    llx = np.log(lx)
    ly = np.log(np.asarray(fam["gamma"], float))
    z = -2.0 * lx
    X = np.vstack([np.ones_like(lx), llx]).T
    theta, *_ = np.linalg.lstsq(X, ly - z, rcond=None)
    print(f"\nsanity: slab_unif_w1.5 M2 p = {theta[1]:.3f} "
          f"(analysis.py reports logcorr p=0.90)")


if __name__ == "__main__":
    main()