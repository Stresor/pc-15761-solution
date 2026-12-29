"""Analysis for PC-15761.

Reads runs/*.npz, computes survival/escape metrics and scaling fits,
writes results.json and prints a summary.  Safe to rerun while the
production campaign is still appending results.

Fits
  P(t) tails      : stretched exponential exp(-(t/ts)^beta), exponential,
                    power law t^-theta  (window P in [0.02, 0.8])
  gamma(L) family : gamma = A L^-q (ln L)^p   -> p via dln(gamma L^2)/dlnlnL
                    (p ~ 1 => ln L / L^2, p ~ 0 => clean L^-2)
  injection T,tau : T = A L^-b (ln L)^s,  tau = A L^b (ln L)^s
  p(r) tails      : log-log slope
  pi(n)           : Sparre-Andersen exponent of left-exit collision number
  D_eff(L)        : gamma L^2 / (2 pi^2) for the square box, vs ln L
"""
import glob
import json
import os
import re

import numpy as np
from scipy.optimize import curve_fit

HERE = os.path.dirname(os.path.abspath(__file__))
RUNS = os.path.join(HERE, "runs")
OUT = os.path.join(HERE, "results.json")

TAG_RE = re.compile(
    r"^(?:slab_(?P<sf>unif|norm|iso)_w(?P<sw>\d+)_L(?P<sl>\d+)"
    r"|sq_r(?P<sr>\d+)_L(?P<sz>\d+)"
    r"|flights_slab_w(?P<fw>\d+)"
    r"|flights_sq_r(?P<fr>\d+)"
    r"|levy(?P<la>\d+)_(?P<le>inj|unif)_X(?P<lx>\d+))$")


def parse_tag(tag):
    m = TAG_RE.match(tag)
    if not m:
        return None
    g = m.groupdict()
    if g["sf"]:
        return dict(family="slab_" + g["sf"], w=int(g["sw"]) / 10.0,
                    L=int(g["sl"]), tag=tag)
    if g["sr"]:
        return dict(family="square", r=int(g["sr"]) / 100.0,
                    L=int(g["sz"]), tag=tag)
    if g["fw"]:
        return dict(family="flights_slab", w=int(g["fw"]) / 10.0,
                    tag=tag)
    if g["fr"]:
        return dict(family="flights_square", r=int(g["fr"]) / 100.0,
                    tag=tag)
    return dict(family="levy", alpha=int(g["la"]),
                ensemble=g["le"], X=int(g["lx"]), tag=tag)


def load(tag):
    d = np.load(os.path.join(RUNS, tag + ".npz"), allow_pickle=True)
    meta = json.loads(str(d["meta"]))
    out = dict(t_exit=d["t_exit"], side=d["side"], meta=meta)
    if "ncoll" in d.files:
        out["ncoll"] = d["ncoll"]
    if "n_exit" in d.files:
        out["n_exit"] = d["n_exit"]
    if "flight_hist" in d.files:
        out["flight_edges"] = d["flight_edges"]
        out["flight_hist"] = d["flight_hist"]
    return out


# ----------------------------------------------------------------- P(t) fits

def survival_curve(t, n_grid=90):
    fin = np.isfinite(t)
    tf = t[fin]
    grid = np.logspace(np.log10(max(tf.min(), 1e-9)), np.log10(tf.max()),
                       n_grid)
    P = (tf[:, None] > grid[None, :]).mean(axis=0)
    return grid, P


def _fit_window(grid, P):
    w = (P >= 0.02) & (P <= 0.80)
    if w.sum() < 8:
        w = (P >= 0.01) & (P <= 0.9)
    return w


def fit_P(grid, P):
    """Fit ln P on the tail window; return rmse for 3 models + params."""
    w = _fit_window(grid, P)
    if w.sum() < 8:
        return None
    t, lp = grid[w], np.log(P[w])
    res = {}
    # exponential: lnP = a - t/ts  (free amplitude a)
    ts_exp, a_exp = None, float(np.max(lp))
    try:
        A = np.vstack([np.ones_like(t), t]).T
        c, *_ = np.linalg.lstsq(A, lp, rcond=None)
        res["exp"] = dict(rmse=float(np.sqrt(np.mean((A @ c - lp) ** 2))),
                          ts=float(1.0 / max(-c[1], 1e-12)))
        a_exp = float(c[0])
        ts_exp = float(1.0 / max(-c[1], 1e-12))
    except Exception:
        pass
    # power law: lnP = a - theta ln t  (free amplitude a)
    try:
        A = np.vstack([np.ones_like(t), np.log(t)]).T
        c, *_ = np.linalg.lstsq(A, lp, rcond=None)
        res["pow"] = dict(rmse=float(np.sqrt(np.mean((A @ c - lp) ** 2))),
                          theta=float(-c[1]))
    except Exception:
        pass
    # stretched: lnP = a - (t/ts)^beta  (free amplitude a, matched to the
    # exponential -- NOT pinned at P(0)=0.999.  The pinned amplitude was the
    # convention artifact behind the retracted "exponential best at L>=128"
    # claim; see solution.md §4.4.  Starts from the exponential solution.)
    try:
        def stretch(tt, a, ts, beta):
            return a - (tt / ts) ** beta
        ts0 = ts_exp if ts_exp else float(np.median(t))
        popt, _ = curve_fit(stretch, t, lp, p0=[a_exp, ts0, 0.9], maxfev=20000)
        rmse = float(np.sqrt(np.mean((stretch(t, *popt) - lp) ** 2)))
        res["stretch"] = dict(rmse=rmse, ts=float(popt[1]),
                              beta=float(popt[2]), a=float(popt[0]))
    except Exception:
        pass
    return res


def gamma_t(grid, P):
    """Instantaneous rate -dlnP/dt on the grid (central differences)."""
    lp = np.log(np.maximum(P, 1e-300))
    g = np.full_like(grid, np.nan)
    g[1:-1] = -(lp[2:] - lp[:-2]) / (grid[2:] - grid[:-2])
    ok = np.isfinite(g) & (g > 0)
    return grid[ok], g[ok]


# ----------------------------------------------------------------- family fits

def family_power_law(xs, ys):
    """Fit ln y = c - b ln x.  Returns (b, c, sem_b, rmse)."""
    lx, ly = np.log(xs), np.log(ys)
    A = np.vstack([np.ones_like(lx), lx]).T
    c, res, *_ = np.linalg.lstsq(A, ly, rcond=None)
    rmse = float(np.sqrt(np.mean((A @ c - ly) ** 2)))
    # covariance of slope
    n = len(lx)
    sxx = float(np.sum((lx - lx.mean()) ** 2))
    sem = rmse * np.sqrt(n / max(n - 2, 1)) / np.sqrt(sxx) if n > 2 else np.nan
    return float(-c[1]), float(c[0]), float(sem), rmse


def log_correction_exponent(xs, ys):
    """p in  y ~ x^-2 (ln x)^p   via dln(y x^2)/dlnlnx (linear fit).
    p ~ 1 => ln L / L^2 (infinite horizon), p ~ 0 => clean L^-2."""
    z = np.log(ys * xs ** 2)          # ~ p lnlnx + const
    u = np.log(np.log(xs))
    A = np.vstack([np.ones_like(u), u]).T
    c, *_ = np.linalg.lstsq(A, z, rcond=None)
    rmse = float(np.sqrt(np.mean((A @ c - z) ** 2)))
    return float(c[1]), float(c[0]), rmse


def two_param_log_fit(xs, ys, fix_b=None):
    """y = A x^-b (ln x)^s.  If fix_b given, fit only (A, s)."""
    lx, llx, ly = np.log(xs), np.log(np.log(xs)), np.log(ys)
    if fix_b is None:
        A = np.vstack([np.ones_like(lx), lx, llx]).T
        c, *_ = np.linalg.lstsq(A, ly, rcond=None)
        rmse = float(np.sqrt(np.mean((A @ c - ly) ** 2)))
        n, k = len(lx), 3
        s2 = rmse ** 2 * n / max(n - k, 1)
        try:
            cov = s2 * np.linalg.inv(A.T @ A)
            sems = np.sqrt(np.diag(cov))
        except Exception:
            sems = [np.nan] * 3
        return dict(A=float(np.exp(c[0])), b=float(-c[1]), s=float(c[2]),
                    sem_b=float(sems[1]), sem_s=float(sems[2]), rmse=rmse)
    else:
        A = np.vstack([np.ones_like(lx), llx]).T
        c, *_ = np.linalg.lstsq(A, ly + fix_b * lx, rcond=None)
        rmse = float(np.sqrt(np.mean((A @ c - (ly + fix_b * lx)) ** 2)))
        return dict(A=float(np.exp(c[0])), b=float(fix_b), s=float(c[1]),
                    rmse=rmse)


# ----------------------------------------------------------------- main

def main():
    results = dict(runs={}, families={}, levies={}, flights={})
    for path in sorted(glob.glob(os.path.join(RUNS, "*.npz"))):
        tag = os.path.basename(path)[:-4]
        rec = parse_tag(tag)
        if rec is None:
            continue
        data = load(tag)
        t = data["t_exit"]
        fin = np.isfinite(t)
        entry = dict(meta=data["meta"], N=int(len(t)),
                     n_finite=int(fin.sum()))
        if fin.sum():
            entry["tau"] = float(t[fin].mean())
            entry["sem_t"] = float(t[fin].std() / np.sqrt(fin.sum()))
            entry["median_t"] = float(np.median(t[fin]))
            entry["p95_t"] = float(np.quantile(t[fin], 0.95))
        if "side" in data and data["side"].size:
            entry["T_right"] = float((data["side"] > 0).mean())
        grid, P = survival_curve(t)
        entry["P_grid"] = grid.tolist()
        entry["P_vals"] = P.tolist()
        f = fit_P(grid, P)
        if f:
            entry["P_fits"] = f
            best = min(f, key=lambda k: f[k]["rmse"])
            entry["P_best"] = best
        g_t, g_v = gamma_t(grid, P)
        entry["gamma_t"] = [g_t[::2].tolist(), g_v[::2].tolist()]
        results["runs"][tag] = entry
        print(f"{tag}: tau={entry.get('tau', float('nan')):.2f} "
              f"T={entry.get('T_right', float('nan')):.4f} "
              f"Pbest={entry.get('P_best', '-')}")

        # Sparre-Andersen pi(n) for left exits (injection runs)
        if rec["family"] == "slab_norm" and "L" in rec:
            left = data["side"] < 0
            if left.sum() > 50:
                nn = data["ncoll"][left]
                nb = np.unique(np.logspace(np.log10(max(nn.min(), 1)),
                                           np.log10(nn.max()), 40).astype(int))
                hist, edges = np.histogram(nn, bins=nb)
                ctr = np.sqrt(edges[:-1] * edges[1:])
                ok = (hist > 0) & (ctr > 3)
                if ok.sum() > 5:
                    lx, ly = np.log(ctr[ok]), np.log(hist[ok] /
                                                  (np.diff(edges)[ok] * left.sum()))
                    A = np.vstack([np.ones_like(lx), lx]).T
                    c, *_ = np.linalg.lstsq(A, ly, rcond=None)
                    results["runs"][tag]["pi_n_slope"] = float(c[1])

    # flight distributions
    for tag, e in list(results["runs"].items()):
        if not tag.startswith("flights"):
            continue
        d = load(tag)
        edges, hist = d["flight_edges"], d["flight_hist"]
        ctr = np.sqrt(edges[:-1] * edges[1:])
        w_ = np.diff(edges)
        dens = hist / (w_ * hist.sum())
        ok = (hist > 20) & (ctr > 2.0)
        slope = np.nan
        if ok.sum() > 4:
            lx, ly = np.log(ctr[ok]), np.log(dens[ok])
            A = np.vstack([np.ones_like(lx), lx]).T
            c, *_ = np.linalg.lstsq(A, ly, rcond=None)
            slope = float(c[1])
        results["flights"][tag] = dict(centers=ctr.tolist(),
                                       dens=dens.tolist(),
                                       tail_slope=slope)

    # levy runs
    for tag, e in list(results["runs"].items()):
        if not tag.startswith("levy"):
            continue
        d = load(tag)
        rec = parse_tag(tag)
        n_fin = np.isfinite(d["t_exit"])
        results["levies"][tag] = dict(
            alpha=rec["alpha"], ensemble=rec["ensemble"], X=rec["X"],
            T_right=float((d["side"] > 0).mean()),
            tau_n=float(d["n_exit"][n_fin].mean()) if n_fin.any() else None,
            tau_phys=float(d["t_exit"][n_fin].mean()) if n_fin.any() else None)

    # ---- family scalings -------------------------------------------------
    fams = {}
    for tag, e in results["runs"].items():
        rec = parse_tag(tag)
        if rec is None or "L" not in rec or "tau" not in e:
            continue
        key = f"{rec['family']}_w{rec.get('w', rec.get('r'))}"
        fams.setdefault(key, []).append((rec["L"], e["tau"],
                                          e.get("T_right"), e))
    for key, rows in fams.items():
        rows.sort()
        Ls = np.array([r[0] for r in rows], dtype=float)
        taus = np.array([r[1] for r in rows])
        gam = 1.0 / taus
        out = dict(L=Ls.tolist(), tau=taus.tolist(), gamma=gam.tolist())
        if len(Ls) >= 3:
            b, c, sem, rmse = family_power_law(Ls, gam)
            out["gamma_pow"] = dict(b=b, sem_b=sem, rmse=rmse)
            p, pc, prmse = log_correction_exponent(Ls, gam)
            out["gamma_logcorr"] = dict(p=p, rmse=prmse)
        Ts = np.array([r[2] for r in rows if r[2] is not None])
        if len(Ts) >= 3:
            Lt = Ls[:len(Ts)]
            out["T_pow"] = two_param_log_fit(Lt, Ts)
            out["T_pow_b1"] = two_param_log_fit(Lt, Ts, fix_b=1.0)
            tt = taus[:len(Ts)]
            out["tau_pow"] = two_param_log_fit(Lt, tt)
            out["tau_pow_b1"] = two_param_log_fit(Lt, tt, fix_b=1.0)
        results["families"][key] = out

    # square box D_eff
    sq = {}
    for tag, e in results["runs"].items():
        rec = parse_tag(tag)
        if rec and rec["family"] == "square" and "tau" in e:
            sq[rec["L"]] = e["tau"]
    if len(sq) >= 3:
        Ls = np.array(sorted(sq))
        gam = 1.0 / np.array([sq[int(L)] for L in Ls])
        Deff = gam * Ls ** 2 / (2 * np.pi ** 2)
        u = np.log(Ls)
        A = np.vstack([np.ones_like(u), u]).T
        c, *_ = np.linalg.lstsq(A, Deff, rcond=None)
        results["square_Deff"] = dict(
            L=Ls.tolist(), Deff=Deff.tolist(),
            fit_slope=float(c[1]), fit_intercept=float(c[0]))

    with open(OUT, "w", encoding="utf-8") as f:
        json.dump(results, f)
    print("\nwrote", OUT)

    # summary
    print("\n=== family scalings ===")
    for key, out in results["families"].items():
        gp = out.get("gamma_pow")
        gl = out.get("gamma_logcorr")
        s = f"{key}: "
        if gp:
            s += f"gamma~L^-{gp['b']:.2f}+/-{gp['sem_b']:.2f}  "
        if gl:
            s += f"logcorr p={gl['p']:.2f}  "
        tp = out.get("T_pow")
        if tp:
            s += f"T: b={tp['b']:.2f} s={tp['s']:.2f} | "
        tp1 = out.get("T_pow_b1")
        if tp1:
            s += f"T(b=1): s={tp1['s']:.2f} | "
        up = out.get("tau_pow")
        if up:
            s += f"tau: b={up['b']:.2f} s={up['s']:.2f}"
        print(s)
    if "square_Deff" in results:
        print("square D_eff slope vs lnL:",
              round(results["square_Deff"]["fit_slope"], 4))
    print("\n=== flight tail slopes ===")
    for tag, fl in results["flights"].items():
        print(f"{tag}: slope={fl['tail_slope']:.3f}")
    print("\n=== levy ===")
    for tag, lv in sorted(results["levies"].items()):
        print(f"{tag}: T={lv['T_right']:.4f} tau_n={lv['tau_n']}")


if __name__ == "__main__":
    main()