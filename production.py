"""Production runs for PC-15761.

Runs the full simulation campaign, saving each result to runs/<tag>.npz.
Existing results are skipped (resume support).  Order is by importance:
headline uniform-IC survival runs first, expensive finite-horizon injection
runs last.

Ensembles / geometries
  slab  : triangular lattice, L columns, absorbing ends x=0,X.
          injection = normal | isotropic | uniform (survival problem)
  square: square lattice spacing 1, radius r (< 1/2 => infinite horizon),
          box [0,L]^2, uniform IC, absorbing walls (source's example)
  levy  : 1D Levy walk comparison (Larralde model)
"""
import json
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import lorentz_open as lo

RUNS = os.path.join(os.path.dirname(os.path.abspath(__file__)), "runs")
os.makedirs(RUNS, exist_ok=True)
LOG = os.path.join(RUNS, "progress.log")

LOGFB = np.logspace(np.log10(0.5), np.log10(2.0e4), 61)  # flight-length bins


def log(msg):
    line = f"[{time.strftime('%H:%M:%S')}] {msg}"
    print(line, flush=True)
    with open(LOG, "a", encoding="utf-8") as f:
        f.write(line + "\n")


def save(tag, res, extra_meta):
    payload = dict(t_exit=res["t_exit"], side=res["side"], ncoll=res["ncoll"])
    if "flight_hist" in res:
        payload["flight_edges"] = res["flight_hist"][0]
        payload["flight_hist"] = res["flight_hist"][1]
    payload["meta"] = json.dumps({**res["params"], **extra_meta})
    np.savez(os.path.join(RUNS, tag + ".npz"), **payload)


def run(tag, fn, extra_meta=None):
    """Run fn() unless runs/<tag>.npz exists; save and log."""
    extra_meta = extra_meta or {}
    path = os.path.join(RUNS, tag + ".npz")
    if os.path.exists(path):
        log(f"{tag}: exists, skipping")
        return
    t0 = time.perf_counter()
    res = fn()
    dt = time.perf_counter() - t0
    te = res["t_exit"]
    fin = np.isfinite(te)
    mean_t = float(te[fin].mean()) if fin.any() else float("nan")
    sem = float(te[fin].std() / np.sqrt(fin.sum())) if fin.sum() > 1 else 0.0
    log(f"{tag}: {dt:.0f}s  censored={res['censored']}  "
        f"mean_t={mean_t:.3f} +/- {sem:.3f}  n={res['N']}")
    save(tag, res, {**extra_meta, "seconds": round(dt, 1),
                    "mean_t": mean_t, "sem_t": sem})


# ---------------------------------------------------------------- campaigns

def slab_inj(w, L, N, mode, seed):
    return lambda: lo.simulate_slab(w, L, N, mode, seed=seed)


def slab_unif(w, L, N, seed):
    return lambda: lo.simulate_slab(w, L, N, "uniform", seed=seed)


def square(r, L, N, seed, fb=False):
    return lambda: lo.simulate_square(r, L, N, seed=seed,
                                      flight_bins=LOGFB if fb else None)


def levy(X, N, seed, uniform_ic, alpha=2.0):
    return lambda: lo.levy_walk(N, X, alpha=alpha, seed=seed,
                                uniform_ic=uniform_ic)


def main():
    S = 100003  # seed base

    # --- 1. headline: slab uniform IC, infinite horizon w=1.5 -----------
    for i, L in enumerate([25, 50, 100, 200, 400, 800]):
        N = 5 * 10**4 if L <= 100 else (2 * 10**4 if L <= 400 else 10**4)
        run(f"slab_unif_w15_L{L}", slab_unif(1.5, L, N, S + i),
            dict(w=1.5, L=L, injection="uniform"))

    # --- 2. square box r=0.3 (infinite horizon), uniform IC -------------
    for i, (L, N) in enumerate([(16, 10**5), (32, 10**5), (64, 10**5),
                                (128, 10**5), (256, 5 * 10**4)]):
        run(f"sq_r30_L{L}", square(0.3, L, N, S + 100 + i),
            dict(r=0.3, L=L))

    # --- 3. slab injection, infinite horizon (Larralde reproduction) ----
    for i, L in enumerate([25, 50, 100, 200, 400, 800]):
        run(f"slab_norm_w15_L{L}", slab_inj(1.5, L, 2 * 10**5, "normal",
                                            S + 200 + i),
            dict(w=1.5, L=L, injection="normal"))
    for i, L in enumerate([25, 50, 100, 200, 400]):
        run(f"slab_norm_w06_L{L}", slab_inj(0.6, L, 2 * 10**5, "normal",
                                            S + 300 + i),
            dict(w=0.6, L=L, injection="normal"))
        run(f"slab_norm_w20_L{L}", slab_inj(2.0, L, 2 * 10**5, "normal",
                                            S + 400 + i),
            dict(w=2.0, L=L, injection="normal"))

    # --- 4. slab uniform IC: finite horizon w=0.1 + other w -------------
    for i, L in enumerate([25, 50, 100, 200]):
        run(f"slab_unif_w01_L{L}", slab_unif(0.1, L, 2 * 10**4, S + 500 + i),
            dict(w=0.1, L=L, injection="uniform"))
    for i, L in enumerate([50, 100, 200]):
        run(f"slab_unif_w06_L{L}", slab_unif(0.6, L, 2 * 10**4, S + 600 + i),
            dict(w=0.6, L=L, injection="uniform"))
        run(f"slab_unif_w20_L{L}", slab_unif(2.0, L, 2 * 10**4, S + 700 + i),
            dict(w=2.0, L=L, injection="uniform"))

    # --- 5. isotropic injection (Larralde: tau ~ L, no logs) ------------
    for i, L in enumerate([25, 50, 100, 200, 400, 800]):
        run(f"slab_iso_w15_L{L}", slab_inj(1.5, L, 2 * 10**5, "isotropic",
                                           S + 800 + i),
            dict(w=1.5, L=L, injection="isotropic"))
    for i, L in enumerate([50, 100, 200, 400]):
        run(f"slab_iso_w06_L{L}", slab_inj(0.6, L, 2 * 10**5, "isotropic",
                                           S + 900 + i),
            dict(w=0.6, L=L, injection="isotropic"))

    # --- 6. free-flight distributions p(r) ------------------------------
    run("flights_slab_w15", lambda: lo.simulate_slab(
        1.5, 100, 10**6, "normal", seed=S + 1000, flight_bins=LOGFB),
        dict(w=1.5, L=100, injection="normal"))
    run("flights_slab_w01", lambda: lo.simulate_slab(
        0.1, 100, 2 * 10**5, "normal", seed=S + 1001, flight_bins=LOGFB),
        dict(w=0.1, L=100, injection="normal"))
    run("flights_sq_r30", square(0.3, 64, 2 * 10**5, S + 1002, fb=True),
        dict(r=0.3, L=64))

    # --- 7. 1D Levy-walk comparison -------------------------------------
    for i, X in enumerate([100, 300, 1000, 3000, 10000]):
        run(f"levy2_inj_X{X}", levy(X, 10**6, S + 1100 + i, False, alpha=2.0),
            dict(X=X, alpha=2.0, uniform_ic=False))
        run(f"levy2_unif_X{X}", levy(X, 10**6, S + 1200 + i, True, alpha=2.0),
            dict(X=X, alpha=2.0, uniform_ic=True))
        run(f"levy3_inj_X{X}", levy(X, 10**6, S + 1300 + i, False, alpha=3.0),
            dict(X=X, alpha=3.0, uniform_ic=False))

    # --- 8. finite-horizon injection (expensive) ------------------------
    for i, L in enumerate([25, 50, 100, 200]):
        run(f"slab_norm_w01_L{L}", slab_inj(0.1, L, 10**5, "normal",
                                            S + 1300 + i),
            dict(w=0.1, L=L, injection="normal"))

    log("ALL DONE")


if __name__ == "__main__":
    main()