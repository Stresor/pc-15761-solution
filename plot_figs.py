"""Figures for PC-15761.  Reads runs/*.npz (+ results.json), writes figs/.

Degraded gracefully: missing runs are simply skipped, so this can be run
while the production campaign is still going.
"""
import glob
import json
import os

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from analysis import load, parse_tag, survival_curve, gamma_t

HERE = os.path.dirname(os.path.abspath(__file__))
RUNS = os.path.join(HERE, "runs")
FIGS = os.path.join(HERE, "figs")
os.makedirs(FIGS, exist_ok=True)

plt.rcParams.update({
    "figure.dpi": 150, "font.size": 10, "axes.grid": True,
    "grid.alpha": 0.3, "axes.spines.top": False, "axes.spines.right": False,
})

CMAP = plt.get_cmap("viridis")


def collect():
    """tag -> parsed record + data dict, for runs that exist."""
    out = {}
    for path in sorted(glob.glob(os.path.join(RUNS, "*.npz"))):
        tag = os.path.basename(path)[:-4]
        rec = parse_tag(tag)
        if rec:
            out[tag] = (rec, load(tag))
    return out


def save(fig, name):
    fig.savefig(os.path.join(FIGS, name), bbox_inches="tight")
    plt.close(fig)
    print("wrote figs/" + name)


# ------------------------------------------------------------------ fig 1

def fig1_survival(data):
    """P(t) for slab uniform IC w=1.5, all L: semi-log, log-log, gamma(t)."""
    rows = sorted([(rec["L"], tag) for tag, (rec, _) in data.items()
                   if rec["family"] == "slab_unif" and rec.get("w") == 1.5])
    if not rows:
        return
    fig, axes = plt.subplots(1, 3, figsize=(13, 4))
    for i, (L, tag) in enumerate(rows):
        rec, d = data[tag]
        col = CMAP(i / max(len(rows) - 1, 1))
        grid, P = survival_curve(d["t_exit"])
        fin = np.isfinite(d["t_exit"])
        tau = d["t_exit"][fin].mean()
        axes[0].plot(grid, P, color=col, label=f"L={L}")
        tt = np.linspace(grid[0], grid[-1], 200)
        axes[0].plot(tt, np.exp(-tt / tau), color=col, ls="--", lw=0.8,
                     alpha=0.7)
        axes[1].plot(grid, P, color=col, label=f"L={L}")
        gt, gv = gamma_t(grid, P)
        axes[2].plot(gt, gv, color=col, label=f"L={L}")
    axes[0].set_yscale("log"); axes[0].set_xlabel("t")
    axes[0].set_ylabel("P(t)"); axes[0].set_title("semi-log (dashed: exp)")
    axes[1].set_xscale("log"); axes[1].set_yscale("log")
    axes[1].set_xlabel("t"); axes[1].set_title("log-log")
    axes[2].set_xscale("log"); axes[2].set_yscale("log")
    axes[2].set_xlabel("t"); axes[2].set_ylabel(r"$-\,d\ln P/dt$")
    axes[2].set_title("instantaneous rate")
    for ax in axes:
        ax.legend(fontsize=8)
    fig.suptitle("Slab uniform IC, w=1.5 (infinite horizon): survival")
    save(fig, "fig1_survival_slab_w15.png")


# ------------------------------------------------------------------ fig 2

def fig2_gamma_L(data):
    """gamma(L) and tau(L) vs L: infinite-horizon families + finite control."""
    fams = {}
    for tag, (rec, _) in data.items():
        if rec["family"] == "slab_unif":
            fams.setdefault(rec["w"], []).append((rec["L"], tag))
    if not fams:
        return
    ws = sorted(fams)
    fig, axes = plt.subplots(1, 3, figsize=(13, 4))
    for i, w in enumerate(ws):
        rows = sorted(fams[w])
        col = CMAP(i / max(len(ws) - 1, 1))
        Ls, taus = [], []
        for L, tag in rows:
            rec, d = data[tag]
            fin = np.isfinite(d["t_exit"])
            if fin.sum() > 10:
                Ls.append(L); taus.append(d["t_exit"][fin].mean())
        if len(Ls) < 2:
            continue
        Ls, taus = np.array(Ls, float), np.array(taus)
        gam = 1.0 / taus
        axes[0].plot(Ls, gam, "o-", color=col, label=f"w={w}")
        axes[1].plot(Ls, taus, "o-", color=col, label=f"w={w}")
        axes[2].plot(Ls, gam * Ls ** 2 / np.log(Ls), "o-", color=col,
                     label=f"w={w}")
    # references on panel 0 at w=1.5 if present
    if 1.5 in fams:
        Lmin = min(L for L, _ in fams[1.5])
        Lmax = max(L for L, _ in fams[1.5])
        Lr = np.logspace(np.log10(Lmin), np.log10(Lmax), 50)
        axes[0].plot(Lr, 1.0 / Lr ** 2, "k--", lw=1, label=r"$L^{-2}$")
        axes[0].plot(Lr, np.log(Lr) / Lr ** 2 / np.log(Lmax),
                     "k:", lw=1.5, label=r"$\ln L/L^{2}$")
    axes[0].set_xscale("log"); axes[0].set_yscale("log")
    axes[0].set_xlabel("L"); axes[0].set_ylabel(r"$\gamma=1/\tau$")
    axes[0].set_title("escape rate")
    axes[1].set_xscale("log"); axes[1].set_yscale("log")
    axes[1].set_xlabel("L"); axes[1].set_ylabel(r"$\tau=\langle t_{\rm exit}\rangle$")
    axes[1].set_title("mean survival time")
    axes[2].set_xscale("log")
    axes[2].set_xlabel("L"); axes[2].set_ylabel(r"$\gamma L^{2}/\ln L$")
    axes[2].set_title(r"plateau $\Leftrightarrow\ \gamma\sim\ln L/L^{2}$")
    for ax in axes:
        ax.legend(fontsize=8)
    save(fig, "fig2_gamma_L.png")


# ------------------------------------------------------------------ fig 3

def fig3_square(data):
    rows = sorted([(rec["L"], tag) for tag, (rec, _) in data.items()
                   if rec["family"] == "square" and rec.get("r") == 0.3])
    if len(rows) < 2:
        return
    fig, axes = plt.subplots(1, 3, figsize=(13, 4))
    Ls, taus, Ps = [], [], []
    for i, (L, tag) in enumerate(rows):
        rec, d = data[tag]
        fin = np.isfinite(d["t_exit"])
        if fin.sum() < 10:
            continue
        tau = d["t_exit"][fin].mean()
        Ls.append(L); taus.append(tau)
        grid, P = survival_curve(d["t_exit"])
        Ps.append((grid, P))
        col = CMAP(i / max(len(rows) - 1, 1))
        axes[2].plot(grid, P, color=col, label=f"L={L}")
    Ls, taus = np.array(Ls), np.array(taus)
    axes[0].plot(Ls, taus, "o-")
    axes[0].set_xscale("log"); axes[0].set_yscale("log")
    axes[0].set_xlabel("L"); axes[0].set_ylabel(r"$\tau$")
    axes[0].set_title("mean escape time")
    axes[1].plot(Ls, taus / Ls ** 2, "o-")
    axes[1].set_xscale("log")
    axes[1].set_xlabel("L"); axes[1].set_ylabel(r"$\tau/L^{2}$")
    axes[1].set_title(r"$\tau/L^{2}$ growing $\Rightarrow$ logs")
    gam = 1.0 / taus
    Deff = gam * Ls ** 2 / (2 * np.pi ** 2)
    axes[2].plot(np.log(Ls), Deff, "s-", color="crimson")
    axes[2].set_xlabel(r"$\ln L$"); axes[2].set_ylabel(r"$D_{\rm eff}=\gamma L^{2}/2\pi^{2}$")
    axes[2].set_title("effective diffusion (hydrodynamics)")
    # P(t) on its own axes
    fig2, ax = plt.subplots(figsize=(5, 4))
    for i, (L, tag) in enumerate(rows):
        rec, d = data[tag]
        grid, P = survival_curve(d["t_exit"])
        ax.plot(grid, P, color=CMAP(i / max(len(rows) - 1, 1)),
                label=f"L={L}")
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlabel("t"); ax.set_ylabel("P(t)")
    ax.set_title("Square box r=0.3: survival")
    ax.legend(fontsize=8)
    save(fig, "fig3_square_tau.png")
    save(fig2, "fig3b_square_survival.png")


# ------------------------------------------------------------------ fig 4

def fig4_larralde(data):
    """Injection ensembles: T(L), tau(L) and Larralde-style normalized plots."""
    fams = {}
    for tag, (rec, _) in data.items():
        if rec["family"] in ("slab_norm", "slab_iso"):
            fams.setdefault((rec["family"], rec["w"]), []).append((rec["L"], tag))
    if not fams:
        return
    keys = sorted(fams)
    fig, axes = plt.subplots(2, 2, figsize=(11, 8))
    for i, key in enumerate(keys):
        rows = sorted(fams[key])
        col = CMAP(i / max(len(keys) - 1, 1))
        Ls, Ts, taus = [], [], []
        for L, tag in rows:
            rec, d = data[tag]
            fin = np.isfinite(d["t_exit"])
            if fin.sum() < 10:
                continue
            Ls.append(L); Ts.append((d["side"] > 0).mean())
            taus.append(d["t_exit"][fin].mean())
        lbl = f"{key[0][5:]}, w={key[1]}"
        Ls, Ts, taus = np.array(Ls), np.array(Ts), np.array(taus)
        axes[0, 0].plot(Ls, Ts, "o-", color=col, label=lbl)
        axes[1, 0].plot(Ls, (Ts * Ls) ** 2, "o-", color=col, label=lbl)
        axes[0, 1].plot(Ls, taus, "o-", color=col, label=lbl)
        axes[1, 1].plot(Ls, (taus / Ls) ** 2, "o-", color=col, label=lbl)
    # references
    Lr = np.logspace(np.log10(25), np.log10(800), 60)
    axes[0, 0].plot(Lr, 1.0 / Lr, "k--", lw=1, label=r"$L^{-1}$")
    axes[0, 0].plot(Lr, np.sqrt(np.log(Lr)) / Lr / np.sqrt(np.log(400)),
                    "k:", lw=1.5, label=r"$\sqrt{\ln L}/L$")
    axes[1, 0].plot(Lr, np.log(Lr) / np.log(400), "k--", lw=1,
                    label=r"$\propto\ln L$")
    axes[0, 1].plot(Lr, Lr / np.sqrt(np.log(Lr)) / np.sqrt(400), "k:",
                    lw=1.5, label=r"$L/\sqrt{\ln L}$")
    axes[0, 1].plot(Lr, Lr / 400, "k--", lw=1, label=r"$L$")
    axes[1, 1].plot(Lr, np.log(Lr) / np.log(400), "k--", lw=1,
                    label=r"$\propto\ln L$")
    axes[0, 0].set_xscale("log"); axes[0, 0].set_yscale("log")
    axes[0, 0].set_xlabel("L"); axes[0, 0].set_ylabel("T")
    axes[0, 0].set_title("transmission T(L)")
    axes[1, 0].set_xscale("log")
    axes[1, 0].set_xlabel("L"); axes[1, 0].set_ylabel(r"$(TL)^{2}$")
    axes[1, 0].set_title(r"$(TL)^{2}\propto\ln L$  (Larralde Fig. 5)")
    axes[0, 1].set_xscale("log"); axes[0, 1].set_yscale("log")
    axes[0, 1].set_xlabel("L"); axes[0, 1].set_ylabel(r"$\tau$")
    axes[0, 1].set_title("mean escape time (injection)")
    axes[1, 1].set_xscale("log")
    axes[1, 1].set_xlabel("L"); axes[1, 1].set_ylabel(r"$(\tau/L)^{2}$")
    axes[1, 1].set_title(r"$(\tau/L)^{2}$ vs $\ln L$  (Larralde Fig. 6)")
    for ax in axes.flat:
        ax.legend(fontsize=7)
    save(fig, "fig4_larralde_injection.png")


# ------------------------------------------------------------------ fig 5

def fig5_flights(data):
    panels = [("flights_slab_w15", "slab w=1.5 (infinite)", "tab:blue"),
              ("flights_sq_r30", "square r=0.3 (infinite)", "tab:green"),
              ("flights_slab_w01", "slab w=0.1 (finite)", "tab:red")]
    have = [p for p in panels if p[0] in data]
    if not have:
        return
    fig, ax = plt.subplots(figsize=(6, 4.5))
    for tag, lbl, col in have:
        rec, d = data[tag]
        edges, hist = d["flight_edges"], d["flight_hist"]
        ctr = np.sqrt(edges[:-1] * edges[1:])
        dens = hist / (np.diff(edges) * hist.sum())
        ok = hist > 0
        ax.loglog(ctr[ok], dens[ok], "o-", ms=3, color=col, label=lbl)
    rr = np.logspace(np.log10(1), np.log10(1e4), 100)
    ax.loglog(rr, rr ** -3 / np.log(10), "k--", lw=1, label=r"$r^{-3}$")
    ax.set_xlabel("free flight length r")
    ax.set_ylabel("p(r)")
    ax.set_title("Free-flight distributions")
    ax.legend(fontsize=8)
    save(fig, "fig5_flight_distributions.png")


# ------------------------------------------------------------------ fig 6

def fig6_levy(results):
    lev = results.get("levies", {})
    if not lev:
        return
    fig, axes = plt.subplots(1, 2, figsize=(10, 4))
    for alpha, mk, col in [(2, "o", "tab:blue"), (3, "s", "tab:orange")]:
        for ens, ls in [("inj", "-"), ("unif", "--")]:
            xs, Ts, taus = [], [], []
            for tag, lv in lev.items():
                if lv["alpha"] == alpha and lv["ensemble"] == ens:
                    xs.append(lv["X"]); Ts.append(lv["T_right"])
                    taus.append(lv["tau_n"])
            if xs:
                o = np.argsort(xs)
                xs = np.array(xs)[o]; Ts = np.array(Ts)[o]
                taus = np.array(taus)[o] if taus else None
                lbl = f"α={alpha} {ens}"
                axes[0].loglog(xs, Ts, mk + ls, color=col, label=lbl)
                if taus:
                    axes[1].loglog(xs, taus, mk + ls, color=col, label=lbl)
    Xr = np.logspace(np.log10(100), np.log10(1e4), 60)
    axes[0].loglog(Xr, 1.0 / Xr, "k--", lw=1, label=r"$X^{-1}$")
    axes[0].loglog(Xr, np.sqrt(np.log(Xr)) / Xr / np.sqrt(np.log(3000)),
                   "k:", lw=1.5, label=r"$\sqrt{\ln X}/X$")
    axes[1].loglog(Xr, Xr / np.sqrt(np.log(Xr)), "k:", lw=1.5,
                   label=r"$X/\sqrt{\ln X}$")
    axes[1].loglog(Xr, Xr ** 2 / np.log(Xr) / 3e4, "k--", lw=1,
                   label=r"$X^{2}/\ln X$")
    axes[0].set_xlabel("X"); axes[0].set_ylabel("T")
    axes[0].set_title("Levy flight: transmission")
    axes[1].set_xlabel("X"); axes[1].set_ylabel(r"$\tau_n$ (steps)")
    axes[1].set_title("Levy flight: mean exit time (step count)")
    for ax in axes:
        ax.legend(fontsize=8)
    save(fig, "fig6_levy_flight.png")


def main():
    data = collect()
    print(f"{len(data)} runs found")
    results = {}
    rpath = os.path.join(HERE, "results.json")
    if os.path.exists(rpath):
        with open(rpath, encoding="utf-8") as f:
            results = json.load(f)
    fig1_survival(data)
    fig2_gamma_L(data)
    fig3_square(data)
    fig4_larralde(data)
    fig5_flights(data)
    fig6_levy(results)


if __name__ == "__main__":
    main()