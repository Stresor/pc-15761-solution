"""
Open infinite-horizon Lorentz gas: escape from finite domains.

Physics Commons problem PC-15761 (Dettmann, "Diffusion in the Lorentz gas",
Commun. Theor. Phys. 62, 521 (2014), Open problem 7; slab setup from
Larralde, Leyvraz, Martinez-Mekler, Rechtman, Ruffo, Phys. Rev. E 58, 4254
(1998), arXiv:cond-mat/9804289).

Two geometries, both with absorbing boundaries:

1. SLAB: hard disks of radius 1 on a triangular lattice (neighbour centre
   distance d = 2 + w), L columns of centres parallel to the y axis at
   x_i = (i + 1/2) * dx, dx = sqrt(3)/2 * d, slab = [0, X] x R with
   X = L * dx.  The y direction is translation invariant (equivalently the
   Wigner-Seitz unfolding of the 1998 paper: the lattice has vertical period
   d, so the unfolded plane with all columns j in Z is exact).  Particles are
   injected at x = 0, y uniform in [0, d), either parallel to +x (normal) or
   isotropically (angle uniform in (-pi/2, pi/2)).  Absorbed at x = X
   (transmitted) or x = 0 (reflected).  Speed 1, specular reflections.

2. SQUARE BOX: hard disks of radius r < 1/2 on a square lattice of spacing 1
   (centres at (i+1/2, j+1/2), i,j = 0..L-1), box [0,L]^2, uniform initial
   position (resampled if inside a disk) and isotropic direction, absorbed at
   the walls.  r < 1/2 gives an infinite horizon (open channels along the
   lines x = integer); r > 1/2 gives a finite horizon.

Algorithm: event-driven, ensemble-vectorised (numpy).  Time is advanced in
"chunks" of length ell = 1.6 * (lattice scale).  At each chunk the earliest
disk intersection is searched in the 5x5 neighbourhood (in lattice indices)
of the nearest centre to the chunk start.  Completeness argument: any disk
hit at parameter t <= ell has its centre within ell + 1 of the chunk start,
hence within ell + 1 + (half cell diagonal) of the nearest centre; for the
chosen neighbourhood radius and lattice spacings this is covered by the 5x5
index window (verified in the code constants below).  Hits farther than ell
are re-found at the next chunk, so events are processed chronologically.
Exits at the absorbing walls are checked every chunk.

Per-particle capping: a run time cap (chunk count) can be imposed; particles
not exited by the cap are reported as censored (the censored fraction is
returned and should be ~0 for sane parameters).
"""

import numpy as np

SQRT3 = np.sqrt(3.0)
EPS = 1e-9          # min time after a collision before the same disk counts
TOL = 1e-12


def _inside_disk_slab(x, y, dx, d, L):
    """Boolean mask: is (x, y) inside a disk of the triangular slab lattice?

    Checks the nearest centre of each column i0-1..i0+2 (a start point inside
    a disk can only lie in columns i0 or i0+1 of the cell lookup)."""
    i0 = np.floor(x / dx - 0.5).astype(np.int64)
    best = np.full(len(x), np.inf)
    for oi in (-1, 0, 1, 2):
        ci = i0 + oi
        valid = (ci >= 0) & (ci < L)
        cif = np.where(valid, ci, 0)
        cx = (cif + 0.5) * dx
        cyb = (cif & 1) * (d / 2.0)
        cj = np.round((y - cyb) / d).astype(np.int64)
        cy = cj * d + cyb
        dist2 = (x - cx) ** 2 + (y - cy) ** 2
        best = np.where(valid, np.minimum(best, dist2), best)
    return best < 1.0


# --------------------------------------------------------------------------
# Slab geometry (triangular lattice, L columns, absorbing ends)
# --------------------------------------------------------------------------

def simulate_slab(w, L, N, injection="normal", seed=0, max_chunks=10**7,
                  flight_bins=None):
    """Simulate N particles through a slab of L columns.

    injection: "normal" (from x=0 along +x), "isotropic" (from x=0, angles
    in (-pi/2, pi/2)), or "uniform" (uniform initial condition in the slab,
    isotropic directions -- the survival-problem ensemble).

    Returns dict with:
      t_exit   : exit time per particle (inf if censored)
      side     : +1 transmitted (x > X), -1 reflected (x < 0), 0 censored
      ncoll    : number of disk collisions before exit
      censored : number of particles that hit the chunk cap
      flight_hist : (optional) histogram of free-flight lengths
    """
    d = 2.0 + w
    dx = SQRT3 * d / 2.0
    X = L * dx
    ell = 1.6 * d                      # chunk length
    # Completeness argument.  A disk hit at flight parameter t <= ell has its
    # centre within (t + 1) <= ell + 1 of the chunk start p.  The nearest
    # centre c0 is within the Wigner-Seitz circumradius h = d/sqrt(3) of p,
    # so a hit centre is within R = ell + 1 + h of c0.  Centres with lattice
    # index offset (di, dj) sit at distance >= hypot(di*dx, (|dj|-|di|/2)*d)
    # (adjacent columns are offset by d/2 in y).  Choose the window radius
    # `win` so that every centre OUTSIDE the window is farther than R.
    h = d / np.sqrt(3.0)
    R = ell + 1.0 + h
    win = 2 if np.hypot(3.0 * dx, 0.5 * d) >= R else 3
    assert min(np.hypot((win + 1) * dx, 0.5 * d), (win + 1) * d) >= R, \
        "chunk/neighborhood unsafe"

    rng = np.random.default_rng(seed)
    x = np.zeros(N)
    # Injection plane x=0, y uniform over one period [0, d).  When dx < 2
    # (w < wc) the first-column disks protrude slightly past x=0, so a small
    # band of y values would start INSIDE a disk; those positions are
    # rejected (batched resampling).  The rejected set is L-independent and
    # consists of near-head-on shots on the first disk (prompt reflection),
    # so it shifts O(1) prefactors but not the L-scaling.
    fb2 = 1.0 - (0.5 * dx) ** 2
    y = rng.random(N) * d
    if fb2 > 0.0:
        fb = np.sqrt(fb2)
        bad = (y < fb) | (y > d - fb)
        while bad.any():
            m = int(bad.sum())
            y[bad] = rng.random(m) * d
            bad = (y < fb) | (y > d - fb)
    if injection == "normal":
        vx = np.ones(N)
        vy = np.zeros(N)
    elif injection == "isotropic":
        phi = rng.uniform(-np.pi / 2.0, np.pi / 2.0, N)
        vx = np.cos(phi)
        vy = np.sin(phi)
    elif injection == "uniform":
        # Uniform initial condition in the slab: x ~ U[0,X), y ~ U[0,d),
        # direction isotropic over the full circle.  Starts inside a disk are
        # rejected (batched).  Only columns i0 and i0+1 of the cell lookup can
        # contain the start point, so the check over i0-1..i0+2 is exhaustive.
        x = rng.random(N) * X
        y = rng.random(N) * d
        phi = rng.uniform(0.0, 2.0 * np.pi, N)
        vx = np.cos(phi)
        vy = np.sin(phi)
        inside = _inside_disk_slab(x, y, dx, d, L)
        while inside.any():
            m = int(inside.sum())
            x[inside] = rng.random(m) * X
            y[inside] = rng.random(m) * d
            phi = rng.uniform(0.0, 2.0 * np.pi, m)
            vx[inside] = np.cos(phi)
            vy[inside] = np.sin(phi)
            inside = _inside_disk_slab(x, y, dx, d, L)
    else:
        raise ValueError(injection)

    t = np.zeros(N)
    ncoll = np.zeros(N, dtype=np.int64)
    alive = np.ones(N, dtype=bool)
    t_exit = np.full(N, np.inf)
    side = np.zeros(N, dtype=np.int8)
    ncoll_exit = np.zeros(N, dtype=np.int64)
    last_i = np.full(N, -99, dtype=np.int64)
    last_j = np.full(N, -99, dtype=np.int64)
    flight = np.zeros(N)              # current free-flight length accumulator

    if flight_bins is not None:
        edges = np.asarray(flight_bins, dtype=float)
        fhist = np.zeros(len(edges) - 1, dtype=np.int64)

    di = np.arange(-win, win + 1)
    offs_i = np.repeat(di, 2 * win + 1)
    offs_j = np.tile(di, 2 * win + 1)

    nchunk = 0
    while alive.any() and nchunk < max_chunks:
        nchunk += 1
        idx = np.nonzero(alive)[0]
        xa = x[idx]; ya = y[idx]; vxa = vx[idx]; vya = vy[idx]

        # --- exit times -------------------------------------------------
        t_ex = np.where(vxa > TOL, (X - xa) / np.where(vxa > TOL, vxa, 1.0),
                        np.where(vxa < -TOL, (0.0 - xa) / np.where(vxa < -TOL, vxa, 1.0), np.inf))

        # --- nearest lattice cell --------------------------------------
        i0 = np.floor(xa / dx - 0.5).astype(np.int64)
        i0 = np.clip(i0, 0, L - 1)
        yo = ya - (i0 & 1) * (d / 2.0)
        j0 = np.floor(yo / d).astype(np.int64)

        # --- earliest disk intersection in 5x5 window ------------------
        best_t = np.full(len(idx), np.inf)
        best_i = np.zeros(len(idx), dtype=np.int64)
        best_j = np.zeros(len(idx), dtype=np.int64)
        cx0 = (i0[:, None] + offs_i[None, :] + 0.5) * dx  # (n, nwin)
        cy0 = (j0[:, None] + offs_j[None, :]) * d + ((i0[:, None] + offs_i[None, :]) & 1) * (d / 2.0)
        # columns i outside [0, L-1] are empty: mask them
        valid = (i0[:, None] + offs_i[None, :] >= 0) & (i0[:, None] + offs_i[None, :] <= L - 1)
        rx = xa[:, None] - cx0
        ry = ya[:, None] - cy0
        b = rx * vxa[:, None] + ry * vya[:, None]
        c2 = rx * rx + ry * ry - 1.0
        disc = b * b - c2
        hit = (disc >= 0.0) & valid
        sq = np.sqrt(np.where(hit, disc, 0.0))
        r1 = -b - sq
        r2 = -b + sq
        # only FORWARD intersections count; a disk behind the particle has
        # both roots <= 0 and must not contaminate the argmin.  (r2 fallback
        # covers the unphysical-but-possible case of a particle numerically
        # inside a disk: it leaves through the far side.)
        thit = np.where(r1 > EPS, r1, np.where(r2 > EPS, r2, np.inf))
        # skip the disk just left (re-hit guard)
        same_last = (i0[:, None] + offs_i[None, :] == last_i[idx][:, None]) & \
                    (j0[:, None] + offs_j[None, :] == last_j[idx][:, None])
        thit = np.where(same_last & (thit < 1e-6), np.inf, thit)
        thit = np.where(hit, thit, np.inf)
        k = np.argmin(thit, axis=1)
        rows = np.arange(len(idx))
        best_t = thit[rows, k]
        best_i = (i0[:, None] + offs_i[None, :])[rows, k]
        best_j = (j0[:, None] + offs_j[None, :])[rows, k]
        finite = np.isfinite(best_t) & (best_t > EPS)

        # --- resolve the chunk -----------------------------------------
        # a collision earlier in the chunk than the wall takes precedence
        do_coll = finite & (best_t <= ell) & (best_t < t_ex)
        do_exit = (t_ex <= ell) & ~do_coll
        advance = ell

        # exits
        ex = do_exit
        if ex.any():
            ie = idx[ex]
            tt = t[ie] + t_ex[ex]
            t_exit[ie] = tt
            side[ie] = np.where(vx[ie] > 0, 1, -1)
            ncoll_exit[ie] = ncoll[ie]
            alive[ie] = False
            if flight_bins is not None:
                fl = flight[ie] + np.minimum(t_ex[ex], ell)
                bi = np.searchsorted(edges, fl, side="right") - 1
                bi = np.clip(bi, 0, len(fhist) - 1)
                np.add.at(fhist, bi, 1)

        # collisions
        co = do_coll & ~ex
        if co.any():
            ic = idx[co]
            tc = best_t[co]
            xc = xa[co] + vxa[co] * tc
            yc = ya[co] + vya[co] * tc
            # contact normal from the best disk
            cxh = (best_i[co] + 0.5) * dx
            cyh = best_j[co] * d + (best_i[co] & 1) * (d / 2.0)
            nx = xc - cxh
            ny = yc - cyh
            nn = np.hypot(nx, ny)
            nx /= nn; ny /= nn
            dot = vxa[co] * nx + vya[co] * ny
            vx[ic] = vxa[co] - 2.0 * dot * nx
            vy[ic] = vya[co] - 2.0 * dot * ny
            x[ic] = xc + EPS * nx          # nudge off the surface
            y[ic] = yc + EPS * ny
            t[ic] = t[ic] + tc
            ncoll[ic] += 1
            last_i[ic] = best_i[co]
            last_j[ic] = best_j[co]
            flight[ic] += tc
            if flight_bins is not None:
                fl = flight[ic]
                bi = np.searchsorted(edges, fl, side="right") - 1
                bi = np.clip(bi, 0, len(fhist) - 1)
                np.add.at(fhist, bi, 1)
                flight[ic] = 0.0

        # advance the rest of the chunk (no event within ell)
        adv = ~ex & ~co
        if adv.any():
            ia = idx[adv]
            x[ia] = xa[adv] + vxa[adv] * advance
            y[ia] = ya[adv] + vya[adv] * advance
            t[ia] = t[ia] + advance
            flight[ia] += advance

    censored = int(alive.sum())
    if censored:
        t_exit[alive] = np.inf
        side[alive] = 0
        ncoll_exit[alive] = ncoll[alive]

    out = dict(t_exit=t_exit, side=side, ncoll=ncoll_exit, censored=censored,
               N=N, params=dict(w=w, L=L, injection=injection, seed=seed,
                               max_chunks=max_chunks))
    if flight_bins is not None:
        out["flight_hist"] = (edges, fhist)
    return out


# --------------------------------------------------------------------------
# Square box geometry (square lattice, absorbing walls)
# --------------------------------------------------------------------------

def simulate_square(r, L, N, seed=0, max_chunks=10**7, flight_bins=None):
    """Disks of radius r on a square lattice (spacing 1, centres at
    (i+1/2, j+1/2), i,j = 0..L-1) inside the box [0,L]^2.  Uniform initial
    position (resampled if inside a disk), isotropic direction, absorbed at
    the walls.  Returns the same dict structure as simulate_slab (including
    the optional flight_hist free-flight histogram)."""
    ell = 1.0
    # Completeness: a hit at t <= ell has centre within ell+1 of the chunk
    # start; nearest centre within the square-cell circumradius sqrt(2)/2;
    # centres outside the 5x5 index window are at distance >= 3 (spacing 1);
    # need 3 >= ell + 1 + sqrt(2)/2 = 2.707.  OK.
    assert 3.0 >= ell + 1.0 + np.sqrt(2.0) / 2.0

    rng = np.random.default_rng(seed)
    # initial positions, rejecting disks (batched resampling)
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
    vx = np.cos(phi); vy = np.sin(phi)
    t = np.zeros(N)
    ncoll = np.zeros(N, dtype=np.int64)
    alive = np.ones(N, dtype=bool)
    t_exit = np.full(N, np.inf)
    side = np.zeros(N, dtype=np.int8)
    ncoll_exit = np.zeros(N, dtype=np.int64)
    last_i = np.full(N, -99, dtype=np.int64)
    last_j = np.full(N, -99, dtype=np.int64)
    flight = np.zeros(N)

    if flight_bins is not None:
        edges = np.asarray(flight_bins, dtype=float)
        fhist = np.zeros(len(edges) - 1, dtype=np.int64)

    di = np.arange(-2, 3)
    offs = np.array([[a, b] for a in di for b in di])

    nchunk = 0
    while alive.any() and nchunk < max_chunks:
        nchunk += 1
        idx = np.nonzero(alive)[0]
        xa = x[idx]; ya = y[idx]; vxa = vx[idx]; vya = vy[idx]

        # exit time (first wall crossing)
        txp = np.where(vxa > TOL, (L - xa) / np.where(vxa > TOL, vxa, 1.0), np.inf)
        txm = np.where(vxa < -TOL, (0.0 - xa) / np.where(vxa < -TOL, vxa, 1.0), np.inf)
        typ = np.where(vya > TOL, (L - ya) / np.where(vya > TOL, vya, 1.0), np.inf)
        tym = np.where(vya < -TOL, (0.0 - ya) / np.where(vya < -TOL, vya, 1.0), np.inf)
        t_ex = np.minimum(np.minimum(txp, txm), np.minimum(typ, tym))

        i0 = np.clip(np.floor(xa).astype(np.int64), 0, L - 1)
        j0 = np.clip(np.floor(ya).astype(np.int64), 0, L - 1)

        best_t = np.full(len(idx), np.inf)
        best_di = np.zeros(len(idx), dtype=np.int64)
        best_dj = np.zeros(len(idx), dtype=np.int64)
        cxi = (i0[:, None] + offs[None, :, 0]) + 0.5
        cyj = (j0[:, None] + offs[None, :, 1]) + 0.5
        valid = (i0[:, None] + offs[None, :, 0] >= 0) & (i0[:, None] + offs[None, :, 0] <= L - 1) & \
                (j0[:, None] + offs[None, :, 1] >= 0) & (j0[:, None] + offs[None, :, 1] <= L - 1)
        rx = xa[:, None] - cxi
        ry = ya[:, None] - cyj
        b = rx * vxa[:, None] + ry * vya[:, None]
        c2 = rx * rx + ry * ry - r * r
        disc = b * b - c2
        hit = (disc >= 0.0) & valid
        sq = np.sqrt(np.where(hit, disc, 0.0))
        r1 = -b - sq
        r2 = -b + sq
        thit = np.where(r1 > EPS, r1, np.where(r2 > EPS, r2, np.inf))
        same_last = (i0[:, None] + offs[None, :, 0] == last_i[idx][:, None]) & \
                    (j0[:, None] + offs[None, :, 1] == last_j[idx][:, None])
        thit = np.where(same_last & (thit < 1e-6), np.inf, thit)
        thit = np.where(hit, thit, np.inf)
        k = np.argmin(thit, axis=1)
        rows = np.arange(len(idx))
        best_t = thit[rows, k]
        best_di = offs[k, 0]; best_dj = offs[k, 1]
        finite = np.isfinite(best_t) & (best_t > EPS)

        do_coll = finite & (best_t <= ell) & (best_t < t_ex)
        do_exit = (t_ex <= ell) & ~do_coll
        advance = ell

        ex = do_exit
        if ex.any():
            ie = idx[ex]
            t_exit[ie] = t[ie] + t_ex[ex]
            # which wall: +x, -x, +y, -y
            wall = np.zeros(len(ie), dtype=np.int8)
            is_yp = t_ex[ex] <= typ[ex] + TOL
            is_ym = t_ex[ex] <= tym[ex] + TOL
            is_xp = t_ex[ex] <= txp[ex] + TOL
            wall = np.where(is_yp, 2, np.where(is_ym, -2, np.where(is_xp, 1, -1)))
            side[ie] = wall
            ncoll_exit[ie] = ncoll[ie]
            alive[ie] = False
            if flight_bins is not None:
                fl = flight[ie] + np.minimum(t_ex[ex], ell)
                bi = np.searchsorted(edges, fl, side="right") - 1
                bi = np.clip(bi, 0, len(fhist) - 1)
                np.add.at(fhist, bi, 1)

        co = do_coll & ~ex
        if co.any():
            ic = idx[co]
            tc = best_t[co]
            xc = xa[co] + vxa[co] * tc
            yc = ya[co] + vya[co] * tc
            bdi = best_di[co]
            bdj = best_dj[co]
            cxh = (i0[co] + bdi) + 0.5
            cyh = (j0[co] + bdj) + 0.5
            nx = xc - cxh; ny = yc - cyh
            nn = np.hypot(nx, ny)
            nx /= nn; ny /= nn
            dot = vxa[co] * nx + vya[co] * ny
            vx[ic] = vxa[co] - 2.0 * dot * nx
            vy[ic] = vya[co] - 2.0 * dot * ny
            x[ic] = xc + EPS * nx
            y[ic] = yc + EPS * ny
            t[ic] += tc
            ncoll[ic] += 1
            last_i[ic] = i0[co] + bdi
            last_j[ic] = j0[co] + bdj
            flight[ic] += tc
            if flight_bins is not None:
                fl = flight[ic]
                bi = np.searchsorted(edges, fl, side="right") - 1
                bi = np.clip(bi, 0, len(fhist) - 1)
                np.add.at(fhist, bi, 1)
                flight[ic] = 0.0

        adv = ~ex & ~co
        if adv.any():
            ia = idx[adv]
            x[ia] = xa[adv] + vxa[adv] * advance
            y[ia] = ya[adv] + vya[adv] * advance
            t[ia] += advance
            flight[ia] += advance

    censored = int(alive.sum())
    if censored:
        t_exit[alive] = np.inf
        side[alive] = 0
        ncoll_exit[alive] = ncoll[alive]

    out = dict(t_exit=t_exit, side=side, ncoll=ncoll_exit, censored=censored,
               N=N, params=dict(r=r, L=L, seed=seed, max_chunks=max_chunks))
    if flight_bins is not None:
        out["flight_hist"] = (edges, fhist)
    return out


# --------------------------------------------------------------------------
# 1D Levy-walk comparison (Larralde et al. model)
# --------------------------------------------------------------------------

def levy_walk(N, X, alpha=2.0, seed=0, uniform_ic=False, lmin=1.0):
    """1D Levy-flight comparator for the Larralde et al. analysis.

    Symmetric steps p(l) ~ l^{-(1+alpha)} on [lmin, X] (lmin absolute,
    microscopic; X the system size).  Following the 1998 paper, TIME IS THE
    STEP COUNT n (they identify time with the number of collisions, valid
    since the mean free path is finite for alpha > 1); the physical time
    t_phys = sum of step lengths is tracked alongside.

    uniform_ic=False: walkers start at x = lmin (a << X, the Sparre-Andersen
    injection set-up; the slab's effective start is the first column, O(d)).
    uniform_ic=True: starts uniform in [lmin, X - lmin) (survival ensemble).

    Sparre-Andersen predictions (step-count units):
      alpha > 2:  T ~ 1/X,            tau_n ~ X
      alpha = 2:  T ~ sqrt(ln X)/X,   tau_n ~ X/sqrt(ln X)   (injection)
      isotropic first step (alpha=1 effective): tau_n ~ X
    """
    rng = np.random.default_rng(seed)
    if uniform_ic:
        x = lmin + rng.random(N) * (X - 2.0 * lmin)
    else:
        x = np.full(N, lmin)
    n = np.zeros(N, dtype=np.int64)        # step count = "time" in the paper
    tphys = np.zeros(N)                   # physical time = sum of lengths
    alive = np.ones(N, dtype=bool)
    n_exit = np.full(N, -1, dtype=np.int64)
    t_exit = np.full(N, np.inf)
    side = np.zeros(N, dtype=np.int8)

    lminA = lmin ** (-alpha)
    XA = X ** (-alpha)

    while alive.any():
        idx = np.nonzero(alive)[0]
        u = rng.random(len(idx))
        l = (u * (lminA - XA) + XA) ** (-1.0 / alpha)
        s = rng.integers(0, 2, len(idx)) * 2 - 1
        nxt = x[idx] + s * l
        n[idx] += 1
        tphys[idx] += l
        out_r = nxt >= X
        out_l = nxt <= 0.0
        done = out_r | out_l
        if done.any():
            idd = idx[done]
            n_exit[idd] = n[idd]
            t_exit[idd] = tphys[idd]
            side[idd] = np.where(out_r[done], 1, -1)
            alive[idd] = False
        rest = ~done
        if rest.any():
            x[idx[rest]] = nxt[rest]

    return dict(n_exit=n_exit, t_exit=t_exit, side=side, N=N,
                params=dict(X=X, alpha=alpha, seed=seed, lmin=lmin,
                            uniform_ic=uniform_ic))