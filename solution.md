# PC-15761 — Survival probability and escape rate of an open infinite-horizon Lorentz gas

**Problem.** Periodic Lorentz gas: unit-speed point particle, periodic array of
disjoint strictly convex scatterers, specular reflections, restricted to a large
bounded region; the particle is absorbed when it leaves the region. Start the
particle uniformly in the region; let P(t) be the probability that it has not
escaped by time t.

* For the **finite-horizon** case rigorous results exist (Demers–Wright–Young):
  P(t) is exponential, P(t) ~ e^{−γ(L)t}, with γ given by a pressure/escape-rate
  variational formula. A diffusion comparison — the slowest Dirichlet mode of
  the region — gives γ ≈ 2π²D/L² for the square box [0,L]² and γ ≈ π²D/X² for
  the slab [0,X] (effectively 1D in x). The slab of this work uses a triangular
  lattice; the square box (§2, §4.4) is the square-lattice geometry.
* **Open problem (infinite horizon)** — posed as Open problem 7 in C. P. Dettmann's
  survey "Diffusion in the Lorentz gas" (arXiv:1402.7010, §5.1): corridors of unbounded free paths produce
  superdiffusive spreading, MSD ~ t ln t. Quantify:
  **(i)** the time dependence of P(t) at fixed L — is it still exponential at long
  times?
  **(ii)** the dependence of the escape rate on L — how do the corridors /
  superdiffusion modify the 1/L² scaling?

Closest prior results: Larralde, Leyvraz, Martínez-Mekler, Rechtman & Ruffo,
"Transmission and Scattering of a Lorentz Gas on a Slab", *Phys. Rev. E* **58**,
4254 (1998) (arXiv:cond-mat/9804289) — but a different set-up (injection into a
slab from the boundary, scattering observables).

---

## 1. Summary of answers

**(i) Over the bulk range, yes — P(t) is near-exponential at fixed L (stretched
β ≈ 0.95–0.99; a pure exponential is an excellent approximation); but the open
slab carries a corridor-induced heavy tail, so its population mean exit time
diverges (logarithmically) and the t→∞ escape rate is 0.** For the
infinite-horizon triangular-lattice slab (w = 1.5) and uniform initial
condition, a single exponential fits P(t) with rmse ~0.01 in ln P over the
bulk, and the fitted rate is flat (drifts ≲6%) as P decreases from 0.8 down to
~2×10⁻³ (N = 5×10⁴; a N = 4×10⁵ probe reaches ~10⁻⁵). The y-periodic vertical
channels (open width dx−2 ≈ 1.03, ~34% of the area at w = 1.5) trap particles
with near-zero x-velocity, giving a heavy power-law-like tail: below P ~ 4×10⁻⁴
a power law beats an exponential fit and the local rate slows (ts/τ̄:
1.23 → 1.51 → 3.42 as P: 10⁻³ → 10⁻⁵; §4.1). The tail P(t) ≳ C/t is
non-integrable, so the population mean exit time diverges (logarithmically) and
the asymptotic rate is 0; the tabulated τ̄ is a **finite-N truncated sample
mean**, and §4.1 reports finite-window rates and truncated means E[t|t<T]
instead of a converged population mean. The infinite-horizon physics does
**not** change the *bulk* shape of P(t) at fixed L; it shows up in the
**L-dependence of the rate** and in the deep-tail / mean behaviour.

**(ii) The 1/L² scaling is modified by a logarithmic factor: the family
γ(L) = A·L⁻²·(ln L)^p is strongly supported, and γ ~ ln L / L² (p = 1) is the
hydrodynamically motivated hypothesis consistent with the data — a numerical
conjecture, not a proven law.** A pure L⁻² law is decisively rejected
(ΔAICc +38 over the six-point slab family, +33 over the square family), but
the exact exponent is not resolved: p ≈ 0.9–1.3 depending on the fit
(p = 0.90 over L = 25…800 for the uniform-IC slab; p = 1 is the best simple
model for the absorbing square of the problem, L = 16–256, free p = 1.03).
The exponents are robust to the rate observable: refits with γ replaced by the
finite-window ln P slope (≈0.75×1/τ̄ for the square, ≈0.85× for the slab)
reproduce b and p within errors (§4.2, §4.4).
This is consistent with the hydrodynamic argument γ ≈ π² D/X² for the slab
(γ ≈ 2π² D/L² for the square box) with a scale-dependent diffusivity
D(L) ∝ ln L — the fingerprint of the superdiffusive MSD ~ t ln t. The
finite-horizon control (w = 0.1 < w_c = 0.3094), included to recover the
clean γ ~ 1/L², is reported in §4.2.

Mechanism: corridor states (unbounded free paths) → superdiffusive spreading →
scale-dependent D(L) ~ ln L → γ ~ D(L)/L² ~ ln L / L².

Relation to Larralde et al. (1998): their scalings (τ ~ X/√ln X normal
incidence, ~X isotropic; T ~ √ln X / X) belong to the **injection ensemble**
(particles incident from the boundary), where the mean residence time is
dominated by prompt exit and Lévy first-step statistics (Katz formula). The
**uniform bulk ensemble** asked for in PC-15761 contains no prompt reflectors;
its mean escape time is set by bulk hydrodynamic transport, τ_unif ~ X²/ln X.
The two ensembles weight the multi-scale survival-time distribution differently;
  both scalings are addressed here; the injection runs (§4.3) are designed to reproduce Larralde's figures.

---

## 2. Set-up and geometry

**Scatterers.** Disks of radius 1 on a triangular lattice, neighbouring centres
at distance d = 2 + w (gap w). Infinite horizon iff w > w_c = 4/√3 − 2 ≈ 0.3094.

**Slab.** Region [0, X] × ℝ with X = L·dx, dx = (√3/2)·d (L columns of disks),
absorbing at x = 0 and x = X, y-periodic (unfolding / Wigner–Seitz cell).
Same geometry as Larralde et al. Fig. 1.

**Square box (second geometry).** Disks of radius r at half-integer positions of
a unit square lattice, box [0, L]², absorbing boundary; infinite horizon for
r < 1/2 (diagonal corridors for r < 1/(2√2)).

**Observables.**
* P(t) = Pr[t_exit > t], uniform initial condition in the allowed region
  (rejection-sampled off the disks).
* γ(L) ≡ 1/τ̄(L), the reciprocal of the **sample mean** exit time
  τ̄ = ⟨t_exit⟩. This is a finite-window observable, distinct from the
  asymptotic escape rate lim_{t→∞}(−d ln P/dt): for the open slab (y-periodic,
  open vertical channels) the latter is 0 and the population mean diverges
  (§4.1), while for the square box (four absorbing walls) the population mean
  is finite. We also report truncated means E[t|t<T] and windowed ln P slopes;
  the family exponents are robust to this choice (§4.2, §4.4).
* Injection-ensemble transmission T and residence time τ (comparison with
  Larralde et al.).
* Free-flight distribution p(r) (accumulated per collision).
* Effective diffusion D_eff = γ L²/(2π²) (square box [0,L]², slowest Dirichlet
  mode 2π²/L²) or γ X²/π² (slab [0,X], effectively 1D in x, mode π²/X²),
  with γ = 1/τ̄ as above (mean-time based).

---

## 3. Numerical methods

Event-driven particle tracking, ensemble-vectorised in NumPy:

* **Chunk marching.** The trajectory is advanced in chunks of length
  ell = 1.6·(lattice scale). Within each chunk the earliest disk intersection
  is found by ray–circle intersection over a 5×5 (w-dependent) neighbourhood of
  Wigner–Seitz cells; the earliest of {collision, wall crossing} is resolved.
  Specular reflection off the disk boundary; absorbing walls checked per chunk.
  Only surviving particles are processed each step, so total work ∝ N·⟨t_exit⟩.
* **Initial conditions.** Uniform: rejection sampling off the disks (slab:
  uniform in the Wigner–Seitz unfolding; box: uniform in [0,L]² off disks).
  Injection: normal (parallel x) and isotropic incidence from the left wall.
* **Statistics.** N = 5×10⁴ per headline run (2×10⁴ / 1×10⁴ at the largest L),
  distinct seeds; SEM/mean of τ ≈ 0.5%. Censoring at max_chunks = 10⁷
  (never triggered in the runs so far).

**Validation.**
* Slab tracker checked against an exhaustive brute-force reference tracer:
  0 mismatches in 60 trajectories (collision sequences and exit times exact).
* Square-box tracker checked against a bit-identical scalar replica
  (0/200 mismatches) and statistically against an independent implementation
  (agreement within 0.06σ, N = 1000).
* Lévy-flight comparator verified against Sparre–Andersen predictions
  (see §5.6).

---

## 4. Results

### 4.1 Time dependence of P(t) at fixed L (question i)

Slab, w = 1.5 (infinite horizon), uniform IC, N = 5×10⁴. τ̄ is the **sample**
mean exit time; for the open slab its population value diverges (deep-tail
probe below), so τ̄ ± sem is a finite-N quantity, not a converged mean.

| L | τ̄ ± sem | median | bulk fit of P(t) | rate drift |
|---|---|---|---|---|
| 25 | 378.9 ± 1.9 | 239 | stretched β≈0.98, rmse 0.006 | ts: 421→430 (P: 0.5→0.002) |
| 50 | 1252.9 ± 6.4 | 770 | stretched β≈0.97, rmse 0.007 | ts: 1403→1486 (drift +6%) |
| 100 | 4297.8 ± 22.1 | 2608 | stretched β≈0.99, rmse 0.011 | ts: 4923→4963 (flat) |

* **Bulk shape.** Over P ∈ [0.8, 2×10⁻³] P(t) is near-exponential: a stretched
  exponential with β = 0.95–0.99 fits to rmse ~0.01 in ln P, and a pure
  exponential is an excellent approximation (rmse ~0.01–0.02). With a **matched
  amplitude convention** (both models fit with free amplitude) the stretched
  form is marginally better at every L (L = 50, P ∈ [0.02,0.8]: rmse 0.0073 vs
  0.0115); an earlier claim that the exponential beats the stretched form "by a
  factor 3–8" came from pinning the stretched amplitude at P(0) = 0.999 and is
  retracted (§4.4). A pure power law is far worse over the bulk (rmse ~0.4) —
  there is no power-law regime at fixed L in the bulk. The bulk rate is flat to
  ≲6% over this range.
* **High-N deep-tail probe (N = 4×10⁵, L = 50)** extends the fit to P ~ 10⁻⁵
  (t up to 1.4×10⁵, max/τ̄ ≈ 115). The exponential-like bulk rate holds
  (ts/τ̄ = 1.13–1.18) down to P ~ 2×10⁻³; below that a **power law beats the
  exponential** and the local rate slows (fix_deeptail_fit.py):

  | P-window | ts/τ̄ | θ (P ~ t^{−θ}) | rmse exp | rmse pow | better |
  |---|---|---|---|---|---|
  | 0.2–0.8 | 1.13 | 0.5 | 0.010 | 0.108 | exp |
  | 2×10⁻³–10⁻² | 1.18 | 5.1 | 0.006 | 0.019 | exp |
  | 4×10⁻⁴–2×10⁻³ | 1.23 | 6.5 | 0.015 | 0.009 | pow |
  | 8×10⁻⁵–4×10⁻⁴ | 1.51 | 6.7 | 0.029 | 0.022 | pow |
  | 10⁻⁵–8×10⁻⁵ | 3.42 | 4.2 | 0.120 | 0.097 | pow |

  The crossover at P ~ 4×10⁻⁴ is the corridor-trapped tail. The y-periodic
  vertical channels (open width dx−2 ≈ 1.03, ~34% of the area at w = 1.5) trap
  particles with near-zero x-velocity, which circulate along a channel and reach
  an absorbing wall only after a long time. A tail P(t) ≳ C/t is non-integrable,
  so the **population mean exit time diverges (logarithmically) and the t→∞
  escape rate is 0**. The asymptotic P ~ C/t regime lies below the probe's depth
  (~3 exits under P = 10⁻⁵), so only finite-window rates are quoted.
* **τ̄ is a truncated mean.** Consistently, the sample truncated means keep
  growing with the cut-off and never plateau below τ̄ (L = 800:
  E[t|t<τ̄] = 6.9×10⁴ → E[t|t<5τ̄] = 1.9×10⁵ → E[t|t<10τ̄] = 2.0×10⁵, vs
  τ̄ = 2.0×10⁵), the SEM is inflated over the i.i.d. value (1.16% vs
  1/√N = 1.0% at L = 800), and single lifetimes reach 10–35 τ̄. We therefore
  report finite-window rates and truncated means rather than a converged
  τ̄ ± sem as a population mean.
* Systematic pattern: P(t) lies slightly **below** exp(−t/τ̄) at early times
  (t ≲ 0.4τ̄) and **above** it at late times — the signature of a multi-scale
  mixture (fast near-wall/channel particles + slow bulk). The bulk rate time
  ts ≈ 1450 exceeds the mean τ̄ = 1250 by ~16% (fast component pulls the mean
  down); ts/τ̄ drifts slowly upward with L (1.12 at L=25 → 1.15 at L=100),
  a subleading finite-size correction that does not change the leading
  ln L/L² scaling of either quantity.

### 4.2 System-size dependence of the escape rate (question ii)

Slab, uniform IC:

| L | X = L·dx | τ̄ (sample mean) | γ = 1/τ̄ | τ̄·ln(X)/X² | γ·X²/ln X |
|---|---|---|---|---|---|
| 25 | 75.8 | 378.9 ± 1.9 | 2.639×10⁻³ | 0.286 | 3.50 |
| 50 | 151.6 | 1252.9 ± 6.4 | 7.981×10⁻⁴ | 0.274 | 3.65 |
| 100 | 303.1 | 4297.8 ± 22.1 | 2.327×10⁻⁴ | 0.267 | 3.74 |
| 200 | 606.2 | 15114.2 ± 124.7 | 6.616×10⁻⁵ | 0.264 | 3.79 |
| 400 | 1212.4 | 55088.0 ± 448.2 | 1.815×10⁻⁵ | 0.266 | 3.76 |
| 800 | 2424.9 | 201607.5 ± 2333.2 | 4.960×10⁻⁶ | 0.267 | 3.74 |

Ratios: τ(50)/τ(25) = 3.31, τ(100)/τ(50) = 3.43, τ(200)/τ(100) = 3.52,
τ(400)/τ(200) = 3.64, τ(800)/τ(400) = 3.66, vs X²/lnX prediction
3.45, 3.51, 3.57, 3.61, 3.64 — within 1–4%. The prefactor τ·ln(X)/X²
drifts from 0.286 (L=25) but stabilises at 0.264–0.267 for L ≥ 100
(equivalently γ·X²/ln X ≈ 3.7–3.8): a subleading finite-size correction
saturates, leaving the leading asymptotics γ ≈ 3.76·ln X / X², i.e.
γ ~ ln X / X² (equivalently D_eff = γX²/π² ≈ 0.38·ln X — prefactor
3.76/π² ≈ 0.38, a logarithmically divergent diffusivity). Family fit over
L = 25…800 (6 points): γ ∝ L^{−1.81±0.01}·
(ln L)^{0.90}, i.e. consistent with γ ∝ ln L / L² (the effective power −1.81
equals −2 + p/ln L at L ≈ 150). Two-parameter fit of τ: τ ∝ L^{2.08}·(ln L)^{−1.27}
≈ L²/ln L, matching the hydrodynamic self-consistency prediction X² ~ D(τ)·τ
with D ~ ln.

The tabulated γ = 1/τ̄ uses the **sample** mean exit time; for the open slab
(§4.1) the population mean diverges, so this is a finite-window observable. The
scaling is nonetheless robust to the rate observable: refitting the family with γ
replaced by the windowed ln P slope (≈0.80–0.87·(1/τ̄), nearly L-independent)
gives b = 1.81–1.84 and p = 0.80–0.90 across P-windows [0.03,0.1], [0.01,0.03],
[0.003,0.01] — the same L^{−1.81}(ln L)^{≈0.9} family, only the amplitude shifts
by the nearly constant slope/mean ratio.

Finite-horizon control (w = 0.1, uniform IC, N = 2×10⁴, reduced to 10⁴ (L = 100) and 5×10³ (L = 200) to bound runtime): γ ∝ L^{−2.017±0.006} (L = 25–200, 4 points) with log-correction exponent p = −0.07 ≈ 0 — a clean γ ~ L⁻², no logarithmic factor, as expected below the infinite-horizon threshold.  τ quadruples per doubling of L (ratios 4.01, 4.03, 4.11), and D_eff = γX²/π² = 0.125, 0.125, 0.124, 0.121 (X = L·dx, dx ≈ 1.82) — constant within 4% across the range, in contrast to the ln-divergent D_eff ≈ 0.38·ln X of the infinite-horizon slab (above) and 0.175·ln L of the square (§4.4).  This is the Fickian regime: γ = π²D/X² with a finite, L-independent diffusivity.
Further infinite-horizon widths (uniform IC, N = 2×10⁴, L = 50–200): γ ∝ L^{−1.91±0.01}·(ln L)^{0.40} (w = 0.6) and γ ∝ L^{−1.76±0.02}·(ln L)^{1.10} (w = 2.0) — the same L⁻²(ln L)^p family as w = 1.5, with the correction exponent p growing monotonically with gap width (−0.07, 0.40, 0.90, 1.10 for w = 0.1, 0.6, 1.5, 2.0): wider corridors → longer channelled flights → stronger superdiffusive correction.  With only three points over a factor-4 range these families cannot resolve the logarithmic factor from a pure power law on their own; the six-point w = 1.5 family (L = 25–800) carries the p = 0.90 result.  An explicit model comparison over the six points (model_compare.py; log-space least squares + AICc, the same estimator as above) sharpens what "p = 0.90" does and does not establish: pure γ ∝ L⁻² is decisively rejected (ΔAICc +38.3, systematic residual arc up to 0.37 in ln γ), a free power law L^−1.81 is disfavoured (ΔAICc +20.6), p = 0.90 with free amplitude beats p = 1 fixed (ΔAICc +6.9 in its favour), and the fully free two-parameter fit wins outright (ΔAICc 0; its γ-space parameters b = 2.08, s = 1.27 are the τ-space fit τ ∝ L^2.08·(ln L)^−1.27 quoted above) — the logarithmic correction is strongly supported as a family, but six points do not pin down its exact exponent, and the asymptotic law remains a conjecture.

### 4.3 Injection ensemble — reproduction of Larralde et al. (1998)

Particles are injected on the plane x = 0 (y uniform across the slab
width, disk-overlap rejection applied) with velocity exactly along +x
("normal incidence"); N = 2×10⁵ per run.  τ is averaged over all
injected particles, transmitted or reflected, as in the paper.  The
widths used, w = 0.6, 1.5, 2.0 (unit disk radius), all exceed the
critical gap w_c = 4/√3 − 2 ≈ 0.309, so all three are in the
infinite-horizon regime.  Larralde, Leyvraz, Martínez-Mekler, Rechtman
& Ruffo, "Transmission and scattering of a Lorentz gas on a slab",
Phys. Rev. E 58, 4254 (1998) [arXiv:cond-mat/9804289] predict for
normal incidence (§V): τ ~ L/√(ln L), T ~ √(ln L)/L, flight
distribution p(r) ~ r⁻³, and π(n) ~ n^(−3/2) (Sparre–Andersen) for the
collision number of back-scattered particles; for isotropic incidence
(§VI) the Katz formula forces τ ~ L with no logarithmic correction
while T keeps the √(ln L)/L anomaly (both points verified against the
published text).

| w | L | τ ± sem | T | π(n) slope |
|---|---|---|---|---|
| 0.6 | 25 | 41.07 ± 0.46 | 0.01358 | −1.73 |
| 0.6 | 50 | 79.29 ± 1.23 | 0.00691 | −1.65 |
| 0.6 | 100 | 163.29 ± 3.46 | 0.00400 | −1.58 |
| 0.6 | 200 | 304.55 ± 9.05 | 0.00191 | −1.55 |
| 0.6 | 400 | 641.59 ± 27.20 | 0.00111 | −1.56 |
| 1.5 | 25 | 68.08 ± 0.47 | 0.03539 | −1.96 |
| 1.5 | 50 | 130.65 ± 1.23 | 0.02015 | −1.81 |
| 1.5 | 100 | 249.17 ± 3.18 | 0.01113 | −1.68 |
| 1.5 | 200 | 479.99 ± 8.41 | 0.00602 | −1.64 |
| 1.5 | 400 | 948.75 ± 22.68 | 0.00367 | −1.60 |
| 1.5 | 800 | 2027.90 ± 64.29 | 0.00228 | −1.55 |
| 2.0 | 25 | 93.13 ± 0.54 | 0.05216 | −2.12 |
| 2.0 | 50 | 178.21 ± 1.39 | 0.02949 | −2.00 |
| 2.0 | 100 | 341.96 ± 3.61 | 0.01611 | −1.72 |
| 2.0 | 200 | 655.70 ± 9.42 | 0.00885 | −1.69 |
| 2.0 | 400 | 1299.26 ± 25.34 | 0.00501 | −1.58 |

Fits (same estimators as §4.2; see fig4_larralde_injection.png):

* Escape rate: γ ∝ L^(−0.987±0.014) (w = 0.6), L^(−0.972±0.014)
  (w = 1.5), L^(−0.948±0.006) (w = 2.0) — leading order τ ∝ L,
  as predicted.
* Two-parameter fits T = A·L^(−b)·(ln L)^s and τ = A·L^(−b_τ)·(ln L)^s:
  b = 0.83±0.32 / 0.53±0.13 / 0.85±0.07 and s_τ = −0.42±0.79 /
  −1.07±0.40 / −0.39±0.19 (w = 0.6 / 1.5 / 2.0).  The negative s_τ has
  the sign of the predicted L/√(ln L) suppression, but over
  L = 25–400(800) the error bars do not resolve the 1/√ln L factor
  from a pure power law; the w = 1.5 transmission decays more slowly
  than L⁻¹ (b = 0.53±0.13), the largest deviation from T ~ √(ln L)/L.
* Larralde's own test variables: (T·L)² grows with ln L for w = 1.5
  (slope +0.68) and w = 2.0 (+0.81), nearly flat for w = 0.6 (+0.03);
  (τ/L)² declines mildly for w ≥ 1.5 (slopes −0.37, −1.24) and is flat
  for w = 0.6 (−0.07).  The directions agree with the predicted
  logarithmic corrections; the magnitudes are pre-asymptotic,
  consistent with the paper's own large-L tests (N = 10⁷, L up to
  1500).
* Sparre–Andersen: π(n) slopes drift from ≈ −2.0 at small L to
  −1.55…−1.58 at the largest L, approaching the predicted −3/2.

Verdict: the leading-order laws (τ ∝ L, T → 0, π(n) → n^(−3/2)) are
reproduced; the asymptotic logarithmic structure is only partially
resolved at accessible system sizes.

Finite-horizon injection control (w = 0.1 < w_c, normal incidence, N = 10⁵, L = 25–200; fig4_larralde_injection.png, “norm, w=0.1”): τ/L ≈ 1.14–1.33 and γ ∝ L^{−1.04±0.04} — below the critical gap the injected particles still escape ballistically, τ ∝ L with no logarithmic suppression, in contrast to the Fickian uniform-IC control of §4.2 (γ ∝ L^{−2.017±0.006}): directional injection makes the escape traversal-limited rather than diffusion-limited.

Isotropic incidence (velocity angle φ uniform on (−π/2, π/2), so every particle enters the slab; N = 2×10⁵ per run), w = 1.5:

| L | τ ± sem | τ/L | T | (T·L)² |
|---|---|---|---|---|
| 25 | 69.68 ± 0.72 | 2.79 | 0.03959 ± 0.00044 | 0.98 |
| 50 | 131.80 ± 1.23 | 2.64 | 0.02269 ± 0.00033 | 1.29 |
| 100 | 266.67 ± 3.88 | 2.67 | 0.01271 ± 0.00025 | 1.62 |
| 200 | 541.25 ± 9.16 | 2.71 | 0.00762 ± 0.00019 | 2.32 |
| 400 | 1127.65 ± 25.21 | 2.82 | 0.00450 ± 0.00015 | 3.24 |
| 800 | 2259.49 ± 67.54 | 2.82 | 0.00293 ± 0.00012 | 5.48 |

Family fit over L = 25–800: γ ∝ L^{−1.012±0.010} — strictly linear survival time with no logarithmic correction, confirming §VI's prediction that isotropic incidence removes the log correction to τ (the equal-angle Katz argument: the mean residence time then scales exactly as the phase-space volume ~ L).  Normal incidence, by contrast, requires the L/√(ln L) suppression fitted above (s_τ < 0).  τ/L is flat at 2.6–2.8.

Transmission: §VI reports that T retains the normal-incidence peculiar behaviour — T ~ √(ln L)/L, equivalently (T·L)² ~ ln L.  Our (T·L)² grows from 0.98 to 5.48 over ln L = 3.2–6.7 (mean slope +1.3): the direction agrees, but the growth is not linear in ln L over our range (the local slope drifts upward) and T·L/√(ln L) is not constant (0.55 → 0.91).  At N = 2×10⁵ — the paper uses 10⁷ — and L ≤ 800 the √(ln L)/L law for T is only partially resolved; the leading statements are τ ∝ L and T → 0, matching the verdict above.  The w = 0.6 isotropic family (L = 50–400) shows the same pattern: τ/L ≈ 1.17–1.25 (flat), T·L ≈ 0.28 → 0.38 (mild growth).

### 4.4 Square box (second geometry)

L×L square box, disk radius r = 0.3 (infinite horizon), uniform bulk
initial conditions, N = 10⁵ (5×10⁴ at L = 256):

| L | τ̄ ± sem | γ = 1/τ̄ | D_eff = γL²/(2π²) |
|---|---|---|---|
| 16 | 27.58 ± 0.10 | 3.626×10⁻² | 0.4703 |
| 32 | 86.89 ± 0.33 | 1.151×10⁻² | 0.5970 |
| 64 | 286.67 ± 1.13 | 3.488×10⁻³ | 0.7239 |
| 128 | 985.10 ± 3.92 | 1.015×10⁻³ | 0.8426 |
| 256 | 3475.11 ± 19.70 | 2.878×10⁻⁴ | 0.9554 |

D_eff(L) = γL²/(2π²) grows with L: a linear fit in ln L gives
D_eff = 0.175·ln L − 0.012, and D_eff(256)/D_eff(16) = 2.03 against
ln(256)/ln(16) = 2.00 — a logarithmically diverging diffusivity at
scale L, i.e. superdiffusive transport (MSD ~ t·ln t) in the square
geometry too, matching the slab uniform-IC law γ ~ ln L / L² (here
γ = 2π²·D_eff(L)/L²).  An explicit model comparison over these five points
(model_compare.py; log-space least squares + AICc) supports the log law but
does not establish it uniquely: pure γ ∝ L⁻² is decisively disfavoured
(ΔAICc +33.3; residual arc up to 0.39 in ln γ, i.e. ~50% in γ), while
γ = A·ln L/L² with p = 1 fixed is the best simple model (max residual 1.6%;
free p = 1.03 disfavoured by ΔAICc +3.4; a free power law L^−1.75 by
ΔAICc +19.3; the fully free two-parameter fit by ΔAICc +6.7 — three
parameters on five points).  With a lever arm of only a factor 16 in L, the
logarithmic correction is supported but its exact form remains a conjecture;
and it is this square family — not the larger slab range — that supports the
square's γ law (the §4.2 slab fit is a different geometry).  The local τ
exponents drift 1.66 → 1.82 over
L = 16–256, slower than L² because D_eff itself grows.

**P(t) shape — retraction.** The earlier claim that "the exponential fit is
best for L ≥ 128" was an artifact of the amplitude convention: the exponential
was fit with a free amplitude while the stretched form was pinned at
P(0) = 0.999. With a **matched convention** (both amplitudes free) the stretched
exponential fits better at **every** L, not just small L: for P ∈ [0.02,0.8] the
rmse is 0.042 vs 0.022 (L = 256), 0.043 vs 0.019 (L = 128), 0.034 vs 0.010
(L = 16), with β ≈ 0.88–0.91 (rising to β ≈ 0.95–1.05 in deeper windows). We
withdraw the "exponential best at large L" statement; the square P(t) is a
stretched exponential (β < 1) throughout, approaching exponential only in the
deepest tail (fig3_square_tau.png, fig3b_square_survival.png).

**Slope vs. 1/τ̄ (distinct observables).** γ = 1/τ̄ above is the reciprocal
*mean* exit time. The square is a four-wall box, so its population mean is
**finite** (y is bounded; the vertical channels terminate at the absorbing walls
and act as escape lanes, not divergent corridors) — but the windowed ln P
*slope* is a different, finite-window observable and is smaller:
slope/(1/τ̄) = 0.75–0.78 across P ∈ [0.03,0.1] for every L (L = 128:
7.6×10⁻⁴ ± 3×10⁻⁶ vs 1/τ̄ = 1.02×10⁻³; a resampling CI on the deeper window
P ∈ [0.01,0.002], 7.5×10⁻⁴ ± 3×10⁻⁵, also excludes 1/τ̄). The slope below 1/τ̄
reflects the stretched (β < 1) shape of P(t) — a pre-asymptotic effect, not a
divergent mean. Crucially the *family exponent* is robust to this choice:
fitting γ = A·L^{−b}(ln L)^p with the windowed slope instead of 1/τ̄ gives
b = 1.757–1.762, p = 0.96–0.98 (vs b = 1.746 ± 0.019, p = 1.025 for 1/τ̄) —
the L⁻²·log law is unchanged, only the amplitude shifts by the nearly
L-independent slope/mean ratio.

### 4.5 Free-flight distribution p(r)

Runs: slab w = 1.5 (normal injection, L = 100, N = 10⁶), square r = 0.3 (L = 64, N = 2×10⁵), slab w = 0.1 (L = 100, N = 2×10⁵); log-spaced flight histograms (60 bins, r ∈ [0.5, 2×10⁴]), tail slope fitted over bins with > 20 counts and r > 2 (fig5_flight_distributions.png).

* Slab w = 1.5: tail slope −3.02 — the p(r) ~ r⁻³ tail is confirmed (Bunimovich–Sinai; Larralde et al.'s flight statistics).
* Square r = 0.3: slope −3.25 — somewhat steeper, but the fit range is capped by the box (chords ≤ L√2 ≈ 90) with 2×10⁵ samples; we do not claim a distinct square-lattice exponent.
* Slab w = 0.1 (finite horizon): every flight is bounded by r < 2.1 — the lattice-spacing scale — and no bin beyond r = 2 holds more than 20 counts, so the log–log tail fit finds no scaling region at all.  Counts are concentrated over r ∈ [0.5, 2.1] with geometric shell structure (a nearly empty bin at r ≈ 1.2–1.4 flanked by populated ones): a rapidly decaying, bounded flight distribution — the finite-horizon counterpart of the r⁻³ tail.

### 4.6 Lévy-flight comparator

Discrete-time symmetric Lévy flights (time = step count, following Larralde's
identification), step distribution p(l) ~ l^{−(1+α)} on [1, X]:

* α = 2, injection at a = 1 ≪ X (Sparre–Andersen set-up): T ~ √(ln X)/X and
  mean exit step count τ_n ~ X/√(ln X), up to O(1) prefactors.
* α = 3, injection: τ_n ~ X exactly (α > 2, finite step variance); the naive
  point martingale T = a/X underestimates T — flights of length up to X taken
  deep inside the interval land far below 0, so the exit-position balance
  T·E[pos|right] + (1−T)·E[pos|left] = a pushes T above a/X by an O(1) factor.
* Uniform IC, α = 2: τ_n ~ X²/(12 ln X) up to a still-drifting prefactor
  (T = 1/2 at every X, as symmetry requires).

Full scan (N = 10⁶ per run; levy2_unif at X = 10⁴ omitted — extrapolated runtime ≈ 17 h):

| X | τ_n (α=2 inj) | τ_n√(ln X)/X | T (α=2 inj) | T·X/√(ln X) | τ_n (α=3 inj) | τ_n/X | T·X (α=3) | τ_n (α=2 unif) | 12 τ_n ln X/X² |
|---|---|---|---|---|---|---|---|---|---|
| 100 | 33.3 | 0.72 | 0.0257 | 1.20 | 59.5 | 0.595 | 1.69 | 243.9 | 1.35 |
| 300 | 87.8 | 0.70 | 0.00962 | 1.21 | 178.4 | 0.595 | 1.76 | 1627 | 1.24 |
| 1000 | 260.3 | 0.68 | 0.00325 | 1.24 | 587.3 | 0.587 | 1.79 | 14173 | 1.17 |
| 3000 | 726.8 | 0.69 | 0.00113 | 1.20 | 1766 | 0.589 | 1.85 | 106896 | 1.14 |
| 10000 | 2323 | 0.71 | 0.000389 | 1.28 | 6355 | 0.636 | 1.76 | … | … |

Verdict.  (i) α = 2 injection: τ_n√(ln X)/X = 0.68–0.72 and T·X/√(ln X) =
1.20–1.28 over X = 100–10⁴ — both ratios constant to within a few percent
across two decades, so the Sparre–Andersen pair τ_n ~ X/√ln X, T ~ √(ln X)/X
is confirmed up to fixed prefactors (≈ 0.70 and ≈ 1.2).
(ii) α = 3 injection: τ_n/X = 0.587–0.636 — linear in X, as the α > 2 (finite-
variance) prediction requires; T·X = 1.69–1.85 sits well above the naive
martingale value 1 — the O(1) excess B = T·X − 1 grows slowly with X (within
errors at the largest X) and is the overshoot correction from deep backward
exits. The α = 3 X = 10⁴ point (τ_n = 6355, τ_n/X = 0.636) continues the
linear trend.
(iii) Uniform IC, α = 2: 12 τ_n ln X/X² falls from 1.35 to 1.14 (X = 100–3000)
— the X²/ln X law holds within ~15% with a prefactor still drifting toward its
asymptote; T = 0.500 (spread 0.001 over the four X), exactly as symmetry
requires.

---

## 5. Theoretical interpretation

**Finite horizon.** Normal diffusion with finite D; Demers–Wright–Young give the
escape rate for finite-horizon periodic Lorentz gases with holes; the diffusive
estimate for a slab of width X is γ ≈ π²D/X² (the slowest Dirichlet mode
sin(πx/X); the square box gives 2π²D/L²). Our finite-horizon control
(w = 0.1, uniform IC) reproduces this cleanly: γ ∝ L^{−2.017±0.006} over L = 25–200 with log-correction exponent p ≈ 0, and D_eff = γX²/π² = 0.125 → 0.121 — constant to within 4%, a finite L-independent diffusivity exactly as the diffusive estimate assumes, in contrast to the ln-divergent D_eff of the infinite-horizon families.

**Infinite horizon — hydrodynamic argument.** Corridor states produce
superdiffusive spreading, MSD(t) ~ D·t·ln t (Bunimovich–Sinai; Dettmann survey).
A particle started in the bulk must transport a distance ~X to reach an
absorbing wall; self-consistency X² ~ D(τ)·τ with D(τ) ~ ln τ gives
τ ~ X²/ln X, hence γ ~ ln X / X². Equivalently, in the hydrodynamic picture
γ ≈ π²D(X)/X² for the slab (γ ≈ 2π²D(L)/L² for the square box), with a
scale-dependent diffusivity D ∝ ln evaluated at the system size. Our
uniform-IC fits — p = 0.90 over L = 25…800 (slab), p = 1 the best simple model
(square) — are consistent with this, though the exact exponent is not pinned
down (§4.2, §4.4).

**Why P(t) is near-exponential over the bulk range — and what happens beyond.**
A leading transfer-operator eigenvalue γ₁(L) > 0 (a spectral gap at fixed L) is
a possible interpretation of the bulk near-exponential (stretched β ≈ 0.95–0.99
for the slab): the corridor physics would renormalise γ₁(L) ~ ln L/L² rather
than destroy the gap. This remains a conjecture. For the **open slab** the gap
does not survive to t→∞: the y-periodic vertical channels trap particles with
near-zero x-velocity, the survival develops a heavy tail P(t) ≳ C/t (§4.1), and
the population mean exit time diverges (logarithmically) with asymptotic rate 0
— the spectral-gap picture holds only over the bulk range (down to
P ~ 10⁻³–10⁻⁵). For the **square box** (four absorbing walls, finite mean) the
tail is a pre-asymptotic stretched correction (β ≈ 0.88–0.91 wide-window), not
a divergence. In both geometries the family law γ ~ ln L/L² is a statement
about the reciprocal mean exit time (a finite-window observable) and is robust
to using the windowed ln P slope instead (§4.2, §4.4).

**Relation to Larralde et al. (1998).** Their injection ensemble measures the
mean residence time of particles *incident from the boundary*, dominated by
prompt exit and by the Lévy first-step statistics: normal incidence gives
τ ~ X/√ln X (Sparre–Andersen with τα ~ X²/ln X), isotropic incidence gives
τ ~ X exactly (Katz formula: ∫ residence time over entry points = phase-space
volume ~ L; equivalently the isotropic first-step distribution has an x⁻² tail).
The uniform bulk ensemble of PC-15761 has no prompt reflectors: every particle
must hydrodynamically transport across the corridor network, giving
τ ~ X²/ln X. The ensemble-dependence of the *mean* is compatible with an
ensemble-independent asymptotic rate only through the prefactor
τ = C/γ₁ + transients; the two ensembles have very different overlaps C with
the slow escape mode. Both are reproduced in §4.3/§4.6.

---

## 6. Conclusions

1. At fixed L the survival probability of the open infinite-horizon Lorentz gas
   is **near-exponential over the bulk range** (stretched β ≈ 0.95–0.99 for the
   slab; resolved down to P ~ 2×10⁻³ at N = 5×10⁴, rate flat to ≲6% there).
   Beyond the bulk, the y-periodic vertical channels produce a corridor-trapped
   heavy tail: a power law beats the exponential below P ~ 4×10⁻⁴ and the local
   rate slows (ts/τ̄: 1.23 → 3.42 by P ~ 10⁻⁵ at N = 4×10⁵). The tail
   P(t) ≳ C/t is non-integrable, so the **population mean exit time diverges
   (logarithmically) and the asymptotic escape rate is 0**; the tabulated τ̄ is
   a finite-N truncated sample mean, reported with finite-window rates and
   truncated means (§4.1).
2. The escape rate crosses over from the finite-horizon γ ~ 1/L² to the
   infinite-horizon regime: the family γ = A·L⁻²·(ln L)^p with a logarithmic
   correction is strongly supported — a pure L⁻² law is decisively rejected
   (ΔAICc +38 slab, +33 square) — but the exact exponent is not resolved
   (p ≈ 0.9–1.3 depending on the fit). γ ~ ln L / L² (p = 1) is the
   hydrodynamically motivated hypothesis consistent with the data (γ ≈ π²D/X²
   for the slab, 2π²D/L² for the square, D ∝ ln L, i.e. the superdiffusive
   MSD ~ t ln t) — numerical evidence, not a proof.
3. The injection-ensemble scalings of Larralde et al. (1998) are reproduced and
   distinguished from the bulk-uniform result: the mean escape time is
   ensemble-dependent, the asymptotic rate is not.

## 7. References

Sources actually opened and used for this work:
* OpenRSI Physics Commons — problem PC-15761 and the submission protocol
  (`openrsi.foundation/openrsi-physics/join.txt`, `commons_founding.json`,
  `shared/template_submit_solution.yml`).
* C. P. Dettmann, "Diffusion in the Lorentz gas", arXiv:1402.7010
  (§5.1 "Escape from finite domains", Open problem 7) — source of the problem
  statement and of the MSD ~ t ln t superdiffusion statement.
* H. Larralde, F. Leyvraz, G. Martínez-Mekler, R. Rechtman, S. Ruffo,
  "Transmission and Scattering of a Lorentz Gas on a Slab", Phys. Rev. E 58,
  4254 (1998); arXiv:cond-mat/9804289 — finite/infinite-horizon scaling, the
  Lévy-walk comparator, and the Sparre Andersen persistence argument (as used
  there).

Background invoked but **not** opened directly (cited only as referenced by the
problem statement / Dettmann review):
* M. F. Demers, "Escape rates and physical measures for the infinite horizon
  Lorentz gas with holes" (2013 preprint), cited as [Dem13] in the Dettmann
  review; the problem statement attributes the finite-horizon rigorous escape
  rate to Demers–Wright–Young. Neither paper was opened for this work.
* Infinite-horizon dynamics and logarithmically diverging diffusion
  (Bunimovich–Sinai); the n^{-3/2} Sparre Andersen theorem as presented in
  Larralde et al. (1998).

## 8. Reproducibility

All code, data and figures in `PC-15761/`:
* `lorentz_open.py` — simulators (slab, square box, Lévy flights);
* `production.py` — campaign runner (resume support);
* `analysis.py`, `plot_figs.py` — analysis and figures;
* `model_compare.py` — γ(L) family model comparison (log-space LS + AICc);
* `fix_deeptail_fit.py` — §4.1 deep-tail windowed fits (exponential vs power
  law, free amplitudes); reads `runs/deeptail_w15_L50_N4e5.npz`;
* `test_reference.py`, `test_verify3.py`, `test_verify4.py` — validation;
* `runs/deeptail_w15_L50_N4e5.npz` — the N = 4×10⁵ deep-tail probe of §4.1
  (per-run exit times); the full campaign raw output is regenerable with
  `production.py` and is summarised in `results.json`;
* `results.json`, `figs/*.png` — analysis output.