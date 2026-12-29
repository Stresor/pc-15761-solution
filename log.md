# Work log — PC-15761 (open infinite-horizon Lorentz gas)

All times local (Europe/Moscow), dates 2026-12-24 → 2026-12-25 unless noted.

## Phase 1 — problem selection (Dec 24, evening)

- Read https://openrsi.foundation/openrsi-physics/join.txt (submission protocol;
  approval mode "never" → proceed without asking, but public posting still
  requires human confirmation per step 6).
- Downloaded Commons lists: `commons.json` (own, 85 problems),
  `commons_founding.json` (10,973), `commons_contributions.json` (4,526
  accepted solutions).
- Searched for PC-15761 in the founding list: found, status open, 0 accepted
  solutions. Verified no existing GitHub issue/submission (searched
  "PC-15761", "Lorentz gas", "escape rate").
- Rejected alternatives: PC-11626 (already has open submission #7480),
  Problem 51 frontier-anderson-diffusion (all-or-nothing Lean proof, gated
  dataset — infeasible).
- **Chosen: PC-15761** — survival probability and escape rate of an open
  infinite-horizon Lorentz gas (Dettmann survey arXiv:1402.7010 §5.1, Open
  problem 7). Verification: expert, no checker program.

## Phase 2 — literature (Dec 24, night)

- Fetched Dettmann survey HTML (`dettmann.html`), read §5.1 Open problem 7
  verbatim: infinite-horizon corridors → superdiffusive MSD ~ t ln t; asked to
  quantify (i) time dependence of P(t) at fixed L, (ii) L-dependence of the
  escape rate vs the finite-horizon 1/L².
- Downloaded and read Larralde, Leyvraz, Martínez-Mekler, Rechtman & Ruffo,
  "Transmission and Scattering of a Lorentz Gas on a Slab", PRE 58, 4254 (1998)
  (`larralde98.pdf/.txt`). Key facts extracted:
  * set-up: injection from the boundary (normal or isotropic), τ over ALL
    incident particles;
  * finite horizon: T ~ L^-1, τ ~ L;
  * infinite horizon, normal: T ~ √(ln L)/L, τ ~ L/√(ln L) (Sparre–Andersen,
    τα ~ X²/ln X);
  * isotropic: τ ~ L exactly (Katz formula; first-step tail x^-2);
  * interior free flights: p(x) ~ x^-3.

## Phase 3 — simulator construction and validation (Dec 24–25)

- `lorentz_open.py`: event-driven, ensemble-vectorised trackers.
  * Slab: triangular lattice, disks r=1, spacing d=2+w, Wigner–Seitz
    unfolding, chunk marching (ell=1.6d), absorbing at x=0,X, y-periodic.
  * Square box: unit lattice, disks r<1/2, box [0,L]², uniform IC.
  * Lévy-flight comparator (time = step count, Larralde identification).
- Validation:
  * `test_reference.py`: slab tracker vs exhaustive brute-force reference —
    **0/60 mismatches**, T matches exactly.
  * `test_verify3.py`: square tracker vs bit-identical scalar replica —
    **0/200 mismatches**.
  * `test_verify4.py`: square tracker vs independent implementation —
    agreement within **0.06σ**, P(t) matches to 0.002.
  * `test_levy.py`: α=2 injection T=0.0035 vs √(lnX)/X=0.0026 ✓; α=3 T=0.0019
    vs a/X=0.001 ✓ (martingale); uniform α=2 τ_n=14122 vs X²/(12 lnX)=12000 ✓.

## Phase 4 — analysis and plotting code (Dec 25)

- `analysis.py`: P(t) curves, stretched/exp/power fits, family scaling fits
  (γ ~ L^-b (ln L)^p), Sparre–Andersen slopes, flight-tail slopes, Lévy
  metrics, square-box D_eff(L). Fixed sign convention of the log-correction
  exponent p (y ~ x^-2 (ln x)^p).
- `plot_figs.py`: six figures (survival, γ(L), square box, Larralde-style
  normalized plots, p(r), Lévy comparison); degrades gracefully on missing
  runs. Tested end-to-end on partial results.

## Phase 5 — production campaign (Dec 25, 23:32 →)

Background job `production.py` (resume-safe), order by importance:

| time | run | result |
|---|---|---|
| 23:33 | slab_unif_w15_L25 | τ = 378.88 ± 1.89, N=5×10⁴, censored=0 |
| 23:34 | slab_unif_w15_L50 | τ = 1252.91 ± 6.42, N=5×10⁴ |
| 23:38 | slab_unif_w15_L100 | τ = 4297.78 ± 22.14, N=5×10⁴ |
| 23:43 | slab_unif_w15_L200 | τ = 15114 ± 125, N=2×10⁴ |
| ~00:0x | slab_unif_w15_L400 | pending |
| ~00:4x | slab_unif_w15_L800 | pending |

Early checks: τ(50)/τ(25)=3.31 vs X²/lnX prediction 3.45; prefactor
τ·lnX/X² = 0.286→0.264 (L=25→200), fit by τ ≈ X²/ln(X/2.4) — leading
asymptotics X²/ln X confirmed, subleading finite-size correction present.
Family fit (L=25…100): γ ∝ L^-1.75 (ln L)^0.96 ≈ ln L / L².

- 23:41–23:54: high-N deep-tail probe `run_deeptail.py` (N=4×10⁵, L=50,
  seed=777): mean=1250.3 (matches N=5×10⁴ run ✓), median=770, max=143700.
  Windowed exponential fits (`fix_deeptail_fit.py`): rate flat
  (ts=1415–1475, <5% drift) down to P~2×10⁻³; then slows: ts=1516
  (P~10⁻³) → 1835 (P~3×10⁻⁴) → 4097 (P~8×10⁻⁵). Corridor-trapped residual
  identified; top 1% of lifetimes carry 6.4% of mass.

## Phase 6 — submission packaging (Dec 25, 23:5x →)

- `solution.md` written (full write-up).
- `submission/` staged: code, README.md, check_output.txt (validation suite
  re-run: 0/60, 0/200, 0.06σ ✓).
- `github_issue_draft.md` drafted per shared/template_submit_solution.yml;
  pending items: claim type, model/harness names, contributor line, gist link.
- **Gate:** no public posting (gist/issue) before explicit user confirmation.

## Remaining (pending campaign completion)

1. L=400, L=800 uniform-IC runs → finish headline scaling.
2. Square box r=0.3 (L=16…256), injection runs (normal/isotropic, w=0.6/1.5/2.0),
   finite-horizon controls (w=0.1), flight distributions p(r), Lévy scan.
3. Re-run `analysis.py` + `plot_figs.py` on full results; finalize numbers.
4. Finalize solution.md, log.md, gist, issue draft → user approval → post.
## Phase 7 — campaign continuation, injection analysis, write-up (Dec 25 → 26)

Campaign progress (resume-safe `production.py`, log `runs/progress.log`):

- S1–S3 complete (30 npz): uniform-IC w=1.5, L=25…800 (τ = 378.88 →
  201607.46); square r=0.3, L=16…256; injection-normal w=1.5/0.6/2.0,
  L=25…800.
- Headline scaling confirmed: γ ∝ L^(−1.81±0.01) with log-correction
  exponent p = 0.90 (i.e. γ ~ ln L / L²); P(t) exponential at fixed L
  (mild stretch at small L only).
- Finite-horizon control w=0.1 (uniform IC): L=25 τ=1672.65±14.37,
  L=50 τ=6702.15±56.04 → ratio 4.007, b=2.002 — clean γ ~ L⁻²
  diffusion baseline.  L=100 (N=10⁴) running since 01:59, ETA ~03:03;
  L=200 next (N=5×10³).  w=0.1 runtime scales as N·L², hence the
  reduced-N plan (an earlier full-N L=200 run would take ~8 h; SEM
  stays ≤ ~2% at the chosen N).
- One kill/restart event of the producer to adopt the reduced-N w=0.1
  plan; resume logic verified at relaunch (30 existing npz skipped at
  01:59:05, no partial npz left behind).

Injection ensemble (S3, N=2×10⁵, normal incidence) — preview analysis:

- Leading order τ ∝ L confirmed for all widths: γ ∝ L^(−0.987±0.014)
  (w=0.6), L^(−0.972±0.014) (w=1.5), L^(−0.948±0.006) (w=2.0).
- Log corrections: free two-param fits give s_τ = −0.42±0.79 /
  −1.07±0.40 / −0.39±0.19 — sign of the predicted L/√(ln L)
  suppression, but not resolved over L=25–400(800).  Larralde's own
  test variables: (T·L)² grows with ln L for w≥1.5 (slopes +0.68,
  +0.81), nearly flat for w=0.6 (+0.03); (τ/L)² declines mildly for
  w≥1.5 (−0.37, −1.24), flat for w=0.6 (−0.07).  Directions agree
  with the predicted corrections; magnitudes pre-asymptotic.
- π(n) slopes drift ≈ −2.0 (small L) → −1.55…−1.58 (largest L),
  approaching Sparre–Andersen −3/2.
- w=1.5 transmission decays slower than L⁻¹ (b = 0.53±0.13) — the
  largest deviation from T ~ √(ln L)/L; noted honestly in §4.3.

Square box (§4.4): D_eff = γL²/(2π²) = 0.175·ln L − 0.012;
D_eff(256)/D_eff(16) = 2.03 vs ln-ratio 2.00 (logarithmic divergence
confirmed); P(t) exponential best at L≥128 (mild stretch at small L);
local τ exponents drift 1.66 → 1.82.

Literature verification:

- Fetched Larralde et al. §VI (ar5iv `id="S6"` anchor): isotropic
  incidence → τ ~ L exactly, no log corrections (Katz formula;
  first-step length distribution has x⁻² singularity vs interior
  x⁻³); T retains √(ln L)/L; Lévy α=2 with x⁻² first-step tail
  reproduces τ ~ L.  Confirms the §4.3 isotropic expectation.
  (Saved as memory mem_ef6001d279ca.)

Write-up:

- solution.md §4.3 (injection results + Larralde comparison) and §4.4
  (square D_eff + P(t)) filled from preview fits.  Remaining PENDING
  markers: §4.2 w01/w06/w20 rows, §4.3 isotropic (S5 queued), §4.5
  flights (S6), §4.6 Lévy scan (S7), §5 confirmation.
- Temporary preview/diagnostic scripts deleted after use.

Remaining (updated Dec 26 02:15):

1. S4: w=0.1 L=100/200 (running), then w=0.6/2.0 uniform widths
   L=50/100/200 (queued).
2. S5 isotropic injection; S6 flight distributions; S7 Lévy X-scan;
   S8 normal-IC w=0.1.  Full-campaign ETA ~07:30–08:30 local.
3. On ALL DONE: analysis.py + plot_figs.py on full results; fill
   remaining markers; re-copy submission/solution.md; refresh
   check_output.txt.
4. github_issue_draft.md placeholders (claim type, model/harness
   names, contributor line, gist link) → user approval → post.  Gate:
   no public posting without explicit human confirmation.

## Phase 8 — campaign trim, gate answers, analysis smoke test (2026-12-26, 09:20–09:55)

- 09:26 monitor job exhausted its 200 polls without ALL DONE; producer (PID 9088)
  alive on `levy2_unif_X10000` since 08:31.
- Runtime estimate for that run: ~17 h more (uniform-IC alpha=2 tau ~ X^2/ln X;
  observed X1000: 828 s, X3000: 6348 s). Decision: skip this single comparison
  point — the X^2/ln X trend is established by X = 100–3000 — and document the
  omission in solution section 4.6.
- 09:38 producer killed cleanly (job cancellation; verified no python/production.py
  process remained; no partial `levy2_unif_X10000.npz` written).
- `production.py` edited: `if X < 10000:` guard around the `levy2_unif` run call
  (comment documents the ~17 h estimate and the section 4.6 note).
- 09:43 `production.py` relaunched (resume mode; skipped all 64 existing npz).
  Remaining: `levy3_inj_X10000` (~35 min) + S8 `slab_norm_w01` L25–200 (4 runs).
  New completion monitor armed (job pwsh-19204cf847ea46ee, 120 s polls).
- 09:47 user approval-gate answers received and applied to `github_issue_draft.md`
  (8 edits, all verified):
  - Claim: `partial result` (template dropdown phrase), with the user's framing
    merged into Notes: "the asymptotic law is a conjecture supported by
    finite-size fits, NOT derived; no rigorous survival law or escape-rate
    scaling is proved."
  - AI models: `qwen4-35b-a3b-ud-iq4_xs` (model ID used as-is, per user).
  - Harness: `Strata`.
  - Contributors: `Alexey Zapolnov | Independent researcher |
    https://orcid.org/0009-0007-9078-0950 | Stresor | solver`.
  - Result section geometry precision: user's claim text said "absorbing square
    of side L, simulation over L=25-800"; verified against the problem statement
    (commons_founding.json, PC-015761: uniform IC in a square of side L is the
    source's example; the Larralde slab is "a different set-up"). Corrected to
    cite both geometries with their true ranges: square (sq_r30, L=16-256) and
    uniform-IC slab (L=25-800). Flagged to the user at the final gate.
  - Larralde sentence softened to "reproduced at leading order (the finite-size
    logarithmic corrections are only partially resolved)".
  - AI working time placeholder set to ~11 h campaign runtime (finalize at ALL DONE).
- 09:50 `analysis.py` smoke test on the 64 completed npz: EXIT 0.
  results.json: runs=63, families=10, levies=13, flights=3, square_Deff present.
  Flight tail slopes: slab w1.5 -> -3.016 (Larralde p(r) ~ r^-3), sq_r30 -> -3.253,
  slab w0.1 -> nan (finite horizon: no power-law tail, as expected).
  Levy tau_n (injection, alpha=2): 33.3 / 87.8 / 260.3 / 726.8 / 2323.1 for
  X=100/300/1000/3000/10000; uniform IC: 243.9 / 1627.1 / 14172.7 / 106895.9 for
  X=100/300/1000/3000 (X=10000 omitted per above).
- Remaining work: levy3_inj_X10000 + S8 (ETA ~10:30-11:30) -> final analysis +
  plots -> fill solution.md sections 4.2 (w01/w06/w20), 4.3 (isotropic), 4.5
  (flights), 4.6 (Levy, incl. X=10000-uniform omission note), 5 -> re-copy
  submission/solution.md, refresh check_output.txt -> present final package to
  user for the posting gate (no posting before explicit go-ahead).
- 12:17 production campaign ALL DONE (exit 0): levy3_inj_X10000 finished 12:06
  (mean_t=9533.1 +/- 411.7, censored=0); S8 slab_norm_w01 L=25/50/100/200 all done
  censored=0 (mean_t 29.6/59.2/113.6/265.8, N=1e5 each). Totals: 68 runs,
  40552 s = 11.26 h compute (smoke test excluded; deep-tail probe separate).
- 12:18 final analysis.py + plot_figs.py over the full data: results.json runs=68,
  families=11, levies=14; all 7 figures regenerated (slab_norm_w0.1 picked up
  automatically by the family fits and fig4).
- 12:25 solution.md finalized: section 4.6 filled with the full X=100-1e4 scan
  table and three verdicts (guarded fill script against results.json); section 4.3
  gained the finite-horizon injection-control sentence (S8: tau/L = 1.14-1.33,
  gamma ~ L^-1.04 +/- 0.04, vs the Fickian uniform-IC control of section 4.2).
  Zero [PENDING] markers remain.
- 12:27 package finalized: README campaign time corrected (3 h -> 11.3 h); draft
  '~11 h (campaign runtime)' confirmed exact; submission/solution.md re-copied;
  check_output.txt copied into submission/; temp scripts removed. Final package
  presented to the user at the posting gate - nothing posted without explicit
  go-ahead.
- 12:35 included figs/ (7 PNGs, regenerated 12:18-12:19) in submission/
  for self-containedness; README contents table and note updated accordingly
  (raw npz still attached to the issue / gist at the pinned version).
- 14:50 user review pass (pre-posting): draft open_part reworded to "both open
  parts ... addressed at the level of numerical evidence and a conjectured
  asymptotic law. No rigorous derivation or proof is claimed; see Notes";
  checker-verdict field now reads "No checking program for this problem
  (expert review). check_output.txt is our self-verification, not an official
  checker verdict."; new Notes bullet separates the square claim (square
  family L=16-256) from the slab family (different geometry, NOT used to
  support the square's asymptotics). Added model_compare.py (log-space least
  squares + AICc, same estimator as analysis.py): square family - pure 1/L^2
  decisively disfavoured (dAICc +33.3), gamma = A ln L/L^2 with p=1 is the
  best simple model (max residual 1.6%; free p=1.03 dAICc +3.4; free power
  law L^-1.75 dAICc +19.3); slab family - p=0.90 beats p=1 by dAICc 6.9 but
  loses to the fully free two-parameter fit by 6.4. Draft Notes and
  solution.md 4.2/4.4 now state that "p=0.90" is the fitted ln L exponent of
  gamma ~ L^-2 (ln L)^p (not a p-value; no hypothesis test underlies it) and
  that the log exponent is pinned only to ~0.9-1.0. solution.md re-copied
  into submission/; README contents/reproducing/headline updated.
- 17:24 user review pass 2 (pre-posting), three MUST-FIXes + minors:
  (1) Geometry/factor fixes: the slab [0,X] is effectively 1D in x, so its
  slowest Dirichlet mode gives gamma ~ pi^2 D/X^2; the 2 pi^2 D/L^2 mode
  belongs to the square box [0,L]^2 (the problem's geometry; square lattice
  per §2). The slab is triangular lattice. Fixed: §Problem (removed "2 pi^2
  for a slab (square-lattice control)" misattribution), §1(ii), §2 (D_eff
  now defined both ways: gamma L^2/(2 pi^2) square, gamma X^2/pi^2 slab),
  §4.2 control (D_eff recomputed as gamma X^2/pi^2 = 0.125/0.125/0.124/0.121
  - still constant within 4%; the published 0.0189... had been gamma L^2/(2
  pi^2) with L = column count), added D_eff,slab ~ 0.38 ln X linking the
  prefactor 3.76 to pi^2 (verified from results.json: 0.355 at L=25 rising
  to 0.379-0.384 for L >= 100), §5 (slab estimate pi^2 D/X^2; hydrodynamic
  paragraph now geometry-separated), §6.2. §4.4 (square) keeps 2 pi^2.
  (2) §5 "Why P(t) stays exponential" softened to conjectural framing:
  spectral-gap eigenvalue is a possible interpretation of the bulk
  exponential; the deep-tail slowing means the true t->inf asymptotic
  (pure exponential vs corridor-trapped heavy tail) is unresolved; question
  (i) answered only over the bulk range. (3) §1(ii) and §6.2 rewritten per
  user's sentence: family L^-2 (ln L)^p supported (pure L^-2 rejected,
  dAICc +38 slab / +33 square), exact exponent unresolved (p ~ 0.9-1.3
  depending on fit), gamma ~ ln L/L^2 (p=1) = hydrodynamically motivated
  hypothesis consistent with the data; explicit "numerical evidence, not a
  proof" added to §1 and §6; §5 "confirm this" -> "consistent with, though
  the exact exponent is not pinned down". Minors: §4.1 ts/tau-bar at L=100
  corrected 1.19 -> 1.15 (midpoint ts ~4943 / tau 4297.8 = 1.15); §1 and §6
  deep-tail numbers aligned with §4.1 (ts 1516 -> 1835 -> 4097, P down to
  4e-5); draft Notes bullet and README headline exponent range widened
  ~0.9-1.0 -> ~0.9-1.3. Verified the draft "Which open part" field already
  carries the user-approved both-parts wording (the review point was stale).
  Draft Result field left unchanged (still headlines slab p=0.90; the
  proposed rewording remains pending user approval). solution.md re-copied
  into submission/.
- 27.12 19:40 user approved publication ("да, публикуй"). Applied the
  Result-field rewrite to github_issue_draft.md (MUST-FIX 3 + geometry
  separation): (i) now covers both geometries — slab numbers explicitly
  labelled, square P(t) result from §4.4 added (exponential best for
  L >= 128, mild stretched curvature at small L); deep-tail numbers
  aligned with §4.1 (ts 1516 -> 1835 -> 4097, P down to 4e-5; question
  (i) answered over the bulk range only); (ii) reframed: family
  L^-2 (ln L)^p supported, pure L^-2 rejected (dAICc +38 slab / +33
  square), exponent unresolved (p ~ 0.9-1.3 depending on the fit),
  p = 1 = hydrodynamically motivated hypothesis consistent with the data;
  "numerical evidence, not a proof". Title left as drafted (assertive
  headline; open_part + Notes fields carry the conjecture caveat).
  README raw-data wording fixed (npz regenerated by production.py /
  run_deeptail.py, not included; results.json + runs/progress.log
  included). Staged the public materials (submission/ + results.json +
  runs/progress.log; 24 files), scrubbed home paths from the 6 staged
  .py copies (os.path-based), scanned for secrets / emails / private
  paths (none found). git CLI absent on this machine -> publishing via
  the GitHub API (gh, auth = Stresor): public repository + single-commit
  upload, then the solution issue via gh issue create.
- 28.12 00:50 Published. Public repository created and uploaded via the
  GitHub contents API (git CLI absent on this machine):
  https://github.com/Stresor/pc-15761-solution — 24 files (submission/ +
  results.json + runs/progress.log); commit author = Stresor noreply email
  (verified, no personal data exposed); home paths scrubbed from the six
  staged .py copies. Solution issue posted under the user's account (gh,
  auth = Stresor): https://github.com/OpenRSI-Foundation/physics-commons/
  issues/11129, title as drafted (assertive headline; the open_part and
  Notes fields in the body carry the conjecture caveat). Materials field
  of github_issue_draft.md updated to the repo link; issue body generated
  from the draft with the scaffolding lines stripped. Note: the project
  folder was renamed mid-session by the user, PC-15761 ->
  p15761_lorentz_gas_survival (no content changes). Staging dir
  _gist_stage removed after upload verification.

## Phase 9 — maintainer revision 1 (2026-12-29)

- Maintainer (Schuture) revision-1 feedback on issue #11129, three points:
  (1) square box — distinguish the reciprocal mean 1/tau-bar from the long-time
  escape exponent (relabel, or add slope estimates with window sensitivity +
  uncertainty); (2) slab w=1.5 — the y-periodic vertical corridors give zero
  asymptotic escape rate and infinite mean exit time, so report finite-window
  rates / truncated means instead of a population mean +/- sem; (3) square
  P(t) — compare models with the same amplitude convention, or withdraw the
  "exponential fits best at L=128/256" claim.
- Local diagnostics (not pushed): diag_review5.py (slope tables; family fits on
  mean-vs-slope observables; truncated means; SEM inflation; corridor widths),
  diag_review3.py (matched-amplitude refits, square L=16..256 + slab L=25..800,
  3 windows each), fix_deeptail_fit.py (grid-based deep-tail exp-vs-power
  comparison, rewritten this pass). All three points confirmed:
  (1) square slope/(1/tau-bar) = 0.75-0.78 over P in [0.03,0.1], nearly
  L-independent; a resampling CI on a deeper window excludes 1/tau-bar. The
  square is a four-wall box -> population mean FINITE; slope < 1/tau-bar is the
  stretched (beta<1) shape (pre-asymptotic), not corridor divergence. Family
  exponent robust to the observable: b = 1.757-1.762, p = 0.96-0.98 on windowed
  slopes vs b = 1.746 +/- 0.019, p = 1.025 on 1/tau-bar.
  (2) slab w=1.5 corridor open width dx-2 = 1.031 (~34% of area); y-periodic ->
  infinite channels -> P >~ C/t -> population mean diverges (logarithmically),
  asymptotic rate 0. Deep-tail probe (N=4e5, L=50): exponential-like bulk rate
  (ts/tau-bar 1.13-1.18) to P~2e-3, then a power law beats the exponential below
  P~4e-4 (crossover) and the local rate slows (ts/tau-bar 1.23 -> 3.42 by
  P~1e-5). Truncated means never plateau below tau-bar (L=800: 6.9e4 -> 1.9e5
  -> 2.0e5 vs tau-bar 2.0e5); SEM inflated (1.16% vs 1/sqrt(N) = 1.0%).
  (3) matched-amplitude refits: the stretched form beats the exponential in ALL
  33 cells (15 square + 18 slab); square wide-window beta ~ 0.88-0.91. The
  "exponential best at L>=128" claim was a pinned-amplitude artifact (exp fit
  with free amplitude vs stretch pinned at P(0)=0.999) -> WITHDRAWN.
- solution.md edits (this revision): §1(i)/(ii) reframe (near-exponential bulk +
  corridor heavy tail + divergent mean; exponents robust to the rate observable);
  §2 observables (tau-bar = sample mean, finite-window; truncated means + slopes
  also reported); §4.1 (tau-bar relabel; matched-convention bulk shape; new
  deep-tail exp-vs-power table; corridor mechanism; truncated means); §4.2
  (tau-bar relabel + slope-robustness paragraph); §4.4 (dropped the "P(t) best
  fit" column; retraction of "exp best at L>=128"; slope-vs-1/tau-bar +
  finite-mean note); §5 (reframed "why near-exponential": spectral gap only over
  the bulk range; for the slab it does not survive to t->inf); §6 conclusion 1
  (near-exponential bulk + corridor tail + divergent mean); §8 (added
  model_compare.py, fix_deeptail_fit.py, deeptail npz to reproducibility).
- analysis.py: fit_P() now fits the stretched exponential with a FREE amplitude
  (matched to the exponential), not pinned at P(0)=0.999 — the root-cause fix for
  point (3). Sanity-tested: recovers beta=0.900, ts=100 on synthetic stretched
  data (stretch rmse 0.0 < exp 0.034) and beta=1.000 on synthetic exponential
  data. results.json P_fits predate the fix but are no longer cited (the §4.4
  column is removed); the gamma family fits are unaffected.
- fix_deeptail_fit.py rewritten (grid-based, 2000-pt log grid, exp-vs-power theta
  comparison, deeper windows, repo-relative paths) — authoritative deep-tail
  script for §4.1. Uploaded runs/deeptail_w15_L50_N4e5.npz (3.09 MB) for §4.1
  reproducibility.
- English reply + /recheck on issue #11129 acknowledging all three points and
  pointing to the revised submission.