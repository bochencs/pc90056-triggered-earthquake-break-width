# PC-90056 · How sharp is the change in triggered earthquake magnitudes?

**The blind data favor a change in slope, but do not resolve its sharpness.** On 5,389 previously unscored targets, the sharp law gained 48.315 nats over one triggered slope and only 0.095 over a transition of width 0.20. A smooth fit gained at most 0.087 nats over sharp in the continuous numerical search. Zero remains in every primary set. None of these comparisons identifies a physical discontinuity.

## Apparent width

Widths are in reported local-magnitude units. NB denotes a separate no-break state, not width zero. The primary numerical sets invert Monte Carlo tests of the specified **selected-mark model** at nominal 95%. The endpoints are approximate, conditional on the simulator and interpolation. The much larger last column protects against treating a numerical interpolation as a coverage theorem.

| Linked targets | n | numerical optimum | nominal 95% set | NB | conservative guarded set |
|---|---:|---:|---|---|---|
| 2019–22 development | 8,727 | 0.0174 | [0, 1.194] | out | [0, 1957.22] |
| 2023–25 blind | 5,389 | 1.1283 | [0, 8.894] | out | [0, 1798.95] |
| 2019–25 combined | 14,116 | 0.0310 | [0, 1.582] | out | [0, 1886.60] |

The guarded sets also exclude NB under the stated conditional law. Their rounded upper limits are outward, not estimates of geophysically plausible widths. The blind nominal endpoint lies **between 5 and infinity in the compact coordinate**; it is not a calibrated observation at 8.894. It is particularly sensitive to tail interpolation. Under a separate simulation envelope allowing physical thinning, the corresponding sets are [0,3.298] ∪ [40.683,∞) plus NB, [0,40.922] without NB, and [0,4.214] without NB. These discrepancies, the first-hour diagnostic, and validation errors below preclude a model-independent finite upper limit. No result here is a uniform 95% claim over arbitrary detection processes.

## Predictive evidence

Each entry is sharp minus the column model, in total natural log score. Outside windows exclude targets, **not history**. Linear means a trigger-dependent single slope; common means a fitted fixed center. [Full numerical tables](TABLES.md) include all masks on both scales, all trial statistics and thresholds, deletion results, and Monte Carlo errors.

| Period / linked sample | n | NB | Linear | Common | .05 | .10 | .20 | .40 | .80 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Development |8727|71.182|35.375|42.857|.009|.061|.278|.856|1.371|
| Outside 1 h |8316|39.835|24.662|16.508|.013|.063|.207|.664|1.587|
| Outside 24 h |7055|26.388|15.260|9.452|.003|.035|.151|.588|1.394|
| Blind |5389|48.315|15.328|32.977|−.014|−.007|.095|.353|.017|
| Outside 1 h |5166|23.765|9.584|13.830|−.008|.003|.046|.152|−.135|
| Outside 24 h |4690|20.951|9.779|13.987|−.008|.002|.054|.195|−.014|
| Combined |14116|119.497|50.703|75.834|−.005|.054|.372|1.209|1.387|
| Outside 1 h |13482|63.599|34.246|30.338|.005|.065|.254|.817|1.452|
| Outside 24 h |11745|47.338|25.039|23.439|−.005|.037|.205|.783|1.380|

Using the original HYS scale gives NB gains 72.439, 49.140 and 121.579 and .20 gains .264, .104 and .368. The HYS numerical upper endpoints are 1.991, 9.733 and 6.672. Replacing the quadratic join by `sqrt(x²+(w/2)²)` gives 1.699, 4.508 and 3.180. **The sets are not invariant**; the hyperbolic parameter is a scale rather than the length of a finite transition. Even the blind .20 contrast changes sign (−.021). Neither alternative resolves zero.

## Sample, scale and blind protocol

Use the Hauksson–Yang–Shearer (HYS) Southern California 1981–2025 release updated 27 February 2026, `sc_1981_2025_1d_3d_gc_soda_noqb_10_1_SCSN.gc`, SHA-256 `0435c757694bcf75ec53eca97e89c752a3c82d360ab81e413322ee9c20a43844`. Keep local earthquakes in [33,35.5) × [−119.5,−115.5), HYS magnitude ≥1.50, nonnegative horizontal error <1 km for `gc`, or <2 km and nonnegative RMS <0.40 s for `1d`/`3d`. No history upper cutoff. Score only `gc` with explicit `l` in [1.50,4.50). Histories/targets: 5568/5207, 9590/8727, 5992/5389. The first 300 days initialize history, leaving 3593 training targets in 2016–18. `history.csv` records all 21,150 IDs and both marks in hundredths.

Use unique CI ML by event ID from the SCEDC FDSN event service, all magnitudes requested in batches of 150. Never reselect after linking. Development used the reproduced 14 December 2026 UTC snapshot; blind queries were 14 December 2026 UTC (15 December local, UTC+8). `crosswalk.csv` contains 1827 links or attempted links: 1221/1224 and 599/603 unique. Empty `ml` flags a retained HYS proxy. Development: 39116535 and 39141727 absent, 37488924 without CI ML. Blind: 40486282 absent; 40865656 (3.10/3.16), 40869312 (1.52/1.60), 40869432 (1.50/1.58) ambiguous. No choice between revisions was made.

Development contrasts and published results on a different sample were known. Here only counts and file checksums for the later years preceded the lock. The combined analysis is **not blind**. [Specification](SPEC.md) and `FROZEN_PIPELINE.sha256` (manifest digest `f440d6ee428b5a367ccff225767699566c63e95cca6b906d23e9f0273d2a814e`) were recorded at 21:21 UTC before blind linkage. This is a local integrity record, not independent preregistration. Two input issues preceded scoring: the query stopped on duplicate CI ML; `resolve.py` applies the proposal's nonunique-match proxy rule. The first loader check then stopped on ID mismatch because the loader expects the development filename. `launch.py` stages the complete crosswalk under that name beside a byte-identical loader. See `LINKAGE.sha256` and `INPUTS.sha256`. Neither stop reached scoring. The frozen evaluator completed once; no score-based changes or refits followed. Verification uses saved parameters. The fitted laws do not use later magnitudes; the descriptive maximizing width **does** use the evaluation scores.

## Model and inference

Distances use 111.195 km/degree and longitude cosine at 34.25°. Use background `(N+1)/(2 × 1096 × area)` from pre-2019 targets in 0.5° cells. For each strictly earlier history event at lag `t ≤ 300` days and `r ≤ 50` km, use productivity `0.297 exp[0.871(M−1.5)]`, normalized time density proportional to `(t+0.000285)^−0.936` and spatial density `D(2500+D)/[2500π(r²+D)²]`, `D=.005 exp[.8(M−1.5)]`. Normalize jointly with background. The same linked M enters productivity, spatial scale, center and the 20 km masks for M ≥4. Ties cannot trigger. No current magnitude chooses a trigger.

Each component is normalized separately over m=1.50,…,4.49 at .01 spacing, even for parents outside this support. Background is exponential. Triggered log mass up to normalization is `−β(m−1.50)−δ h_w(m−M)`. Use absolute value except inside `|x|<w/2`, where `h=x²/w+w/4`. Slopes lie in [1.1,4.5], half-contrast in [0,1]. NB fixes δ=0. Linear adds `a(M−2.5)` to the slope, |a|≤.45. Common searches all 300 centers. Pre-2019 mixture likelihood fits use analytic gradients. Sharp (background, β, δ) = (2.261758, 2.175761, .417001); common reaches δ=1 at center 3.20. `evaluation.json` includes fitted parameters, mask-specific contrasts and all deletion fits.

For each candidate i and alternative j let `d_q` be the sum in calendar quarter q of log p_j minus log p_i. Test with

`T_i = max_j Σ_q d_q / sqrt(1 + Σ_q d_q²)`.

One squared nat regularizes near ties; include self, so T≥0. This self-normalized cluster score uses uncentered quarter outer products. It is not exactly pivotal: adjacent histories overlap, large sequences can dominate, and model selection is nonregular. We simulate the **entire statistic** rather than use independent-event Wilks or a normal cutoff. The grid is 0, .02, .05, .10, .15, .20, .30, .40, .60, .80, 1, 1.5, 2, 3, 5, ∞. At infinity use NB: for `w>2D*`, `D*=max |m−M|`, the constant w/4 cancels and the remaining quadratic penalty is uniformly ≤`D*²/w`. Thus the normalized law converges uniformly to the exponential; this does not imply any particular finite cutoff. Invert linearly interpolated `T−critical` in `w/(1+w)` including that endpoint. The separate continuous search profiles training nuisance parameters at each evaluation, refining grid-local maxima in that compact coordinate to tolerance 10⁻⁶ and comparing endpoints. This is numerical, not a proof of global optimality.

**Tail safeguard.** An independent argument explains what is defensible beyond the tested knots. Assume the selected-mark mixture is the true sequential conditional law, including predictable eligibility and weights. For any fixed null parameter, the product of training-sharp probabilities divided by true probabilities has mean at most one by sequential conditioning. Rejecting only if its log exceeds log 20 therefore has size ≤.05, even with dependence. The following upper bound on the denominator works for all nuisance slopes. Choose positive reference probabilities r_i from a fitted NB mixture and use `log p_i ≤ log r_i + p_i/r_i − 1`. The summed ratio separates into background and triggered terms `B(s), F(s)` using their mixture weights and exponential masses. Bound each maximum by its largest value on a .001 slope grid divided by `1−2.99²(.001)²/8`: each exponential mass has absolute second derivative ≤2.99² times itself (centered square minus variance), so linear interpolation gives this bound. For `w≥2D*` multiply the triggered bound by at most `exp(D*²/w)`. `tail_guard` solves where the resulting log-score margin exceeds log 20, with numerical slack. The guarded set retains all widths through the larger cutoff and rejects nothing if NB survives either check. This conservative coverage argument does not rely on interpolation, but it **does** require the conditional model and a prespecified predictor. Development and combined results remain exploratory. The first-hour discrepancy warns against treating this assumption as established.

## Clustered calibration

`sim.cpp` ran **9,040 ten-year catalogs** (62 scenarios, 763.6 seconds summed batch wall time, 12 OpenMP threads). The generator is a hybrid empirical immigrant process plus recursive ETAS offspring, not a claim to have fitted a unique seismicity process. The sole design input uses 2016–22; repeat the first 1096 days shifted by 2557 days to simulate the later three years. This reuses geography and sequences, not actual later events. Condition on linked M≥4 seeds. Other design points seed Poisson immigrants with mean `.70/max(.07,retention)` and Gaussian time/space jitter .00002 days/.12 km. Each latent event has Poisson offspring with mean `.18 exp[.871(M−1.5)]` and the normalized time and radial kernels above. The immigrant fraction and productivity are working count-calibration choices; burst templates are not independent new faults.

The simulator generates latent hundredth marks, applies independent perturbations, rounding, region cuts, thinning, magnitude and quality selection. A .91 `gc` probability and remaining 1d:3d split 5:1074 approximate the flags. Horizontal/RMS errors are half-normal (.18 or .6 km; .18 s). A simulated explicit-local flag requires `gc`, a .99 Bernoulli draw and latent mark <4; thus larger events are conservatively history-only. It does not recreate every catalog reporting convention or FDSN revision. Recompute cell counts, all candidate kernels, masks, mixture probabilities and training fits in each realization. The compiled optimizer uses bounded responsibility-weighted information steps, warm starts and up to 22 iterations, not the Python optimizer. A common simulated catalog replay differed by <0.00008 in T and <0.000081 nat in NB gain. No inference treats trigger assignments as observed.

Two experiments answer different questions:

- **Q, apparent:** after selection, draw eligible marks sequentially from the specified reported-law mixture, using earlier regenerated marks in later weights. This enforces an apparent truth, not a physical detection model. Non-target seeds retain simulated marks. At sharp, mean development count 8728, later count 5109; early high fraction .351, **not** the observed .540. Sharp and NB selected-law simulations cannot explain the first-hour distribution. Indeed a 1-Lipschitz hinge makes each fitted component's slope at least its lower slope s; hence `P(m≥2) ≤ (exp(−.5s)−exp(−3s))/(1−exp(−3s))`. For the development fits excluding linear this is ≤.41565, versus 222/411.
- **Physical screen:** retain the branching marks through observation; do not redraw. The same apparent fitter is now misspecified. Physical NB gives mean 8763 development targets, 5120 later, 451 early and early high fraction .5315; physical sharp gives .539. The envelope takes the larger critical value at each state across these and Q, including weak sharp. This is a sensitivity analysis across two data-generating interpretations, not an exact identification of apparent and physical parameters.

At each quadratic knot use 200 catalogs, also weak sharp (δ=.2085), physical-grid states, physical NB with and without screening; hyperbolic uses 100 per state, secondary perturbations 40 each. Slopes 2.261758/2.175761, δ=.417 unless noted. Seed `876123 + 100000 × scenario + replicate`. Critical values are order statistic `ceil(.95(B+1))`, rejecting strictly above. Sharp takes the larger of standard and weak cutoffs in Q. At a simulated simple state exchangeability bounds unconditional rejection by 5%; no such guarantee follows for untested nuisances or interpolated widths. For an honest check use first half for thresholds, second half for validation, then all runs for the frozen cutoff. Reported validation SE is `sqrt(p(1−p)/n)` conditional on split thresholds, not including threshold uncertainty; zero plug-in SE at a boundary is not certainty. Stress rows use independent runs. Mean scores and their SE use all replicates. `runs.npz` columns: scenario, replicate, history n, development n, later n, development early n, early high n, fitted sharp δ, two development outside gains, then three blocks (development/later/combined) of 15 finite T values, NB gain, NB T. The label order is in `calibrate.py`.

| Q split validation | Development | Blind-length | Combined |
|---|---:|---:|---:|
| False rejection of NB | .03 ± .017 | .10 ± .030 | .06 ± .024 |
| False rejection of sharp | .01 ± .010 | .02 ± .014 | .01 ± .010 |
| Coverage, weak sharp | .96 ± .020 | .97 ± .017 | .96 ± .020 |
| Coverage, .20 | .95 ± .022 | .97 ± .017 | .96 ± .020 |
| Reject sharp at .20 | .02 ± .014 | .01 ± .010 | .02 ± .014 |
| Largest rejection of sharp across positive knots | .49 ± .050 | .40 ± .049 | .65 ± .048 |

Coverage is uneven: combined width 2 retained 84/100 (SE .037). **No tested positive width reaches 80% power.** Conditional on the split thresholds, one-sided exact binomial upper bounds with Bonferroni over 14 positive knots are .628, .540 and .773 respectively (rounded up). The empirical FPR is not exactly .05. Power need not be monotone: as width increases the signal can collapse to NB. There is no defensible exact continuous minimum detectable width from these simulations.

For a separate fixed-n oracle experiment with shared non-mark kernels and fixed sharp slopes, chain-rule KL is at most n times the maximum single-parent KL(smooth‖sharp); revealing assignments can only increase information. A size-.05 test with power r≥.05 therefore requires `KL_Bern(r‖.05)` no larger than that bound. `oracle.py` scans every relevant hundredth center. At .20 the maximum is 0.0000155616 per mark, giving power ≤.19744 and ≤.24707 at 8727 and 14116 marks. The simulated .02 rates are smaller, but the oracle is not a theorem about random counts, different training distributions or physical thinning.

## Stress and physical interpretation

Development jitter reselects from raw rows, retaining existing linkage shifts and using proxies for new entrants. Both mark roles share each event's error; coordinates affect both windows and weights. One seeded perturbation per level is a sensitivity, not an uncertainty distribution. Magnitude SD .05/.10/.15/.20 gives nominal upper endpoints 1.887/1.927/1.992/2.729; .15 and .20 exclude zero. Location SD .5/1/2 km reduces NB gains to 49.014/41.507/32.680; at 2 km the set splits. Multiplying background by .25 or 4 produces upper endpoints 1.462/.948. Extra thinning by detection ratios shifts them to 1.556 and 1.343. Physical sharp catalogs with added error are not calibrated as Q sharp: at .20 magnitude SD the apparent test rejects sharp in .700 ± .072 of 40 trials. Do not interpret this as physical power.

Delete the July 4, 2019 in-region Ridgecrest margin (30 days, latitude ≥35 and longitude [−118.5,−117)), then independently delete each of the four densest 30-day, 20-km sequences per period as defined in `SPEC.md`. Remove history as well as targets and recompute. The margin removes 128 history rows, leaving NB gain 71.643. The four other development gains span 43.097–71.051; blind gains 33.267–49.108. Zero survives each deletion. Exclusion and deletion sets reuse full-period cutoffs; they are not separately validated intervals.

**Detection.** For lag in days $0<t\le 1$ and distance ≤20 km, define exposure E as the maximum `M−.75 log10(t)` over qualifying earlier main events, zero if none. The empirical offset fit and `forward.py` use all earlier linked M≥4 history events. In `sim.cpp`, the thinning screen instead conditions on the fixed M≥4 design seeds, including translated seeds, using their latent locations and magnitudes whether or not they survive selection. Newly generated large immigrants and offspring do not initiate additional thinning screens. The simulated exclusion masks and trigger weights nevertheless use the retained reported history, including new large events. Thus the physical-screen simulations describe a seed-conditioned observation model, not fully endogenous catalog incompleteness. Within the screen use `d(m)=.04+.96 Φ((m−E+offset)/.20)`. Fit the offset by matching conditional high fractions with a 2.24 exponential on the 411 development early targets, then subtract .09 for dilution seen in a development-only simulation pilot (4.327013 → 4.237013). This is a calibrated proxy, not a measured completeness curve. Perturb by ±.25. The absence of an independent detection sample matters.

| Development, sharp vs NB | All | Outside hour | Outside day | sharp δ |
|---|---:|---:|---:|---:|
| Observed |71.182|39.835|26.388|.417|
| Physical NB, screened |6.813 ± .283|−.132 ± .229|−1.212 ± .239|.101 ± .004|
| Physical NB, screen off |−.386 ± .134|−.294 ± .122|−.227 ± .105|.047 ± .004|

Screening raises the mean gain by about 7.20 nats, roughly a tenth of the observed gain, and does not reproduce the outside-window gains. These are independent ensemble comparisons, not a causal subtraction. Despite its smaller gain, physical NB trips the Q NB test in 199/200 development simulations; the envelope's split NB false rejection is 5/100. A normalized model comparison is not a detector of physical breaks.

**Forward calculation.** `forward.py` treats the development trigger-weight distribution over parent marks and exposures as a fixed direct-parent design. On a latent child grid .50–5.49 use β=2.175761, δ=.417 or zero. For each role use independent Gaussian errors and the exact bin kernel `K(z|x)=Φ((z+.005−x)/σ)−Φ((z−.005−x)/σ)` (identity at zero). Sum the latent joint law times detection and both kernels, retain reported parents 1.50–7.50 and children 1.50–4.49, normalize, and minimize conditional cross entropy. This finite sum is exact for this discrete design up to floating point, not a full inverse likelihood of the catalog. In particular exposure is fixed, weights are not reestimated in this projection, and the latent parent prior is a plug-in. `forward.csv` also gives screen-off controls, δ and gains; the projection scan ends at 12, not a confidence bound.

| physical width → apparent under screen | σ=0 | .05 | .10 | .15 | .20 |
|---|---:|---:|---:|---:|---:|
| 0 |.214|.405|.666|.931|1.197|
| .20 |.355|.476|.705|.956|1.216|
| .40 |.562|.634|.807|1.028|1.271|
| .80 |.981|1.017|1.119|1.276|1.473|

Without screen or noise the controls recover sharp and .20; with σ=.20 even those two apparent projections under screening differ by only .019. Propagating the empirical upper limit backwards through a single curve would ignore the unknown error and detection laws.

**Identification.** With unrestricted detection the exact conditional identified set is NB plus all nonnegative widths: for any positive desired grid law q and candidate physical density f, take `d=c q/f`, `0<c≤min(f/q)`. The detected distribution is q. This construction also works before a common measurement kernel for any feasible latent detected law. Even monotone detection admits observational equivalence: choose a common exponential q with slope no larger than every candidate's lower slope. Since each hinge is 1-Lipschitz, q/f is nondecreasing. A common sufficiently small c equalizes retention on finite supports. This is an existence result for monotonicity, not proof that every observed law has every monotone representation. Under the specific parametric screen only sensitivity projections and simulated compatibility are established, not an exact physical confidence region. Independent constraints on completeness and both magnitude errors would be needed for that claim.

## Reproduction

Use Python 3.12, NumPy 2.2.6, SciPy 1.15.3. Run inside this directory. Use a fresh copy for regenerated artifacts; simulation binaries, raw catalog and query caches are not distributed.

```sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python verify.py
curl -fL 'https://scedc.caltech.edu/ftp/catalogs/hauksson/Socal_DD/sc_1981_2025_1d_3d_gc_soda_noqb_10_1_SCSN.gc' -o ../catalog.gc
python verify.py ../catalog.gc
LC_ALL=C awk 'substr($0,1,4)>=2016 && substr($0,1,4)<=2022' ../catalog.gc > ../dev.gc
python launch.py ../catalog.gc
python sensitivity.py
python forward.py
python oracle.py
python tables.py
```

The first check verifies manifests, all simulation summaries, IDs and score contrasts. The catalog check also recomputes all 762,264 saved log probabilities from parameters without fitting. `launch.py` is a replication, not another blind trial. For a fresh query move `crosswalk.csv` aside and run `python resolve.py ../catalog.gc ../cache`; compare with the archive before use. The archived development links are retained. For full simulation replay in a separate copy use `python design.py`, `OMP_NUM_THREADS=12 make run`, `python calibrate.py`, then `python tables.py`. GCC 11.4, C++17 and OpenMP were used; native math and standard-library random transforms can differ by platform. `timing` contains scenario and elapsed seconds. For the single-catalog numerical cross-check run `DUMP_SELECTED=1 OMP_NUM_THREADS=1 ./sim 1 0 1 > check.txt` then `python crosscheck.py`. Regenerating compressed files can change hashes even for the same numbers. Keep the frozen copy for comparison.

Credit: Caltech/USGS Southern California Seismic Network (doi:10.7914/SN/CI), Southern California Earthquake Data Center (doi:10.7909/C3WD3xH1), Hauksson, Yang & Shearer (doi:10.1785/0120120010). Selection, linked-magnitude recovery, working weights and Python likelihood adapt Yaozhong Shi's `Triggered-Earthquake-Magnitudes`, `revision_1`, and its Physics Commons #861 proposal. Background: Nandan, Ouillon & Sornette (doi:10.1029/2018JB017118), Taroni (doi:10.1093/gji/ggae007) and Sornette & Petrillo (arXiv:2611.41350v1).
