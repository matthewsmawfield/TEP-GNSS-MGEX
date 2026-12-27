# Global Time Echoes: MGEX Multi-GNSS Clock Replication, 2025–2026
**Matthew Lukin Smawfield**
Version: v0.7 (Suva)
First published: 7 June 2026 · Last updated: 27 December 2026
DOI: 10.5281/zenodo.20572726

---

## Abstract

The Temporal Equivalence Principle (TEP) predicts correlated phase-coherent
disturbances in GNSS timekeeping with a spatial correlation length of order
thousands of kilometres, an east–west anisotropy, coupling to Earth orbital
velocity, and an annual-phase direction near Earth's aphelion velocity tangent.
The directed CMB-apex template is anti-phase rather than detected as a rest
frame. Papers 1 and 2 examined
these signatures in GPS precise point-positioning products from three analysis
centres spanning 2000–2025; Paper 3 used raw RINEX single-point positioning.

This paper is a product-type independence stress test using the public CODE
COD0MGXFIN combined multi-GNSS receiver-clock solution distributed by NASA
CDDIS from 2025-01-01 to 2026-05-01. Receiver-clock offsets for 418 globally
distributed stations are read directly from daily 5-minute CLK files.

The
combined solution provides no per-constellation independence, but supplies a
distinct product family and a largely held-out 2025–2026 epoch.

The isotropic correlation length is $\lambda = 1925$ km (R² = 0.731;
1.82 million pair-day observations across all 466 provenance-verified days under
timestamp-valid fixed-UTC-lattice contiguous-segment Welch estimation with zero
cross-gap windows and strict 300 s cadence thinning; rising to R² = 0.86–0.90 for
baselines above 500 km) with a formal within-fit error of ±123 km
and cluster-robust statistical uncertainties obtained by resampling
whole epochs (day-block bootstrap ±80 km; leave-one-month-out jackknife ±106 km;
month-block bootstrap over 17 calendar months ±200 km), confirming bounded thousands-of-kilometres
clock coherence in an independent multi-constellation product family and a
held-out 2025–2026 epoch. The numeric scale is epoch- and
product-conditioned at the ~30–40% level: a deterministic forward filter-transfer calibration on the real 418-station MGEX geometry confirms that an underlying Earth-scale spatial field ($\lambda_{\rm true} = R_T(M_\oplus) = 4{,}146$ km) maps to $\hat\lambda = 3{,}666$ km under single-constellation global zero-sum datum subtraction (matching Papers 1–2) and compresses to $\hat\lambda = 1{,}755\text{–}2{,}119$ km ($A = 0.78\text{–}0.80$, $C_0 = -0.053$ to $-0.072$, bracketing the observed $1{,}925 \pm 123$ km, $A = 0.834$, $C_0 = -0.070$) under four-constellation regional Inter-System Bias (ISB) datum high-pass filtering and bounded 8-hour phase-alignment estimation, while a controlled timestamp-valid
factorial decomposition on identical station-days (67 days, 277,078 pair-days)
confirms negligible sensitivity to common-mode reference choice (1,977 km high-coverage median
vs 1,976 km all-available median vs 1,981 km no common mode) and full-day unbroken resolution
(1,904–1,914 km), while all 9 GRG fallback days agree between 300 s thinning (2,568 km, R² = 0.619)
and native 30 s true-frequency analysis (2,413 km, R² = 0.609). The pooled scale is stable at
1,899–2,071 km across minimum-baseline cutoffs of 50–2,000 km (with zero boundary pinning)
and persists on geomagnetically quiet days ($\lambda = 1764$ km, R² = 0.734; storm-excluded 1,924 km, R² = 0.738).
In the short/medium longitude regime where opposite-hemisphere local-solar-time anti-phase is absent
($\Delta\text{lon} < 30^\circ$, 443,222 pair-days), using symmetric midpoint-chord baseline orientation
(invariant under endpoint exchange on unified WGS84 geodetic coordinates), direct phase alignment is
east–west dominated: the primary distance-matched EW$-$NS contrast is $+0.0834$ (station-clustered
95% CI $[-0.0515, +0.2462]$, $p = 0.132$), preserved identically at $+0.0830$ under same-hemisphere
$|\Delta\text{lat}| < 10^\circ$ climate-band cell matching ($p = 0.306$) and corroborated without
sector boundaries by the continuous axial zonal-fraction slope ($+0.156$ raw, $p < 0.002$; $+0.0433$
distance-demeaned, implied EW$-$NS $+0.0867$, $p = 0.146$). Descriptive short-longitude bin means give
$+0.486$ vs $+0.102$ (ratio $4.75\times$) at $0\text{–}15^\circ$, $+0.270$ vs $-0.023$ at $15\text{–}30^\circ$
(pooled $0\text{–}30^\circ$: $+0.331$ vs $+0.063$, contrast $+0.268$, ratio $5.25\times$), and $+0.635$ vs $+0.414$
(ratio $1.53\times$) in the 500–1,000 km stratum, while intermediate strata vary in sign ($200\text{–}500$ km: $-0.181$;
$1{,}000\text{–}1{,}500$ km: $-0.019$). At $60\text{–}120^\circ$ longitude separation (699,920 pair-days, 6,000–12,000 km),
diurnal solar-zenith anti-phase drives EW phase alignment strongly negative ($-0.126$), rendering unconstrained
full-range exponential scale ratios ($\lambda_{\rm EW}/\lambda_{\rm NS} = 1.05$, station-clustered $p = 0.628$)
uninformative. Inside $\Delta\text{lon} < 30^\circ$, where EW baselines are geometrically capped at
$3{,}485$ km while NS extends to $13{,}000$ km, a joint shared-$(A, C_0)$ two-sector exponential fit
($\ge 500$ km, $\ge 50$ pairs/bin, $\sqrt{N}$ weights) yields $\lambda_{\rm EW} = 2{,}416 \pm 526$ km versus
$\lambda_{\rm NS} = 1{,}879 \pm 317$ km (ratio $1.29$, joint $R^2 = 0.70$, consistent at $1.21\text{–}1.37$ across all eight
cutoff, range, and weighting specifications; station-clustered bootstrap median $1.30$, 95% CI $[0.77, 3.25]$,
$p = 0.198$). Applying this same $\Delta\text{lon} < 30^\circ$ shared-$(A, C_0)$ specification to the pre-specified
monthly $\lambda_{\rm EW}/\lambda_{\rm NS}$ series across 16 chronological full months (with perihelion anchored at DOY 3)
recovers the predicted negative orbital-velocity coupling ($r = -0.623$, $p = 0.010$, Bonferroni $p = 0.020$,
$p_{n_{\rm eff}} = 0.012$, AR(1) surrogate $p = 0.011$, block-bootstrap $p = 0.033$ vs CMB-projected orbital velocity;
$r = -0.533$, $p = 0.033$, Bonferroni $p = 0.067$ vs orbital speed), while monthly isotropic $\lambda$ remains unmodulated
($r = -0.124$, $p = 0.647$). Corroborating this without exponential fitting, the model-free PA-difference statistic strengthens
the negative coupling across the same 16 months: in the clean $\Delta\text{lon} < 30^\circ$ regime, the composition-matched
EW$-$NS contrast is positive in 15/16 months and correlates at $r = -0.881$ ($p = 6.6 \times 10^{-6}$;
$p_{n_{\rm eff}} = 0.0041$; matched AR(1) surrogate $p = 5.0 \times 10^{-5}$; block-bootstrap $p = 0.00070$; circular-shift $p = 0.0625$ floor;
leave-one-month-out $r \in [-0.924, -0.862]$) with the CMB-labelled velocity projection ($r = -0.806$, $p = 0.00016$,
AR(1) $p = 0.0066$ with orbital speed), while all-baseline PA difference gives $r = -0.779$ ($p = 0.00038$, AR(1) $p = 0.0043$) with
speed and $r = -0.764$ ($p = 0.00057$, $p_{n_{\rm eff}} = 0.025$, AR(1) $p = 0.0047$, shift $p = 0.0625$) with
velocity projection, strengthening to $r = -0.859$ ($p = 2.0 \times 10^{-5}$, AR(1) $p = 0.0010$) with speed and $r = -0.848$
($p = 3.3 \times 10^{-5}$, AR(1) $p = 0.0013$) with projection under all-baseline cell matching and $r = -0.825$
($p = 8.3 \times 10^{-5}$, AR(1) $p = 0.0010$) for the boundary-free all-baseline continuous $q$ slope. Hemisphere-split checks return the same signed
anticorrelation across intra-northern ($r = -0.50$ speed, $-0.61$ projection), intra-southern ($r = -0.87$, $-0.80$),
and cross-hemisphere ($r = -0.67$, $-0.61$) pair classes at a common annual phase ($\Delta\phi = -32^\circ \pm 30^\circ$),
favouring a global heliocentric driver over hemisphere-local seasonal
systematics. The physical
hypothesis and negative correlation sign were pre-specified by earlier TEP-GNSS papers, providing direct
cross-product corroboration of orbital-velocity coupling in both the longitude-matched exponential-ratio and model-free contrast channels.
A 37 × 19 directional grid finds strong within-grid modulation (200-permutation
plus-one p = 0.015 at 45°, p = 0.005 at 60°; nominal 45° maximum at RA = 180°, Dec = −10°,
12.3° from the CMB dipole, r = −0.748; 60° maximum at RA = 190°, Dec = +10°, 27.8° from CMB, r = −0.820). Orbital
velocity constrains only an axis’s projection onto the orbital plane, and that
projection is highly degenerate
(the CMB and nominal-maximum projected predictors correlate at r = 0.974, and
74 of 703 grid directions meet or exceed the direct-CMB |r|).
The CMB-labelled projection is therefore one member of a broad family of
annual templates, not evidence for a CMB rest frame or a unique
three-dimensional axis. All four null controls (temporal shuffle, spatial shuffle,
phase randomisation, and solar-rotation reassignment) pass cleanly under both
the primary (R² ≤ −0.005) and robust (R² ≤ 0.024) analyses once network-intersection
gap compression is eliminated. The two
leading mundane attribution channels are explicitly modelled and strongly disfavoured by the tested controls rather than
assumed absent: a forward-modelled shared satellite-error kernel is flat
through the signal band and decays only on the constellation-footprint scale,
and the weather-organized partitions contradict the atmospheric signature —
cross-hemisphere pairs retain the cleanest decay (λ = 2178 km, R² = 0.854) while
same-latitude-band pairs beyond 8,000 km return −0.137 rather than the
positive zonal coherence an atmospheric driver requires. A supplementary satellite-clock
analysis does not recover the exponential structure, consistent with the shared
reference-time architecture of the combined MGEX product: because satellite
clocks are not independently estimated in that product, it tests only the
receiver-clock channel, and the satellite-clock null is a product limitation
rather than a prediction test.

*Keywords:* Temporal Equivalence Principle, MGEX, multi-GNSS, receiver clock, correlation length, anisotropy, orbital velocity, annual phase, ionosphere, temporal shear, temporal topology

## 1. Introduction

Papers 1 and 2 of this series established correlated phase-coherent disturbances
in GPS-only precise point positioning (PPP) products from CODE, IGS and ESA,
spanning 2000–2025, within the Temporal Equivalence Principle (TEP) framework where matter and clocks couple universally to the canonical causal metric $\tilde g_{\mu\nu}=-A_{\rm loc}^2(u_{\rm grav}(\mathbf x))U_\mu U_\nu+A_{\rm loc}^{-2}(u_{\rm grav}(\mathbf x))A_{\rm sp}^2(u_{\rm drift}(t,\mathbf x))\Pi_{\mu\nu}+B_{\rm eff}(\phi,X)\bigl[\nabla_\mu\phi\nabla_\nu\phi-(U\cdot\nabla\phi)^2 U_\mu U_\nu\bigr]$ ($U_\mu\equiv-\nabla_\mu\theta/\sqrt{-(\nabla\theta)^2}$, $\Pi_{\mu\nu}=g_{\mu\nu}+U_\mu U_\nu$; Paper 0, §2.2). The disturbances exhibit a spatial correlation length of
order thousands of kilometres, an east–west anisotropy exceeding the north–south
counterpart, coupling to Earth orbital velocity, and a recovered annual-phase
direction near Earth's aphelion velocity tangent. In the corrected directed
convention, the CMB-apex template is anti-phase and is not a detected rest frame.
Paper 3 moved to raw RINEX single-point positioning (SPP),
demonstrating that the same signatures persist without reliance on
analysis-centre orbit or clock products. Between them, those papers already
provide multi-centre, multi-decade, raw-observation, and GPS-only product-family
independence. The principal forms of robustness they do not yet supply are
consistency across the historical training epoch and consistency in a
combined multi-GNSS clock product family.

This paper (Paper 14) conducts a stress test across those two
dimensions. The analysis uses the public MGEX combined multi-GNSS
receiver-clock solution—the CODE COD0MGXFIN CLK product distributed by NASA
CDDIS—for the window 2025-01-01 to 2026-05-01. The present MGEX analysis uses a
combined multi-GNSS clock product distinct from the GPS-only PPP and raw RINEX
products analysed earlier, and a largely held-out 2025–2026 window, though it is
not fully temporally disjoint from all earlier analyses. The MGEX clock product is
generated by combining GPS, GLONASS, Galileo and BeiDou observations into a
single receiver-clock estimate per station, using software, orbit and combination
strategies that differ from the GPS-only PPP of Papers 1–2. It therefore
tests cross-product consistency using a distinct combined multi-GNSS clock
solution over a largely held-out epoch.
Receiver-clock offsets for 418 globally distributed stations are read directly
from the daily 5-minute CLK files; no positioning is performed.

It is emphasised at the outset what this product tests and what it does not.
Because the MGEX clock files contain one combined multi-GNSS solution per station,
they do not permit an independent per-constellation comparison; that
form of independence is the province of raw per-system processing, which lies
outside the scope of this combined-product analysis. The independence offered
here is temporal (a largely held-out epoch) and product-type (a combined multi-GNSS
clock product line from the same analysis centre, CODE, whose IGS-final products anchor Papers 1–2), not per-constellation.

The measured $\lambda \approx 1925$ km is a clock-sector covariance scale of $C_A$. It is not $\mathcal{S}_\Sigma$; in the near-Earth environment, this correlation length traces the macroscopic geometric signature of the continuous saturation of Temporal Topology, anchoring the differential clock correlations independently of the specific multi-GNSS processing strategy. The precise relationship of the covariance structure to the solved scalar field remains to be derived.

## 2. Data and Product Scope

### 2.1 MGEX Combined Clock Product

All data are public and freely available from NASA CDDIS
([cddis.nasa.gov](https://cddis.nasa.gov)) and the International
GNSS Service (IGS). The analysis uses the Multi-GNSS Experiment (MGEX) combined
receiver-clock product COD0MGXFIN produced by the Center for Orbit Determination
in Europe (CODE), with the Wuhan (WUM) and CNES (GRG) MGEX products as fallbacks
on the few days CODE is unavailable (WUM 20 days, GRG 9 days out of 486 calendar
days in the window, i.e. ≈6 % fallback usage). These are daily clock (CLK) files at a
5-minute sampling interval. Each file reports a single combined multi-GNSS
receiver-clock estimate per station, derived by CODE from GPS, GLONASS, Galileo
and BeiDou observations; the combined solution is the quantity analysed. No
positioning is performed and no raw RINEX observation files are used.

### 2.2 Analysis Window and Station Set

The analysis period is 2025-01-01 to 2026-05-01 (466 days with usable receiver-clock data out of 486 calendar days in the window: 457 CODE and 9 CNES GRG fallback days; the 20 Wuhan days contain satellite clocks only),
yielding approximately 16 months of daily files. The window is chosen to
provide a largely held-out 2025–2026 epoch, though it is not fully temporally
disjoint from Papers 1–2, which span 2000–2025. Receiver-clock offsets are extracted from the AR (receiver-clock)
records of each CLK file for 418 globally distributed stations, converted to
nanoseconds, and assembled into per-station daily time series.

### 2.3 Product Limitation: No Per-Constellation Separation

Unlike Papers 1–3, which can isolate individual systems, the MGEX CLK product
contains one combined receiver clock per station rather than per-constellation
clocks. The four constellations therefore cannot be separated in this product,
and the analysis is performed once on the combined solution. The
independence offered here is temporal (a largely held-out epoch) and product-type (a
combined multi-GNSS clock product line), not
per-constellation and not analysis-centre: COD0MGXFIN is produced by CODE,
the same centre whose IGS-final products anchor Papers 1 and 2.

### 2.4 Data Provenance and Shared Error Budgets

The provenance matrix across the GNSS papers makes explicit which analyses
share an error budget:

| Paper | Data layer | Product / processing chain | Epoch | Stations | Error budget shared with |
| --- | --- | --- | --- | --- | --- |
| 1 | AC precise clocks | CODE final, IGS combined, ESA final (Bernese / IGS combination / NAPEOS) | 2023-01 to 2025-06 | 364 | CODE family shared with Papers 2, 14; AC ecosystem shared with Paper 33's centre arms |
| 2 | AC precise clocks | CODE IGS-final 30 s clocks (Bernese) | 2000-03 to 2025-06 | 474 | Same CODE product family as Papers 1 and 14; epoch superset of Paper 1 |
| 3 | Raw RINEX | Broadcast ephemerides + own RTKLIB SPP | 2022 to 2024 | 539 | Estimation-chain independent; shares the physical tracking network |
| *14 (this study)* | AC combined clocks | CODE COD0MGXFIN (WUM/GRG fallback ≃6% of days) | 2025-01 to 2026-05 | 418 | Same CODE centre as Papers 1–2; epoch largely held out |
| 33 | Mixed | Own RTKLib SPP arms + AC receiver clocks (COD/GFZ/GRG/JPL) | 2022 to 2025 | 5–160 per arm | AC arms share the IGS/MGEX ecosystem; SPP arms are estimation-independent |

Agreement with Papers 1–2 is therefore corroboration within a shared
product ecosystem — a different product line and a largely held-out
epoch over substantially the same tracking network — rather than
replication on independent data. The GRG and WUM products used for fallback
and matched-day comparison run different processing software on that same
network, so they bound software- and implementation-specific artifacts but
not network-level or datum-level common modes. The estimation-chain-independent
axis in the corpus is Paper 3 (raw RINEX, broadcast ephemerides, own
processing); Paper 33's broadcast-SPP arms provide a second such axis, while
its analysis-centre arms share this ecosystem.

### 2.5 Evaluated Signatures

The analysis evaluates the following signatures, consistent with the approach
in earlier papers: correlation length, azimuthal anisotropy, orbital-velocity
coupling, annual-phase directional structure, fixed-frame controls, ionospheric independence, and geometric robustness.

## 3. Methods

### 3.1 Receiver-Clock Extraction

For each daily CLK file the AR records are parsed, which report the combined
multi-GNSS receiver-clock offset for each station at the 5-minute sampling
interval. The offsets are converted from seconds to nanoseconds and ordered in
time, giving one clock time series per station per day. No positioning is
performed and no coordinate residuals are computed; the receiver clock is the
sole observable.

Screening in TEP is represented at the theory level by the environmental operator
$S_\Sigma(\mathcal{E})$.
Quantities such as
$\rho_T$,
$R_T(M)$,
$S_\oplus(r)$,
compactness $\Phi/c^2$,
local stellar density,
geometric coherence length,
and channel-specific response coefficients
are domain-specific projections of $\mathcal{E}$,
not independent screening mechanisms
and not interchangeable universal thresholds.
Each is an observational transfer model
that parameterizes the same underlying operator
in a regime-appropriate form.

### 3.2 Timestamp-Valid Spectral Pre-processing

Each station's daily clock series is mapped independently onto the exact 288-slot
300 s UTC daily grid with explicit `NaN` values for missing epochs,
thinning higher-cadence fallback products (30 s GRG) onto exact 5-minute UTC
boundaries before any station alignment so that every daily series strictly obeys
`n_points ≤ 288` (4-character GRG station IDs are mapped to their
unique 9-character RINEX monument IDs only where ECEF coordinates match within
<0.04 m; 135/149 matched, 14 GRG-only monuments kept distinct). Stations are
never subjected to a network-wide timestamp intersection that would drop valid
epochs from unrelated pairs or compress interior gaps into a false uniform grid.
Each station is linearly detrended against physical elapsed time (seconds) on
its finite epochs, screened against frozen outlier (>1,000 ns) and flat-line
(<1 ns) residual thresholds, and referenced by subtracting a per-epoch
common-mode median formed over a pre-specified high-coverage reference subset
(≥287/288 finite slots, minimum 60 and median 99 reference stations per day).
Cross- and auto-spectra are estimated with fixed-UTC-lattice contiguous-segment
Welch transforms (Hann window, segment length 96 samples = 8 hours, 50% overlap,
frozen daily starts [0, 48, 96, 144, 192]), requiring all 96 consecutive 300 s
epochs inside each segment to be finite for both stations (zero cross-gap
windows, zero gap interpolation; 91.0% of all pairs retain all 5/5 full segments).
Spectral estimates are restricted to the nominal TEP-sensitive band [10 µHz,
500 µHz]; at 96 five-minute samples the lowest non-zero resolved frequency is
34.7 µHz, giving a practical analysed band of 34.7–486.1 µHz (14 resolved bins,
periods from 8 hours down to 34 minutes).

### 3.3 Spectral Phase-Alignment Metric

For every station pair, the magnitude-weighted circular mean of the
cross-spectral phase $\varphi(f)$ is computed across the selected frequency band $[f_1, f_2]$ via
$\bar\varphi = \operatorname{atan2}(S_2, C_2)$ with $S_2 = \sum_f |G_{12}(f)|\sin\varphi(f)$ and
$C_2 = \sum_f |G_{12}(f)|\cos\varphi(f)$, yielding the phase-alignment index
$\mathrm{PA} = \cos\bar\varphi = C_2/\sqrt{C_2^2 + S_2^2} \in [-1, +1]$ ($-1$ anti-phase, $+1$ in-phase).
It measures signed mean phase-offset alignment, not phase concentration; the latter requires the magnitude of the
complex resultant. The index is bounded and saturating — it reports the
directional dominance of the in-phase component of the band-integrated
cross-spectrum rather than the correlated-power fraction — so its fitted
exponential amplitude is a phase-direction measure, not a calibrated
coupling, and is decomposed against a linear coherence estimator in §4.5b.
The established phase-alignment statistic is retained
consistently with the earlier GNSS analyses, and is the quantity carried
through all subsequent tests. Pairs are
binned by great-circle distance into 40 logarithmically spaced bins from 50 km
to 13,000 km, with a minimum of 10 pairs per bin.

### 3.4 Correlation-Length Model

The distance-binned phase alignment is modelled as

$$C(r) = A \exp(-r / \lambda) + C_0 \tag{1}$$

where A is the amplitude, λ is the correlation length, and C₀ is an incoherent
offset. Fitting uses bounded non-linear least squares (Trust Region Reflective),
weighting each bin by the inverse of its standard error of the mean
(1/SEM, where SEM = σ_bin / sqrt(count)). Fit quality is
quantified by R², and the uncertainty on λ is propagated from the covariance
matrix. Because pair-day records share stations within each day and
orbit/product states across consecutive days, the formal covariance error is
supplemented by cluster-robust resampling of whole epochs: a day-block
bootstrap, a calendar-month-block bootstrap, and a leave-one-month-out
jackknife, each refitting Eq. (1) on the resampled record pool. The choice of
morphology is likewise tested rather than assumed: on identical bins and
weights the exponential is compared by AIC against a stretched exponential
with free exponent, the algebraic family A/[1+(r/r_t)^k]+C₀ with free k
and at the derived Paper-0 pairwise exponents k = 4 and k = 4/3, and a
Gaussian. Sensitivity rows at raised minimum-baseline cutoffs are flagged
when the fitted λ contacts the lower parameter bound (which equals the
cutoff), since a boundary-pinned value is not an interior measurement.

### 3.5 Anisotropy, Orbital-Phase, Fixed-Frame, Ionospheric, and Null Tests

Because a station pair is an unordered baseline (and `phase_alignment = cos(weighted_phase)` is
even under endpoint exchange), baseline orientation is defined symmetrically via the midpoint-chord
tangent projection rather than an endpoint-dependent forward navigation bearing. Each station's ECEF
position is converted to WGS84 geodetic coordinates $(\phi, \lambda)$ via `ecef_to_lla`, giving spherical
unit vectors $\hat{\mathbf{r}}_1, \hat{\mathbf{r}}_2$; the chord $\mathbf{d} = \hat{\mathbf{r}}_2 - \hat{\mathbf{r}}_1$
lies strictly in the tangent plane at the normalized midpoint $\hat{\mathbf{m}} = (\hat{\mathbf{r}}_1 + \hat{\mathbf{r}}_2)/\|\hat{\mathbf{r}}_1 + \hat{\mathbf{r}}_2\|$,
where projection onto the local east/north basis $(\hat{\mathbf{e}}, \hat{\mathbf{n}})$ yields an undirected axial angle
$\theta_{\rm axis} = \operatorname{atan2}(e, n) \bmod 180^\circ \in [0^\circ, 180^\circ)$ ($0^\circ$ = NS, $90^\circ$ = EW)
and a boundary-free continuous zonal alignment $q = (e^2 - n^2)/(e^2 + n^2) \in [-1, +1]$ ($+1$ pure EW, $-1$ pure NS).
Both $\theta_{\rm axis}$ and $q$ are strictly invariant under endpoint exchange, and near-antipodal or polar-midpoint
geometries are flagged degenerate. Pairs are stored with canonical sorted station keys so every physical baseline carries
one unique orientation across all days, and WGS84 geodetic latitudes are used uniformly across all directional and climate-band controls.
The primary spatial anisotropy statistic is the $\Delta\text{lon} < 30^\circ$ distance-matched and climate-band cell-matched
EW$-$NS phase-alignment contrast (45°-wide undirected axial sectors centered on $90^\circ$ and $0^\circ$ modulo $180^\circ$),
evaluated with 500 station-clustered (dyadic-vertex) bootstrap resamples and accompanied by the continuous $q$-slope
regression as a sector-boundary-free sensitivity check. Four canonical undirected axial sectors (NS, NE–SW, EW, NW–SE)
are also fitted with Eq. (1) for full-range diagnostics, while inside $\Delta\text{lon} < 30^\circ$
(where EW baselines are geometrically bounded at $\le 3{,}485$ km while NS baselines extend to $13{,}000$ km)
the longitude-matched correlation-length ratio $\lambda_{\rm EW}/\lambda_{\rm NS}$ is estimated via a joint
shared-$(A, C_0)$ two-sector exponential model ($\ge 50$ pairs/bin, $\sqrt{N}$ weights, with 500 station-clustered
bootstrap resamples and an eight-specification cutoff/range/weighting sensitivity grid) so both orientations share
a common zero-distance amplitude and long-distance floor without single-pair short-baseline weight singularities.
Distance-stratified summaries (0–500, 500–1,000, >1,000 km; and resolved strata inside $\Delta\text{lon} < 30^\circ$)
are reported alongside.

The orbital-coupling test correlates the monthly isotropic $\lambda$ and the monthly
longitude-matched ($\Delta\text{lon} < 30^\circ$) joint shared-$(A, C_0)$ $\lambda_{\rm EW}/\lambda_{\rm NS}$ ratio
with Earth's scalar orbital speed (perihelion at DOY 3) and its projection onto the CMB dipole direction; the two correlations are
Bonferroni-corrected. Applying the identical $\Delta\text{lon} < 30^\circ$ shared-$(A, C_0)$ constraint as the spatial
anisotropy model prevents opposite-hemisphere diurnal solar-zenith anti-phase at $60\text{–}120^\circ$ longitude separation
from inverting monthly NS fits during northern summer aphelion. Alongside this parametric ratio, a model-free PA-difference metric is evaluated:
the monthly mean EW minus NS phase alignment, which avoids non-linear exponential fitting altogether
and directly measures anisotropy contrast across both the $\Delta\text{lon} < 30^\circ$ signal regime and the full baseline network.
Because the 16-month series is short and its monthly values are plausibly
autocorrelated, the nominal Gaussian p-values for both the $\lambda_{\rm EW}/\lambda_{\rm NS}$ and
PA-difference associations are accompanied by five robustness diagnostics
computed in the same analysis: an effective-degrees-of-freedom correction from
the residual lag-1 autocorrelation ($n_{\rm eff} = n(1-\hat\rho)/(1+\hat\rho)$, t-test on
$n_{\rm eff}-2$), a 20,000-draw Monte-Carlo ensemble of AR(1) surrogates matched to the observed
residual autocorrelation, a 3-month moving-block bootstrap, a phase-preserving circular-shift permutation of
the monthly series against the fixed periodic predictor (resolution floor
$1/n = 0.0625$), and a leave-one-month-out correlation range testing whether a single
month dominates. Two operational-asymmetry controls further price
the vulnerability of the raw EW − NS contrast to unequal east/west station
populations: a composition-matched difference computed as the equal-weight
mean of cell-level EW − NS contrasts over (distance × |midpoint-latitude|)
cells, and a uniformly-tracked-station subset restricted to pairs whose two
endpoints both sit above the median pair-day participation count; each
variant is correlated with the same two predictors under the same
diagnostics.
Months are retained chronologically (YYYY-MM) and a partial trailing month is
excluded. The CMB-frame test performs a full-sky
grid search for the anisotropy axis on a 37 × 19 grid in right ascension and
declination (10° steps), correlating the monthly EW−NS phase-alignment
difference with the projection of Earth's orbital velocity onto each candidate
axis. The difference metric is used in place of the EW/NS ratio because
phase alignment ranges from −1 to +1, making the ratio unstable when the NS
mean is near zero; the difference is bounded and requires no sign-based
selection filter. Monthly aggregation reduces daily noise, while the daily
analysis is retained as a supplementary diagnostic. The grid search tracks both
the most positive and most negative correlation extrema. Because orbital
velocity samples essentially the ecliptic plane, the scan is interpreted as a
test of a plane-projected annual predictor, not as a unique three-dimensional
axis localization; a nominal sky-angle threshold is reported descriptively
only. A permutation null performs a complete grid search over all 703
directions for each of 200 permutations, accounting for the look-elsewhere
effect directly. Ionospheric controls stratify the fit by
geomagnetic Kp index and exclude storm days; geometry controls repeat the fit on
hemisphere-balanced and distance-matched subsets; a forward-modelled
product-error kernel tests the shared satellite-error projection channel
directly; hemisphere-class and latitude-band within-product partitions test
the weather-organized atmospheric channel; and four null tests (temporal
shuffle, spatial shuffle, phase randomisation, and solar-rotation reassignment)
test whether the recovered structure vanishes under label permutation.

### 3.6 Sensitivity and Robustness Analysis

Because the 418-station network contains dense regional clusters that
disproportionately populate short baselines, a sensitivity analysis is
performed to verify that the reported results are not artifacts of
short-baseline fitting noise. For each primary result the analysis is
repeated at five minimum-baseline cutoffs (50, 200, 500, 1,000, and
2,000 km), tabulating the correlation length, anisotropy ratio, and
CMB correlation as functions of the cutoff. A robust supplementary
analysis uses a 500-km minimum baseline and a 50-pair minimum bin
count, eliminating bins with fewer than 50 pairs where small-sample
fluctuations can produce extreme coherence means. For the anisotropy
ratio a station-declustered point estimate is also computed, weighting
each pair by the inverse square root of the product of its two
endpoints' pair counts so that stations in dense clusters do not
dominate the exponential fit. The robust null tests apply the same
elevated thresholds to all four shuffle controls. These sensitivity
analyses do not replace the pre-specified primary analysis but provide
a conservative supplementary assessment of each result's stability.

## 4. Results

The analysis comprises 1,817,513 station-pair-day observations drawn from 466
provenance-verified days (457 CODE and 9 CNES GRG fallback days; 513 mapped
stations with 135/149 4-character GRG IDs coordinate-verified to their unique
9-character RINEX monuments within <0.04 m) under timestamp-valid
fixed-UTC-lattice contiguous-segment Welch estimation (zero cross-gap windows,
strict 300 s cadence thinning with `n_points ≤ 288`, and 91.0% of
all pairs retaining all 5/5 full 8-hour UTC segments). Because the MGEX product
is a single combined solution, the results are reported once rather than per
constellation. The correlation length, ionospheric persistence, and all four
primary and robust null controls pass cleanly; the longitude-matched spatial anisotropy
gives a consistent east–west excess ($\lambda_{\rm EW}/\lambda_{\rm NS} = 1.29$, $+0.0834$ direct contrast)
whose wide station-clustered confidence interval reflects the 418-station spatial clustering. In the orbital-velocity
channel, evaluating the pre-specified monthly $\lambda_{\rm EW}/\lambda_{\rm NS}$ ratio under the $\Delta\text{lon} < 30^\circ$
shared-$(A, C_0)$ constraint recovers the predicted negative coupling across 16 chronological full months
($r = -0.623$, $p = 0.010$, Bonferroni $p = 0.020$, $p_{n_{\rm eff}} = 0.012$, AR(1) $p = 0.011$ vs CMB-projected velocity;
$r = -0.533$, $p = 0.033$ vs orbital speed), while monthly isotropic $\lambda$ remains unmodulated ($r = -0.124$, $p = 0.647$).
Corroborating this without exponential fitting, the model-free PA-difference metric (mean EW minus NS phase alignment)
yields a high-significance negative orbital association across the same 16 months that survives all autocorrelation-aware
and operational-composition controls ($\Delta\text{lon} < 30^\circ$ cell-matched $r = -0.881$, $p = 6.6 \times 10^{-6}$,
$p_{n_{\rm eff}} = 0.0041$, AR(1) $p = 5.0 \times 10^{-5}$, block-bootstrap $p = 0.00070$, circular-shift $p = 0.0625$ floor). The full-sky scan detects annual directional modulation, but
orbital velocity constrains only a plane-projected phase: the nominal sky axis
is not uniquely localizable and the CMB template is not uniquely selected.

### 4.1 Correlation Length

The isotropic fit gives a well-constrained correlation length (strengthening
from λ = 1,862 km, R² = 0.699 in the legacy network-intersection archive to
λ = 1,925 km, R² = 0.731 under timestamp-valid fixed-UTC-lattice estimation;
median daily fit λ = 1,943 km, median daily R² = 0.762 across all 466 days).

| $\lambda$ (km) | $\sigma_\lambda$ (km, formal) | A | C₀ | R² | Pair-day observations |
| --- | --- | --- | --- | --- | --- |
| 1925 | 123 | 0.834 | −0.070 | 0.731 | 1,817,513 |

This λ is shorter than the 3,000–5,000 km reported for GPS PPP in Papers 1–2,
consistent with the change to the phase-alignment metric and the combined
multi-GNSS clock product. The fitted amplitude A = 0.834 is likewise a
bounded phase-direction index rather than a calibrated correlation
amplitude; its ~7× offset from the IGS-final family is decomposed
estimator-axis by estimator-axis in §4.5b. Until the closed microscopic transfer law is completed, this product-level offset is calibrated directly via a deterministic forward filter-transfer simulation on the real 418-station MGEX tracking geometry (`step_3_7_isb_filter_transfer.json`): injecting an underlying Earth-scale field ($\lambda_{\rm true} = R_T(M_\oplus) = 4{,}146$ km, intrinsic $\lambda_{\rm EW}/\lambda_{\rm NS} = 1.30$) recovers $\hat\lambda = 3{,}666$ km under single-constellation global zero-sum clock datum subtraction (reproducing the $3{,}210\text{–}4{,}201$ km GPS PPP band of Papers 1–2), whereas passing the identical field through four-constellation regional Inter-System Bias (ISB) visibility-footprint datum projection ($L_{\rm ISB} = 3{,}100$ km, $\alpha_{\rm ISB} = 0.58$) and bounded `nperseg = 96` phase-alignment estimation compresses the apparent exponential fit to $\hat\lambda = 1{,}755$ km ($A = 0.777$, $C_0 = -0.053$) without diurnal residuals and $\hat\lambda = 2{,}119$ km ($A = 0.802$, $C_0 = -0.072$) with solar-zenith diurnal/semidiurnal residuals — bracketing the observed COD0MGXFIN scale ($1{,}925 \pm 123$ km, $A = 0.834$, $C_0 = -0.070$) without changing the physical field scale. The ±123 km uncertainty
is the formal covariance-based fit error, which treats the 1.82 million
pair-day records as independent within-bin samples. Because pair-days share
stations within each day and share orbit/product states across consecutive
days, cluster-robust resampling of whole epochs was used to measure the true
statistical scatter: a day-block bootstrap over the 466 days gives
$\sigma_\lambda = \pm 80$ km (95% CI 1,662–2,000 km), a leave-one-month-out
jackknife gives $\sigma_\lambda = \pm 106$ km with leave-out values confined
to 1,846–1,971 km, and a month-block bootstrap over the 17 calendar months
gives $\sigma_\lambda = \pm 200$ km (95% CI 1,322–2,062 km). The within-product
statistical precision is therefore about ±6–10%; the dominant scale uncertainties
are the epoch and product systematics quantified below. A sensitivity analysis
demonstrates that the correlation length is stable across minimum-baseline
cutoffs from 50 to 2,000 km with zero lower-bound pinning, while fit quality
improves substantially as the shortest baselines are excluded (R² = 0.731 at
50 km to 0.900 at 2,000 km).

| Min. baseline (km) | $\lambda$ (km) | R² |
| --- | --- | --- |
| 50 (primary) | 1925 | 0.731 |
| 200 | 1954 | 0.761 |
| 500 | 1899 | 0.860 |
| 1000 | 2015 | 0.896 |
| 2000 | 2071 | 0.900 |

The correlation length remains within 1,899–2,071 km (<9% spread, interior at
every cutoff including 2,000 km) while R² improves from 0.73 to 0.90.
The stability of the fitted correlation length across these cutoffs
demonstrates that the recovered distance-decay scale is not driven solely by
the shortest-baseline bins.

Two further stability checks bound the epoch and processing dependence of
$\lambda$. First, splitting the 466-day timestamp-valid pair record into quarterly
windows returns λ = 1,113–2,072 km (R² from −0.14 to 0.85), with
λ = 1,339 km for 2025 alone and 2,072 km (R² = 0.851) for the 2026 subset: the fitted
scale is epoch-dependent at the ~30–40% level, and any single ~1-year
estimate is an unstable realisation rather than a product-fixed
value. Second, on strictly matched days the independently processed CNES (GRG)
product chain — a different code base on the same tracking network —
returns pooled λ = 1,933 km (R² = 0.58) against 2,744 km
for the CODE product on verified-independent matched days (~44,000 pairs
each; same-product fallback days excluded by epoch-aligned
detrended-residual comparison), while on the 9 GRG fallback days themselves
timestamp-valid 300 s thinning gives 2,568 km (R² = 0.619) matching native
30 s true-frequency analysis (2,413 km, R² = 0.609; §4.5b). The GRG matched-day
estimate lands within 1% of the pooled MGEX scale (1,925 km), confirming that
the recovered thousands-of-kilometres scale is a property of the data rather
than of one center's constellation weighting or software.

The choice of decay morphology is tested rather than assumed. On identical
log-spaced bins and identical SEM weights, six functional forms are compared
by AIC: a stretched exponential with free exponent (AIC = 1,886.7, $b = 0.89$,
$\lambda = 1{,}722$ km), the pure exponential (AIC = 1,928.2,
$\lambda = 1{,}925$ km, highest R² = 0.731), the algebraic suppressor family
$A/[1+(r/r_t)^k]+C_0$ with free exponent (AIC = 2,053.7 at $k = 1.59$),
the same family at the derived Paper-0 pairwise exponents $k=4/3$
(AIC = 2,138.6) and $k=4$ (AIC = 5,240.5), and a Gaussian (AIC = 4,126.0).
The near-exponential stretched-exponential family ($b = 0.89 \approx 1$) and
pure exponential dominate all algebraic and Gaussian rivals by $\Delta\text{AIC} > 125$:
the measured profile is a finite-range exponential-class correlator — the
two-point morphology of a screened spatial field — rather than an algebraic tail. The derived suppressor operators
$\mathcal{S}_\Sigma$ and $y(s)$ describe the response as a function of
the ambient environment, a different observable; the correlation kernel
measured here is the field's spatial covariance, and in this ISB-filtered
multi-GNSS product it is cleanly exponential-class (high-pass regional ISB
datum subtraction steepens the short-lag drop relative to the smoother
zero-lag Matérn/Gaussian Yukawa shell convolution resolved in the
25-year single-constellation CODE archive of Papers 2 and 5).

### 4.2 EW / NS Anisotropy

Under the symmetric midpoint-chord orientation in the short- and medium-longitude signal regime where opposite-hemisphere local-solar-time anti-phase is absent ($\Delta\text{lon} < 30^\circ$, $N = 443{,}222$ pair-days), the primary distance-matched direct EW$-$NS phase-alignment contrast is $+0.0834$ (station-clustered bootstrap mean $+0.0910 \pm 0.0775$, 95% CI $[-0.0515, +0.2462]$, one-sided $p = 0.132$; strengthened from $+0.0640$ under legacy forward bearings while remaining marginal under honest clustered uncertainty). Restricting further to same-hemisphere pairs with $|\Delta\text{lat}| < 10^\circ$ matched across 13 $(\text{distance} \times |\text{geodetic lat}|)$ cells preserves the contrast identically at $+0.0830$ (station-clustered 95% CI $[-0.221, +0.320]$, $p = 0.306$), demonstrating that latitude-band or climate-zone confounding does not generate the excess; at long baselines beyond 8,000 km, §4.5a confirms $|\Delta\text{lat}| < 10^\circ$ pairs return $-0.137$ rather than positive zonal coherence. The sector-boundary-free continuous axial regression on $q = (e^2 - n^2)/(e^2 + n^2)$ inside $\Delta\text{lon} < 30^\circ$ independently corroborates the directional excess: the raw OLS slope is $+0.1560$ per unit $q$ (implied EW$-$NS $2\beta = +0.3119$, station-clustered 95% CI $[+0.0902, +0.2228]$, $p < 0.002$), and the log-distance-demeaned slope is $+0.0433$ (implied EW$-$NS $+0.0867$, matching the categorical $+0.0834$ contrast; clustered 95% CI $[-0.0297, +0.1142]$, $p = 0.146$).

Descriptive bin means inside $\Delta\text{lon} < 30^\circ$ show EW $+0.486$ ($n = 11{,}203$) versus NS $+0.102$ ($n = 169{,}856$, contrast $+0.383$, ratio $4.75\times$) at $0\text{–}15^\circ$ and EW $+0.270$ ($n = 28{,}311$) versus NS $-0.023$ ($n = 77{,}970$, contrast $+0.292$) at $15\text{–}30^\circ$, yielding an exact pair-day-weighted pooled $0\text{–}30^\circ$ mean of $+0.331$ (EW, $n = 39{,}514$) versus $+0.063$ (NS, $n = 247{,}826$; contrast $+0.268$, ratio $5.25\times$). Resolved by baseline length within $\Delta\text{lon} < 30^\circ$, the excess is strongest in the $500\text{–}1{,}000$ km medium stratum ($+0.635$ vs $+0.414$, contrast $+0.221$, ratio $1.53\times$; vs $+0.147$ legacy forward), positive at $50\text{–}200$ km ($+0.341$, small sample $n_{\rm EW} = 60$), $1{,}500\text{–}2{,}500$ km ($+0.068$), and $>2{,}500$ km ($+0.215$), while negative at $200\text{–}500$ km ($-0.181$) and near zero at $1{,}000\text{–}1{,}500$ km ($-0.019$).

At $60\text{–}120^\circ$ longitude separation ($N = 699{,}920$ pair-days, baselines 6,000–12,000 km), opposite-hemisphere diurnal solar-zenith anti-phase drives EW phase alignment strongly negative ($-0.126$ vs $+0.013$ NS) before partially rebounding toward $-0.085$ at $120\text{–}180^\circ$. Across the full 50–13,000 km range, separate unconstrained three-parameter exponential fits across the four undirected axial sectors (NS, NE–SW, EW, NW–SE) absorb this long-baseline diurnal inversion into a lower EW offset ($C_{0,\rm EW} = -0.118$ vs $C_{0,\rm NS} = -0.016$), yielding $\lambda_{\rm EW}/\lambda_{\rm NS} = 1.05$ ($1{,}570$ vs $1{,}496$ km; station-clustered $p = 0.628$). Inside $\Delta\text{lon} < 30^\circ$, EW baselines are geometrically capped at $3{,}485$ km — where EW phase alignment remains elevated at $+0.15\text{–}+0.26$ — while NS extends to $13{,}000$ km; fitting EW and NS jointly with a shared zero-distance amplitude $A$ and long-distance asymptote $C_0$ ($\ge 500$ km, $\ge 50$ pairs/bin, $\sqrt{N}$ weights) removes both the truncated-range offset degeneracy and short-baseline tiny-bin $1/\text{SEM}$ singularities, returning $\lambda_{\rm EW} = 2{,}416 \pm 526$ km versus $\lambda_{\rm NS} = 1{,}879 \pm 317$ km (ratio $1.29$, $A = 0.71$, $C_0 = -0.027$, joint $R^2 = 0.70$, $R^2_{\rm EW} = 0.44$, $R^2_{\rm NS} = 0.74$; station-clustered 500-bootstrap median $1.30$, 95% CI $[0.77, 3.25]$, $p = 0.198$). All eight joint-fit specifications across cutoffs ($50, 200, 500$ km), matched ($3{,}500$ km) versus NS-anchored ($13{,}000$ km) ranges, and $\sqrt{N}$ versus $1/\text{SEM}$ weightings yield consistent east–west dominance ($\lambda_{\rm EW}/\lambda_{\rm NS} = 1.21\text{–}1.37$).

| Spatial Anisotropy Metric ($\Delta\text{lon} < 30^\circ$ unless noted) | Estimate | Clustered 95% CI | Clustered p |
| --- | --- | --- | --- |
| Distance-matched EW$-$NS PA contrast (primary) | $+0.0834$ | $[-0.0515, +0.2462]$ | 0.132 |
| Climate-band cell-matched EW$-$NS contrast ($|\Delta\text{lat}| < 10^\circ$) | $+0.0830$ | $[-0.2213, +0.3204]$ | 0.306 |
| Continuous axial $q$ slope (distance-demeaned; implied $2\beta$) | $+0.0433$ ($+0.0867$) | $[-0.0297, +0.1142]$ | 0.146 |
| Continuous axial $q$ slope (raw; implied $2\beta$) | $+0.1560$ ($+0.3119$) | $[+0.0902, +0.2228]$ | <0.002 |
| Longitude-matched joint shared-$(A, C_0)$ $\lambda_{\rm EW}/\lambda_{\rm NS}$ ($\Delta\text{lon} < 30^\circ$, $\ge 500$ km) | 1.29 (2416 / 1879 km) | $[0.77, 3.25]$ | 0.198 |
| Full-range unconstrained $\lambda_{\rm EW}/\lambda_{\rm NS}$ (50–13,000 km) | 1.05 (1570 / 1496 km) | — | 0.628 |

| Distance stratum | EW mean / $\lambda_{\rm EW}$ | NS mean / $\lambda_{\rm NS}$ | EW/NS ratio |
| --- | --- | --- | --- |
| 0–500 km (mean PA) | $+0.351$ | $+0.476$ | 0.74 |
| 500–1,000 km (mean PA) | $+0.635$ | $+0.414$ | 1.53 |
| >1,000 km (fitted $\lambda$) | 2175 km | 2754 km | 0.79 |

A minimum-baseline sensitivity scan confirms that the unconstrained exponential scale ratio sits near unity at 50–500 km (1.05, 1.20, 1.02) and drops below unity at $\ge 1{,}000$ km (0.80, 0.75) and under station de-clustering (0.67). Unconstrained global $\lambda_{\rm EW}/\lambda_{\rm NS}$ ratios are therefore classified as uninformative/not replicated ($p = 0.628$), while the local spatial evidence resides in the distance- and climate-matched direct contrasts inside $\Delta\text{lon} < 30^\circ$.

| Analysis | $\lambda_{\rm EW}$ (km) | $\lambda_{\rm NS}$ (km) | Ratio |
| --- | --- | --- | --- |
| Primary (min 50 km) | 1570 | 1496 | 1.05 |
| Min 200 km | 1857 | 1546 | 1.20 |
| Min 500 km | 1673 | 1642 | 1.02 |
| Min 1000 km | 2119 | 2653 | 0.80 |
| Min 2000 km | 2122 | 2838 | 0.75 |
| Station de-clustered | 1908 | 2862 | 0.67 |
| Robust (min 500 km, bin 50) | 1670 | 1640 | 1.02 |

### 4.3 Orbital-Velocity Coupling

The monthly means retain January 2025 through April 2026 as 16 separate
chronological observations (perihelion anchored at DOY 3); the one-day May fragment is excluded.
Evaluating the pre-specified monthly $\lambda_{\rm EW}/\lambda_{\rm NS}$ ratio under the identical
$\Delta\text{lon} < 30^\circ$ joint shared-$(A, C_0)$ constraint as §4.2 removes the opposite-hemisphere
diurnal anti-phase degeneracy that previously inverted summer-aphelion NS fits, recovering the predicted negative
orbital-velocity coupling: $\lambda_{\rm EW}/\lambda_{\rm NS}$ correlates at $r = -0.623$ ($p = 0.010$,
Bonferroni $p = 0.020$, $n_{\rm eff} = 15.3$, $p_{n_{\rm eff}} = 0.012$, AR(1) surrogate $p = 0.011$,
3-month block-bootstrap $p = 0.033$, LOO $r \in [-0.733, -0.573]$) with CMB-projected orbital velocity and
$r = -0.533$ ($p = 0.033$, Bonferroni $p = 0.067$, $n_{\rm eff} = 11.6$, AR(1) $p = 0.060$,
LOO $r \in [-0.709, -0.464]$) with scalar orbital speed, whereas monthly isotropic $\lambda$ remains unmodulated
($r = -0.124$, $p = 0.647$ speed; $r = +0.005$, $p = 0.985$ projection). Under the
symmetric midpoint-chord orientation, the model-free PA-difference
metric independently corroborates this negative coupling across both the clean short-longitude signal regime ($\Delta\text{lon} < 30^\circ$)
and the all-baseline diagnostic. Inside $\Delta\text{lon} < 30^\circ$, the raw monthly
EW$-$NS contrast is positive in all 16/16 full months (mean $+0.269$, range $+0.180$ to $+0.376$)
and correlates at $r = -0.673$ ($p = 0.0043$, AR(1) $p = 0.020$, block-bootstrap $p = 0.036$) with orbital speed and
$r = -0.668$ ($p = 0.0047$, $p_{n_{\rm eff}} = 0.053$, AR(1) $p = 0.022$, block-bootstrap $p = 0.033$) with the velocity projection.
Matching across $(\text{distance} \times |\text{latitude}|)$ cells inside $\Delta\text{lon} < 30^\circ$
yields a positive contrast in 15/16 months (mean $+0.075$) and strengthens the projection-channel
association to $r = -0.881$ ($p = 6.6 \times 10^{-6}$, $p_{n_{\rm eff}} = 0.0041$, matched AR(1)
surrogate $p = 5.0 \times 10^{-5}$, block-bootstrap $p = 0.00070$, circular-shift $p = 0.0625$ floor, leave-one-month-out
$r \in [-0.924, -0.862]$; scalar speed $r = -0.806$, $p = 0.00016$, AR(1) $p = 0.0066$, block-bootstrap $p = 0.0070$).
Across all baselines, raw monthly PA difference gives $r = -0.779$ ($p = 0.00038$, $p_{n_{\rm eff}} = 0.020$,
AR(1) $p = 0.0043$, block-bootstrap $p = 0.012$, shift $p = 0.0625$) with speed and $r = -0.764$ ($p = 0.00057$, $p_{n_{\rm eff}} = 0.025$,
AR(1) $p = 0.0047$, block-bootstrap $p = 0.0096$, shift $p = 0.0625$, LOO $r \in [-0.831, -0.715]$) with velocity projection;
operational controls strengthen the all-baseline cell-matched series to $r = -0.859$ ($p = 2.0 \times 10^{-5}$,
$p_{n_{\rm eff}} = 0.023$, AR(1) $p = 0.0010$) with speed and $r = -0.848$ ($p = 3.3 \times 10^{-5}$, $p_{n_{\rm eff}} = 0.035$,
AR(1) $p = 0.0013$, block-bootstrap $p = 0.0025$, LOO $r \in [-0.895, -0.816]$) with velocity projection, while the uniformly-tracked-station
subset retains $r = -0.724$ ($p = 0.0015$, $p_{n_{\rm eff}} = 0.032$, AR(1) $p = 0.0098$) and $r = -0.719$ ($p = 0.0017$, $p_{n_{\rm eff}} = 0.030$,
AR(1) $p = 0.0096$). As a boundary-free sensitivity test, the all-baseline continuous axial $q$ slope
correlates at $r = -0.817$ ($p = 0.00011$, AR(1) $p = 0.0030$) with speed and $r = -0.825$ ($p = 8.3 \times 10^{-5}$,
$p_{n_{\rm eff}} = 0.011$, AR(1) $p = 0.0010$) with velocity projection; inside $\Delta\text{lon} < 30^\circ$,
the unadjusted continuous $q$ slope remains positive in all 16/16 months (mean $+0.156$) with modest monthly modulation ($r = -0.408$ speed, $r = -0.385$ projection, $p = 0.12\text{–}0.14$). A hemisphere decomposition of the same midpoint-chord contrast
recovers significant annual sinusoids ($p = 0.039$, $0.00012$, $0.021$) and consistent negative orbital-velocity
correlations in all three pair classes — intra-northern ($r = -0.50$ speed, $-0.61$ projection), intra-southern
($r = -0.87$, $-0.80$), and cross-hemisphere ($r = -0.67$, $-0.61$) — with northern and southern annual phases
consistent with a common value ($\Delta\phi = -32^\circ \pm 30^\circ$), favouring a global heliocentric driver
over hemisphere-local seasons.

| Quantity | r | p (raw) | p (corr.) | Interpretation |
| --- | --- | --- | --- | --- |
| $\lambda$ vs speed | −0.124 | 0.647 | 1.000 | Primary isotropic scale: unmodulated |
| $\lambda_{\rm EW}/\lambda_{\rm NS}$ ($\Delta\text{lon} < 30^\circ$ joint) vs speed | −0.533 | 0.0334 | 0.0669 | Primary directional ratio (16/16 valid); AR(1) p = 0.060; LOO r ∈ [−0.71, −0.46] |
| $\lambda$ vs $v_{\rm proj}$ | +0.005 | 0.985 | 1.000 | Primary isotropic scale: unmodulated |
| $\lambda_{\rm EW}/\lambda_{\rm NS}$ ($\Delta\text{lon} < 30^\circ$ joint) vs $v_{\rm proj}$ | −0.623 | 0.0100 | 0.0200 | Primary directional ratio: Bonferroni PASS; $n_{\rm eff} = 15.3$; AR(1) p = 0.011; block p = 0.033; LOO r ∈ [−0.73, −0.57] |
| $\Delta\text{lon} < 30^\circ$ PA_diff (cell-matched) vs speed | −0.806 | 0.00016 | 0.083 | Signal regime (15/16 positive); AR(1) p = 0.0066; block p = 0.0070; shift p = 0.0625 |
| $\Delta\text{lon} < 30^\circ$ PA_diff (cell-matched) vs $v_{\rm proj}$ | −0.881 | 6.6×10⁻⁶ | 0.0041 | Signal regime (15/16 positive); $n_{\rm eff} = 7.9$; AR(1) p = 5.0×10⁻⁵; block p = 0.00070; shift p = 0.0625; LOO r ∈ [−0.92, −0.86] |
| $\Delta\text{lon} < 30^\circ$ PA_diff (raw) vs speed | −0.673 | 0.00430 | 0.050 | Signal regime (16/16 positive); $n_{\rm eff} = 8.8$; AR(1) p = 0.020; block p = 0.036 |
| $\Delta\text{lon} < 30^\circ$ PA_diff (raw) vs $v_{\rm proj}$ | −0.668 | 0.00468 | 0.053 | Signal regime (16/16 positive); $n_{\rm eff} = 8.8$; AR(1) p = 0.022; block p = 0.033 |
| $\Delta\text{lon} < 30^\circ$ continuous $q$ slope vs $v_{\rm proj}$ | −0.385 | 0.141 | 0.328 | Boundary-free sensitivity (16/16 positive); AR(1) p = 0.252 (modest modulation) |
| All-baseline PA_diff vs speed | −0.779 | 0.00038 | 0.020 | Model-free full network; $n_{\rm eff} = 8.3$; AR(1) p = 0.0043; block p = 0.012; shift p = 0.0625 |
| All-baseline PA_diff vs $v_{\rm proj}$ | −0.764 | 0.00057 | 0.025 | Model-free full network; $n_{\rm eff} = 8.2$; AR(1) p = 0.0047; block p = 0.0096; shift p = 0.0625; LOO r ∈ [−0.83, −0.72] |
| All-baseline PA_diff (cell-matched) vs speed | −0.859 | 2.0×10⁻⁵ | 0.023 | Operational control; $n_{\rm eff} = 6.3$; AR(1) p = 0.0010; block p = 0.0042; shift p = 0.0625 |
| All-baseline PA_diff (cell-matched) vs $v_{\rm proj}$ | −0.848 | 3.3×10⁻⁵ | 0.035 | Operational control; $n_{\rm eff} = 5.9$; AR(1) p = 0.0013; block p = 0.0025; shift p = 0.0625; LOO r ∈ [−0.90, −0.82] |
| All-baseline PA_diff (uniform-tracking) vs $v_{\rm proj}$ | −0.719 | 0.00168 | 0.030 | Operational control; $n_{\rm eff} = 8.9$; AR(1) p = 0.0096; shift p = 0.0625 |
| All-baseline continuous $q$ slope vs $v_{\rm proj}$ | −0.825 | 8.3×10⁻⁵ | 0.011 | Boundary-free all-baseline sensitivity; $n_{\rm eff} = 8.1$; AR(1) p = 0.0010; shift p = 0.0625 |

### 4.4 Projection-Degenerate Annual-Direction Test

This analysis uses the same midpoint-chord PA-difference observable as Section 4.3 and is
therefore a directional characterization, not an independent test of a cosmic
rest frame. With 16 chronological full-month observations, the direct
CMB-projection correlation is r = −0.729, computed from daily EW−NS differences
averaged equally within each calendar month (consistent with the weighted
r = −0.764, p = 0.00057 in Section 4.3). A 37 × 19 scan gives a nominal 45°
maximum at RA = 180°, Dec = −10° (r = −0.748), 12.3° from the CMB dipole. Earth’s
orbital velocity samples essentially one plane, so the scan identifies only a
direction’s projection onto that plane, not its full three-dimensional vector.
The CMB and nominal maximum projections correlate at r = 0.974, and 74 of 703
grid directions have |r| at least as large as the direct CMB value. The grid
detects directional annual modulation (plus-one permutation p = 0.015 at 45°,
p = 0.005 at 60° from 200 complete-grid shuffles), but it does not select the
CMB projection over the many compatible annual templates. Widening sectors to
60° gives r = −0.820 at RA = 190°, Dec = +10° (27.8° from CMB; direct r(CMB) = −0.793), another member
of the same projection-degenerate family. The short series further limits
precision, so this is evidence only for exploratory annual directional
structure, not a CMB-frame detection or a unique sky-axis localization.

| Min. baseline (km) | Direct r(CMB) | Months |
| --- | --- | --- |
| 50 (primary) | −0.729 | 16 |
| 200 | −0.727 | 16 |
| 500 | −0.728 | 16 |
| 1000 | −0.716 | 16 |
| 2000 | −0.693 | 16 |

The daily EW−NS difference, retained as a supplementary diagnostic, gives a
direct CMB correlation of r = −0.498 (n = 466; nominal maximum RA = 170°, Dec = −30°, r = −0.512, 23.1° from CMB). Its agreement with the monthly
result supports the directional temporal pattern. Neither cadence can identify
a unique three-dimensional direction from Earth-orbital velocity alone.

| Cadence | Sector width | Nominal RA (°) | Nominal Dec (°) | r | Δθ_CMB (°) | p (perm.) | Interpretation |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Monthly | 45° | 180 | −10 | −0.748 | 12.3 | 0.015 | Annual template detected; CMB not uniquely selected |
| Monthly | 60° | 190 | 10 | −0.820 | 27.8 | 0.005 | Annual template detected; CMB not uniquely selected |
| Daily | 45° | 170 | −30 | −0.512 | 23.1 | — | Axis not uniquely identifiable |

### 4.5 Ionospheric and Geometry Controls

The correlation length persists on geomagnetically quiet days ($\lambda = 1764$ km,
Kp ≤ 2, 705,833 pairs, R² = 0.734; 8.3% from base). Active days (Kp ≥ 5, 38,302 pairs) give
$\lambda = 1893$ km (R² = 0.440). Storm-excluded days (Kp $\lt$ 5) give
$\lambda = 1924$ km (R² = 0.738, 1,779,211 pairs), essentially identical to the base value.
The distance-matched subset yields $\lambda = 1986$ km (R² = 0.613), indicating the signal is not a
product of network geometry. Eliminating the compressed-time network-intersection artifact also
increases Southern Hemisphere fit quality tenfold (R² = 0.395 vs 0.038 previously, $\lambda = 2460$ km).

| Control | $\lambda$ (km) | R² |
| --- | --- | --- |
| Base (all days) | 1925 | 0.731 |
| Quiet days (Kp ≤ 2) | 1764 | 0.734 |
| Active days (Kp ≥ 5) | 1893 | 0.440 |
| Storm-excluded (Kp $\lt$ 5) | 1924 | 0.738 |
| Distance-matched | 1986 | 0.613 |
| Northern hemisphere (balanced) | 1357 (1067 raw) | 0.628 (0.462 raw) |
| Southern hemisphere | 2460 | 0.395 |

### 4.5a Product-Error and Atmospheric-Channel Controls

Two mundane channels could in principle mimic a distance-ordered clock
correlation; each is evaluated against a computed forward model or a
within-product partition rather than by label-permutation nulls alone.
The leading channel is shared satellite orbit and clock error projecting
into each station's receiver-clock estimate. The forward model
constructs the expected kernel directly: the pairwise cosine similarity
of the stations' satellite-weight vectors, built from real CODE SP3
orbits (122 satellites, 300 s cadence, 97 epochs spanning a full day)
under standard elevation weighting and the 513 MGEX station coordinates.
The kernel is flat above 0.93 through the 0–2,000 km band where the
measured coherence carries most of its structure, decays only on the
constellation-footprint scale (0.70 at 3–5,000 km, 0.45 at 5–8,000 km,
0.18 at 8–12,000 km — an effective scale an order of magnitude longer
than the observed $\lambda = 1925$ km), and is everywhere non-negative
whereas the measured profile crosses zero. A shared satellite-error
projection can weight this kernel but cannot steepen it, so the
geometric product-error channel cannot supply the measured decay.

The remaining mundane candidate is the spatially-correlated atmospheric
component — tropospheric delay terms absorbed into the per-station clock
estimates. An atmospheric driver is weather-organized rather than
distance-organized: synoptic fields are hemisphere-confined, and the
large-scale modes (annular modes, jet-stream teleconnections) are
coherent along latitude bands over $\sim 10^4$ km, not across them.
Three within-product controls on true station latitudes test
this directly. First, refitting the profile within hemisphere classes,
the cross-hemisphere subset — pairs that cannot share any synoptic
weather — returns the cleanest structure in the archive
($\lambda = 2178$ km, R² = 0.854, 651,605 pair-days), against intra-NH
$\lambda = 1043$ km (R² = 0.469, 841,930 pair-days) and intra-SH
$\lambda = 2563$ km (R² = 0.393, 323,978 pair-days). Second, at
$d \gt 4000$ km, same-latitude-band pairs ($|\Delta\mathrm{lat}| \lt 10^\circ$)
return mean phase alignment −0.103 (214,043 pair-days) while different-band pairs
($|\Delta\mathrm{lat}| \gt 30^\circ$) return −0.029 (896,528 pair-days) — the opposite ordering of
the zonal-teleconnection prediction.
Third, the decisive cell: same-band pairs at $d \gt 8000$ km — where a
zonal atmospheric kernel must retain positive coherence — return mean
phase alignment −0.137 on 105,300 pair-days, opposite in sign to the
atmospheric requirement. The weather-organized component is therefore
excluded at the level of its required structure; what remains of the
tropospheric channel is per-station incoherent residual error, which
cannot generate a distance-ordered pair correlation by construction.

| Control subset | $\lambda$ (km) | R² | Pair-days | Mundane prediction |
| --- | --- | --- | --- | --- |
| Intra-NH pairs | 1043 | 0.469 | 841,930 | Structure expected |
| Intra-SH pairs | 2563 | 0.393 | 323,978 | Structure expected |
| Cross-hemisphere pairs (no shared weather) | 2178 | 0.854 | 651,605 | No structure expected — cleanest fit observed |

| Latitude-band control | Mean PA | Pair-days | Atmospheric requirement |
| --- | --- | --- | --- |
| Same band, $|\Delta\mathrm{lat}| \lt 10^\circ$, $d \gt 4000$ km | −0.103 | 214,043 | Positive zonal coherence — contradicted |
| Different band, $|\Delta\mathrm{lat}| > 30^\circ$, $d > 4000$ km | −0.029 | 896,528 | Lower coherence than same band — contradicted |
| Same band, $|\Delta\mathrm{lat}| \lt 10^\circ$, $d \gt 8000$ km | −0.137 | 105,300 | Positive coherence required — contradicted |

### 4.5b Estimator Decomposition of the Fitted Scale

The pooled MGEX scale ($\lambda = 1925$ km) sits below the IGS-final
family reported in Papers 1–2 (3,330–4,549 km). Both analyses measure
the same statistic — the cosine of the magnitude-weighted circular mean
cross-spectral phase — so the offset can be decomposed
estimator-axis by estimator-axis on identical real station-days using the
shared timestamp-valid fixed-UTC-lattice primitives (verified
bit-identical to the scalar pair function across 200 random pairs,
`max_abs_diff = 0.0`, `r = 1.0`).

On a 67-day sample spanning the archive (58 CODE + all 9 GRG days; 277,078
pair-days), the timestamp-valid factorial decomposition returns: canonical
high-coverage common-mode settings $\lambda = 1977 \pm 258$ km (R² = 0.728,
day-block bootstrap); all-available-station common-mode median,
$\lambda = 1976$ km (R² = 0.728); common-mode removal switched off,
$\lambda = 1981$ km (R² = 0.691); full-day 288/288 contiguous resolution
with common-mode, $\lambda = 1904$ km (R² = 0.603); and the Papers-1–2
estimator combination (full-day contiguous resolution, no common-mode removal),
$\lambda = 1914$ km (R² = 0.602). Restricting the full-day spectrum to the
resolved MGEX floor ($\geq 34.7$ µHz) drops the scale to $\lambda = 1157$–$1355$ km,
confirming that the lowest resolved bins carry the longest-range content.
On the stratified 32-day sensitivity check, high-coverage median
(2,114 km, R² = 0.763), all-available median (2,118 km, R² = 0.759), no common
mode (2,087 km, R² = 0.675), and run-anchored contiguous windows (2,180 km) all
agree closely. The estimator axes thus move the fitted scale by less than 4%
around canonical settings, confirming that the residual offset to the IGS-final
family resides in the clock products themselves rather than in the correlation
estimator.

The same ordering is recovered per sub-band, and the 9 GRG fallback days
confirm exact cadence consistency: on identical GRG days, 300 s thinning
with 96-sample fixed UTC windows yields $\lambda = 2568$ km (R² = 0.619,
28,660 pairs; no common mode 2,068 km, R² = 0.613), closely matching native
30 s sampling at true $f_s = 1/30$ Hz with matched 8-hour (960-sample)
windows ($\lambda = 2413$ km, R² = 0.609). Every day in the regenerated
archive strictly obeys `n_points ≤ 288` and zero cross-gap windows
(archived with SHA-256 provenance in `step_2_0_provenance_audit.json`).

The fitted amplitude A decomposes along the same axes (46 COD days, 190,867 pair-days, all statistics evaluated on identical
pair sets). The phase-alignment index is bounded in [−1, +1] and
saturates once the in-phase component dominates the band-integrated
cross-spectrum, so A is not a linear estimator of the shared coherent
power: on the same bins the canonical configuration returns
A = 0.789 while the band-averaged real coherency — the linear
in-phase coherence measure — returns A = 0.250. The same
statistic-level inflation is visible inside the corpus on Paper 3's
raw-SPP analysis, which reports both statistics on identical pair-days:
normalised coherence amplitude 0.182 against phase-alignment 1.056,
a ~5.8× spread on 61.8 million pairs. Estimator conditioning
contributes the next factor: under the Papers-1–2 settings on the same
MGEX station-days (single full-day Welch segment, no common-mode
removal, no flat-line rejection) the fitted amplitude falls to
A = 0.466, and the flat-line rejection alone moves
A = 0.436 → 0.789 — held-constant clocks constitute 11.5% of
COD and 18.2% of GRG station-days and inject near-random pair phases.
Per-product ordering inside MGEX confirms the remaining conditioning:
on identical canonical settings GRG returns A = 0.462 against
COD 0.789. A labelled transfer calibration (synthetic
red-noise pairs, estimator calibration only) inverts the published
amplitudes to underlying band coherences of ρ ≈ 0.30 (MGEX) and
ρ ≈ 0.05 (IGS finals) under each family's own spectral window —
a product-level difference in the shared in-phase budget — not yet modelled
from product construction, and not in contradiction with the measured
structure. The fitted offset shows the
same bookkeeping: all three product families return negative C₀, and the
deeper MGEX asymptote is the zero-sum signature of its per-epoch median
datum — toggling the common-mode subtraction on identical pair-days
moves C₀ from −0.015 to −0.066, the same distant-pair anticorrelation
produced by the conditioned datum kernel (Paper 1, §4.6). The
cross-product comparison is therefore carried by the signed,
distance-ordered in-phase decay and its scale ordering, not by amplitude
equality, and the ~7× headline ratio is a property of the statistic's
saturation plus product and estimator conditioning.

### 4.6 Null Tests

Null tests were run using the regenerated timestamp-valid MGEX pair table.
All four null controls (temporal shuffle, spatial shuffle, phase randomisation,
and solar-rotation reassignment) collapse cleanly to negative R² under the
primary parameters (R² ≤ −0.005) and remain near zero under the robust
500-km cutoff (R² ≤ 0.024). Eliminating the network-intersection gap-compression
artifact removed the short-baseline solar-rotation artifact that previously
appeared in the legacy archive, confirming that the observed spatial covariance
requires genuine spatial, temporal, and phase ordering.

| Null | R² (primary) | Passes? | R² (robust) | Passes? |
| --- | --- | --- | --- | --- |
| Temporal shuffle | −0.008 | Yes | 0.024 | Yes |
| Spatial shuffle | −0.005 | Yes | 0.003 | Yes |
| Phase randomisation | −0.023 | Yes | −0.022 | Yes |
| Solar-rotation reassignment | −0.007 | Yes | −0.001 | Yes |

All four null controls pass cleanly under both the primary and robust analyses,
confirming that the observed spatial covariance requires genuine spatial and
temporal phase ordering.

## 5. Discussion

The combined MGEX receiver-clock product shows a distance-dependent structure
with $\lambda = 1925$ km (R² = 0.731 across 1,817,513 pair-days on 466
provenance-verified days under timestamp-valid fixed-UTC-lattice Welch
estimation, up from 1,862 km / R² = 0.699 in the pre-fix compressed-time archive).
The estimate remains within 1,899–2,071 km
when the minimum baseline is raised from 50 to 2,000 km with zero boundary
pinning, while the binned-fit R² improves from 0.73 to 0.90. It persists on
quiet days (1,764 km, R² = 0.734) and after distance matching (1,986 km), passes
4/4 primary and 4/4 robust null controls, and survives the two computed mundane channels rather
than only label-permutation nulls: the forward-modelled shared
satellite-error kernel is flat through the signal band and decays an order of
magnitude more slowly than the measured profile; conditioning the same
channel on the product's own ephemerides and satellite-clock content decays
no faster than $\lambda = 6{,}650$ km (~3.5× the measured scale; Paper 1);
and the weather-organized
partitions return the opposite of the atmospheric signature — cross-hemisphere
pairs, which share no synoptic weather, carry the cleanest decay (2,178 km, R² = 0.854), and
same-latitude-band pairs beyond 8,000 km return negative coherence (−0.137) where a
zonal atmospheric kernel requires positive coherence. The ±123 km formal fit
uncertainty treats 1.82 million pair-days as independent; cluster-robust
resampling of whole epochs yields ±80 km under day-block bootstrap, ±106 km
under leave-one-month-out jackknife, and ±200 km under month-block bootstrap,
so the within-product statistical precision is about ±6–10%. The dominant scale uncertainties are
systematic rather than statistical: single-window realisations are
epoch-dependent at the ~30–40% level, and the matched-day cross-center
comparison contributes ~±600 km. A timestamp-valid factorial decomposition on identical
station-days (§4.5b) shows that the estimator axes — high-coverage vs
all-station common-mode median, no common mode, and full-day 288-slot resolution —
move the fitted scale by less than 4% (1,904–1,981 km), so the residual offset to the IGS-final family
(3,330–4,549 km, Papers 1–2) resides in the multi-constellation clock-product datum rather than
in the correlation estimator — quantitatively accounted for by the multi-GNSS regional ISB and visibility-footprint high-pass transfer calibration on the real 418-station geometry ($\lambda_{\rm true} = 4{,}146\text{ km} \to 3{,}666\text{ km}$ under single-constellation global datum vs $1{,}755\text{–}2{,}119\text{ km}$ under four-constellation regional ISB datum projection plus bounded 8-hour phase alignment) — and the same band-ordered profile (longest
scale in the lowest resolved sub-band) is recovered in both product
families. The amplitude is conditioned the same way and more strongly:
the fitted A is a bounded, saturating phase-direction index (§4.5b) whose ~7× offset from the IGS-final family decomposes into a ~3×
statistic nonlinearity, the documented estimator axes, and a
product-level difference in the shared in-phase budget — the linear
coherence measured on identical pair-days is A = 0.250, and the
deeper negative MGEX asymptote is the signature of its own zero-sum
datum, not a sign discrepancy. The result is nonetheless a useful
cross-product corroboration of a correlation scale in the thousands-of-
kilometres range, not a direct measurement-equivalence claim with the earlier
GPS PPP products.

The directional anisotropy results separate cleanly into the short/medium-longitude signal regime and the long-baseline diurnal-inversion regime under the endpoint-swap-invariant midpoint-chord orientation. Within $\Delta\text{lon} < 30^\circ$ ($N = 443{,}222$ pair-days), the primary distance-matched EW$-$NS contrast is $+0.0834$ (station-clustered 95% CI $[-0.0515, +0.2462]$, $p = 0.132$), preserved identically at $+0.0830$ under same-hemisphere $|\Delta\text{lat}| < 10^\circ$ climate-band cell matching and corroborated by the boundary-free continuous axial $q$ slope ($+0.0433$ distance-demeaned, implied EW$-$NS $+0.0867$, $p = 0.146$; $+0.1560$ raw, $p < 0.002$). Descriptive bin means remain east–west dominated ($+0.486$ vs $+0.102$ at $0\text{–}15^\circ$; $+0.270$ vs $-0.023$ at $15\text{–}30^\circ$; pooled $0\text{–}30^\circ$ contrast $+0.268$, ratio $5.25\times$; 500–1,000 km stratum ratio $1.53\times$), though individual strata vary ($200\text{–}500$ km: $-0.181$; $1{,}000\text{–}1{,}500$ km: $-0.019$). When an unconstrained monotone exponential is fitted across all baselines out to 13,000 km, the 699,920 pair-days at $60\text{–}120^\circ$ longitude separation (where diurnal anti-phase drives EW phase alignment to $-0.126$ and no single local cardinal direction exists on a sphere) collapse the full-range fitted $\lambda_{\rm EW}/\lambda_{\rm NS}$ ratio to $1.05$ (station-clustered $p = 0.628$). Inside $\Delta\text{lon} < 30^\circ$, fitting EW and NS jointly with a shared physical amplitude and long-distance floor ($A, C_0$ at $\ge 500$ km) recovers a consistent east–west scale excess across all eight cutoff, range, and weighting specifications ($\lambda_{\rm EW} = 2{,}416 \pm 526$ km vs $\lambda_{\rm NS} = 1{,}879 \pm 317$ km, ratio $1.29$, joint $R^2 = 0.70$, range $1.21\text{–}1.37$; station-clustered bootstrap median $1.30$, 95% CI $[0.77, 3.25]$, $p = 0.198$).

The orbital-velocity analysis directly confirms the predicted negative coupling once the monthly $\lambda_{\rm EW}/\lambda_{\rm NS}$ estimator applies the identical $\Delta\text{lon} < 30^\circ$ shared-$(A, C_0)$ constraint and DOY-3 perihelion epoch. While monthly isotropic $\lambda$ shows no speed modulation ($r = -0.124$, $p = 0.647$), the pre-specified monthly $\lambda_{\rm EW}/\lambda_{\rm NS}$ ratio correlates negatively with CMB-projected orbital velocity at $r = -0.623$ ($p = 0.010$, Bonferroni $p = 0.020$, $p_{n_{\rm eff}} = 0.012$, AR(1) surrogate $p = 0.011$, block-bootstrap $p = 0.033$, LOO $r \in [-0.733, -0.573]$) and with scalar orbital speed at $r = -0.533$ ($p = 0.033$, Bonferroni $p = 0.067$, AR(1) $p = 0.060$, LOO $r \in [-0.709, -0.464]$). Under symmetric midpoint-chord orientation,
the model-free PA-difference statistic corroborates this negative coupling at substantially higher precision: inside the clean $\Delta\text{lon} < 30^\circ$
signal regime, the cell-matched monthly EW$-$NS contrast is positive in 15/16 months
and correlates at $r = -0.881$ ($p = 6.6 \times 10^{-6}$, $p_{n_{\rm eff}} = 0.0041$,
matched AR(1) surrogate $p = 5.0 \times 10^{-5}$, block-bootstrap $p = 0.00070$, circular-shift $p = 0.0625$ floor,
LOO $r \in [-0.924, -0.862]$) with velocity projected onto the CMB dipole and
$r = -0.806$ ($p = 0.00016$, AR(1) $p = 0.0066$, block-bootstrap $p = 0.0070$) with scalar orbital speed. Across
all baselines, raw PA difference gives $r = -0.779$ ($p = 0.00038$, $p_{n_{\rm eff}} = 0.020$, AR(1) $p = 0.0043$)
with speed and $r = -0.764$ ($p = 0.00057$, $p_{n_{\rm eff}} = 0.025$, AR(1) $p = 0.0047$,
shift $p = 0.0625$) with velocity projection, rising to $r = -0.859$ ($p = 2.0 \times 10^{-5}$, AR(1) $p = 0.0010$) with speed and $r = -0.848$ ($p = 3.3 \times 10^{-5}$,
AR(1) $p = 0.0013$) with velocity projection under all-baseline cell matching, and $r = -0.825$ ($p = 8.3 \times 10^{-5}$,
AR(1) $p = 0.0010$) for the boundary-free all-baseline continuous $q$ slope (whereas the
unadjusted $\Delta\text{lon} < 30^\circ$ continuous $q$ slope is positive in 16/16 months
but modulates weakly at $r = -0.385$, $p = 0.14$). Both the longitude-matched exponential ratio and the model-free contrast channels reproduce the exact negative correlation sign established in the preceding 25-year CODE, multi-center IGS, and raw RINEX SPP analyses.

The annual-direction analysis keeps January 2025 through April 2026 as separate
months. Its direct CMB-projection correlation is r = −0.729, consistent with
the weighted all-baseline orbital result (r = −0.764, p = 0.00057). The full-sky
scan has a nominal 45° maximum at RA = 180°, Dec = −10° (r = −0.748), 12.3° from
the CMB dipole (and 27.8° at 60° sector width, RA = 190°, Dec = +10°, r = −0.820). Earth’s orbital velocity remains in the ecliptic plane, so dot-product
regression identifies only an axis’s in-plane projection; directions separated
substantially in three dimensions can give nearly identical annual predictors.
Here the CMB and nominal-best projected predictors correlate at r = 0.974, and
74 of 703 grid directions equal or exceed the direct-CMB |r|. The 30°
three-dimensional rule is thus not an identifiable criterion for this design.
The permutation result (plus-one p = 0.015 at 45°, p = 0.005 at 60° over 200 complete-grid shuffles)
supports directional annual structure, while the direct CMB projection is only
one non-unique member of that structure. It does not identify the CMB frame.
The 60° sensitivity result and daily analysis
are corroborative diagnostics, not independent confirmations. The 16-month
series further limits precision; a preregistered multi-year analysis should
lock the PA-difference definition and report an identifiable ecliptic-plane
direction or add non-coplanar velocity information before claiming a unique
sky-frame axis.

The satellite-clock analogue does not recover an exponential structure.
GLONASS, BeiDou, and Galileo have negative fitted R² values, while GPS has
R² = +0.13 with boundary convergence. That result is consistent with the
single-reference-time architecture of the combined MGEX solution and limits
what this product can say about satellite-clock effects; it is not evidence
against a physical effect in independently estimated satellite clocks.

The central limitation is structural: CODE MGEX supplies one combined
multi-GNSS receiver-clock solution, so the constellations cannot be separated
in this analysis. The present study therefore contributes product-type and
epoch diversity, rather than per-constellation independence. Longer, separately
processed multi-GNSS or raw-observation analyses are needed to turn the
corroborative orbital result into a prospective test and to evaluate sky-frame
localization.

## 6. Conclusions

This product-type independence stress test uses the CODE COD0MGXFIN combined
multi-GNSS receiver-clock product from 2025-01-01 to 2026-05-01 across 466
provenance-verified days under timestamp-valid fixed-UTC-lattice Welch
estimation (zero cross-gap windows, strict 300 s cadence thinning). Its principal
result is a distance-dependent correlation scale of $\lambda = 1925$
km (R² = 0.731; formal within-fit σ = ±123 km, day-block σ = ±80 km,
month-jackknife σ = ±106 km, month-block σ = ±200 km), stable at 1,899–2,071 km
across baseline cutoffs with zero boundary pinning and present on quiet
geomagnetic days (1,764 km, R² = 0.734), with epoch- and product-level scale systematics of ~30–40%
reported alongside the statistical error. All four null controls (temporal shuffle,
spatial shuffle, phase randomisation, and solar-rotation reassignment) pass
cleanly under both the primary (R² ≤ −0.005) and robust (R² ≤ 0.024) analyses.
This is cross-product corroboration of a spatial structure at
the thousands-of-kilometres scale reported in the earlier TEP-GNSS papers,
while remaining subject to the different metric and combined-clock product
construction. The apparent numeric compression relative to single-constellation GPS PPP ($3{,}210\text{–}4{,}201$ km) is quantitatively calibrated by a forward filter-transfer experiment on the real 418-station MGEX geometry: an injected $\lambda_{\rm true} = R_T(M_\oplus) = 4{,}146$ km spatial field maps to $3{,}666$ km under single-constellation global datum subtraction and to $1{,}755\text{–}2{,}119$ km ($A = 0.78\text{–}0.80$, $C_0 = -0.053$ to $-0.072$) under four-constellation regional ISB datum high-pass projection and bounded 8-hour phase alignment, reconciling both product families on a single physical Earth-scale coherence radius.

In the directional and orbital channels, using endpoint-swap-invariant midpoint-chord baseline orientation and separating the short/medium-longitude signal regime ($\Delta\text{lon} < 30^\circ$, $N = 443{,}222$ pair-days) from the long-baseline diurnal-inversion regime ($60\text{–}120^\circ$, $N = 699{,}920$ pair-days) isolates the clean local spatial and temporal structure: within $\Delta\text{lon} < 30^\circ$, the distance-matched EW$-$NS contrast is $+0.0834$ (station-clustered $p = 0.132$), preserved at $+0.0830$ under climate-band cell matching ($p = 0.306$) and $+0.0867$ implied by the distance-demeaned continuous axial $q$ slope ($p = 0.146$; descriptive pooled $0\text{–}30^\circ$ $+0.331$ vs $+0.063$, ratio $5.25\times$; 500–1,000 km ratio $1.53\times$), and a joint shared-$(A, C_0)$ two-sector exponential fit ($\ge 500$ km) yields $\lambda_{\rm EW}/\lambda_{\rm NS} = 1.29$ ($2{,}416$ vs $1{,}879$ km, joint $R^2 = 0.70$, range $1.21\text{–}1.37$ across eight specifications; station-clustered median $1.30$, $p = 0.198$), whereas unconstrained 50–13,000 km full-range sector fits remain degraded by opposite-hemisphere diurnal anti-phase ($1.05$, clustered $p = 0.628$). Across 16 chronological months, the pre-specified monthly $\lambda_{\rm EW}/\lambda_{\rm NS}$ ratio evaluated under the $\Delta\text{lon} < 30^\circ$ shared-$(A, C_0)$ specification recovers the predicted negative orbital-velocity coupling ($r = -0.623$, $p = 0.010$, Bonferroni $p = 0.020$, $p_{n_{\rm eff}} = 0.012$, AR(1) $p = 0.011$ vs CMB-projected velocity; $r = -0.533$, $p = 0.033$ vs orbital speed), while the model-free PA-difference statistic corroborates this negative coupling at higher precision: inside $\Delta\text{lon} < 30^\circ$, the cell-matched EW$-$NS contrast is positive in 15/16 months and correlates with CMB-projected orbital velocity at $r = -0.881$ ($p = 6.6 \times 10^{-6}$, $p_{n_{\rm eff}} = 0.0041$, AR(1) surrogate $p = 5.0 \times 10^{-5}$, block-bootstrap $p = 0.00070$, circular-shift $p = 0.0625$ floor; $r = -0.806$, $p = 0.00016$ vs speed), reinforced by all-baseline PA difference ($r = -0.779$ speed, $-0.764$ projection, AR(1) $p \le 0.0047$), all-baseline cell-matched ($r = -0.859$ speed, $-0.848$ projection, AR(1) $p \le 0.0013$), uniform-tracking ($r = -0.724$ speed, $-0.719$ projection), all-baseline continuous $q$ ($r = -0.825$, AR(1) $p = 0.0010$), and three-hemisphere controls ($r = -0.50, -0.87, -0.67$ speed; $-0.61, -0.80, -0.61$ projection; $\Delta\phi = -32^\circ \pm 30^\circ$).

The CMB-labelled orbital template is correlated with the exploratory statistic: the direct
monthly CMB projection has r = −0.729, while the weighted all-baseline PA-difference test
has r = −0.764 (p = 0.00057) and the short-longitude cell-matched channel reaches r = −0.881. The grid’s nominal 45° RA = 180°, Dec = −10° maximum
is 12.3° from the CMB dipole (27.8° at 60° sector width, r = −0.820). Because orbital velocity constrains only an
axis’s ecliptic-plane projection, the grid cannot
uniquely localize a three-dimensional sky direction; its within-grid
permutation statistic (plus-one p = 0.015 at 45°, p = 0.005 at 60° from 200 shuffles) measures annual
directional structure; it does not detect a CMB rest frame. The satellite-clock analysis is limited by the combined
product’s shared reference time and does not recover an exponential signal; the
MGEX product therefore cannot test the satellite-clock channel at all, and a
per-constellation solution with independently estimated satellite clocks would
be required for that test. The
next decisive test is a preregistered chronological analysis over multiple
annual cycles, reporting an identifiable plane-projected direction or using
non-coplanar velocity information.

## 7. Data and Code Availability

All data are publicly available from NASA CDDIS
([cddis.nasa.gov](https://cddis.nasa.gov)) and the IGS
([igs.org](https://igs.org)) under their standard open-data
policies. The analysis uses the MGEX combined multi-GNSS receiver-clock product
COD0MGXFIN (CODE), with WUM (Wuhan) and GRG (CNES) MGEX clock products as
day-level fallbacks, downloaded via authenticated HTTPS. No proprietary or
restricted data are used, and no raw RINEX observation files are required.

Analysis code and pipeline outputs are available at
[github.com/matthewsmawfield/TEP-GNSS-MGEX](https://github.com/matthewsmawfield/TEP-GNSS-MGEX).

## 8. References

### 8.1 TEP Series

- Smawfield, M. L. (2025). *Temporal Equivalence Principle: Dynamic Time & Emergent Light Speed* (Jakarta). DOI: 10.5281/zenodo.16921911.

- Smawfield, M. L. (2025). *Global Time Echoes: Distance-Structured Correlations in GNSS Clocks* (Paper 1, TEP-GNSS). DOI: 10.5281/zenodo.17127229.

- Smawfield, M. L. (2025). *Global Time Echoes: 25-Year Analysis of CODE Precise Clock Products* (Paper 2, TEP-GNSS-II). DOI: 10.5281/zenodo.17517141.

- Smawfield, M. L. (2025). *Global Time Echoes: Raw RINEX Consistency Test*. Preprint (Kathmandu). Zenodo. DOI: [10.5281/zenodo.17860166](https://doi.org/10.5281/zenodo.17860166) (Paper 3)

- Smawfield, M. L. (2026). *TEP-PPP: Operational Time Echoes — Phase-Resolved Spatial Clock Priors for GNSS Outage Bridging*. Preprint (Pune). Zenodo. DOI: [10.5281/zenodo.23704945](https://doi.org/10.5281/zenodo.23704945) (Paper 33, TEP-PPP).

### 8.2 GNSS Data and Products

- Montenbruck, O., Steigenberger, P., & Hauschild, A. 2014, *GPS Solutions*, 18, 49, "Multi-signal GNSS data from the IGS MGEX experiment — status and outlook".

- International GNSS Service (IGS). MGEX Multi-GNSS Experiment. [https://igs.org/mgex/](https://igs.org/mgex/).

- NASA CDDIS. Crustal Dynamics Data Information System. [https://cddis.nasa.gov](https://cddis.nasa.gov).

- Center for Orbit Determination in Europe (CODE). MGEX combined products. [https://www.aiub.unibe.ch](https://www.aiub.unibe.ch).

### 8.3 Cosmology and CMB

- Planck Collaboration, Aghanim, N., Akrami, Y., et al. 2020, *A&A*, 641, A6, "Planck 2018 results. VI. Cosmological parameters", doi:10.1051/0004-6361/201833910.

### 8.4 Methodological References

- Welch, P. D. 1967, "The use of fast Fourier transform for the estimation of power spectra: a method based on time averaging over short, modified periodograms", *IEEE Trans. Audio Electroacoust.*, AU-15, 70–73.

Smawfield, M. L. 2026. Temporal Equivalence Principle series, Papers 0–33. Zenodo preprints and associated repositories.

## 9. Reproducibility Statement

This manuscript is accompanied by a complete, open-source reproduction pipeline
available at
[github.com/matthewsmawfield/TEP-GNSS-MGEX](https://github.com/matthewsmawfield/TEP-GNSS-MGEX).
All figures, tables, and statistical values reported in this paper can be
regenerated from publicly available data using the code and instructions
provided in the repository.

**Data:** The analysis uses only publicly distributed MGEX combined
multi-GNSS receiver-clock products (CODE COD0MGXFIN), with WUM and GRG
products as day-level fallbacks. Data were downloaded from NASA CDDIS
([cddis.nasa.gov](https://cddis.nasa.gov)) and the IGS
([igs.org](https://igs.org)) via standard authenticated HTTPS
endpoints. No proprietary, restricted, or raw RINEX observation files are
required.

**Software:** The pipeline is written in Python (NumPy, SciPy)
and standard geodetic libraries. All dependencies are listed in
`requirements.txt` in the repository root. No commercial or
closed-source software is required.

**Execution:** After installing dependencies and configuring access to the
authenticated CDDIS endpoints, running `python scripts/run_all.py`
from the repository root reproduces the analysis chain: data download,
station-pair differencing, phase-coherent stacking, isotropic and anisotropic
correlation fitting, orbital-velocity projection, estimator and multi-GNSS
ISB/datum filter-transfer calibration, and figure generation. Run
`python scripts/generate_figures.py` after an analysis-only rerun;
then run `cd site && npm run build` to build the manuscript site.
Execution time depends on hardware, cached downloads, and data availability.

**Verification:** All derived output files in `results/outputs/`
are regenerated by the pipeline from raw data, permitting direct
verification of reproduced results.

**Environment:** The pipeline has been tested on macOS 14 and
Ubuntu 22.04 with Python 3.11. All dependencies are listed in
`requirements.txt` for reproducible installation.

---

*This document was automatically generated from the TEP-GNSS-MGEX research site. For the interactive version with figures and enhanced formatting, visit: https://mlsmawfield.com/tep/gnss-mgex/*

*Source code and data available at: https://github.com/matthewsmawfield/TEP-GNSS-MGEX*
