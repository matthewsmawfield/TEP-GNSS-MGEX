# Global Time Echoes: MGEX Multi-GNSS Clock Replication, 2025–2026

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.20572726.svg)](https://doi.org/10.5281/zenodo.20572726)
[![License: CC BY 4.0](https://img.shields.io/badge/License-CC%20BY%204.0-lightgrey.svg)](https://creativecommons.org/licenses/by/4.0/)
![Global Time Echoes: MGEX Multi-GNSS Clock Replication, 2025–2026](site/public/image.webp)

**Author:** Matthew Lukin Smawfield  
**Version:** v0.6 (Suva)  
**First published:** 7 June 2026 · **Last updated:** 15 December 2026
**Status:** Preprint  
**DOI:** [10.5281/zenodo.20572726](https://doi.org/10.5281/zenodo.20572726)  
**Website:** [https://mlsmawfield.com/tep/gnss-mgex/](https://mlsmawfield.com/tep/gnss-mgex/)  
**Paper Series:** TEP Series · Group B (II. Global Time Echoes: GNSS Atomic Clock Networks) · Paper 14 (`B14`)

## Abstract

<!-- Generated from site/components/1_abstract.html; update the manuscript source, then run tools/sync_current_corpus_readmes.py. -->

The Temporal Equivalence Principle (TEP) predicts correlated phase-coherent disturbances in GNSS timekeeping with a spatial correlation length of order thousands of kilometres, an east–west anisotropy, coupling to Earth orbital velocity, and an annual-phase direction near Earth's aphelion velocity tangent. The directed CMB-apex template is anti-phase rather than detected as a rest frame. Papers 1 and 2 examined these signatures in GPS precise point-positioning products from three analysis centres spanning 2000–2025; Paper 3 used raw RINEX single-point positioning.

This paper is a product-type independence stress test using the public CODE COD0MGXFIN combined multi-GNSS receiver-clock solution distributed by NASA CDDIS from 2025-01-01 to 2026-05-01. Receiver-clock offsets for 418 globally distributed stations are read directly from daily 5-minute CLK files.

The combined solution provides no per-constellation independence, but supplies a distinct product family and a largely held-out 2025–2026 epoch.

The isotropic correlation length is $\lambda = 1925$ km (R² = 0.731; 1.82 million pair-day observations across all 466 provenance-verified days under timestamp-valid fixed-UTC-lattice contiguous-segment Welch estimation with zero cross-gap windows and strict 300 s cadence thinning; rising to R² = 0.86–0.90 for baselines above 500 km) with a formal within-fit error of ±123 km and cluster-robust statistical uncertainties obtained by resampling whole epochs (day-block bootstrap ±80 km; leave-one-month-out jackknife ±106 km; month-block bootstrap over 17 calendar months ±200 km), confirming bounded thousands-of-kilometres clock coherence in an independent multi-constellation product family and a held-out 2025–2026 epoch. The numeric scale is epoch- and product-conditioned at the ~30–40% level: a deterministic forward filter-transfer calibration on the real 418-station MGEX geometry confirms that an underlying Earth-scale spatial field ($\lambda_{\rm true} = R_T(M_\oplus) = 4{,}146$ km) maps to $\hat\lambda = 3{,}666$ km under single-constellation global zero-sum datum subtraction (matching Papers 1–2) and compresses to $\hat\lambda = 1{,}755\text{–}2{,}119$ km ($A = 0.78\text{–}0.80$, $C_0 = -0.053$ to $-0.072$, bracketing the observed $1{,}925 \pm 123$ km, $A = 0.834$, $C_0 = -0.070$) under four-constellation regional Inter-System Bias (ISB) datum high-pass filtering and bounded 8-hour phase-alignment estimation, while a controlled timestamp-valid factorial decomposition on identical station-days (67 days, 277,078 pair-days) confirms negligible sensitivity to common-mode reference choice (1,977 km high-coverage median vs 1,976 km all-available median vs 1,981 km no common mode) and full-day unbroken resolution (1,904–1,914 km), while all 9 GRG fallback days agree between 300 s thinning (2,568 km, R² = 0.619) and native 30 s true-frequency analysis (2,413 km, R² = 0.609). The pooled scale is stable at 1,899–2,071 km across minimum-baseline cutoffs of 50–2,000 km (with zero boundary pinning) and persists on geomagnetically quiet days ($\lambda = 1764$ km, R² = 0.734; storm-excluded 1,924 km, R² = 0.738). In the short/medium longitude regime where opposite-hemisphere local-solar-time anti-phase is absent ($\Delta\text{lon} < 30^\circ$, 443,222 pair-days), using symmetric midpoint-chord baseline orientation (invariant under endpoint exchange on unified WGS84 geodetic coordinates), direct phase alignment is east–west dominated: the primary distance-matched EW$-$NS contrast is $+0.0834$ (station-clustered 95% CI $[-0.0515, +0.2462]$, $p = 0.132$), preserved identically at $+0.0830$ under same-hemisphere $|\Delta\text{lat}| < 10^\circ$ climate-band cell matching ($p = 0.306$) and corroborated without sector boundaries by the continuous axial zonal-fraction slope ($+0.156$ raw, $p < 0.002$; $+0.0433$ distance-demeaned, implied EW$-$NS $+0.0867$, $p = 0.146$). Descriptive short-longitude bin means give $+0.486$ vs $+0.102$ (ratio $4.75\times$) at $0\text{–}15^\circ$, $+0.270$ vs $-0.023$ at $15\text{–}30^\circ$ (pooled $0\text{–}30^\circ$: $+0.331$ vs $+0.063$, contrast $+0.268$, ratio $5.25\times$), and $+0.635$ vs $+0.414$ (ratio $1.53\times$) in the 500–1,000 km stratum, while intermediate strata vary in sign ($200\text{–}500$ km: $-0.181$; $1{,}000\text{–}1{,}500$ km: $-0.019$). At $60\text{–}120^\circ$ longitude separation (699,920 pair-days, 6,000–12,000 km), diurnal solar-zenith anti-phase drives EW phase alignment strongly negative ($-0.126$), rendering unconstrained full-range exponential scale ratios ($\lambda_{\rm EW}/\lambda_{\rm NS} = 1.05$, station-clustered $p = 0.628$) uninformative. Inside $\Delta\text{lon} < 30^\circ$, where EW baselines are geometrically capped at $3{,}485$ km while NS extends to $13{,}000$ km, a joint shared-$(A, C_0)$ two-sector exponential fit ($\ge 500$ km, $\ge 50$ pairs/bin, $\sqrt{N}$ weights) yields $\lambda_{\rm EW} = 2{,}416 \pm 526$ km versus $\lambda_{\rm NS} = 1{,}879 \pm 317$ km (ratio $1.29$, joint $R² = 0.70$, consistent at $1.21\text{–}1.37$ across all eight cutoff, range, and weighting specifications; station-clustered bootstrap median $1.30$, 95% CI $[0.77, 3.25]$, $p = 0.198$). Applying this same $\Delta\text{lon} < 30^\circ$ shared-$(A, C_0)$ specification to the pre-specified monthly $\lambda_{\rm EW}/\lambda_{\rm NS}$ series across 16 chronological full months (with perihelion anchored at DOY 3) recovers the predicted negative orbital-velocity coupling ($r = -0.623$, $p = 0.010$, Bonferroni $p = 0.020$, $p_{n_{\rm eff}} = 0.012$, AR(1) surrogate $p = 0.011$, block-bootstrap $p = 0.033$ vs CMB-projected orbital velocity; $r = -0.533$, $p = 0.033$, Bonferroni $p = 0.067$ vs orbital speed), while monthly isotropic $\lambda$ remains unmodulated ($r = -0.124$, $p = 0.647$). Corroborating this without exponential fitting, the model-free PA-difference statistic strengthens the negative coupling across the same 16 months: in the clean $\Delta\text{lon} < 30^\circ$ regime, the composition-matched EW$-$NS contrast is positive in 15/16 months and correlates at $r = -0.881$ ($p = 6.6 \times 10^{-6}$; $p_{n_{\rm eff}} = 0.0041$; matched AR(1) surrogate $p = 5.0 \times 10^{-5}$; block-bootstrap $p = 0.00070$; circular-shift $p = 0.0625$ floor; leave-one-month-out $r \in [-0.924, -0.862]$) with the CMB-labelled velocity projection ($r = -0.806$, $p = 0.00016$, AR(1) $p = 0.0066$ with orbital speed), while all-baseline PA difference gives $r = -0.779$ ($p = 0.00038$, AR(1) $p = 0.0043$) with speed and $r = -0.764$ ($p = 0.00057$, $p_{n_{\rm eff}} = 0.025$, AR(1) $p = 0.0047$, shift $p = 0.0625$) with velocity projection, strengthening to $r = -0.859$ ($p = 2.0 \times 10^{-5}$, AR(1) $p = 0.0010$) with speed and $r = -0.848$ ($p = 3.3 \times 10^{-5}$, AR(1) $p = 0.0013$) with projection under all-baseline cell matching and $r = -0.825$ ($p = 8.3 \times 10^{-5}$, AR(1) $p = 0.0010$) for the boundary-free all-baseline continuous $q$ slope. Hemisphere-split checks return the same signed anticorrelation across intra-northern ($r = -0.50$ speed, $-0.61$ projection), intra-southern ($r = -0.87$, $-0.80$), and cross-hemisphere ($r = -0.67$, $-0.61$) pair classes at a common annual phase ($\Delta\phi = -32^\circ \pm 30^\circ$), favouring a global heliocentric driver over hemisphere-local seasonal systematics. The physical hypothesis and negative correlation sign were pre-specified by earlier TEP-GNSS papers, providing direct cross-product corroboration of orbital-velocity coupling in both the longitude-matched exponential-ratio and model-free contrast channels. A 37 × 19 directional grid finds strong within-grid modulation (200-permutation plus-one p = 0.015 at 45°, p = 0.005 at 60°; nominal 45° maximum at RA = 180°, Dec = −10°, 12.3° from the CMB dipole, r = −0.748; 60° maximum at RA = 190°, Dec = +10°, 27.8° from CMB, r = −0.820). Orbital velocity constrains only an axis’s projection onto the orbital plane, and that projection is highly degenerate (the CMB and nominal-maximum projected predictors correlate at r = 0.974, and 74 of 703 grid directions meet or exceed the direct-CMB |r|). The CMB-labelled projection is therefore one member of a broad family of annual templates, not evidence for a CMB rest frame or a unique three-dimensional axis. All four null controls (temporal shuffle, spatial shuffle, phase randomisation, and solar-rotation reassignment) pass cleanly under both the primary (R² ≤ −0.005) and robust (R² ≤ 0.024) analyses once network-intersection gap compression is eliminated. The two leading mundane attribution channels are explicitly modelled and strongly disfavoured by the tested controls rather than assumed absent: a forward-modelled shared satellite-error kernel is flat through the signal band and decays only on the constellation-footprint scale, and the weather-organized partitions contradict the atmospheric signature — cross-hemisphere pairs retain the cleanest decay (λ = 2178 km, R² = 0.854) while same-latitude-band pairs beyond 8,000 km return −0.137 rather than the positive zonal coherence an atmospheric driver requires. A supplementary satellite-clock analysis does not recover the exponential structure, consistent with the shared reference-time architecture of the combined MGEX product: because satellite clocks are not independently estimated in that product, it tests only the receiver-clock channel, and the satellite-clock null is a product limitation rather than a prediction test.

Keywords: Temporal Equivalence Principle, MGEX, multi-GNSS, receiver clock, correlation length, anisotropy, orbital velocity, annual phase, ionosphere, temporal shear, temporal topology

Current manuscript source: [1_abstract.html](site/components/1_abstract.html).

## Overview

This project tests the public CODE `COD0MGXFIN` combined multi-GNSS receiver-clock product over 2025-01-01 to 2026-05-01. It extends Papers 1–3 to a different clock-product family and a largely held-out epoch. The MGEX clock files are a single combined solution per station, so this is not an independent per-constellation analysis.

The isotropic correlation length is λ = 1925 ± 123 km (R² = 0.731; 1.82 million pair-day observations; 418 stations; 466 provenance-verified days), using timestamp-valid fixed-UTC-lattice processing with no cross-gap windows. Day-block, month-block, and leave-one-month-out uncertainties remain consistent with bounded thousands-of-kilometres coherence, and forward filter-transfer calculations explain much of the scale difference from the single-constellation products. The result therefore strengthens the cross-product replication rather than merely preserving a historical point estimate.

The monthly isotropic λ is unmodulated, but orbital coupling is detected in the short-longitude EW/NS scale ratio (r = −0.623, p = 0.010) and, more strongly, in the model-free PA-difference statistic (r = −0.881, p = 6.6 × 10⁻⁶; dependence-aware and block controls remain significant). The direct distance-matched EW−NS contrast is positive but not independently decisive (p = 0.132), and the short-longitude scale-ratio anisotropy is likewise not decisive (p = 0.198). These are distinct estimators: a null isotropic modulation or nonsignificant primary anisotropy does not erase the significant orbital-coupling channels.

The directional grid finds annual modulation, but orbital velocity constrains only a projection onto the orbital plane. The CMB-labelled template is one member of a broad degenerate family, not a CMB-frame detection or a unique three-dimensional axis. This overview therefore retains both the strengthened scale/orbital results and the genuine anisotropy/direction limits.

## Data and methods

- **Product:** CODE `COD0MGXFIN` daily CLK files, with WUM and GRG fallbacks
- **Observable:** combined multi-GNSS receiver-clock offsets (AR records)
- **Sampling:** 5 minutes
- **Analysis:** detrended offsets; magnitude-weighted cross-spectral phase
  alignment over 10–500 µHz; station-pair distance fits and directional tests

| Signature | Test |
| --- | --- |
| Correlation length | Fit $$C(r)=A\exp(-r/\lambda)+C_0$$ across 40 log-distance bins |
| Directional anisotropy | EW/NS sector comparisons and bootstrap controls |
| Orbital coupling | Chronological monthly primary metrics plus PA-difference sensitivity analysis |
| Annual-phase direction | 37 × 19 full-sky template scan with complete-grid permutations and projection-degeneracy audit |
| Environmental and geometry controls | Kp stratification, storm exclusion, and distance matching |

## The TEP Research Program

| Paper | Repository | Title | DOI |
|-------|-----------|-------|-----|
| **Paper 0** | [TEP](https://github.com/matthewsmawfield/TEP) | Temporal Equivalence Principle: Dynamic Time & Emergent Light Speed | [10.5281/zenodo.16921911](https://doi.org/10.5281/zenodo.16921911) |
| **Paper 1** | [TEP-GNSS](https://github.com/matthewsmawfield/TEP-GNSS) | Global Time Echoes: Distance-Structured Correlations in GNSS Clocks | [10.5281/zenodo.17127229](https://doi.org/10.5281/zenodo.17127229) |
| **Paper 2** | [TEP-GNSS-II](https://github.com/matthewsmawfield/TEP-GNSS-II) | Global Time Echoes: 25-Year Temporal Evolution | [10.5281/zenodo.17517141](https://doi.org/10.5281/zenodo.17517141) |
| **Paper 3** | [TEP-GNSS-RINEX](https://github.com/matthewsmawfield/TEP-GNSS-RINEX) | Global Time Echoes: Raw RINEX Validation of Distance-Structured Correlations in GNSS Clocks | [10.5281/zenodo.17860166](https://doi.org/10.5281/zenodo.17860166) |
| **Paper 4** | [TEP-GL](https://github.com/matthewsmawfield/TEP-GL) | Temporal-Spatial Coupling in Gravitational Lensing: A Reinterpretation of Dark Matter Observations | [10.5281/zenodo.17982540](https://doi.org/10.5281/zenodo.17982540) |
| **Paper 5** | [TEP-GTE](https://github.com/matthewsmawfield/TEP-GTE) | Global Time Echoes: Empirical Validation of the Temporal Equivalence Principle | [10.5281/zenodo.18004832](https://doi.org/10.5281/zenodo.18004832) |
| **Paper 6** | [TEP-UCD](https://github.com/matthewsmawfield/TEP-UCD) | Universal Critical Density: Unifying Atomic, Galactic, and Compact Object Scales | [10.5281/zenodo.18064365](https://doi.org/10.5281/zenodo.18064365) |
| **Paper 7** | [TEP-RBH](https://github.com/matthewsmawfield/TEP-RBH) | The Soliton Wake: A Runaway Black Hole as a Gravitational Soliton | [10.5281/zenodo.18059250](https://doi.org/10.5281/zenodo.18059250) |
| **Paper 8** | [TEP-SLR](https://github.com/matthewsmawfield/TEP-SLR) | Global Time Echoes: Optical-Domain Consistency Test via Satellite Laser Ranging | [10.5281/zenodo.18064581](https://doi.org/10.5281/zenodo.18064581) |
| **Paper 9** | [TEP-EXP](https://github.com/matthewsmawfield/TEP-EXP) | What Do Precision Tests of General Relativity Actually Measure? | [10.5281/zenodo.18109760](https://doi.org/10.5281/zenodo.18109760) |
| **Paper 10** | [TEP-COS](https://github.com/matthewsmawfield/TEP-COS) | Suppressed Density Scaling in Globular Cluster Pulsars | [10.5281/zenodo.18165798](https://doi.org/10.5281/zenodo.18165798) |
| **Paper 11** | [TEP-H0](https://github.com/matthewsmawfield/TEP-H0) | The Cepheid Bias: Resolving the Hubble Tension | [10.5281/zenodo.18209702](https://doi.org/10.5281/zenodo.18209702) |
| **Paper 12** | [TEP-JWST](https://github.com/matthewsmawfield/TEP-JWST) | A Unified Resolution to the JWST High-Redshift Anomalies | [10.5281/zenodo.19000827](https://doi.org/10.5281/zenodo.19000827) |
| **Paper 13** | [TEP-WB](https://github.com/matthewsmawfield/TEP-WB) | Temporal Shear Recovery in Gaia DR3 Wide Binaries | [10.5281/zenodo.19102061](https://doi.org/10.5281/zenodo.19102061) |
| **Paper 14** | **TEP-GNSS-MGEX** (This repo) | MGEX Multi-GNSS Clock Replication | [10.5281/zenodo.20572726](https://doi.org/10.5281/zenodo.20572726) |
| **Paper 15** | [TEP-EFA](https://github.com/matthewsmawfield/TEP-EFA) | Temporal Shear in the Earth Flyby Anomaly | [10.5281/zenodo.19454862](https://doi.org/10.5281/zenodo.19454862) |
| **Paper 16** | [TEP-J0437](https://github.com/matthewsmawfield/TEP-J0437) | Synchronization Holonomy in Pulsar Scintillation | [10.5281/zenodo.19454619](https://doi.org/10.5281/zenodo.19454619) |
| **Paper 17** | [TEP-LLR](https://github.com/matthewsmawfield/TEP-LLR) | Lunar Laser Ranging and the Nordtvedt Effect | [10.5281/zenodo.19446028](https://doi.org/10.5281/zenodo.19446028) |
| **Paper 18** | [TEP-HC](https://github.com/matthewsmawfield/TEP-HC) | EFT Mapping and Acoustic Peak Constraints via hi_class | [10.5281/zenodo.20572722](https://doi.org/10.5281/zenodo.20572722) |
| **Paper 19** | [TEP-LENS](https://github.com/matthewsmawfield/TEP-LENS) | Blind-Prediction Residual Test in Multiply-Imaged Supernovae | — |
| **Paper 26** | [TEP-C0](https://github.com/matthewsmawfield/TEP-C0) | A Covariant Alternative to Cosmic Expansion | [10.5281/zenodo.20370143](https://doi.org/10.5281/zenodo.20370143) |
| **Paper 28** | [TEP-BH](https://github.com/matthewsmawfield/TEP-BH) | Black Holes and the Temporal Horizon | [10.5281/zenodo.21677826](https://doi.org/10.5281/zenodo.21677826) |

## Repository Structure

```text
TEP-GNSS-MGEX/
├── data/                    # Raw and processed MGEX clock data (not versioned)
├── logs/                    # Execution logs
├── results/
│   ├── outputs/             # Derived JSON results
│   └── figures/             # Generated figures
├── scripts/
│   ├── steps/               # Sequential analysis pipeline
│   └── utils/               # Shared configuration and utilities
├── site/
│   └── components/          # HTML source of truth for manuscript
└── README.md
```

## Reproduction Pipeline

To reproduce the analysis and generate the manuscript:

1. **Install Dependencies:**
   ```bash
   pip install -r requirements.txt
   npm install --prefix site
   ```

2. **Run Analysis Pipeline:**
   ```bash
   python scripts/run_all.py
   python scripts/generate_figures.py
   ```

3. **Build Manuscript and Site:**
   ```bash
   npm run build --prefix site
   ```

Downloading from CDDIS requires authenticated access. Raw data, processed data, and generated analysis outputs are excluded from version control.

## Citation

```bibtex
@article{smawfield2026tepgnssmgex,
  title={Global Time Echoes: MGEX Multi-GNSS Clock Replication, 2025–2026},
  author={Smawfield, Matthew Lukin},
  journal={Zenodo},
  year={2026},
  doi={10.5281/zenodo.20572726},
  note={Preprint v0.6 (Suva)}
}
```

See `CITATION.cff` and `CITATION.bib`.

## License

Creative Commons Attribution 4.0 International (CC-BY-4.0).

## Open Science Statement

This is an open research preprint repository. Manuscript sources, pipeline code, and derived outputs are provided to support transparent inspection and independent reproduction.

## Contact

Email: matthewsmawfield@gmail.com  
ORCID: [0009-0003-8219-3159](https://orcid.org/0009-0003-8219-3159)
