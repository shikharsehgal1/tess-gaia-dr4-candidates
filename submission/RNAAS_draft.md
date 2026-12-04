# TESS Recovery of Seven Gaia DR4 Transiting Giant-Planet Candidates Not Previously Identified by TESS

*Draft Research Note of the AAS, under 1000 words. Fill in author names and affiliations, and acknowledge AI assistance per AAS policy.*

## Abstract-style opening
Gaia DR4 published 1,309 transit candidates from Gaia photometry (TROIs). We searched TESS photometry of the 414 that are not matched to a known system or rejected, at Gaia's period and its simple multiples and fractions.

Ten TESS recoveries are not TESS Objects of Interest (TOIs), community TOIs (CTOIs) or known planets, and pass light-curve and pixel-level vetting. Four further false-positive checks (Gaia DR4 radial-velocity scatter, phase-curve ellipsoidal limits, transit-shape stellar density and TRICERATOPS) remove three of them, leaving **seven candidates**.

Their TESS-derived radii are 10–16 R⊕ and their periods 1.74–8.14 d. Projecting each TESS ephemeris back 250–1,306 orbits lands within 0.4 h of Gaia's own reference transit time, so TESS and Gaia see the same transits, not just the same period.

## Method
- **Matching to TESS stars.** We matched the Gaia DR4 TROIs to the TESS Input Catalog (TIC v8.2) by position (within 4″). 397 have Tmag < 14.4, and 285 with Tmag < 13.5 were searched.
- **Light curves.** We used SPOC 2-min, TESS-SPOC and QLP light curves from MAST, binned to 30 min. We detrended them with a biweight filter (wotan) and searched with box least squares within ±0.4 % of P_Gaia, 2P, P/2, 3P and P/3.
- **Detection count.** 125 of the 285 are detected at SNR > 8, and 52 also pass simple odd/even and secondary-eclipse tests.
- **Vetting.** For the strongest 22 we inspected phase folds, odd/even and secondary-eclipse depths, and per-transit depth consistency.
- **Pixel localization.** TESScut 11 × 11 cutouts of 1–5 sectors per target: per-pixel fractional transit depth and difference-image centroids. A blend shows up as a larger fractional depth in a pixel holding a different star.
- **Catalog checks.** ExoFOP TOIs and CTOIs (queried per target, December 2026), the NASA Exoplanet Archive, VSX, Gaia DR3 eclipsing binaries, the TESS EB catalog (Prša et al. 2022), DIAmante (Montalto et al. 2020), Olmschenk et al. (2021), the RAVEN TESS-SPOC catalog (Lafarga et al. 2026, arXiv:2603.22597; all published tables) and SIMBAD. None of the candidates is in the Gaia DR4 eclipsing-binary table; all are classified EP (exoplanet transit) by the DR4 variability classifier.
- **False-positive checks.**
  1. *Gaia DR4 RV scatter:* excess RV scatter over per-epoch errors compared with the K of a 0.1 M☉ companion.
  2. *Phase curve:* ellipsoidal, beaming and reflection terms fit out of transit.
  3. *Transit shape:* batman fit; stellar density from a/R* compared with the TIC density; grazing geometry flagged.
  4. *TRICERATOPS* (Giacalone et al. 2021), with all TIC stars within 10 pixels, and again with resolved neighbours beyond 2.5″ removed, since Gaia's own photometry and our pixel test place the signal on target.
- **Final fits.** Ephemerides come from a trapezoid fit to all TESS data (3–7 yr baselines).

## Results
Table 1 lists the 7 candidates: TIC ID, Gaia DR4 TROI ID, P, T0 (BJD_TDB), depth, T14 and Rp.

Each has 18–104 TESS transits, matching odd and even depths and no secondary eclipse (|depth_sec| < 3σ). The difference-image centroid is within about one TESS pixel of the target, and no pixel containing another catalogued star shows a significantly larger fractional depth. TESS depths are 0.63–0.94 times the Gaia depths, as expected from residual dilution in the larger TESS pixels.

All seven pass the four false-positive checks. Gaia-informed TRICERATOPS FPPs are 0.01–0.11 for six; TIC 339045240 has 0.38 (its Gaia RV data are not constraining) and is the weakest. For six of the seven, the Gaia RV scatter excludes a companion of ≳0.1 M☉, and for four the phase curve does too.

Notes:
- **TIC 106734003** (P = 8.14 d, 0.83 R_J): lowest FPP (0.01). A 310 ± 35 ppm out-of-transit modulation at the orbital period is too large for planetary reflection and is probably starspots or systematics.
- **TIC 210523180:** hot host (Teff ≈ 7950 K).
- **TIC 445282089:** evolved host (R* ≈ 2.3 R☉); a Tmag 13.3 neighbour about one pixel away shows no excess depth.
- **TIC 67326516:** Gaia resolves a G = 18.3 star 1.3″ away, 6.4 mag fainter than the target and too faint to cause the transit.

Rejected:
- In vetting: TIC 41203815 (blend; fractional depth 3–8× larger 1–2 pixels off target). TIC 86898565 passes but is already in RAVEN. Ten others have Rp ≳ 1.6 R_J.
- In the false-positive checks:
  - TIC 365662265: Gaia RV scatter 2× the errors (9σ excess, K ≈ 25 km s⁻¹): a stellar companion.
  - TIC 323979120: grazing V-shaped transit, Rp ≈ 1.9 R_J, FPP 0.94; δ Scuti host.
  - TIC 263494778: transit stellar density 5× lower than the TIC value (3.6σ), mild RV excess.

## Caveats
- None reaches the usual statistical-validation bar (FPP < 1.5 % plus high-resolution imaging); these are candidates.
- Radii depend on TIC stellar radii (≈10 % uncertainties).
- TIC 462737661 has an odd/even depth difference of 2.6σ, and TIC 343804430 a 2.9σ feature at phase 0.5. Both are below rejection thresholds.
- Radial-velocity follow-up is needed to separate planets from brown dwarfs and very-low-mass stars, which can be the same size.

## Data and code
All data are public: Gaia DR4 at the Gaia archive, and TESS data at MAST.
Code: (link the repository / Claudestronomy post).

## Table 1
(paste the rows from tierA_candidates_full.csv: tic, gaia_candidate_id, P, P_err, T0_BJD, T0_err, depth_ppm, T14_h, rp_re)
