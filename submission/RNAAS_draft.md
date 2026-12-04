# TESS Recovery of Ten Gaia DR4 Transiting Giant-Planet Candidates Not Previously Identified by TESS

*Draft Research Note of the AAS, under 1000 words. Fill in author names and affiliations, and acknowledge AI assistance per AAS policy.*

## Abstract-style opening
Gaia DR4 published 1,309 transit candidates from Gaia photometry (TROIs). We searched TESS photometry of the 414 that are not matched to a known system or rejected, at Gaia's period and its simple multiples and fractions.

Ten of them are not TESS Objects of Interest (TOIs) or community TOIs (CTOIs) and are not known planets. TESS recovers each with high significance, the transits are consistent with a planet, and the signal sits on the target star.

Their TESS-derived radii are 10–19 R⊕. Their periods are 1.74–8.14 d.

Projecting each TESS ephemeris back 250–1,306 orbits lands within 0.43 h of Gaia's own reference transit time. This shows that TESS and Gaia see the same transits, not just the same period.

## Method
- **Matching to TESS stars.** We matched the Gaia DR4 TROIs to the TESS Input Catalog (TIC v8.2) by position (within 4″). 397 have Tmag < 14.4, and 285 with Tmag < 13.5 were searched.
- **Light curves.** We used SPOC 2-min, TESS-SPOC and QLP light curves from MAST, binned to 30 min. We detrended them with a biweight filter (wotan) and searched them with box least squares within ±0.4 % of P_Gaia, 2P, P/2, 3P and P/3.
- **Detection count.** 125 of the 285 are detected at SNR > 8, and 52 also pass simple odd/even and secondary-eclipse tests.
- **Vetting.** For the strongest 22 we inspected phase folds and odd/even and secondary-eclipse depths. We also checked that individual transit depths are consistent and that no single transit dominates.
- **Pixel localization.** We made TESScut 11 × 11 cutouts of 1–5 sectors per target. For each pixel we measured the fractional transit depth and the flux-weighted centroid of the difference image. A blend shows up as a larger fractional depth in a pixel holding a different star.
- **Catalog checks.** We cross-matched against ExoFOP TOIs and CTOIs (queried per target in December 2026), the NASA Exoplanet Archive, VSX, Gaia DR3 eclipsing binaries, the TESS EB catalog (Prša et al. 2022), DIAmante (Montalto et al. 2020), Olmschenk et al. (2021), the RAVEN TESS-SPOC catalog (Lafarga et al. 2026, arXiv:2603.22597; all published tables) and SIMBAD. We also checked the Gaia DR4 variability tables: none of the ten is in the DR4 eclipsing-binary table, and all are classified EP (exoplanet transit).
- **Final fits.** Ephemerides come from a trapezoid fit to all TESS data, which span 3–7 yr.

## Results
Table 1 lists the 10 candidates: TIC ID, Gaia DR4 TROI ID, P, T0 (BJD_TDB), depth, T14 and Rp. The source file is `params_planet_YYYYMMDD_001.txt`.

Each candidate has 10–97 TESS transits and matching odd and even depths. No secondary eclipse is detected, with |depth_sec| < 3σ. The difference-image centroid is within about 1 TESS pixel (21″) of the target, and no pixel containing another catalogued star shows a significantly larger fractional depth.

The TESS and Gaia depths agree to within about 40 % (TESS/Gaia ratio 0.63–1.33). The Gaia depth comes from sub-arcsecond photometry, which independently limits where the signal can come from.

Notes on individual candidates:
- **TIC 323979120:** the host is a known δ Scuti/γ Dor pulsator (VSX).
- **TIC 210523180:** the host is hot (Teff ≈ 7950 K).
- **TIC 445282089:** the host is evolved (R* ≈ 2.3 R☉), and a Tmag 13.3 neighbour lies about 1 pixel away. That neighbour shows no significant excess depth.

Rejected: of the 22 vetted, TIC 41203815 (Gaia-TROI-00948) is a blend. Its fractional depth is 3–8 times larger 1–2 pixels from the target, and its centroid is offset 13–35″. TIC 86898565 (Gaia-TROI-01033) passes all tests but is excluded because RAVEN already lists it (at 2P) in its NSFP > 0.9 sample. Ten others are larger than about 1.6 R_J (TESS depth with the TIC stellar radius) and are probably low-mass stars rather than planets.

## Caveats
- The radii depend on TIC stellar radii, which have about 10 % uncertainties.
- The measured T14 values agree within ±10 % with the expected central-transit durations for the TIC stellar parameters. The exception is TIC 210523180 and TIC 323979120, whose transits are shorter, which fits a non-central transit.
- Three tests come close to failing:
  - TIC 263494778 and TIC 462737661 have odd/even depth differences of 2.8σ and 2.6σ.
  - TIC 343804430 has a 2.9σ feature at phase 0.5.
  These are below the rejection thresholds but deserve attention in follow-up.
- TIC 323979120's TESS depth gives Rp ≈ 1.8 R_J, compared with 1.5 R_J from the Gaia depth. A stellar companion is more likely for it than for the rest.
- Radial-velocity follow-up is needed to tell planets apart from brown dwarfs and low-mass stars, which can be the same size.

## Data and code
All data are public: Gaia DR4 at the Gaia archive, and TESS data at MAST.
Code: (link the repository / Claudestronomy post).

## Table 1
(paste the rows from tierA_candidates_full.csv: tic, gaia_candidate_id, P, P_err, T0_BJD, T0_err, depth_ppm, T14_h, rp_re)
