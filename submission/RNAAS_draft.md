# TESS Recovery of Seven Gaia DR4 Transiting Giant-Planet Candidates Not Previously Identified by TESS

**Shikhar Sehgal**¹

¹ University of Chicago, Chicago, IL, USA

*Research Note of the AAS. Keywords: Exoplanets (498); Transit photometry (1709); Hot Jupiters (753).*

## Introduction
Gaia DR4 (Gaia Collaboration et al. 2026) published 1,309 transiting-planet candidates found in Gaia photometry (TROIs). Gaia samples each star sparsely, so independent recovery in dense time series is the natural next step. We searched TESS (Ricker et al. 2015) for the 414 TROIs not matched to a known system, and report seven giant-planet candidates that TESS detects clearly but that are not TESS Objects of Interest (TOIs), community TOIs (CTOIs) or known planets.

## Method
We matched TROIs to TIC v8.2 (Stassun et al. 2019) within 4″ and searched the 285 with Tmag < 13.5. SPOC, TESS-SPOC and QLP light curves from MAST were binned to 30 min, detrended with a biweight filter (wotan; Hippke et al. 2019), and searched with box least squares (Kovács et al. 2002) within ±0.4% of the Gaia period, its double, half, triple and third. 125 were detected at SNR > 8 and 52 passed odd/even and secondary-eclipse tests. For the strongest 22 we inspected phase folds and per-transit depths, and measured per-pixel fractional depths and difference-image centroids in TESScut cutouts; a blend shows a larger fractional depth in a pixel holding another star.

We cross-matched against ExoFOP TOIs and CTOIs (queried per target in December 2026), the NASA Exoplanet Archive, VSX, Gaia DR3 and DR4 eclipsing binaries, the TESS EB catalog (Prša et al. 2022), DIAmante (Montalto et al. 2020), Olmschenk et al. (2021), RAVEN (Lafarga et al. 2026) and SIMBAD.

Survivors faced four false-positive checks: (1) Gaia DR4 radial-velocity scatter relative to per-epoch errors, compared with the semi-amplitude of a 0.1 M☉ companion; (2) out-of-transit ellipsoidal, beaming and reflection terms; (3) a batman (Kreidberg 2015) transit fit, comparing the implied stellar density with the TIC value and flagging grazing geometry; (4) TRICERATOPS (Giacalone et al. 2021) using all TIC stars within 10 pixels, and again with resolved neighbours beyond 2.5″ removed, since Gaia's own photometry and our pixel test place the signal on the target. Final ephemerides come from trapezoid fits to all TESS data (3–7 yr baselines).

## Results
Ten candidates passed vetting; the four checks removed three, leaving the seven in Table 1 and Figure 1. They have radii of 10–16 R⊕ and periods of 1.74–8.14 d. Each has 18–104 TESS transits with consistent odd and even depths and no secondary eclipse (<3σ). Difference-image centroids are within about one TESS pixel of the target, and no pixel containing another catalogued star shows a larger fractional depth. TESS depths are 0.63–0.94 times the Gaia depths, consistent with extra dilution in TESS's larger pixels. Projecting each TESS ephemeris back 250–1,306 orbits lands within 0.4 h of Gaia's reference transit time, so both missions see the same transits. None is in the Gaia DR4 eclipsing-binary table, and the DR4 classifier labels all seven as exoplanet transits.

Gaia-informed false-positive probabilities (FPPs) are 0.01–0.11 for six candidates. TIC 339045240 has 0.38, and its Gaia RVs are too imprecise to rule out a stellar companion; it is the weakest. For six of the seven, the Gaia RV scatter excludes a companion of ≳0.1 M☉, and for four the phase curve does too.

Notes on individual targets: TIC 106734003 (P = 8.14 d) has the lowest FPP (0.01); it shows a 310 ± 35 ppm out-of-transit modulation at the orbital period, too large for planetary reflection and probably due to spots or systematics. TIC 210523180 orbits a hot star (Teff ≈ 7950 K). TIC 445282089's host is evolved (R* ≈ 2.3 R☉). Gaia resolves a G = 18.3 star 1.3″ from TIC 67326516, 6.4 mag fainter and too faint to cause the transit.

Rejected: TIC 41203815 is a blend; TIC 86898565 is already in RAVEN; ten more have Rp ≳ 1.6 R_J. TIC 365662265 shows Gaia RV scatter twice its errors (K ≈ 25 km s⁻¹), TIC 323979120 is grazing with Rp ≈ 1.9 R_J and FPP 0.94, and TIC 263494778 implies a stellar density five times below the TIC value.

## Caveats
None meets the usual validation bar (FPP < 1.5% with high-resolution imaging), so all remain candidates. Radii rely on TIC stellar radii (≈10% uncertainty). TIC 462737661 shows a 2.6σ odd/even difference and TIC 343804430 a 2.9σ feature at phase 0.5, both below rejection thresholds. Radial velocities are needed to distinguish planets from brown dwarfs and very-low-mass stars of similar size; all hosts have Tmag 11.5–13.1, within reach of 2–4 m class spectrographs.

## Data and code
All data are public: Gaia DR4 at the Gaia archive and TESS data at MAST. Code, per-target vetting plots and check outputs are archived at Zenodo, doi:10.5281/zenodo.24857282 (https://github.com/shikharsehgal1/tess-gaia-dr4-candidates).

## Acknowledgements
This paper includes data collected by the TESS mission, funded by the NASA Explorer Program, and data from the ESA mission Gaia, processed by the Gaia DPAC. The analysis code was written with Claude Code (Anthropic), an AI assistant, under the author's direction; the author checked the results and takes responsibility for the content.

*Software:* astropy, astroquery, lightkurve, wotan, batman, TRICERATOPS, numpy, pandas, matplotlib.

## References
- Gaia Collaboration, Brown, A. G. A., Vallenari, A., et al. 2026, Gaia Data Release 4. Content and Properties, arXiv:2612.06191
- Giacalone, S., Dressing, C. D., Jensen, E. L. N., et al. 2021, AJ, 161, 24
- Hippke, M., David, T. J., Mulders, G. D., & Heller, R. 2019, AJ, 158, 143
- Kovács, G., Zucker, S., & Mazeh, T. 2002, A&A, 391, 369
- Kreidberg, L. 2015, PASP, 127, 1161
- Lafarga, M., et al. 2026, arXiv:2603.22597
- Montalto, M., Borsato, L., Granata, V., et al. 2020, MNRAS, 498, 1726
- Olmschenk, G., Silva, S. I., Rau, G., et al. 2021, AJ, 161, 273
- Prša, A., Kochoska, A., Conroy, K. E., et al. 2022, ApJS, 258, 16
- Ricker, G. R., Winn, J. N., Vanderspek, R., et al. 2015, JATIS, 1, 014003
- Stassun, K. G., Oelkers, R. J., Paegert, M., et al. 2019, AJ, 158, 138

**Table 1.** TESS parameters of the seven candidates. P, T0, depth and T14 are from trapezoid fits to all TESS data; Rp uses the TIC v8.2 stellar radius. Teff, R* and Tmag are from TIC v8.2.

| TIC | Gaia DR4 TROI | P (d) | T0 (BJD_TDB − 2450000) | Depth (ppm) | T14 (h) | Rp (R⊕) | Teff (K) | R* (R☉) | Tmag |
|---|---|---|---|---|---|---|---|---|---|
| 343804430 | Gaia-TROI-01236 | 1.7428743 ± 0.0000010 | 10121.59560 ± 0.00051 | 11713 ± 177 | 3.16 ± 0.05 | 16.0 ± 1.6 | 6327 | 1.35 | 12.51 |
| 462737661 | Gaia-TROI-01091 | 2.899963 ± 0.000011 | 9751.1531 ± 0.0016 | 9186 ± 445 | 3.44 ± 0.16 | 14.1 ± 1.5 | 5991 | 1.35 | 12.56 |
| 67326516 | Gaia-TROI-01252 | 3.1569398 ± 0.0000035 | 10043.2131 ± 0.0011 | 4103 ± 110 | 4.21 ± 0.10 | 11.9 ± 1.2 | 6595 | 1.71 | 11.49 |
| 339045240 | Gaia-TROI-01072 | 3.437034 ± 0.000011 | 9770.6266 ± 0.0021 | 8910 ± 489 | 3.49 ± 0.19 | 15.0 ± 1.6 | 6036 | 1.46 | 13.08 |
| 445282089 | Gaia-TROI-00847 | 4.156949 ± 0.000011 | 9891.6602 ± 0.0021 | 3768 ± 136 | 5.88 ± 0.19 | 15.1 ± 1.5 | 6281 | 2.26 | 11.88 |
| 210523180 | Gaia-TROI-01239 | 4.2738338 ± 0.0000047 | 11077.0873 ± 0.0013 | 4548 ± 163 | 3.22 ± 0.10 | 11.9 ± 1.2 | 7952 | 1.62 | 12.44 |
| 106734003 | Gaia-TROI-01147 | 8.143438 ± 0.000010 | 10025.8392 ± 0.0013 | 5993 ± 155 | 4.81 ± 0.12 | 9.9 ± 1.0 | 5968 | 1.17 | 12.47 |

## Figure 1
`figure1.pdf` / `figure1.png`

**Figure 1.** Phase-folded TESS light curves of the seven candidates, ordered by period. Grey: 30-min TESS data after detrending with transits masked. Black: binned data (15 min for TIC 343804430 and TIC 67326516, 30 min otherwise). Red: trapezoid fit. Panel titles give period, radius and the number of TESS transits N.
