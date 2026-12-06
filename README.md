# 12/03 9pm final finds to send:

1. **7 TESS-confirmed giant-planet candidates from Gaia DR4. This is the main result.** (Updated 12/05: refit after fixing transit-masked detrending and switching QLP to raw SAP flux; FPPs rerun.)
   - Send as a Research Note (RNAAS) first, then as CTOIs on ExoFOP.
   - Files: `submission/params_planet_YYYYMMDD_001.txt` and `submission/RNAAS_draft.md`.
   - Strong (FPP 0.02–0.07): TIC 106734003, 67326516, 343804430, 210523180. Weaker (FPP ≈ 0.4): 339045240, 445282089, 462737661.
   - **Verified:**
     - None is a TOI, CTOI or known planet, live on ExoFOP and the NASA archive as of 12/03.
     - None is in the RAVEN 2026 tables, and none is in the Gaia DR4 eclipsing-binary table.
     - The dimming is on the target in TESScut pixel tests.
     - TESS transit times project back to Gaia's to within 0.15 of a transit duration over 251–1,306 orbits.
     - All pass Gaia DR4 RV scatter, phase-curve, transit-shape and TRICERATOPS checks. See `checks/CHECKS.md`.
   - They are still *candidates*: none reaches the statistical-validation bar (FPP < 1.5% plus high-resolution imaging).
2. **TESS EB catalogue correction.** Prša+2022 assigns the P = 6.0299 d eclipsing binary to TIC 182469311, a 25 pc M dwarf, but the source is TIC 182469270. Send to the catalogue team.
   - The binary itself is already in Gaia DR4's eclipsing-binary table, so it isn't a new discovery.
3. **Candidate eclipsing binary TIC 281650488, P = 16.4296 d (optional, VSX).** Not in VSX (snapshot 2026-10-19) and not in Gaia DR4's eclipsing-binary table.

**Dropped after verification:**
- TIC 365662265: Gaia RV scatter shows a ~25 km/s wobble, so a stellar companion.
- TIC 323979120: grazing V-shaped transit, 1.9 R_J, FPP 0.94.
- TIC 263494778: transit-derived stellar density 5× off, plus mild RV excess.
- TIC 86898565: already in RAVEN's candidate list.
- TIC 41203815: blend from a neighbouring star.
- TIC 107768284: only one usable sector.

Steps: see `submission/README.md`.

---

# TESS × Gaia DR4 search: new planet candidates and eclipsing binaries

Built with Claude Code for the Claudestronomy / Codexstronomy program. Uses only public data: TESS from MAST, Gaia DR3/DR4, and catalogs on VizieR/SIMBAD.

## Results
1. **7 TESS-confirmed giant-planet candidates from Gaia DR4** (10 before the false-positive checks in `checks/`).
   - Gaia DR4 transit candidates (TROIs) recovered in TESS. None is a TOI, CTOI or known planet as of 2026-12-03.
   - Each has 10–97 TESS transits, matching odd and even depths, no secondary eclipse, and dimming centred on the target in TESScut per-pixel tests.
   - Radii are 10–18 R⊕ and periods 1.74–8.14 d.
   - See `submission/`.
2. **Eclipsing binary Gaia DR3 5541659309756263168 = TIC 182469270, already in Gaia DR4; what's new is the TESS EB catalogue host correction.**
   - EA type, P = 6.029910 d, 18.6 % deep.
   - The TESS EB catalog (Prša+2022) assigns it to the nearby 25 pc M dwarf TIC 182469311, but pixel data show that star isn't the source.
3. **Candidate eclipsing binary, TIC 281650488.**
   - P = 16.4296 d.
   - It is the source of a false-positive transit signal on the bright pair HD 306367 / TIC 281650466.
4. **Null result.** A BLS search of 2,355 nearby M dwarfs (2-min data) and about 4,300 full-frame stars found no new surviving planet candidates. It recovered LHS 3844 b, LTT 1445A b and TOI-700 b, and it identified several TOIs as blends from neighbouring stars.

## Pipeline
- **Planet search:**
  - `search.py`: BLS on 2-min data.
  - `search_ffi.py`: BLS on full-frame data.
  - `triage*.py`: filters the search output into candidate lists.
- **Gaia DR4 cross-match:**
  - `gaia_fetch.py`: downloads the Gaia DR4 candidate tables.
  - `gaia_tic2.py`: cross-matches them to TESS stars (TIC).
  - `gaia_tess.py`: TESS recovery at Gaia's period.
  - `xm_gaia.py`: catalog checks.
- **Vetting:**
  - `vet.py`, `vet_ffi.py`, `batchvet2.py`: fold, odd/even, secondary and per-transit plots.
  - `known.py`: flags TOI/CTOI neighbours and known variables.
- **Pixel tests:**
  - `pixfrac.py`: TESScut per-pixel fractional depth and difference-image centroids.
  - `pixvet.py`: SPOC target-pixel-file difference images.
- **False-positive checks** (`checks/`): `gaia_rv.py`, `phasecurve.py`, `transitfit.py`, `fpp.py` (TRICERATOPS), `summary.py`, `make_report.py`.
- **Ephemerides:**
  - `fitephem.py`: trapezoid fits giving P, T0, depth and T14 with uncertainties.

Requires Python 3.12 with numpy, pandas, astropy, astroquery, wotan, lightkurve and matplotlib.
