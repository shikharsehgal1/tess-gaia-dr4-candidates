# TESS × Gaia DR4 search: new planet candidates and eclipsing binaries

Built with Claude Code for the Claudestronomy / Codexstronomy program. Uses only public data: TESS from MAST, Gaia DR3/DR4, and catalogs on VizieR/SIMBAD.

## Results
1. **11 TESS-confirmed giant-planet candidates from Gaia DR4.**
   - Gaia DR4 transit candidates (TROIs) recovered in TESS. None is a TOI, CTOI or known planet as of 2026-12-03.
   - Each has 10–97 TESS transits, matching odd and even depths, no secondary eclipse, and dimming centred on the target in TESScut per-pixel tests.
   - Radii are 10–19 R⊕ and periods 1.74–8.14 d.
   - See `submission/`.
2. **New eclipsing binary, Gaia DR3 5541659309756263168 = TIC 182469270.**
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
- **Ephemerides:**
  - `fitephem.py`: trapezoid fits giving P, T0, depth and T14 with uncertainties.

Requires Python 3.12 with numpy, pandas, astropy, astroquery, wotan, lightkurve and matplotlib.
