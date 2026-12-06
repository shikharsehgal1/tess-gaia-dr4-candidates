# How to submit (in order)

All of this has to be done by you under your own name and accounts. Nothing has been submitted anywhere.

## A. Eclipsing binaries (quick and needs no paper)
1. **Main item:** email the TESS EB catalogue team (Prša et al. 2022) about the host correction. Their P = 6.029861 d binary listed on TIC 182469311 is really on TIC 182469270, as the TESScut pixel images show. Gaia DR4 independently lists TIC 182469270 as an eclipsing binary with P = 6.02992 d.
2. **Optional, VSX:** make an AAVSO account at https://www.aavso.org. You can add TIC 182469270, crediting Gaia DR4 as the discovery source; it is not your discovery.
3. **Optional, VSX:** submit TIC 281650488 (`VSX_submissions.md` #2). It is uncatalogued but the evidence is weaker, so it is marked EA:. Search VSX by coordinates first, since my VSX check used a copy from 2026-10-19.

## B. 7 Gaia DR4 / TESS planet candidates (10 before the false-positive checks; see `../checks/CHECKS.md`) → paper, then ExoFOP CTOIs
ExoFOP has accepted new CTOIs only from published work since 19 Aug 2026, and RNAAS notes count.
1. Finish `RNAAS_draft.md`. Add yourself as author, add Table 1 from `tierA_candidates_full.csv`, and add one figure, for example a grid of the phase folds in `TIC*.png`. Submit it at https://journals.aas.org/research-notes/. It is short, free and quick (editor-moderated, not peer reviewed).
2. Make an ExoFOP account at https://exofop.ipac.caltech.edu/account.php. Then file the "Published Candidate Upload Request" on ExoFOP.
3. In `params_planet_YYYYMMDD_001.txt`, change three things:
   - Rename the file to today's date, e.g. `params_planet_20261215_001.txt`.
   - Replace `YYYYMMDD_USERNAME` in the tag column with the date and your ExoFOP username.
   - Replace `PAPER_URL_REQUIRED` with the RNAAS URL.
4. Upload it via ExoFOP → Upload → bulk planet parameters. Use "verify" first.
5. Upload `TIC<id>.png` and `pixel/TIC<id>.png` for each of the 7 targets in the upload file, with the same tag. Ignore the other pixel plots and `dropped/`.
6. Before uploading, recheck that none has become a TOI in the meantime. TESS keeps releasing.

## C. Claudestronomy / Codexstronomy
Post the method, code (`~/astro/*.py`) and results:
- The Gaia DR4 TROI × TESS recoveries.
- The eclipsing-binary host correction.
- The null result from 2,355 nearby M dwarfs.

## Files
- `params_planet_YYYYMMDD_001.txt`: ExoFOP CTOI bulk-upload file (pipe-delimited, 46 columns).
- `tierA_candidates_full.csv`: full parameter table.
- `TIC*.png`: TESS phase folds (top-left raw, then fold, odd/even, secondary, per-transit depths).
- `pixel/TIC*.png`: TESScut difference images and per-pixel fractional depth. The white star is the target and red circles are TIC neighbours.
- `VSX_submissions.md`: the two eclipsing binaries.
- `RNAAS_draft.md`: the note.
- `dropped_after_checks.csv`: the 3 candidates removed by the false-positive checks.
