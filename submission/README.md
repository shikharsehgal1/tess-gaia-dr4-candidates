# How to submit (in order)

All of this has to be done by you under your own name and accounts. Nothing has been submitted anywhere.

## A. Eclipsing binary → VSX (quick and needs no paper)
1. Make an AAVSO account at https://www.aavso.org.
2. VSX → "Submit new variable". Copy the fields from `VSX_submissions.md` #1 (Gaia DR3 5541659309756263168 / TIC 182469270).
3. Optionally submit #2 (TIC 281650488) as well. Its evidence is weaker, and it is marked EA:.
4. Optionally email the TESS EB catalogue team (Prša et al. 2022) about the host correction for TIC 182469311.

## B. 11 Gaia DR4 / TESS planet candidates → paper, then ExoFOP CTOIs
ExoFOP has accepted new CTOIs only from published work since 19 Aug 2026, and RNAAS notes count.
1. Finish `RNAAS_draft.md`. Add yourself as author, add Table 1 from `tierA_candidates_full.csv`, and add one figure, for example a grid of the phase folds in `TIC*.png`. Submit it at https://journals.aas.org/research-notes/. It is short, peer reviewed and quick.
2. Make an ExoFOP account at https://exofop.ipac.caltech.edu/account.php. Then file the "Published Candidate Upload Request" on ExoFOP.
3. In `params_planet_YYYYMMDD_001.txt`, change three things:
   - Rename the file to today's date, e.g. `params_planet_20261215_001.txt`.
   - Replace `YYYYMMDD_USERNAME` in the tag column with the date and your ExoFOP username.
   - Replace `PAPER_URL_REQUIRED` with the RNAAS URL.
4. Upload it via ExoFOP → Upload → bulk planet parameters. Use "verify" first.
5. Upload the plots in `TIC*.png` and `pixel/` to each target with the same tag.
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
