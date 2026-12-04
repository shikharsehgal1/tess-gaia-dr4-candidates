# Four false-positive checks on the 10 Gaia DR4 / TESS candidates

Run 2026-12-03/04. Scripts and per-target outputs are in this folder.

| Target | P (d) | Rp (RJ, fit) | 1. Gaia DR4 RV scatter | 2. Phase curve (ellipsoidal) | 3. Transit shape / density | 4. TRICERATOPS FPP raw / Gaia-informed | Overall |
|---|---|---|---|---|---|---|---|
| TIC 106734003 | 8.143 | 0.83 | PASS: excludes >~0.1 Msun companion | not constraining | PASS: shape consistent with host star | 0.14 / 0.01 | **KEEP** |
| TIC 365662265 | 5.637 | 0.85 | FAIL: RV excess (stellar companion likely) | not constraining | PASS: shape consistent with host star | 0.33 / 0.03 | **DROP: Gaia RV excess** |
| TIC 67326516 | 3.157 | 1.07 | PASS: excludes >~0.1 Msun companion | PASS: excludes 0.1 Msun | PASS: shape consistent with host star | 0.01 / 0.03 | **KEEP** |
| TIC 263494778 | 4.187 | 1.37 | WARN: mild RV excess | not constraining | FLAG: density mismatch >3σ | 0.90 / 0.16 | **DROP: mild Gaia RV excess; transit density mismatch; FPP 0.16** |
| TIC 210523180 | 4.274 | 1.10 | PASS: excludes >~0.1 Msun companion | PASS: excludes 0.1 Msun | PASS: shape consistent with host star | 0.29 / 0.05 | **KEEP** |
| TIC 339045240 | 3.437 | 1.32 | PASS-weak: RV not constraining | not constraining | PASS: shape consistent with host star | 0.31 / 0.38 | **KEEP (caution): FPP 0.38** |
| TIC 462737661 | 2.900 | 1.23 | PASS: excludes >~0.1 Msun companion | not constraining | PASS: shape consistent with host star | 0.13 / 0.10 | **KEEP** |
| TIC 343804430 | 1.743 | 1.36 | PASS: excludes >~0.1 Msun companion | PASS: excludes 0.1 Msun | PASS: shape consistent with host star | 0.13 / 0.09 | **KEEP** |
| TIC 323979120 | 2.125 | 1.90 | PASS-weak: RV not constraining | PASS: excludes 0.1 Msun | FLAG: grazing geometry (b+k>1), V-shaped; EB more likely | 1.00 / 0.94 | **DROP: grazing/V-shaped, large Rp; FPP 0.94; Rp>1.8 RJ** |
| TIC 445282089 | 4.157 | 1.39 | PASS: excludes >~0.1 Msun companion | PASS: excludes 0.1 Msun | PASS: shape consistent with host star | 0.12 / 0.11 | **KEEP** |

## What each check does
1. **Gaia DR4 RV scatter** (`gaia_rv.py`). Gaia DR4 publishes per-star RV scatter statistics (`vari_rad_vel_statistics` / epoch RV summary). A stellar companion on a few-day orbit gives K of tens of km/s, inflating the scatter well above the per-epoch errors. We compare the excess scatter with the K expected for 1 MJ, 13 MJ and 0.1 Msun companions.
2. **Phase curve** (`phasecurve.py`). Fit ellipsoidal (cos 4πφ), beaming (sin 2πφ) and reflection (cos 2πφ) terms to out-of-transit TESS data, with red-noise inflated errors. A 0.1 Msun companion gives a predictable ellipsoidal amplitude; "PASS" means the 2σ upper limit is below it.
3. **Transit shape** (`transitfit.py`). batman fit for Rp/R*, a/R*, b. The implied stellar density is compared with the TIC density, and grazing (b + Rp/R* > 1) V-shaped transits are flagged.
4. **TRICERATOPS** (`fpp.py`, v1.1.0, Giacalone et al. 2021). False-positive probability from all TIC stars within 10 TESS pixels. The "Gaia-informed" run removes resolved neighbours more than 2.5″ away, which is justified because Gaia DR4 detects the transit in its own ~0.1″-resolution photometry of the target and the TESScut per-pixel tests put the signal on target. Unresolved bound and background scenarios are still modelled.

## Decision rule
- DROP: Gaia RV fails, ellipsoidal flagged, grazing transit, FPP > 0.5, or two or more warnings.
- Warning: mild RV excess, density mismatch > 3σ, Rp > 1.8 RJ, FPP 0.15–0.5.

## Caveats
- FPP < 1.5% with high-resolution imaging is the usual statistical-validation bar. None of these meets it, so all remain *candidates*.
- TIC 106734003 shows a 310 ± 35 ppm out-of-transit modulation at the orbital period — far too large for planetary reflection; most likely spots or systematics. Worth a note.
- TIC 67326516: Gaia flags a G = 18.3 star 1.3″ away (RUWE 9.7). It is 6.4 mag fainter than the target (G = 11.9), so it supplies about 0.3% of the light and could not produce the 4,100 ppm transit even if it were fully eclipsed.
- The Gaia-informed FPP assumes the signal is on target, as both Gaia and the TESScut test indicate.
