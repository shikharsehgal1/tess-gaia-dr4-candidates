# VSX submissions (AAVSO Variable Star Index)

Submit at https://www.aavso.org/vsx/ → "Submit a new variable" (needs a free AAVSO account, under your own name).
Data: public TESS full-frame images (TESScut) and QLP / TESS-SPOC light curves from MAST.

---

## 1. Gaia DR3 5541659309756263168 = TIC 182469270 (eclipsing binary; NOT a new discovery)

**Verification update (12/03):** Gaia DR4 already lists this star in `gaiadr4.vari_eclipsing_binary`, with frequency 0.1658398 /d, i.e. P = 6.02992 d, which matches ours. It is not yet in VSX as of the 2026-10-19 VSX snapshot.

What remains new:
- The correction that the TESS EB catalogue (Prša+2022) assigns this signal to the wrong star, TIC 182469311.
- The TESS eclipse parameters.

You may still submit it to VSX, crediting Gaia DR4 as the discovery source, but don't claim discovery.

| Field | Value |
|---|---|
| Name | Gaia DR3 5541659309756263168 (alias TIC 182469270, 2MASS J08151789-3600162) |
| RA, Dec (J2000) | 08 15 17.89, −36 00 16.2 (123.824532, −36.004485) |
| Type | EA |
| Period | 6.029910 ± 0.000002 d (two near-equal eclipses per orbit; half-period 3.0149548 d) |
| Epoch (min I) | BJD_TDB 2459977.44467 ± 0.00014 |
| Range | 12.78 − 13.00 (TESS T band; eclipse depth 18.6 %, ≈0.22 mag) |
| Eclipse duration | 3.17 h (≈2.2 % of the orbit) |
| Star | Teff ≈ 7380 K (A/F type), G = 13.11, Gaia DR3 parallax 0.62 mas (≈1.6 kpc), RUWE 0.96 |

**Remarks to paste:**
> Eclipsing binary found in TESS QLP full-frame light curves (sectors 7, 8, 34, 35, 61, 62, 88, 89; 2019–2025). The two eclipses per orbit have the same depth (17.5 % and 18.1 %), so the orbital period is 2 × 3.0149548 d. Difference images from TESScut cutouts of sectors 35, 61 and 88 put the eclipse signal on this star.
>
> The TESS EB catalogue (Prša et al. 2022, ApJS 258, 16) lists this signal under the nearby M dwarf TIC 182469311 (SCR J0815−3600, about 45″ away, P = 6.029861 d). The pixel data show that the M dwarf is not the eclipsing star.
>
> The only star within 3″ is Gaia DR3 5541659314056098176 (G = 18.2). It is too faint to produce an 18 % eclipse.

Also send a short note to the TESS EB catalogue team (Prša et al.) about the host attribution for TIC 182469311.

---


## 2. TIC 281650488 = Gaia DR3 5337519552887996032 (candidate eclipsing binary, weaker evidence)

**Status (verified 12/03):** not in Gaia DR4 EB table; DR4 classifier gives only 9 % for an eclipsing binary; not in VSX snapshot 2026-10-19

| Field | Value |
|---|---|
| Name | Gaia DR3 5337519552887996032 (alias TIC 281650488, 2MASS J11215895-6024050) |
| RA, Dec (J2000) | 11 21 58.94, −60 24 05.0 (170.495591, −60.401357) |
| Type | EA: (the colon marks it as uncertain) |
| Period | 16.4296 d (or twice this if the alternate eclipses are a secondary of equal depth) |
| Epoch | BTJD 1574.190 = BJD_TDB 2458574.190 |
| Range | Not directly measured: the eclipse is seen only blended in TESS (≈1.6 ‰ in this star's pixel). Its depth on this star is estimated at about 15 % from the flux share. |

**Remarks to paste:**
> Eight eclipses are seen in TESS full-frame data from 2019 to 2025, with combined SNR 21. The signal is diluted in the aperture of the bright pair HD 306367 / TIC 281650466, about 11″ away.
>
> In TESScut cutouts, this star's pixel has twice the fractional depth of the pair's pixel (1642 ± 130 ppm vs ≈800 ± 115 ppm). This holds in every sector where the two stars fall in different pixels, so the eclipsing star is this one.

This one is weaker than #1. Submitting it is optional: it would help most with ground-based photometry from a small telescope or survey data such as ASAS-SN or ATLAS.
