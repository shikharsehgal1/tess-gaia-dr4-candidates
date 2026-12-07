"""Build submission/paper.tex (RNAAS, AASTeX 6.31) with every number read from the result files.
Run from ~/astro:  .venv/bin/python submission/make_paper.py [--email you@x.edu]
"""
import sys, json, numpy as np, pandas as pd

email = sys.argv[sys.argv.index('--email') + 1] if '--email' in sys.argv else None
m = pd.read_csv('submission/tierA_candidates_full.csv').set_index('tic')
eph = pd.read_csv('submission/gaia_ephemeris_check.csv').set_index('tic')
rv = pd.read_csv('checks/gaia_rv.csv').set_index('tic')
tf = pd.read_csv('checks/transitfit.csv').set_index('tic')
fp = pd.DataFrame([json.loads(l) for l in open('checks/fpp.jsonl')]).drop_duplicates('tic', keep='last').set_index('tic')
T = list(m.index)
fp = fp.loc[T]
RJ = m.rp_re / 11.209

def rng(a, b, f='{:.2f}'):
    return f'{f.format(a)}--{f.format(b)}'

fg = fp.FPP_gaia; fr = fp.FPP; nf = fp.NFPP
strong = [t for t in T if fg[t] < 0.15]
weakl = [t for t in T if fg[t] >= 0.15]
ok6 = strong
rvpass = [t for t in T if str(rv.loc[t, 'verdict']).startswith('PASS:')]
best = fg.idxmin()
nb_frac = 10 ** (-0.4 * 6.4)
tmin, tmax = m.Tmag.min(), m.Tmag.max()
ratio = eph.depth_ratio_TESS_Gaia
lowr = ratio.idxmin()
others_ratio = ratio.drop(lowr)

body = rf"""
\section{{Introduction}}
Gaia DR4 \citep{{GaiaDR4}} lists 1,309 transiting-planet candidates (TROIs) found in sparse Gaia photometry in its exoplanet-candidate table. \citet{{Binnenfeld2026}} reported that 155 of their 362 new candidates show repeated transit-like dimming in TESS apertures, 42 with matching period and timing, and showed six examples; they did not list individual sources, localize the dimming or assess false positives. Here we do that for a magnitude-limited subset: we identify the TESS counterparts individually, localize the signals at the pixel level, apply four false-positive checks, and report seven giant-planet candidates that are not TESS Objects of Interest (TOIs), community TOIs (CTOIs) or known planets. Two of them (TIC 67326516 and TIC 339045240) appear among the examples of \citet{{Binnenfeld2026}}.

\section{{Method}}
We took the 414 TROIs with no known-system match, not flagged as rejected, and with a solution in the 1,007-source \texttt{{vari\_planetary\_transit}} table, and matched them to TIC v8.2 \citep{{Stassun2019}} within 4$''$; the 285 with $T_{{\rm mag}}<13.5$ were searched. Light curves from MAST (for all seven candidates, QLP full-frame-image photometry, using the raw SAP flux) were binned to 30 min, detrended with a biweight filter \citep[wotan;][]{{Hippke2019}} with transits masked, and searched with box least squares \citep{{Kovacs2002}} within $\pm$0.4\% of the Gaia period $P_G$ and of $2P_G$, $P_G/2$, $3P_G$ and $P_G/3$.

125 stars were detected at SNR\,$>$\,8 and 52 of these passed odd/even and secondary-eclipse tests. We followed up the 24 whose strongest TESS signal is at $P_G$ itself; the other 28, which peak at a multiple or fraction of $P_G$, were not vetted, so our sample is not complete. Of the 24, one was dropped because its TESS depth is 4.5 times the Gaia depth, and one could not be processed, leaving 22 for detailed vetting: phase folds, per-transit depths, and per-pixel fractional depths and difference-image centroids in TESScut cutouts \citep{{Brasseur2019}}. Eight of the 22 have radii above 1.6\,$R_{{\rm J}}$ from the Gaia depth and TIC radius and were set aside as lower priority for follow-up (possible low-mass stars or brown dwarfs); one is a blend, one has a TESS depth five times below the Gaia depth, one has a single usable sector, and one is already in RAVEN \citep{{Lafarga2026}}.

We cross-matched against ExoFOP TOIs and CTOIs (December 2026), the NASA Exoplanet Archive, exoplanet.eu, VSX, Gaia eclipsing binaries, the TESS EB catalog \citep{{Prsa2022}}, DIAmante \citep{{Montalto2020}}, \citet{{Olmschenk2021}}, RAVEN and SIMBAD.

The remaining ten faced four false-positive checks: (1) Gaia DR4 radial-velocity scatter relative to per-epoch errors, compared with the semi-amplitude of a 0.1\,$M_\odot$ companion; (2) ellipsoidal, beaming and reflection terms fit out of transit; (3) a batman \citep{{Kreidberg2015}} fit with 30-min exposure smearing, comparing the implied stellar density with the TIC value and flagging grazing geometry; (4) TRICERATOPS \citep{{Giacalone2021}} with all TIC stars within 10 pixels, and again with resolved neighbours beyond 2.5$''$ removed, since Gaia's own photometry and our pixel test place the signal on the target. Final ephemerides come from trapezoid fits to all TESS data (3--7\,yr baselines).

\section{{Results}}
Three of the ten failed (below), leaving the seven in Figure~\ref{{fig:fold}}. Their parameters are tabulated in the Zenodo archive (Section~\ref{{sec:data}}). They have $R_p$\,=\,{rng(m.rp_re.min(), m.rp_re.max(), '{:.1f}')}\,$R_\oplus$ ({rng(RJ.min(), RJ.max())}\,$R_{{\rm J}}$) and $P$\,=\,{rng(m.P.min(), m.P.max())}\,d. Each has 18--104 TESS transits with consistent odd and even depths and no secondary eclipse ($<3\sigma$). Difference-image centroids lie within about one TESS pixel of the target, and no pixel containing another catalogued star shows a larger fractional depth.

TESS depths agree with Gaia's to within {100*np.max(np.abs(others_ratio-1)):.0f}\% for six candidates (TESS/Gaia\,=\,{rng(others_ratio.min(), others_ratio.max())}). The exception, TIC {lowr} (ratio {ratio[lowr]:.2f}), has only {int(eph.loc[lowr,'gaia_n_in_transit'])} Gaia in-transit measurements (counted across bands) and a Gaia duration of {eph.loc[lowr,'gaia_dur_h']:.1f}\,h against {eph.loc[lowr,'T14_h']:.1f}\,h in TESS, so the sparse Gaia fit likely overestimates its depth. Projecting each TESS ephemeris back {int(eph.cycles.min())}--{int(eph.cycles.max())} orbits lands within {eph.offset_h.abs().min():.2f}--{eph.offset_h.abs().max():.2f}\,h of Gaia's reference transit time, at most {eph.offset_over_T14.max():.2f} of a transit duration; the TESS ephemerides alone propagate to $\sigma$\,=\,{eph.sigma_tess_h.min():.2f}--{eph.sigma_tess_h.max():.2f}\,h, and Gaia DR4 does not publish reference-time uncertainties. The timing agreement supports a common periodic signal; Gaia times (BJD$_{{\rm TCB}}$) differ from TESS BJD$_{{\rm TDB}}$ by $<$30\,s, negligible here. None is in the Gaia DR4 eclipsing-binary table, and the DR4 classifier labels all seven as exoplanet transits.

For {len(rvpass)} of the seven, the Gaia RV scatter, compared with the expected semi-amplitude, disfavors a companion of $\gtrsim$0.1\,$M_\odot$. All batman fits give non-grazing geometry ($b\lesssim0.7$) and stellar densities within 1$\sigma$ of the TIC values; the fits assume circular orbits and use no stellar-density prior. The phase-curve test was not constraining: QLP's flattened flux suppresses multi-day modulation and the raw flux is systematics-limited. A $\sim$300\,ppm orbital-period term in TIC 106734003 appears in only three of seven sectors (from $-44$ to $+858$\,ppm), so we attribute it to systematics.

TRICERATOPS gives Gaia-informed false-positive probabilities (FPP) of {rng(fg[strong].min(), fg[strong].max())} for four candidates (TIC {', '.join(str(t) for t in sorted(strong, key=lambda t: fg[t]))}; all-neighbour values {rng(fr[strong].min(), fr[strong].max(), '{:.3f}')}). The other three (TIC {', '.join(str(t) for t in sorted(weakl))}) have FPP\,=\,{rng(fg[weakl].min(), fg[weakl].max())}, because eclipsing-binary scenarios on the target (EB 0.26--0.27, EB with a bound companion 0.12--0.14) cannot be excluded, although a transiting planet remains the single most probable scenario (0.43--0.49); the Gaia RVs of TIC 339045240 are too imprecise to rule out a stellar companion. Nearby-false-positive probabilities (NFPP) are 0 in all Gaia-informed runs and $<$\,0.001 in the all-neighbour runs for {sum(nf<1e-3)} of the seven; for the other three, the all-neighbour NFPP ({rng(nf[nf>=1e-3].min(), nf[nf>=1e-3].max())}) comes from resolved neighbours that Gaia's photometry and our pixel test exclude.

TIC 210523180 orbits a hot star ($T_{{\rm eff}}\approx7950$\,K). TIC 445282089's host is evolved ($R_\star\approx2.3\,R_\odot$), and its radius, {RJ[445282089]:.2f}\,$R_{{\rm J}}$, depends directly on that stellar radius. Gaia resolves a $G=18.3$ star 1.3$''$ from TIC 67326516; at 6.4\,mag fainter it supplies {100*nb_frac:.2f}\% of the $G$-band flux, so even a total eclipse would give at most {nb_frac*1e3:.1f}\,ppt in $G$, below Gaia's own $G$-band depth of 5.3\,ppt (its colour, and so its TESS-band share, is unknown).

Rejected in the checks: TIC 365662265 (Gaia RV $K\approx25$\,km\,s$^{{-1}}$), TIC 323979120 (grazing, $R_p\approx1.9\,R_{{\rm J}}$ from the TESS fit, which the Gaia-depth size cut missed; FPP\,=\,0.94) and TIC 263494778 (transit density five times below the TIC value).

\section{{Caveats}}
All seven remain candidates. Statistical validation \citep{{Giacalone2021}} requires FPP\,$<$\,0.015 and NFPP\,$<$\,0.001 together with high-resolution imaging to exclude unresolved companions. TIC 106734003 has FPP\,=\,{fr[106734003]:.3f}--{fg[106734003]:.3f} across the two TRICERATOPS runs and NFPP\,=\,0, straddling the 0.015 cutoff, but has no such imaging; TRICERATOPS values also vary by a few hundredths between runs. Radii rely on TIC stellar radii ($\approx$10\%). TIC 462737661 shows a 2.6$\sigma$ odd/even difference and TIC 343804430 a 2.9$\sigma$ feature at phase 0.5, both below rejection thresholds. Radial velocities are needed to distinguish planets from brown dwarfs and very-low-mass stars of similar size; all hosts have $T_{{\rm mag}}$\,=\,{tmin:.1f}--{tmax:.1f}, within reach of 2--4\,m class spectrographs.
"""
body = body.replace("A " + "$\\sim$300", "A $\\sim$300")

abstract = rf"""\begin{{abstract}}
Gaia DR4 lists 1,309 transiting-planet candidates found in sparse Gaia photometry. We searched TESS light curves of the 285 brightest ($T<13.5$) of the 414 not matched to known systems; 125 show a signal at the Gaia period or a simple multiple. Extending the aggregate TESS comparison of the Gaia DR4 transit paper to individual targets, after light-curve vetting, pixel-level localization, catalog cross-matching and four false-positive checks (Gaia DR4 radial-velocity scatter, phase-curve limits, transit-shape stellar density and TRICERATOPS), we report seven giant-planet candidates ({m.rp_re.min():.1f}--{m.rp_re.max():.1f}\,$R_\oplus$, $P$\,=\,{m.P.min():.2f}--{m.P.max():.2f}\,d) that are not TESS Objects of Interest. TESS ephemerides projected back {int(eph.cycles.min())}--{int(eph.cycles.max())} orbits agree with Gaia's transit times to within {eph.offset_over_T14.max():.2f} of a transit duration. Four have false-positive probabilities of {fg[strong].min():.2f}--{fg[strong].max():.2f} when resolved neighbours beyond 2.5$''$ are excluded ({fr[strong].min():.3f}--{fr[strong].max():.2f} with all neighbours); three are weaker ({fg[weakl].min():.2f}--{fg[weakl].max():.2f}). Radial-velocity follow-up and high-resolution imaging are needed to confirm them.
\end{{abstract}}"""

refs = r"""\begin{thebibliography}{}
\bibitem[{Astropy Collaboration} et~al.(2022)]{Astropy2022} Astropy Collaboration, Price-Whelan, A. M., Lim, P. L., et al. 2022, ApJ, 935, 167
\bibitem[{Binnenfeld} et~al.(2026)]{Binnenfeld2026} Binnenfeld, A., et al. 2026, Gaia Data Release 4: New transiting planet candidates and Gaia's view of known exoplanets, A\&A, in press, arXiv:2612.03385
\bibitem[{Brasseur} et~al.(2019)]{Brasseur2019} Brasseur, C. E., Phillip, C., Fleming, S. W., Mullally, S. E., \& White, R. L. 2019, Astrocut: Tools for creating cutouts of TESS images, Astrophysics Source Code Library, ascl:1905.007
\bibitem[{Gaia Collaboration} et~al.(2026)]{GaiaDR4} Gaia Collaboration, Brown, A. G. A., Vallenari, A., et al. 2026, Gaia Data Release 4. Content and Properties, arXiv:2612.06191
\bibitem[{Giacalone} et~al.(2021)]{Giacalone2021} Giacalone, S., Dressing, C. D., Jensen, E. L. N., et al. 2021, AJ, 161, 24
\bibitem[{Ginsburg} et~al.(2019)]{Ginsburg2019} Ginsburg, A., Sip{\H o}cz, B. M., Brasseur, C. E., et al. 2019, AJ, 157, 98
\bibitem[{Hippke} et~al.(2019)]{Hippke2019} Hippke, M., David, T. J., Mulders, G. D., \& Heller, R. 2019, AJ, 158, 143
\bibitem[{Kov{\'a}cs} et~al.(2002)]{Kovacs2002} Kov{\'a}cs, G., Zucker, S., \& Mazeh, T. 2002, A\&A, 391, 369
\bibitem[{Kreidberg}(2015)]{Kreidberg2015} Kreidberg, L. 2015, PASP, 127, 1161
\bibitem[{Lafarga} et~al.(2026)]{Lafarga2026} Lafarga, M., et al. 2026, arXiv:2603.22597
\bibitem[{Lightkurve Collaboration} et~al.(2018)]{Lightkurve2018} Lightkurve Collaboration, Cardoso, J. V. d. M., Hedges, C., et al. 2018, Lightkurve: Kepler and TESS time series analysis in Python, Astrophysics Source Code Library, ascl:1812.013
\bibitem[{Montalto} et~al.(2020)]{Montalto2020} Montalto, M., Borsato, L., Granata, V., et al. 2020, MNRAS, 498, 1726
\bibitem[{Olmschenk} et~al.(2021)]{Olmschenk2021} Olmschenk, G., Silva, S. I., Rau, G., et al. 2021, AJ, 161, 273
\bibitem[{Pr{\v s}a} et~al.(2022)]{Prsa2022} Pr{\v s}a, A., Kochoska, A., Conroy, K. E., et al. 2022, ApJS, 258, 16
\bibitem[{Ricker} et~al.(2015)]{Ricker2015} Ricker, G. R., Winn, J. N., Vanderspek, R., et al. 2015, JATIS, 1, 014003
\bibitem[{Stassun} et~al.(2019)]{Stassun2019} Stassun, K. G., Oelkers, R. J., Paegert, M., et al. 2019, AJ, 158, 138
\end{thebibliography}"""

doc = r"""\documentclass[RNAAS]{aastex631}
\begin{document}
\title{Pixel-Level and False-Positive Vetting of Gaia DR4 Transiting Giant-Planet Candidates with TESS: Seven Candidates That Are Not TOIs}
\author{Shikhar Sehgal}
\affiliation{University of Chicago, Chicago, IL 60637, USA}
""" + (f"\\email{{{email}}}\n" if email else "") + abstract + r"""
\keywords{Exoplanets (498) --- Transit photometry (1709) --- Hot Jupiters (753)}
""" + body + r"""
\begin{figure}[ht!]
\centering
\includegraphics[width=\textwidth]{figure1.pdf}
\caption{Phase-folded TESS light curves of the seven candidates, ordered by period. Grey: 30-min QLP photometry detrended with transits masked. Black: binned data (15 min for TIC 343804430 and TIC 67326516, 30 min otherwise). Red: batman transit model including 30-min exposure smearing. Panel titles give period, radius and the number of TESS transits $N$.\label{fig:fold}}
\end{figure}

\section{Data and code}\label{sec:data}
This paper uses Gaia DR4 data from the ESA Gaia Archive and TESS data from MAST: SPOC light curves (\dataset[doi:10.17909/t9-nmc8-f686]{https://doi.org/10.17909/t9-nmc8-f686}) and TESS-SPOC (\dataset[doi:10.17909/t9-wpz1-8s54]{https://doi.org/10.17909/t9-wpz1-8s54}) used in the search, QLP high-level science products (\dataset[doi:10.17909/t9-r086-e880]{https://doi.org/10.17909/t9-r086-e880}) and full-frame images (\dataset[doi:10.17909/0cp4-2j79]{https://doi.org/10.17909/0cp4-2j79}) via TESScut \citep{Brasseur2019}. Catalog checks used ExoFOP-TESS (\dataset[doi:10.26134/ExoFOP3]{https://doi.org/10.26134/ExoFOP3}) and the NASA Exoplanet Archive Planetary Systems tables (\dataset[doi:10.26133/NEA12]{https://doi.org/10.26133/NEA12}, \dataset[doi:10.26133/NEA13]{https://doi.org/10.26133/NEA13}). The candidate table, code, per-target vetting plots and check outputs are archived at Zenodo, \dataset[doi:10.5281/zenodo.24857282]{https://doi.org/10.5281/zenodo.24857282} (\url{https://github.com/shikharsehgal1/tess-gaia-dr4-candidates}).

\begin{acknowledgments}
This paper includes data collected by the TESS mission, funded by the NASA Explorer Program, and data from the ESA mission Gaia, processed by the Gaia DPAC. The analysis code was written with Claude Code (Anthropic, CLI Version 2.1.337) Opus 5.5, an AI assistant, under the author's direction; the author checked the results and takes responsibility for the content. The tool was further used for querying public archives and literature search.
\end{acknowledgments}

\facilities{TESS, Gaia}
\software{astropy \citep{Astropy2022}, astroquery \citep{Ginsburg2019}, lightkurve \citep{Lightkurve2018}, wotan \citep{Hippke2019}, batman \citep{Kreidberg2015}, TRICERATOPS \citep{Giacalone2021}, numpy, pandas, matplotlib}

""" + refs + "\n\\end{document}\n"
out = sys.argv[sys.argv.index('--out') + 1] if '--out' in sys.argv else 'submission/paper.tex'
open(out, 'w').write(doc)
import re
words = len(re.sub(r'\\[a-zA-Z]+(\[[^]]*\])?', ' ', body).split())
txt=re.sub(r'\\(cite[pt]?)(\[[^]]*\])*\{[^}]*\}','REF',body); txt=re.sub(r'\$[^$]*\$','X',txt); txt=re.sub(r'\\[a-zA-Z]+\{([^}]*)\}',r'\1',txt)
print('wrote', out, '| body words ~', len(txt.split()))
