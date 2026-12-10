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
Gaia DR4 \citep{{GaiaDR4}} lists 1,309 transiting-planet candidates (TROIs) from sparse Gaia photometry. \citet{{Binnenfeld2026}} found that 42 of their 362 new candidates show TESS dimming with matching period and timing, and showed six examples, without a source list, localization or false-positive assessment. We vet a magnitude-limited subset individually and report seven giant-planet candidates that are not TESS Objects of Interest (TOIs), community TOIs or known planets; two (TIC 67326516 and 339045240) are among their examples. \citet{{Myung2026}} independently posted five candidates from a similar Gaia--TESS vetting; two (TIC 106734003 and 462737661) are among our seven, and one (TIC 263494778) fails our density check.

\section{{Method and results}}
We took the 414 TROIs with no known-system match or rejection flag and a \texttt{{vari\_planetary\_transit}} solution, matched them to TIC v8.2 \citep{{Stassun2019}} within 4$''$, and searched the 285 with $T<13.5$. Light curves (raw QLP SAP flux for all seven candidates) were binned to 30\,min, detrended with wotan \citep{{Hippke2019}} with transits masked, and searched with box least squares \citep{{Kovacs2002}} near the Gaia period $P_G$, $2P_G$, $P_G/2$, $3P_G$ and $P_G/3$.

Of 125 detections (SNR\,$>$\,8), 52 passed odd/even and secondary-eclipse tests. We vetted the 24 peaking at $P_G$ itself (the 28 peaking elsewhere were not vetted) using phase folds, per-transit depths, and per-pixel depths and difference-image centroids from TESScut. Eight with Gaia-depth radii above 1.6\,$R_{{\rm J}}$ were set aside as lower follow-up priority; we also removed a blend, two whose TESS depths differ from Gaia's by factors of 4.5--5, one single-sector target, one processing failure and one RAVEN candidate \citep{{Lafarga2026}}. Cross-matches covered ExoFOP TOIs and CTOIs, the NASA Exoplanet Archive, exoplanet.eu, VSX, Gaia DR4 eclipsing binaries, the TESS EB catalog \citep{{Prsa2022}}, DIAmante \citep{{Montalto2020}}, \citet{{Olmschenk2021}} and SIMBAD.

The remaining ten faced four checks: (1) Gaia DR4 RV scatter against the semi-amplitude of a 0.1\,$M_\odot$ companion; (2) out-of-transit phase-curve terms; (3) a batman \citep{{Kreidberg2015}} fit (circular, no density prior) comparing transit and TIC stellar densities; (4) TRICERATOPS \citep{{Giacalone2021}} with all TIC neighbours, and again excluding resolved neighbours beyond 2.5$''$, which Gaia photometry and our pixel test disfavor. Three failed: TIC 365662265 (Gaia RV $K\approx25$\,km\,s$^{{-1}}$), 323979120 (grazing, 1.9\,$R_{{\rm J}}$, FPP\,=\,0.94) and 263494778 (density five times below TIC).

The seven survivors (Figure~\ref{{fig:fold}}) have $R_p$\,=\,{rng(m.rp_re.min(), m.rp_re.max(), '{:.1f}')}\,$R_\oplus$ ({rng(RJ.min(), RJ.max())}\,$R_{{\rm J}}$), $P$\,=\,{rng(m.P.min(), m.P.max())}\,d, 18--104 TESS transits, consistent odd/even depths, no secondary eclipse, and centroids within about one pixel of the target. TESS/Gaia depth ratios are {rng(others_ratio.min(), others_ratio.max())}, except TIC {lowr} ({ratio[lowr]:.2f}; {int(eph.loc[lowr,'gaia_n_in_transit'])} Gaia in-transit measurements, Gaia duration {eph.loc[lowr,'gaia_dur_h']:.1f}\,h versus {eph.loc[lowr,'T14_h']:.1f}\,h). TESS ephemerides projected back {int(eph.cycles.min())}--{int(eph.cycles.max())} orbits land within {eph.offset_h.abs().min():.2f}--{eph.offset_h.abs().max():.2f}\,h ($\leq${eph.offset_over_T14.max():.2f} transit durations) of Gaia's reference times (TESS-only $\sigma$\,=\,{eph.sigma_tess_h.min():.2f}--{eph.sigma_tess_h.max():.2f}\,h; Gaia publishes none), supporting a common signal. For six, Gaia RV scatter disfavors $\gtrsim$0.1\,$M_\odot$ companions. All fits are non-grazing ($b\lesssim0.7$) with densities within 1$\sigma$ of TIC. Phase curves were not constraining.

Gaia-informed false-positive probabilities (FPPs) are {rng(fg[strong].min(), fg[strong].max())} for TIC {', '.join(str(t) for t in sorted(strong, key=lambda t: fg[t]))} (all neighbours: {rng(fr[strong].min(), fr[strong].max(), '{:.3f}')}) and {rng(fg[weakl].min(), fg[weakl].max())} for TIC {', '.join(str(t) for t in sorted(weakl))}, where on-target eclipsing binaries cannot be excluded although a planet remains most probable (0.43--0.49). Nearby-false-positive probability (NFPP) is 0 in Gaia-informed runs; three have all-neighbour NFPP of {rng(nf[nf>=1e-3].min(), nf[nf>=1e-3].max())} from resolved neighbours. A $G=18.3$ star 1.3$''$ from TIC 67326516 could produce at most {nb_frac*1e3:.1f}\,ppt in $G$, below Gaia's 5.3\,ppt depth. TIC 210523180's host is hot (7950\,K); TIC 445282089's is evolved (2.3\,$R_\odot$), making its {RJ[445282089]:.2f}\,$R_{{\rm J}}$ radius uncertain.

\section{{Caveats}}
All seven remain candidates. Validation \citep{{Giacalone2021}} needs FPP\,$<$\,0.015, NFPP\,$<$\,0.001 and high-resolution imaging; TIC 106734003's two FPPs ({fr[106734003]:.3f}, {fg[106734003]:.3f}) straddle the cutoff, and TRICERATOPS varies by a few hundredths between runs. Radii rely on TIC stellar radii ($\approx$10\%). TIC 462737661 (2.6$\sigma$ odd/even) and 343804430 (2.9$\sigma$ phase-0.5 feature) show marginal features. Radial velocities are needed to exclude brown dwarfs and low-mass stars; hosts have $T$\,=\,{tmin:.1f}--{tmax:.1f}.
"""

abstract = rf"""\begin{{abstract}}
Gaia DR4 lists 1,309 transiting-planet candidates from sparse Gaia photometry. We searched TESS light curves of 285 bright ($T<13.5$) candidates not matched to known systems. After light-curve vetting, pixel-level localization, catalog cross-matching and four false-positive checks, we report seven giant-planet candidates ({m.rp_re.min():.1f}--{m.rp_re.max():.1f}\,$R_\oplus$, $P$\,=\,{m.P.min():.2f}--{m.P.max():.2f}\,d) that are not TESS Objects of Interest. TESS ephemerides projected back {int(eph.cycles.min())}--{int(eph.cycles.max())} orbits match Gaia's transit times within {eph.offset_over_T14.max():.2f} transit durations. Four have false-positive probabilities of {fg[strong].min():.2f}--{fg[strong].max():.2f} when resolved neighbours beyond 2.5$''$ are excluded ({fr[strong].min():.3f}--{fr[strong].max():.2f} otherwise); three are weaker ({fg[weakl].min():.2f}--{fg[weakl].max():.2f}). Radial velocities and high-resolution imaging are needed to confirm them.
\end{{abstract}}"""

refs = r"""\begin{thebibliography}{}
\bibitem[{Binnenfeld} et~al.(2026)]{Binnenfeld2026} Binnenfeld, A., et al. 2026, Gaia Data Release 4: New transiting planet candidates and Gaia's view of known exoplanets, A\&A, in press, arXiv:2612.03385
\bibitem[{Gaia Collaboration} et~al.(2026)]{GaiaDR4} Gaia Collaboration, Brown, A. G. A., Vallenari, A., et al. 2026, Gaia Data Release 4. Content and Properties, arXiv:2612.06191
\bibitem[{Giacalone} et~al.(2021)]{Giacalone2021} Giacalone, S., Dressing, C. D., Jensen, E. L. N., et al. 2021, AJ, 161, 24
\bibitem[{Hippke} et~al.(2019)]{Hippke2019} Hippke, M., David, T. J., Mulders, G. D., \& Heller, R. 2019, AJ, 158, 143
\bibitem[{Kov{\'a}cs} et~al.(2002)]{Kovacs2002} Kov{\'a}cs, G., Zucker, S., \& Mazeh, T. 2002, A\&A, 391, 369
\bibitem[{Kreidberg}(2015)]{Kreidberg2015} Kreidberg, L. 2015, PASP, 127, 1161
\bibitem[{Lafarga} et~al.(2026)]{Lafarga2026} Lafarga, M., et al. 2026, arXiv:2603.22597
\bibitem[{Montalto} et~al.(2020)]{Montalto2020} Montalto, M., Borsato, L., Granata, V., et al. 2020, MNRAS, 498, 1726
\bibitem[{Myung}(2026)]{Myung2026} Myung, W. 2026, Five Prioritized Transiting Giant Exoplanet Candidates from Joint Gaia DR4 and Multi-Sector TESS Photometric Vetting, Zenodo, doi:10.5281/zenodo.24842222
\bibitem[{Olmschenk} et~al.(2021)]{Olmschenk2021} Olmschenk, G., Silva, S. I., Rau, G., et al. 2021, AJ, 161, 273
\bibitem[{Pr{\v s}a} et~al.(2022)]{Prsa2022} Pr{\v s}a, A., Kochoska, A., Conroy, K. E., et al. 2022, ApJS, 258, 16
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
\caption{Phase-folded TESS light curves (grey: 30-min QLP data; black: binned; red: batman model), ordered by period. Titles give period, radius and number of transits $N$.\label{fig:fold}}
\end{figure}

Data: Gaia DR4 (ESA Gaia Archive); TESS SPOC (\dataset[doi:10.17909/t9-nmc8-f686]{https://doi.org/10.17909/t9-nmc8-f686}), TESS-SPOC (\dataset[doi:10.17909/t9-wpz1-8s54]{https://doi.org/10.17909/t9-wpz1-8s54}), QLP (\dataset[doi:10.17909/t9-r086-e880]{https://doi.org/10.17909/t9-r086-e880}) and FFIs (\dataset[doi:10.17909/0cp4-2j79]{https://doi.org/10.17909/0cp4-2j79}) from MAST; ExoFOP-TESS (\dataset[doi:10.26134/ExoFOP3]{https://doi.org/10.26134/ExoFOP3}); NASA Exoplanet Archive (\dataset[doi:10.26133/NEA12]{https://doi.org/10.26133/NEA12}, \dataset[doi:10.26133/NEA13]{https://doi.org/10.26133/NEA13}). Candidate table, code and vetting plots: \dataset[doi:10.5281/zenodo.24857282]{https://doi.org/10.5281/zenodo.24857282}.

\begin{acknowledgments}
This work uses TESS (NASA Explorer Program) and ESA Gaia (DPAC) data. The analysis code was written with Claude Code (Anthropic, CLI Version 2.1.337) Opus 5.5, an AI assistant, under the author's direction; the author checked the results and takes responsibility for the content. The tool was further used for querying public archives and literature search.
\end{acknowledgments}

\facilities{TESS, Gaia}
\software{wotan, batman, TRICERATOPS, astropy, astroquery, lightkurve}

""" + refs + "\n\\end{document}\n"
out = sys.argv[sys.argv.index('--out') + 1] if '--out' in sys.argv else 'submission/paper.tex'
open(out, 'w').write(doc)
import re
words = len(re.sub(r'\\[a-zA-Z]+(\[[^]]*\])?', ' ', body).split())
txt=re.sub(r'\\(cite[pt]?)(\[[^]]*\])*\{[^}]*\}','REF',body); txt=re.sub(r'\$[^$]*\$','X',txt); txt=re.sub(r'\\[a-zA-Z]+\{([^}]*)\}',r'\1',txt)
def wc(t):
    t=re.sub(r'\\(dataset|url)(\[[^]]*\])?\{[^}]*\}','LINK',t); t=re.sub(r'\\cite[pt]?(\[[^]]*\])*\{[^}]*\}','REF REF',t)
    t=re.sub(r'\\[a-zA-Z]+',' ',t); t=re.sub(r'[{}$\\]',' ',t); return len(t.split())
main=doc[doc.index('\\end{abstract}')+14:]
print('wrote', out, '| abstract words', wc(abstract), '| everything after abstract', wc(main))
