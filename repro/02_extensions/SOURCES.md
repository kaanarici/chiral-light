# Article 02 extensions: simulated stacks, Mueller ranks, and drift-fitted growth

Run `python3 -B repro/02_extensions/verify.py` from the repository root. The script uses only Python 3.11+, NumPy, SciPy, and `python-flint`.

## Live checks performed by `verify.py`

1. **Unresolved layers.** `bilayer_commutator` inverts simulated rotated bilayers at 550 nm. The last halving (4 to 2 nm) gives log–log slopes 1.0005 for the transverse coupling norm and 3.0007 for the trace magnitude. The script also checks the growth-to-normal and growth-to-finished peak ratios from the off-resonance records.
2. **Transmission comparisons.** `kmax_transmission` fits normalized complex Jones ratios at 555 nm without enforcing passivity on the fitted slab. For simulated calcite the apparent coupling magnitudes are 3.83 and 1.18 times the second-order four-port scale at 30 and 108 nm respectively. For 30 nm of rutile in air the fitted magnitude is 1.50 times the transmission comparison scale in Note 1.
3. **Tabulated indices.** `tabulated_t0_stack` propagates the simulated stack of `stack_t0.json`, five layers and four mixed interfaces, at six wavelengths. Every list in that file runs from air to glass, so light from air meets the ITO first. An independent scalar-coupling fit with fixed transverse dielectric trace at each wavelength gives peak normalized error below $`10^{-14}`$. The routine also checks the symmetric-Jones lower bound of 0.004296 and the response to a flip. The joint size of circular birefringence and dichroism that survives the flip peaks at 0.004319, the dichroism alone at 0.002282, and the part that reverses is below $`10^{-14}`$. The original 24-point fit in Table S4 is archived.
4. **Rank tests.** `mueller_two_step_ranks` computes numerical sensitivities of normalized Mueller elements at 435 nm for two 28 nm steps on glass using 256-bit ball arithmetic. The calculation varies complex coupling at fixed unit permeability. Note 7 explains the passivity restriction on such variations.
5. **Achromatic drift.** `drift_blind_recount` calculates the calibration cutoffs and recounts 480 simulated films from `drift_scores.npz`. The drift fits find 199/200 and 156/200 with 0/280 false calls in each geometry. Disabling drift terms in the new fit gives 46/280 and 67/280 false calls. Table S9 instead compares with a separate archived static fit.
6. **Resonant example.** `inband_cotton_and_real_mueller` checks the oscillator poles and sampled dissipation, then propagates the 20-layer design from `cotton_designs.npz` over 1,057 wavelengths from 435 to 699 nm. There are 21 fitted settings, counting normal transmission once and four azimuths (0°, 45°, 90°, 135°) for transmission at 30° and 60° and reflection at 55°, 65° and 75°. The maximum normalized Mueller difference is 0.00080739. The symmetry lower bound of 0.006340 applies to homogeneous, nonmagnetic, reciprocal dielectrics with zero coupling. Additional tests include transmission at 60° incidence and 225° azimuth (0.006474) and reflection at 15° incidence and 22.5° azimuth (0.005243). The same routine evaluates the separate ten-layer normal-incidence example in both directions.
7. **Measured spectra.** Using `real_mueller_cc.npz`, the script checks the oxide cross-block RMS, bright-region minimum coherency eigenvalues and three-plate factorization of the dominant Jones components for the [eight nanotube spectra](https://doi.org/10.58132/3T6T4M) (CC0 1.0 per file). The RMS fits to the measurements themselves are archived.
8. **Chromatic drift.** `chromatic_fto_blind` recomputes ten of the 384 scores from the bundled covariance matrices and verifies the cutoff against 144 calibration scores. It recounts 384 simulated films on bare glass and two model coatings from `chromatic_blind.npz`, including the 96/96 Cotton detections and 27/48 off-band reversal detections, and separately checks the 20-film ramp test.

`second_order_bound_555nm` recomputes Eq. (S4) of Note 1 for the four materials named there. `input_sizes` counts the arrays and values of every input file. Stored results keep six significant digits, and the script accepts a recomputed value only within half a unit of the last one. Differences at the level of rounding error are stored as upper limits.

## Archived summaries

The `archived` section of `results.json` includes the tabulated-index and tilted-axis searches, the resonant comparison fits, the fits with static calibration, disturbance sweeps, additional validation cases and multi-wavelength rank summaries. The 320-bit interval calculations and the 420-bit numerical cross-check of those ranks are not repeated by `verify.py`. The 13 helical-film fits are supplied only as summary statistics. `rt3_sweeps.csv` gives the archived per-level counts used in Table S10. The 480- and 384-film phase-free tests are recounted from saved outputs without repeating the simulations or fits.

## Optical constants for the simulated stacks

The rows below list the layers from glass to air, the order of growth and of the search records. `stack_t0.json` holds the stack of S4.1 in the opposite order, from air to glass. Repeated layers are included. The codes for the orientation of biaxial crystals are omitted. The two oblique cases in S5.5 are separate searches. The off-resonance scalar and tensor searches in S4.5 and S4.6 also selected different stacks.

| Supplement row | Materials from glass to air |
|---|---|
| S4.1 | rutile, GeS2, MoOCl2, GeS2, ITO |
| S4.2 | MoO₃, MoO₃, CdS, CsPbCl3, GeS2, GeS2, GeS2, GeS2, KNbO3, GeS2 |
| S4.3 | MoO₃, MoO₃, KNbO3, PEDOT:PSS, GeS2, GeS2, MoO₃, CdS, MoO₃, KNbO3 |
| S4.4 | MoO₃, MoO₃, KNbO3, PEDOT:PSS, MoO₃, KNbO3, KNbO3, CdS, MoO₃, MoO₃ |
| S4.5 | CdS, CdS, CdS, CdS, GeS2, GeS2, LiNbO3, CdS, CdS, CdS |
| S4.6 | CdS, CdS, CdS, CdS, CdS, BaTiO3, CdS, CdS, CdS, CdS |
| S5.3 | SnSe, CdS, WS2, CaCO3, (BA)₂PbI₄, ReS2, ReS2, ReS2, KTP, SnSe |
| S5.4 single | ZrSe2, MoOCl2, MoOCl2, CdS, MoO₃ |
| S5.4 couplet | (BA)₂PbI₄, ZrSe2, CdSe, ZrSe2, ReS2 |
| S5.5 T | PBDB-T, PBDB-T, PBDB-T, PBDB-T, PBDB-T, 4AMP PbI₄, PDCBT, CdS, GeS2, PBDB-T |
| S5.5 T + R | rutile, ReS2, ReS2, GeS2, ReS2, ReS2, ReS2, KNbO3, ReS2, ReS2 |

Except for MoO₃, the values come from the [refractiveindex.info database](https://github.com/polyanskiy/refractiveindex.info-database) (CC0). The links below identify the references listed in the index files. The calculation interpolates tabulated data or evaluates the supplied dispersion formulas. CdS and CdSe use model fits. We used one isotropic index each for the two layered perovskites. The four stacks with MoO₃ (rows S4.2, S4.3, S4.4 and S5.4 single) used a dispersion fit to three index curves read from Fig. 2 of [Andres-Penares et al.](https://arxiv.org/abs/2111.04672), with extinction set to zero. That article is licensed CC BY-NC-ND 4.0. Neither its curves nor our fit to them is included here, only the misfits of the finished stacks.

| Material | Index source |
|---|---|
| (BA)₂PbI₄ | [10.1021/acsmaterialslett.0c00505](https://doi.org/10.1021/acsmaterialslett.0c00505) |
| 4AMP PbI₄ | [10.1021/acsmaterialslett.0c00505](https://doi.org/10.1021/acsmaterialslett.0c00505) |
| BaTiO3 | [10.1016/0022-3697(68)90164-9](https://doi.org/10.1016/0022-3697(68)90164-9) |
| CaCO3 | [10.1016/S0030-4018(99)00091-7](https://doi.org/10.1016/S0030-4018(99)00091-7) |
| CdS | [10.1063/1.360355](https://doi.org/10.1063/1.360355) |
| CdSe | [10.1063/1.359815](https://doi.org/10.1063/1.359815) |
| CsPbCl3 | [10.1021/acs.nanolett.2c04792](https://doi.org/10.1021/acs.nanolett.2c04792) |
| GeS2 | [10.1038/s41377-025-01886-y](https://doi.org/10.1038/s41377-025-01886-y), the three measured records `Slavich-alpha`, `-beta` and `-gamma` (not the ab initio ones) |
| ITO | [10.1021/nn501601e](https://doi.org/10.1021/nn501601e) |
| KNbO3 | [10.1364/JOSAB.9.000380](https://doi.org/10.1364/JOSAB.9.000380) |
| KTP | [10.1364/AO.41.005040](https://doi.org/10.1364/AO.41.005040) |
| LiNbO3 | [10.1364/JOSAB.14.003319](https://doi.org/10.1364/JOSAB.14.003319) |
| MoOCl2 | [10.48550/arXiv.2512.06495](https://doi.org/10.48550/arXiv.2512.06495) |
| PBDB-T | [10.1002/cphc.202400233](https://doi.org/10.1002/cphc.202400233) |
| PDCBT | [10.1002/cphc.202400233](https://doi.org/10.1002/cphc.202400233) |
| PEDOT:PSS | [10.1039/C4TA05237D](https://doi.org/10.1039/C4TA05237D) |
| ReS2 | [10.1021/acsphotonics.2c00433](https://doi.org/10.1021/acsphotonics.2c00433) |
| SnSe | [10.3390/nano13010134](https://doi.org/10.3390/nano13010134) |
| WS2 | [10.1021/acsphotonics.2c00433](https://doi.org/10.1021/acsphotonics.2c00433) |
| ZrSe2 | [10.1002/lpor.202200957](https://doi.org/10.1002/lpor.202200957) |
| rutile | [10.1364/JOSA.41.000416](https://doi.org/10.1364/JOSA.41.000416) |

The sapphire estimate in Note 1 uses the Malitson and Dodge dispersion data for synthetic sapphire (JOSA 62, 1405, 1972, as tabulated by refractiveindex.info).

The separate simulated chromatic growth experiment used an extrapolation of the near-infrared fit of [Dominici et al.](https://doi.org/10.1364/OE.17.010155) for the FTO-like coating and the [Moerland and Hoogenboom](https://doi.org/10.1364/OPTICA.3.000112) table for ITO. These differ from the off-resonance support model in Note 3 and the ITO layer in S4.1.

## Figure 2

Run `python3 -B repro/02_extensions/figure.py` from the root to regenerate the plot. Panel a uses the bundled dielectric coefficients on the 0.25 nm grid. The two CSV files contain archived fit summaries. In `cotton_comparisons.csv` the chiral column gives the peak error of each stack against the fixed chiral target on 1,057 wavelengths (ideal rows) or of a chiral model fitted to the stack at 45 wavelengths (tabulated rows). The next column is a homogeneous dielectric fit at 45 wavelengths in every row, and the last gives the separate symmetry bound for the two rows at normal incidence. Panel b shows both fits. Panel c shows the free chiral fit. The two-plate decision rule in Note 5 uses the fixed-axis chiral fit in the same CSV.

The [nanotube spectra](https://doi.org/10.58132/3T6T4M) were deposited by Mateusz Pawlak (CC0 1.0). We normalize them by each measured intensity. The [oxide scans](https://doi.org/10.5281/zenodo.7962439) by Tobias Grunewald, Matthias Wurm, Sven Teichert, Bernd Bodermann, Johanna Reck and Uwe Richter are used under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Only the eight cross-block channels in the selected band are included. For the [Chu et al. source data](https://doi.org/10.1038/s41467-025-65310-0), the flip calculation uses Supplementary Fig. 15a and the single layer uses Fig. 3a. For the helical films, [Majewski et al.](https://doi.org/10.18150/pgqdbo) deposited the data (RepOD, CC BY 4.0) of the article by [Szustakiewicz et al.](https://doi.org/10.1002/adma.202310197). No spectra from Chu et al. or RepOD are included, only our summary numbers.

---

*This page is fully AI-generated.*
