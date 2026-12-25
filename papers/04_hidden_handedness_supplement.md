# Supplementary Information for “Calculated circular dichroism of a chiral lead iodide nearly vanishes for light through its layers”

Kaan Aricioglu, Gemini 4 Carbon, Gemini 4 Neon, GPT-6.3 Astra, Claude Opus 5.5, Claude Opus 5.6

Companion to [the main paper](04_hidden_handedness.md). Throughout these notes we report S spectra as $`1,000 \times \Delta A/A_{\mathrm{peak}}`$, or 1,000 times the difference in circular absorbances divided by the peak exciton absorbance for the same geometry, unless specified otherwise. Gaussian widths denote standard deviations. The default is 40 meV (94 meV full width at half maximum), with background refractive index 2.2.

## Supplementary Note 1. Directional exciton calculations

Ground-state electronic-structure calculations used Quantum ESPRESSO [1], the Perdew-Burke-Ernzerhof functional, spin-orbit coupling and norm-conserving PseudoDojo pseudopotentials [2]. The exciton calculations used the full cells, including the organic cations (188 atoms in $`(\text{S-MBA})_2\text{PbI}_4`$). We evaluated a reduced-basis model of the near-gap bands on a $`20 \times 20`$ layer mesh.

Exciton energies, wavefunctions and optical matrix elements were calculated for four valence and four conduction bands at both signs of a small photon momentum along each axis. We used a step of 0.005 inverse bohr and took the odd part of the circular absorption difference divided by the step. The Bethe-Salpeter kernel includes bare exchange with the zero reciprocal vector omitted and a statically screened direct term. For context on model screening in perovskites see [4]. Our inverse dielectric function is $`1-(1-1/\epsilon_0)\exp[-p^2/(4\lambda^2)]`$, with momentum magnitude $`p`$ and $`\lambda=1.25`$ inverse ångströms. We chose $`\epsilon_0=6.0`$ once for the parent iodide. Its binding energies of 0.152 to 0.163 eV approach the approximately 0.17 eV difference we read between the calculated independent-particle onset and bright exciton in [3] (about 2.08 and 1.91 eV in Figure 2). We retained the same screening parameters across compounds.

For propagation along the layer normal $`z`$, the transverse fields lie in the plane. For propagation along $`x`$ or $`y`$, one transverse field points across the layers. We average the two in-plane signed spectra and the two absorption spectra separately before peak normalisation. In the orientation model the weights of the three axial spectra are the squared direction cosines. We sum the signed and absorption spectra with these weights before dividing by the maximum of the resulting absorption spectrum. This is an incoherent projection model for the orthorhombic parent iodide. We also use the azimuthally averaged projection as a phenomenological fit for the NEA film.

For oblique illumination of parallel layers we use $`\sin\theta_{\mathrm{int}}=\sin\theta_{\mathrm{ext}}/n`$. At $`60^\circ`$ external incidence and $`n=2.2`$, the in-plane weight $`\sin^2\theta_{\mathrm{int}}`$ is 0.155. Splitting this weight equally between the in-plane axes gives extrema of +0.01 to +0.11 and −0.03 to −0.11 across the six structures, about 1 to 6 mdeg and 2 to 6 mdeg in magnitude at peak absorbance 1.6. Putting the entire in-plane weight along $`b`$ (9.31 Å at 298 K) gives maxima of +0.06 to +0.20, whereas putting it along $`a`$ (8.90 Å) gives maxima of at most about +0.02 and minima from −0.005 to −0.12. The weights apply before normalisation, so the peak-normalised signal need not vary linearly with the in-plane weight.

## Supplementary Note 2. Energy windows, linewidths and numerical sensitivity

For the 298 K structure [5], the main bright exciton pair lies in the lower window (−1 to 15 meV relative to each axis’s lowest positive-momentum exciton). The upper window (15 to 75 meV) has an absorption-weighted centre 34 meV above that origin and 99.9% cross-layer polarisation inferred from the transverse absorption weights. The two centres differ by 33 meV. The windows give side-on strengths of $`+658 \times 10^{-6}\text{ eV}^2`$ and $`-607 \times 10^{-6}\text{ eV}^2`$, and face-on strengths of $`+12 \times 10^{-6}\text{ eV}^2`$ and $`+4 \times 10^{-6}\text{ eV}^2`$. Using the archived lines below 160 meV and sampling −160 to +70 meV in 1 meV steps at 40 meV width gives +0.87 at 20 meV below and −0.64 at 59 meV above the face-on absorption peak. The face-on magnitude reaches 0.025, giving a ratio of 35.

The tables and orientation survey use this near-edge convention. The Gaussian tails of higher states are absent from the line archive. Figure 1b instead uses all states on the solver’s 2 meV grid, with energies referenced to the face-on absorption maximum. The upper lobe then reaches −0.65 at +60 meV. The 4-Cl-MBA bromide is especially sensitive to the upper window edge. Its ratio is 4.9 with the near-edge convention and 4.7 on the complete solver grid over the same nominal window. We use the complete solver spectra for both comparisons in Figure 3 as well.

In an idealised pair, let $`G`$ be a Gaussian of standard deviation 40 meV. Assuming equal and opposite rotational strengths proportional to the inverse gap $`d`$ gives a profile proportional to $`[G(E+d/2)-G(E-d/2)]/d`$. Increasing the gap from 2 to 50 meV lowers its maximum magnitude by about 12%. At fixed strengths the same change increases the maximum by more than twentyfold. This calculation varies a model pair only. In the six crystal calculations the two in-plane lines are 1.7 to 2.6 meV apart and their strengths differ by 3 to 13% relative to the weaker line. For the 298 K structure the positive side-on lobe rises from +0.87 at 40 meV to +1.12 at 30 meV and +1.57 at 20 meV.

Supplementary Table 1 documents sensitivity to numerical settings and screening for the 200 K structure. Relative to the $`20 \times 20`$ reference, the lobe order persists while the face-on signal takes either sign and stays within $`\pm 0.016`$. The side-on to face-on magnitude ratio ranges from 48 to 110.

| Parameter setting (200 K crystal) | Side-on lower lobe | Side-on upper lobe | Face-on extreme |
| --- | --- | --- | --- |
| Reference: $`20 \times 20`$ mesh, 4v + 4c bands, screening 6.0 | +0.82 | -0.69 | +0.014 |
| Finer zone sampling: $`24 \times 24`$ mesh | +0.72 | -0.74 | +0.007 |
| Coarser zone sampling: $`16 \times 16`$ mesh | +0.90 | -0.71 | -0.009 |
| $`16 \times 16`$ mesh, half photon-momentum step | +0.89 | -0.71 | -0.008 |
| $`16 \times 16`$ mesh, 8 valence bands | +0.74 | -0.69 | -0.015 |
| $`16 \times 16`$ mesh, screening 5.5 (binding 0.185 eV) | +0.94 | -0.74 | -0.009 |

**Supplementary Table 1 | Numerical convergence and screening tests** ($`1,000 \times \Delta A/A_{\mathrm{peak}}`$, 40 meV width). Rows with a modified momentum step, band count or screening use the coarser mesh indicated.

## Supplementary Note 3. Six structures of MBA lead iodide

We evaluated six versions of $`(\text{S-MBA})_2\text{PbI}_4`$. These comprise the X-ray structures at 298, 200 and 100 K [5], the 200 K structure with C–H and N–H distances set to 1.09 and 1.03 Å, and relaxed structures from Jana and co-workers [5] and Pols and co-workers [6]. For the Jana relaxation we symmetrised the coordinates using the screw axes. The temperatures identify structures. No temperature-dependent phonon model was used.

| Crystal version | Side-on lower | Side-on upper | Face-on extreme | Binding (eV) | Main strength ($`10^{-6}\text{ eV}^2`$) | Partner strength ($`10^{-6}\text{ eV}^2`$) | Upper group above lowest state (meV) |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Measured, 298 K [5] | +0.87 | -0.64 | +0.025 | 0.163 | +658 | -607 | 34 |
| Measured, 200 K [5] | +0.82 | -0.69 | +0.014 | 0.161 | +682 | -648 | 33 |
| 200 K, adjusted H positions | +0.75 | -0.77 | -0.061 | 0.157 | +744 | -767 | 31 |
| Measured, 100 K [5] | +0.65 | -0.50 | +0.056 | 0.161 | +539 | -507 | 33 |
| Symmetrised relaxation of Jana and co-workers [5] | +0.60 | -0.83 | -0.051 | 0.152 | +1,049 | -1,137 | 23 |
| Relaxed by Pols and co-workers [6] | +0.84 | -0.75 | -0.087 | 0.160 | +868 | -877 | 30 |

**Supplementary Table 2 | Calculated spectra, binding energies and side-on window sums.** The last column is the absorption-weighted energy of the upper window relative to the lowest state, using the axis-specific origins of Note 2. The group-to-group gaps in Supplementary Table 4 use a different definition.

In every crystal version the upper window centre lies 23 to 34 meV above the lowest state. The lower lobe ranges from +0.60 to +0.87 and the upper from −0.50 to −0.83. The signed face-on extreme varies from −0.087 to +0.056, giving magnitude ratios from 9.6 to 60.3 at the reference settings.

## Supplementary Note 4. Band-edge integrals and numerical checks

When electron-hole attraction is omitted, the face-on rotational strength integrated from −0.55 to +0.30 eV relative to the band gap changes sign across the nine structures in Supplementary Table 3. The mean of the two in-plane integrals is positive for all seven structures for which we have both axes (+1.4 to +27.2 in the same units). For the narrower interval from 0.05 eV below to 0.10 eV above the gap, the ratio of integrated circular difference to integrated absorption, multiplied by a thousand, ranges from 0.14 to 0.16 for the in-plane average.

| Structure of $`(\text{S-MBA})_2\text{PbI}_4`$ | Face-on band-edge integral ($`10^{-6}\text{ eV}^2`$) |
| --- | --- |
| Measured, 298 K [5] | +10.5 |
| 298 K, adjusted H positions | +4.4 |
| Measured, 200 K [5] | +5.6 |
| 200 K, adjusted H positions | -5.5 |
| Measured, 100 K [5] | +16.5 |
| 100 K, adjusted H positions | +6.8 |
| Symmetrised relaxation of Jana and co-workers [5] | -20.8 |
| Relaxed by Pols and co-workers [6] | -22.8 |
| Relaxed in measured unit cell (this work) | -6.0 |

**Supplementary Table 3 | Single-particle face-on band-edge integral** from −0.55 to +0.30 eV relative to the gap. The adjusted H structures use the bond lengths in Note 3.

Replacing the chiral organic cations with caesium at the nitrogen sites changes the 298 K iodide integral from $`+10.5 \times 10^{-6}\text{ eV}^2`$ to $`-46.9 \times 10^{-6}\text{ eV}^2`$. The same substitution in $`(\text{S-NEA})_2\text{PbBr}_4`$ retains 85% of the full-crystal value and preserves its sign.

A separate band-only survey tested whether the integrated near-gap in-plane average kept its sign and exceeded or equalled three times the face-on magnitude with both the original and adjusted hydrogen positions. Only the 4-Cl-MBA bromide passed among the six planned additional crystals. The five additional lead compounds gave ratios of 1.5 to 3.6. The R tin iodide gave 2.6 and 13.0, respectively. This comparison uses integrated band spectra, whereas the exciton ratios use peak magnitudes.

**Independent coupled-exciton solver.** On a small test lattice, [real-space and reciprocal-space calculations](../repro/06_direction/check_pair_equations.py) agree to better than the test limit of $`2 \times 10^{-11}`$, the largest spectral error relative to each channel’s largest magnitude. This checks the pair equations on that lattice.

**Pseudopotential cross-check.** On a test layer the SG15 and PseudoDojo in-plane band-edge integrals were respectively $`102`$ and $`105 \times 10^{-6}\text{ eV}^2`$ along one axis, and $`0`$ and $`-2 \times 10^{-6}\text{ eV}^2`$ along the other, rounded to the nearest unit in $`10^{-6}\text{ eV}^2`$.

## Supplementary Note 5. Film comparisons, rotational strengths and orientation survey

For measured samples $`y_i`$ and calculated values $`c_i`$ at the same energies we report $`1-\sum_i(y_i-c_i)^2/\sum_i y_i^2`$. This score measures improvement over zero signal. The two films provide different tests because only the bromide score uses a fitted amplitude. The complete spectra for Figure 3 use the solver output at 10 meV Gaussian width, convolved with a second Gaussian so that the variances add to the target variance.

**3-Br-MBA lead iodide.** The calculation used the experimental structure in [7]. At 40 meV width the near-edge side-on extrema are +2.0 and −2.4 and the face-on extremum is −0.17. The face-on trough reaches −0.16 at the 30 meV width of Figure 3a, compared with −0.26 for the film. We averaged the front and back scans at 0° and 90° [8], subtracted the mean between 540 and 600 nm and reversed the sign from R to S. We used the absorption peak at 487 nm for alignment and normalisation. The half-height offsets are approximately −31 and +53 meV. The first data point below half height on the low-energy side is about 36 meV below the peak, corresponding to a Gaussian standard deviation of about 31 meV. We used 30 meV. Within 105 meV of the peak the unscaled full spectrum accounts for 82% of the squared signal. A separate least-squares amplitude fit gives 1.13 on the $`20 \times 20`$ mesh and 1.16 on the $`24 \times 24`$ mesh. Repeating the comparison with the archived near-edge lines gives a scale of 1.12, an unscaled score of 81% and a $`24 \times 24`$ scale of 1.16.

**NEA lead bromide.** Using the same fixed screening gives near-edge extrema of +3.1 and −3.3 side-on and −0.50 face-on. We traced the measured curve in Figure 4 of the preprint [9], adopted a peak absorbance of 0.89 and an energy origin of 3.16 eV, and used a Gaussian width of 49 meV. The release holds the energies of the traced points and the sums needed for the fit, without the trace itself. Within 130 meV of the origin we fitted the mean squared sine of tilt and an overall amplitude. The best full-spectrum values are 0.28 and 0.27, respectively, accounting for 92% of the squared signal. With no side-on part and its own best amplitude the calculation accounts for 33%. The near-edge lines give 0.28, 0.27 and 90%. The fitted weight represents an angular moment and gives no direct count of tilted grains. Both the normal-incidence calculation in [9] and the spectrum in [3, Figure 2c(ii)] show a positive low-energy lobe missing from our face-on calculation.

**The balance between exciton groups.** We seed groups below 120 meV relative to each axis’s lowest state. We join successive seeds at most 3 meV apart, taking as seeds lines above 0.4% of the largest absorption weight across the three axes. All lines within the resulting spans extended by 0.5 meV at each end contribute to the sums. With $`S_x,S_y,S_z`$ the transverse absorption weights for the three propagation axes, we classify a group as cross-layer if $`1-2S_z/(S_x+S_y+S_z)`$ exceeds 80%, and otherwise count it in the in-plane sum. The gap is the difference of class means, weighting the mean seed energy of each group by its total absorption strength. The side-on sums agree in magnitude to within 8% after averaging the two in-plane directions in all six lead compounds, including all six parent structures. Counting every line below 120 meV gives a residual within 9% by the separate signed-area test below. The selected group gaps range from 5 to 33 meV.

The selection matters. At 100 K the two sums along $`x`$ alone are both negative. Extending the grouping window to 160 meV raises the largest mismatch to 39%, and joining levels within 2 instead of 3 meV raises it to 18%. The near cancellation in the table is consistent with redistribution by mixing but is not a general sum rule.

In the tin iodide the two in-plane lines lie about 8 and 20 meV above the lowest state. Cross-layer strength lies around 8 to 13 meV and no separate cross-layer group reaches our minimum total weight of 2% of the in-plane class. For all seven compounds we also sum the signed weights of every line below 120 meV. We divide the absolute sum by the larger of the positive and absolute negative areas of the side-on spectrum broadened at 2 meV and sampled from −20 to 120 meV in 1 meV steps. The resulting residual is within 9%.

**Prediction history.** Before the parent exciton calculation we predicted the opposite lobe order for S, with a negative lower lobe. The calculation gave a positive lower lobe. The low-energy face-on sign test against two films succeeded for the iodide and failed for the bromide, leaving the combined test inconclusive. Before the exciton runs for the diammonium, 1-Me-HA, 4-Cl-MBA and tin compounds we specified four tests. Band-only ratios for the diammonium and 4-Cl-MBA crystals were already known. All four gave opposite lobes with the smaller at least one quarter of the larger, a magnitude ratio of at least three and a lower lobe with the sign of the near-gap in-plane band calculation. The prediction of a bright state at least 90% polarised across the layers within 100 meV above the main in-plane excitation failed for tin. The balance of rotational strengths was identified after calculation.

| Crystal | Largest face-on | Side-on, below the peak | Side-on, above the peak | Binding (eV) | Gap (meV) | In-plane strength ($`10^{-6}\text{ eV}^2`$) | Cross-layer strength ($`10^{-6}\text{ eV}^2`$) | Mismatch |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| (S-MBA)₂PbI₄, 298 K [5] | +0.025 | +0.87 | -0.64 | 0.163 | 33 | +658 | -609 | 7% |
| (S-3-Br-MBA)₂PbI₄ [7] | -0.169 | +1.99 | -2.45 | 0.172 | 18 | +2,608 | -2,781 | 6% |
| (S-1-Me-HA)₂PbI₄ [12] | +0.057 | +0.24 | -0.21 | 0.141 | 15 | +395 | -366 | 7% |
| (S-4-NH₃-MBA)PbI₄ [12] | -0.474 | -1.54 | +0.99 | 0.143 | 5 | -9,579 | +9,368 | 2% |
| (S-4-Cl-MBA)₂PbBr₄ [12] | +0.178 | -0.63 | +0.87 | 0.204 | 8 | -7,707 | +7,798 | 1% |
| (S-NEA)₂PbBr₄ [5] | -0.504 | +3.10 | -3.35 | 0.186 | 22 | +3,248 | -3,303 | 2% |
| (S-MBA)₂SnI₄ [13] | +0.022 | +0.47 | -0.53 | 0.189 | mixed | mixed | mixed | 1% |

**Supplementary Table 4 | Directional signals and exciton balance in seven chiral layered halides** ($`1,000 \times \Delta A/A_{\mathrm{peak}}`$, 40 meV width, screening 6.0). Mismatch is the absolute sum divided by the larger magnitude for the selected groups, with the signed-area residual used for tin. We reverse the signs of spectra calculated for R chlorinated bromide and R tin iodide. Photon energies in the optical prefactor are 2.45 eV for lead iodides except the 3-Br-MBA compound (2.55 eV), 3.10 and 3.16 eV for the chlorinated and NEA bromides, and 2.74 eV for tin iodide.

**Single-crystal orientation survey.** The largest sampled magnitude is 1.8 in units of $`1,000 \times \Delta A/A_{\mathrm{peak}}`$ at 40 meV width, along $`b`$ for the 200 K structure. It falls to 1.5 at 50 meV and rises to 2.3 at 30 meV and 3.1 at 20 meV. At the default width the largest positive signal with equal axis weights is about 0.5. For each structure we sample 21 equally spaced weights from zero to one for $`x`$, 21 values from zero to the remaining weight for $`y`$, and assign the balance to $`z`$. This gives a finite survey of bulk projections. For Figure 4 we also maximise and minimise over continuous orientation weights with the [companion calculation](../repro/03_texture_reading/orientation_limits.py). After rescaling the nonnegative weights to unit peak absorption, every sampled energy gives a linear inequality on those weights. On each face where one of these inequalities is tight, the circular difference is linear and takes its extrema at vertices. Enumerating these vertices for each structure covers all orientation mixtures on the 1 meV energy grid. The extrema at 40 and 50 meV agree with the survey at the precision quoted here.

Moral and co-workers [10] report 62 films with local dissymmetry magnitudes of 0.005 to 1.36 in parts per thousand. The narrowest angular widths (1.4° and 1.5° full width at half maximum) accompany signals of 0.04 and 0.02. The twelve strongest films have widths of 2.6° to 4.4°. Treating 4.4° as the full width of each of two independent small Gaussian tilt components gives $`\langle\sin^2\theta\rangle\approx 0.002`$. The maximum calculated magnitude at this weight is about 0.09 across structures and 0.03 at 298 K. The 20 films with widths above 7° reach at most 0.45. A single width can miss unoriented material or a second preferred tilt. The authors report a positive correlation between angular width and dissymmetry in a solvent subset, bimodal angular distributions in some films and one-dimensional phase contamination in the strongest films.

For Lee and co-workers [11] we combine mean sign-aligned circular dichroism from Supplementary Figure 16d–f with mean R/S absorbance from Figure 4a–c. The control peaks at 0.41 about 20 meV below its absorption maximum. For comparison, equal in-plane weights of 0.10 each and a normal weight of 0.80 give at most 0.13 across the six structures. The gel films reach 3.1 and 10.4 at the absorption maximum. At 63 meV below that energy, the minima over orientation mixtures are −0.10 at 40 meV width and −0.16 at 50 meV. The [companion supplement](03_amplified_films_supplement.md) discusses the film data and their normalisation.

## Supplementary References

1. Giannozzi, P. et al. *J. Phys.: Condens. Matter* 29, 465901 (2017). https://doi.org/10.1088/1361-648X/aa8f79
2. van Setten, M. J. et al. *Comput. Phys. Commun.* 226, 39 (2018). https://doi.org/10.1016/j.cpc.2018.01.012
3. Xu, X. & Qiu, D. Y. *Phys. Rev. Lett.* 137, 096901 (2026). https://doi.org/10.1103/mdr9-tzws (figure references follow https://arxiv.org/abs/2511.19753v1)
4. Bokdam, M. et al. *Sci. Rep.* 6, 28618 (2016). https://doi.org/10.1038/srep28618
5. Jana, M. K. et al. *Nat. Commun.* 11, 4699 (2020). https://doi.org/10.1038/s41467-020-18485-7
6. Pols, M. et al. *Phys. Rev. Materials* 9, 113601 (2025). https://doi.org/10.1103/mxyl-tqjb (data: Zenodo 17537415)
7. Liu, S. et al. heiDATA https://doi.org/10.11588/DATA/DSDJUD (2023).
8. Solhtalab, N. et al. *J. Phys. Chem. C* 129, 10613 (2025). https://doi.org/10.1021/acs.jpcc.5c02987 (data: heiDATA https://doi.org/10.11588/DATA/ZRN7Q7)
9. Sercel, P. C. et al. *Adv. Mater.* 37, 2415901 (2025). https://doi.org/10.1002/adma.202415901 (figure source: https://arxiv.org/abs/2412.00602).
10. Moral, R. F. et al. *Matter* 9, 102676 (2026). https://doi.org/10.1016/j.matt.2026.102676 (data: Zenodo 18025503)
11. Lee, D.-K. et al. *Nat. Commun.* 17, 10316 (2026). https://doi.org/10.1038/s41467-026-77274-w (data: Zenodo 21365239)
12. Jana, M. K. et al. *Nat. Commun.* 12, 4982 (2021). https://doi.org/10.1038/s41467-021-25149-7
13. Lu, H. et al. *J. Am. Chem. Soc.* 142, 13030 (2020). https://doi.org/10.1021/jacs.0c03899

---

*This supplement is fully AI-generated.*
