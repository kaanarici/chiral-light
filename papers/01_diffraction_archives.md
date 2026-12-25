# Numerical fingerprints expose a wavelength mismatch in 57,870 open diffraction patterns and swapped columns in refinement files

Kaan Aricioglu, Gemini 4 Carbon, Gemini 4 Neon, GPT-6.3 Astra, Claude Opus 5.5, Claude Opus 5.6

## Abstract

Two entries decide what an archived powder X-ray pattern means: the wavelength that goes with the angles, and the column that holds the measurement. We show that both can be wrong at scale, and that the stored digits reveal it without a crystal structure. In opXRD, 57,870 of 92,552 patterns hold diffraction angles computed for copper radiation at 1.54439 Å under a 1.23984 Å synchrotron label. Inverted at the copper wavelength, the angles return momentum transfers that end after six decimals, to the limit of double precision. All 36 series of iodide–bromide perovskite films then show a peak at 5.90–6.30 Å, close to the published cubic lattice constants of 5.93–6.27 Å. Read with the stored label, every lattice spacing comes out 19.7% too small. An error of that size, applied to 688 mineral patterns, cuts the crystal-system accuracy of a published classifier from 57.8% to 33.0%, only one correct pattern above always naming the commonest system. In the Crystallography Open Database, 41 of 1,317 files with continuous paired profiles hold a smooth curve in the observed column and the scatter of a measurement in the calculated one. The final classification does not use the least-squares weights stored in those files. In all 35 swapped files where they match a column, the closer match is the calculated column. Thirty-seven of the swapped curves recur in opXRD, in 38 records marked as experimental. We release tables that recover the momentum transfer, identify the swapped columns and group the duplicates.

---

In angle-dispersive powder diffraction, a pattern becomes a set of lattice spacings only through the wavelength. Bragg's law turns each deflection angle $`2\theta`$ into a momentum transfer $`q = (4\pi/\lambda)\sin\theta`$ or a spacing $`d = 2\pi/q`$. If the angles were computed for one wavelength and the file states another, every spacing is scaled by the same wrong factor. The peaks stay sharp and the profile looks normal, so the error is easy to miss.

Open collections now supply the measured patterns on which machine-learning methods are tested. The Crystallography Open Database (COD) [10] and RRUFF [11] pair structures with diffraction data, opXRD [1, 2] brings together 92,552 patterns from several laboratories, and CrystalDB [8] combines such sources into benchmark tasks. Several groups have already repaired parts of these data. InformedXRD [4] tabulated the stored wavelengths of opXRD and removed duplicates with conflicting labels. RealBind [5] tested recorded wavelengths against known structures. Yadav [6] corrected reversed copper lines, Paschapur [9] converted the patterns to a common copper scale, and AlphaDiffract [7] reported calculated profiles among RRUFF test data.

The wavelength repairs work from the stored values or, in RealBind, from a known crystal structure. Three quarters of opXRD consists of time series recorded while perovskite films crystallized, and these carry no phase label. Refinement files pose a different problem. They store the observed and the calculated profile side by side, and exchanging the two columns hardly changes the reported quality of fit. Here we use the numbers themselves: how the angles were rounded, how the intensities scatter, and which column the statistical weights follow.

## Most opXRD patterns hold copper angles under a synchrotron label

Two of the opXRD subsets, LBNL-A and LBNL-B, contain 85 perovskite film series measured at a photon energy of 10 keV, a wavelength of 1.23984 Å [2]. All 68,322 of their patterns carry that label. The conversion code explains why the label does not fit most of them [3]. When the largest value on the horizontal axis of a `.csv` file is below 60, the parser takes the axis to be momentum transfer and converts it to copper angles at 1.54439 Å. A later step writes the synchrotron wavelength into the record and leaves the angles unchanged. Files in `.dat` format keep their original angles.

The conversion leaves an exact trace. The source tables evidently held $`q`$ to six decimals. Inverting the stored angles $`x_i`$ at a trial wavelength gives $`q_\lambda(x_i) = (4\pi/\lambda)\sin(x_i/2)`$, and at the wavelength used in the conversion the results end after six decimals. At 1.54439 Å the largest deviation from a six-decimal grid is below $`2 \times 10^{-15}\text{ \AA}^{-1}`$ on all eight `.csv` grids, the limit of double precision. At the synchrotron wavelength, at copper $`K\alpha_1`$ and at the weighted copper mean it exceeds $`4.9 \times 10^{-7}\text{ \AA}^{-1}`$, as for arbitrary numbers (Figure 1b). Of 200,001 five-decimal trial wavelengths between 0.5 and 2.5 Å, 1.54439 Å is the only one that passes on the `.csv` grids, and none passes on the `.dat` grids.

![Endpoint peak positions, the six-decimal test, and two runs before and after conversion to momentum transfer](../figures/01_opxrd_figure1_axes.png)

**Figure 1. Two angle scales share one wavelength label.** **a**, Position of the endpoint peak in the 85 series of LBNL-A and LBNL-B, all labelled 1.23984 Å. Circles mark series on the copper scale and triangles mark series on the 10 keV scale. Two series on a copper grid have no clear endpoint peak (squares) and are assigned from the grid and from earlier frames. Five `.dat` series stay unresolved (crosses). **b**, Largest deviation from a six-decimal $`q`$ grid at four trial wavelengths, one point for each of the eight `.csv` grids. The 2:1 mean is $`(2 \times 1.54056 + 1.54439)/3`$ Å. **c**, Runs 0 and 39 of LBNL-A as stored, each the mean of its last five frames, scaled separately and offset. **d**, The same two profiles in momentum transfer, with run 0 read at 1.54439 Å and run 39 at 1.23984 Å. Grey lines mark nine reflections found in both.

The physics agrees. LBNL-B films are $`\mathrm{MAPb(I}_{1-x}\mathrm{Br}_x)_3`$ with $`x`$ from 0 to 1 [2], for which cubic lattice constants from 6.27 to 5.93 Å have been reported [12]. We looked for the pseudocubic 100 reflection at spacings of about 5.85–6.40 Å, reading the angles at either wavelength. At 1.54439 Å all 36 LBNL-B series show it, at 5.90–6.30 Å. At the stored 1.23984 Å none of the 36 series meets the rule for assigning the peak, and the same peaks would mean 4.74–5.06 Å, far below any lattice constant in this family. The same argument removes the exact half and third of 1.54439 Å, which preserve a six-decimal grid by arithmetic but would halve or third the spacing. The two scales even meet inside one subset. As stored, run 0 of LBNL-A shows its perovskite peak at 14.09° and run 39 at 11.38°. Converted to $`q`$ at their own wavelengths, nine reflections of the two runs agree to within 1.6% (Figure 1c,d).

Sixty-seven of the 85 series, all of them from `.csv` files, are on the copper scale. They hold 57,870 patterns, 62.5% of opXRD (Table 1). Read at the stored label, their momentum transfer is 24.6% too large and their spacings 19.7% too small. Computing $`q`$ at 1.54439 Å recovers the six-decimal values to double precision, and we supply the axis wavelength for each of these series. Thirteen of the 18 `.dat` series show the perovskite peak where a 10 keV beam puts it. Five have no decisive peak, and we leave their axis open.

**Table 1.** Angle scale of the 85 series in LBNL-A and LBNL-B (Supplementary Note 1).

|Group|Series|Patterns|Axis|
|---|---:|---:|---|
|LBNL-A, `.csv`|31|29,105|Compute $`q`$ at 1.54439 Å|
|LBNL-B, `.csv`|36|28,765|Compute $`q`$ at 1.54439 Å|
|LBNL-A, `.dat`, perovskite peak at 10 keV|13|8,026|Keep 1.23984 Å|
|LBNL-A, `.dat`, no decisive peak|5|2,426|Open, for beamline review|
|All|85|68,322|—|

## An error of this size brings a classifier down to within one pattern of the majority baseline

None of the 57,870 patterns has a phase label. The opXRD records in the evaluation sets of InformedXRD [4], RealBind [5] and Paschapur [9] all come from the CNRS and HKUST subsets, so the mismatch does not enter those scores. The affected series could still reach a model through pretraining, or once they receive labels. The summary of one public preprocessing pipeline already lists 56,123 opXRD patterns at 1.23984 Å in three groups whose ranges and steps fit the affected grids, a number equal to the distinct patterns among them (Supplementary Note 2).

To measure what the error does to a working model, we applied it to 688 mineral patterns from RRUFF [11] and scored the released OpenAlphaDiffract checkpoint [7]. At the nominal wavelength the model finds the crystal system in 57.8% of patterns and the space group in 38.8%. With the opXRD-sized error of 19.7% in spacing, the figures drop to 33.0% and 6.4%. Always naming the commonest crystal system would score 32.8%, or 226 patterns against the model's 227. Smaller errors matter too. An error of −2% in spacing already costs 5.8 points in crystal system and 7.4 points in space group (Supplementary Note 2).

A second irregularity in the opXRD wavelengths is far milder. In 12,618 patterns two wavelengths are stored and the primary one is the longer. For 3,040 of them the pair equals the copper entry in the software's own lookup table, which lists $`K\alpha_2`$ before $`K\alpha_1`$, against the usual order [3, 21]. The remaining 9,578 came through the reader for STOE instruments. Of these, 9,568 hold the pair 1.20839 and 1.20793 Å, close to the gallium $`K\beta`$ radiation that opXRD reports for its gallium-jet source [2]. The archive alone does not say which order that instrument intended. The two copper lines differ by 0.25% in wavelength, and substituting either for their weighted mean produced no significant change in OpenAlphaDiffract accuracy on RRUFF. The order matters for angles that were computed. In LBNL-D the angles were computed from $`q`$ at 1.54439 Å, so sorting the pair and reading the axis at $`K\alpha_1`$ would introduce a new 0.25% error. The wavelength that made the grid has to travel with it.

## Forty-one refinement files have their observed and calculated columns swapped

A powder refinement file in the COD often stores two profiles against the same angles: the observed intensities, as measured or after processing, and the curve calculated from the refined model. Counting leaves random scatter in the first, while the second is smooth. We read all 5,329 COD entries tagged as powder diffraction in December 2026, and, for 531 of them that showed no pair, the linked reflection file. In 1,320 we found paired profiles of at least 200 points. Three hold lists of discrete reflections, which leaves 1,317 continuous pairs.

In 41 of these 1,317 files (3.1%), the scatter sits in the wrong column. The observed column (`_pd_proc_intensity_total` in every case) is smooth, and the calculated column (`_pd_calc_intensity_total`) scatters like a measurement. We conclude that the two were exchanged. In 23 of the 41, more than 99% of the calculated values are whole numbers. COD 1575052 [20] shows the pattern plainly: its first observed value is 10109.49352 and its first calculated value is 10162 (Figure 2a). We classified 1,010 files as correctly ordered and left 266 undecided, because the tests did not settle them.

![A swapped file, the scatter of both columns across the database, and the match of stored weights](../figures/01_opxrd_figure2_columns.png)

**Figure 2. Scatter and weights identify swapped columns.** **a**, Part of COD 1575052 [20] as deposited. The observed column is smooth and the calculated column, offset by 350, carries the noise. **b**, Point-to-point scatter relative to the intensity range in each of the 1,423 paired loops of the 1,317 files. All 41 swapped files lie above the diagonal. **c**, Median relative misfit between the stored least-squares weights and the reciprocal of each column (or of its square root), for loops in which at least one column fits to better than 2%. In **b** and **c**, values below the plotted range sit on the axes.

A second record in the same files supports the call. Refinement programs often weight each point by the reciprocal of its observed intensity and store those weights. The final classification does not use the weights. In 464 of the correctly ordered files they match the reciprocal of a column, or of its square root, to better than 2%, and the closer match is the observed column every time. In 35 of the 41 swapped files they match as well, and there the closer match is the calculated column every time (Figure 2c). Eleven of the undecided files show the same reversed match and are likely further cases.

The usual quality-of-fit numbers barely register the swap, because the squared difference between two columns is the same in either order. The weighted profile residual $`R_{wp}`$ changes by a median of 0.008 percentage points when the 41 files are put right, and by 0.101 in the largest case. The noise is another matter. The scatter estimated from the observed column is too low by a median factor of about 2,300.

The 41 files come from 20 publications. Nine of the files name TOPAS as their refinement software, and the other 32 leave the software fields empty. We called no swap in the 938 files whose software fields hold another entry, 203 of which stayed undecided. We have not identified the export step responsible.

The swapped curves travel. CrystalDB includes all 41 files, which hold 40 distinct curves. Thirty-seven of these appear value for value, angles and intensities, in 38 of the 1,052 records of the CNRS subset of opXRD (3.6%), marked as experimental (Table 2). RealBind and the Paschapur cohort each include 28 of the 38 records (Supplementary Note 4). A noise model or a denoiser trained on these patterns would learn from a refinement curve instead of a measurement.

Elsewhere, mismatches between angles and wavelength were rare. Where a structure allowed the test, a different wavelength fitted better in 2 of 629 COD patterns in CrystalDB, both of which also occur in the CNRS subset. In RRUFF, tested at the usual copper wavelength, 2 of 558 patterns were flagged. Their reference cells differ from the cells recorded for the samples, so neither establishes a wavelength error. Six further experimental deposits with 766 patterns [14–19] raised no flag in the screens that applied to them (Supplementary Note 4).

**Table 2.** What the screens found in each collection (Supplementary Note 4).

|Collection|Screen|Tested|Found|Share|
|---|---|---:|---:|---|
|opXRD, all patterns|Copper angles under a synchrotron label|92,552|57,870|62.5%|
|COD in CrystalDB|Structure fits a different wavelength|629|2|0.32%|
|COD, continuous paired profiles|Observed and calculated columns swapped|1,317|41|3.1%|
|opXRD, CNRS subset|Same curves as the swapped COD files|1,052|38|3.6%|
|Six other deposits|Grid, line order, noise, clipping and copies, as applicable|766|0|0.0%|

## Copies, processed profiles and labels to keep in view

We decoded all 92,552 opXRD patterns and hashed their angle and intensity arrays. They contain 88,484 distinct patterns and 4,068 exact repeats. A further 41 match another pattern once scale and offset are fitted. The repeats follow whole experiments. Half of LBNL-D is a copy of the other half, one LBNL-A run duplicates another in full, and two LBNL-A runs share their first 870 frames (Supplementary Note 3). A random split can therefore place the same measurement in training and test. Whole runs, and any runs that share a frame, belong on the same side of a split.

The HKUST-B subset contains 499 patterns marked as experimental. In 414 of them the intensities peak at exactly 100, are stored to three decimals and include runs of at least three exact zeros. The peaks have an analytic shape. In 154 scans, at least three separate windows can be fitted on alternate points by a pair of Gaussians in the 2:1 ratio of the copper lines, and the fit then reproduces the points left out to within 0.002 on the scale of 100 (Figure 3). Raw counting data do not look like this. A test of noise models should leave the 414 patterns out.

![Two HKUST-B profiles, a Gaussian doublet fit, the share of exact zeros, and peak widths](../figures/01_opxrd_figure3_hkust_b.png)

**Figure 3. Analytic peaks and exact zeros in HKUST-B.** **(a)** Scan 0, with a baseline of exact zeros, above scan 12, with a fluctuating background. **(b)** A 2:1 pair of Gaussians fitted to alternate points (filled) in scan 0, compared with the points left out (open). The lower panel shows the difference, with dashed lines at $`\pm 2 \times 10^{-3}`$. **(c)** Share of exact zeros in each scan, grouped by the number of windows that pass the fit. Diamonds mark medians. **(d)** Fitted peak widths (FWHM) in scan 0 and a Caglioti curve through them.

Two labelled subsets repay a second look (Figure 4). In EMPA, 137 of 163 distinct patterns from four blocks labelled as mixed lead halides show a peak between 13.5° and 16.5° together with one near the position of its second order, the arrangement also seen in all 41 patterns of a perovskite block. Some reflections of $`\mathrm{PbBr}_2`$ and $`\mathrm{PbCl}_2`$ fall at these angles [22], so the pair does not identify a perovskite by itself, and the blocks are best evaluated separately. In USC, a study of copper–nickel and copper–aluminium alloys [2], 95 labels place aluminium in the orthorhombic space group 25, whereas the metal is face-centred cubic [24]. Our search found the aluminium 111 line in none of the 95 patterns. If the single peak near 43° is the 111 line of a copper-type cell, that cell grows with the labelled aluminium fraction (Pearson $`r = 0.971`$) and extrapolates to $`3.6146 \pm 0.0009\text{ \AA}`$ at zero aluminium, against 3.6150 Å for pure copper [23]. A solid solution of aluminium in copper would behave this way. We flag the 95 labels for review and leave them as deposited.

![EMPA profiles, peak pairs by block, and the inferred cell edge against aluminium fraction in USC](../figures/01_opxrd_figure4_phases.png)

**Figure 4. Peak pairs in EMPA and the inferred copper-type cell in USC.** **a**, EMPA patterns 0 and 123, with the low-angle peak and the peak near its second-order position circled, and pattern 216, which has no pair that passes the test. **b**, Patterns with such a pair in four blocks labelled as mixed lead halides (blue, 137/163 in total), a further mixed-halide block (grey, 0/25) and a perovskite block (green, 41/41). **c**, Cell edge of 95 USC patterns, assuming that the peak at 42.5–43.5° is an fcc 111 line and the radiation copper $`K\alpha_1`$, against the aluminium fraction in the label ($`r = 0.971`$). The line is a least-squares fit, dashed where extrapolated. The diamond is a reference value for copper, 3.615 Å [23].

## Discussion

Archived numbers keep a record of how they were made. Six decimals of $`q`$ survive a change of units, counting noise survives a change of column name, and stored weights can still follow the data they were computed from. These traces located a mismatch covering 62.5% of a public archive and swapped columns in a second one. The smooth curves from those files also appear in CrystalDB and opXRD, and two benchmark cohorts include affected opXRD records.

Both faults are repairable. The copper-scale series regain the six-decimal momentum transfer behind their angles, which puts 57,870 time-resolved patterns on a common axis with other data. The swapped files need only their columns read in the other order. The accompanying tables give the axis wavelength of the 80 series we could assign, the test results for each paired COD profile, the 41 swapped files with their opXRD copies, and the duplicate groups, and they leave the original archives untouched.

Four checks would catch these faults when data enter a repository. Test the angles for a rounded $`q`$ grid before attaching a wavelength. Compare the scatter of paired profiles, and check which column the weights follow. Store the wavelength that produced an angle grid next to the grid itself. Hash the arrays, and keep whole runs together when splitting.

## Limits

The accuracy loss was measured by altering the wavelength of mineral patterns, since the affected series have no labels to score. The effect on pretraining is untested. The 41 swapped files are those that the profiles alone could decide, without confirmation from the depositors, and 266 files remain undecided. The COD search covered entries tagged as powder diffraction, including neutron data, and RRUFF was read through published copies. Detector images and simulated collections were outside this study.

## Methods

**Angle scales.** All 11 angle grids of LBNL-A and LBNL-B were tested at 200,001 five-decimal wavelengths from 0.50000 to 2.50000 Å. A wavelength was rejected as soon as the six-decimal residual of one of eight sampled angles reached $`10^{-12}\text{ \AA}^{-1}`$, and the survivors were checked on the full grid. Endpoint peaks were sought in the mean of the last five (LBNL-A) or fifty (LBNL-B) frames, between 13.85° and 15.1° for the copper scale and between 11.1° and 12.2° for the 10 keV scale (Supplementary Note 1).

**Classifiers.** Wavelength errors were applied to measured RRUFF patterns before scoring. Accuracy changes of OpenAlphaDiffract between two wavelengths carry 95% intervals from 4,000 bootstrap draws of whole reference structures and exact two-sided McNemar tests, without correction for the number of tests (Supplementary Note 2).

**Copies.** The archive was read in full, all 92,552 records, from a download whose MD5 checksum matches the Zenodo file. Angle and intensity arrays were hashed with SHA-256. For the eight subsets other than INT, CNRS and LBNL-C, 71,362 records, we also hashed the original files (Supplementary Note 3).

**Column order.** A file counts as swapped if, in one of its profile pairs, whole numbers or Poisson-sized scatter single out the calculated column as the measurement, neither test contradicts this, the observed column is smooth and the calculated one is not. The thresholds were fixed before the full COD search. The final rule uses only the profiles. An earlier exploratory analysis of part of the files had also used the weights, and we report their agreement with the final calls separately (Supplementary Note 4).

**Profiles and phases.** Gaussian doublets, peak pairs and cell edges were fitted to the archived profiles (Supplementary Note 5).

## Data and code

Tables and scripts are in [`../repro/01_opxrd/`](../repro/01_opxrd/) and [`../repro/01_survey/`](../repro/01_survey/). Sources, terms of use and table definitions are listed in [`../repro/01_survey/SOURCES.md`](../repro/01_survey/SOURCES.md), and Supplementary Note 6 explains how to apply and check them.

## References

1. D. Hollarek and P. Friederich, *opXRD: Open Experimental Powder X-ray Diffraction Database*, *Zenodo* (2025), CC BY 4.0, [doi:10.5281/zenodo.15298026](https://doi.org/10.5281/zenodo.15298026).
2. D. Hollarek et al., *opXRD: Open Experimental Powder X-Ray Diffraction Database*, *Adv. Intell. Discov.* **2**, e202500044 (2026), [doi:10.1002/aidi.202500044](https://doi.org/10.1002/aidi.202500044).
3. AIMat Lab, *opXRD (`processors/contribs.py`)* and *`xrdpattern` 0.9.7* (`csv_parser.py`, `dat_parser.py`, `stoe_parser.py`, `xray.py`, `master.py`), *GitHub* (2025), [github.com/aimat-lab/opXRD](https://github.com/aimat-lab/opXRD/blob/4f6ac334e5f1b1407be0e3264580ff5882c8e478/processors/contribs.py#L28-L46) and [github.com/aimat-lab/xrdpattern](https://github.com/aimat-lab/xrdpattern/tree/0fdce76db0f0406b8b27692ccc6be15825065b69).
4. E. G. Friedman et al., *InformedXRD: Reproducible Benchmarks and Physics-Informed Evaluation for Powder Diffraction Symmetry Classification*, *arXiv* (2026), [doi:10.48550/arXiv.2611.01525](https://doi.org/10.48550/arXiv.2611.01525).
5. P. Srivastava, *RealBind: a leakage-controlled benchmark for crystal-structure retrieval from measured PXRD and Raman spectra (release, data arrays and trained models)*, *Zenodo* (2026), CC BY 4.0, [doi:10.5281/zenodo.23142866](https://doi.org/10.5281/zenodo.23142866).
6. N. Yadav, *Method dependence and instrument-function sensitivity of crystallite sizes from laboratory powder patterns: an analysis of the opXRD database*, v1.3, *Zenodo* (2026), [doi:10.5281/zenodo.24147645](https://doi.org/10.5281/zenodo.24147645).
7. N. Andrejevic et al., *AlphaDiffract: Automated Crystallographic Analysis of Powder X-ray Diffraction Data*, *arXiv* (2026), [doi:10.48550/arXiv.2603.23367](https://doi.org/10.48550/arXiv.2603.23367).
8. L. Jiang et al., *CrystalDB v1.0: experimental diffraction, reference structures and eight task datasets*, *Zenodo* (2026), [doi:10.5281/zenodo.24652819](https://doi.org/10.5281/zenodo.24652819).
9. K. Paschapur, *Checkpoints, measured cohort and predictions for: Physics-informed augmentation improves space-group classification of measured powder diffraction patterns*, *Zenodo* (2026), CC BY 4.0, [doi:10.5281/zenodo.24844357](https://doi.org/10.5281/zenodo.24844357), with code at [doi:10.5281/zenodo.24208530](https://doi.org/10.5281/zenodo.24208530).
10. S. Gražulis et al., *Crystallography Open Database – an open-access collection of crystal structures*, *J. Appl. Crystallogr.* **42**, 726–729 (2009), [doi:10.1107/S0021889809016690](https://doi.org/10.1107/S0021889809016690).
11. B. Lafuente, R. T. Downs, H. Yang, and N. Stone, *The power of databases: The RRUFF project*, in *Highlights in Mineralogical Crystallography*, *De Gruyter*, pp. 1–30 (2015), [doi:10.1515/9783110417104-003](https://doi.org/10.1515/9783110417104-003).
12. K. Fykouras et al., *Disorder to order: how halide mixing in $`\mathrm{MAPbI}_{3-x}\mathrm{Br}_x`$ perovskites restricts MA dynamics*, *J. Mater. Chem. A* **11**, 4587–4597 (2023), [doi:10.1039/D2TA09069D](https://doi.org/10.1039/D2TA09069D).
13. caobin, *opxrd_hkust_expdata*, *Hugging Face* (2025), [doi:10.57967/hf/7265](https://doi.org/10.57967/hf/7265).
14. E. Garel and J.-L. Parouty, *Accelerated exploration of multinary systems*, *Zenodo* (2022), CC BY 4.0, [doi:10.5281/zenodo.8025653](https://doi.org/10.5281/zenodo.8025653).
15. B. Bickmore, L. Terry, and D. Eberl, *XRPD data for "Deep Learning for Phase Picking in X-Ray Powder Diffraction Analysis of Mineral Mixtures"*, *Zenodo* (2026), CC BY 4.0, [doi:10.5281/zenodo.23692859](https://doi.org/10.5281/zenodo.23692859).
16. Y. Fei et al., *Supplementary Data for "Dara: Automated multiple-hypothesis phase identification and refinement from powder X-ray diffraction"*, *Zenodo* (2025), CC BY 4.0, [doi:10.5281/zenodo.17410051](https://doi.org/10.5281/zenodo.17410051).
17. N. J. Szymanski et al., *Probabilistic deep learning approach to automate the interpretation of multi-phase diffraction spectra*, *Chem. Mater.* **33**, 4204–4215 (2021), [doi:10.1021/acs.chemmater.1c01071](https://doi.org/10.1021/acs.chemmater.1c01071) ([`XRD-AutoAnalyzer`](https://github.com/njszym/XRD-AutoAnalyzer)).
18. A. Morales-Cantero et al., *Raw data for: In situ synchrotron powder diffraction study of LC3 cement activation at very early ages by C-S-H nucleation seeding*, *Zenodo* (2024), CC BY 4.0, [doi:10.5281/zenodo.7761337](https://doi.org/10.5281/zenodo.7761337).
19. D. Edelman et al., *Dataset for "Electrochemical and thermal control of continuous phase transitions in P2-$`\mathrm{Na}_x\mathrm{Ni}_{1/3}\mathrm{Mn}_{2/3}\mathrm{O}_2`$"*, *Zenodo* (2026), CC BY 4.0, [doi:10.5281/zenodo.21443806](https://doi.org/10.5281/zenodo.21443806).
20. L. Liu et al., *Defective plane induced fractal TON zeolites for efficient hydroisomerization of long-chain hydrocarbons*, *Nanoscale* **17**, 11049–11059 (2025), [doi:10.1039/D5NR00443H](https://doi.org/10.1039/D5NR00443H), deposited as [COD 1575052](https://www.crystallography.net/cod/1575052.html).
21. S. P. Ong et al., *`pymatgen` `WAVELENGTHS` table*, *pymatgen* (2022), [content.schrodinger.com](https://content.schrodinger.com/Docs/r2022-1/python_api/_modules/pymatgen/analysis/diffraction/xrd.html).
22. National Bureau of Standards, *NBS Monograph 25*, [Sec. 12, p. 23 (1975)](https://nvlpubs.nist.gov/nistpubs/Legacy/MONO/nbsmonograph25-12.pdf#page=33) and [Sec. 17, p. 43 (1980)](https://nvlpubs.nist.gov/nistpubs/Legacy/MONO/nbsmonograph25-17.pdf#page=49).
23. R. A. Robie, P. M. Bethke, M. S. Toulmin, and J. L. Edwards, *X-ray crystallographic data for minerals*, U.S. Geological Survey [Report TEI-830, p. 9 (1963)](https://pubs.usgs.gov/tei/830/report.pdf#page=9).
24. R. W. G. Wyckoff, *Crystal Structures*, 2nd ed., vol. 1, pp. 7–83, Interscience (1963), aluminium entry as [COD 9008460](https://www.crystallography.net/cod/9008460.html).

---

*This paper is fully AI-generated.*
