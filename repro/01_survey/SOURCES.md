# Diffraction survey

Run `python3 -B repro/01_survey/verify.py` from the repository root. It recomputes every
number in `results.json` from the CSV files. Proportions carry 95% Wilson intervals.
The files store screen verdicts, votes and predictions. They cannot repeat peak detection,
read a CIF, compare reference cells or run a classifier.

## Reading the tables

* `archive.csv` has one row for each of the 92,552 opXRD entries, in archive order. Record names
  omit `pattern_` and `.json`. Equal `xy` codes mean equal hashes of the angle and intensity
  arrays. Equal `intensity` codes mean equal intensity arrays, and they share a numbering with the
  groups in `crystal.csv`. The `w` columns give the stored wavelengths in Å. The two peak bits
  record whether one of the six strongest peaks of a frame lies in the 5.85–6.40 Å spacing window
  at 1.54439 or 1.23984 Å, with a prominence above 10% of the smoothed intensity range.
  `verify.py` uses them as a separate check on the series already on a copper grid. The
  assignments themselves come from the angle grids and endpoint peaks in
  `../01_opxrd/overlay/runs.csv`.
* `affine_pairs.csv` lists 41 pairs of patterns that match after a fitted scale and offset, in no
  particular order, with the residual in units of local noise and the ratio of the two intensity
  ranges.
* `grids.csv` gives the largest deviation from a six-decimal q grid at 1.54439 Å and at 1.23984 Å.
  Exact divisors of 1.54439 Å would pass the same test.
* `columns.csv` covers the 1,426 paired `pdCIF` loops (1,320 files) among the 5,329 COD entries
  tagged as powder diffraction in December 2026. `integers` and `poisson` are the two votes on the
  column order. "Observed" means the column under a `_pd_meas_` or `_pd_proc_` intensity tag. The
  smooth columns say whether each profile lacks point-to-point noise, and the roughness columns
  give that noise relative to the intensity range. A loop is called swapped if at least one vote
  says so and none says the opposite, the observed column is smooth and the calculated column is
  not. One such loop marks the file. `peak_table` marks three lists of discrete reflections (COD
  7707495, 7707496 and 7707497), which are left out of the rates for continuous paired files. Two
  of them count among the 1,147 profiles of the CrystalDB smoothness screen. The weight misfits
  are the median relative deviations of w·I or w·√I from a constant, whichever is smaller, for I
  from either column. They do not vote, and both columns can fall below 2%. The remaining columns
  give CrystalDB membership, the five-column layout, the software named in the file (`TOPAS`,
  `other` or `missing`), and anonymous codes for the publication and for groups of publications
  that share authors.
* `swapped.csv` lists the 41 swapped files and, separated by spaces, every opXRD CNRS record whose
  angles and intensities equal their observed column. Three files have none. COD 7232572 and
  7232574 share one profile, which CNRS holds twice.
* `cod_1575052_columns.csv` holds the profile of COD 1575052 as deposited, for Figure 2a.
* `crystal.csv` contains the 3,758 CrystalDB records we screened. Two RRUFF records with fewer
  than 50 points were left out. `axis_review` separates patterns whose structure fits another
  wavelength from those whose reference cell differs from the cell in the sample header. For COD
  rows, `cnrs` lists every opXRD CNRS record with the same intensity array, separated by spaces.
* `benchmarks.csv` lists the CNRS records in the opXRD part of three evaluation sets, with blanks
  for records from other subsets.
* `small.csv` gives the screens that applied to each pattern of six deposits. They contain no
  structures, so the wavelength test does not apply. The combined count of 957 entries in
  `results.json` includes Dara twice, directly and through CrystalDB.
* `calibration.csv` gives errors on the scoring half by screen and presumed class (1 for a planted
  fault or a calculated column, 0 for a pattern taken as good). `swapped_file` marks both columns
  of COD 7232574, 7249693 and 7718265, which are swapped files and are left out of the rates.
  `scale.csv` gives the verdict of the wavelength test on stored patterns and on two planted
  errors. Only patterns that were consistent as stored enter the planted count.
* `planted.csv` stores OpenAlphaDiffract outcomes as bits (1 for a correct crystal system, 2 for a
  correct space group, 3 for both, blank where the pattern could not be scored). Structure and
  crystal-system codes are anonymous. `opxrd_10keV_label` multiplies the wavelength by
  1.23984/1.54439. `ka1` and `ka2` replace the nominal 1.541838 Å by a single copper line.
  `natural.csv` compares corrected with stored wavelengths on labelled opXRD records. Intervals
  use 4,000 bootstrap draws of whole reference structures with seed 0, and p values come from
  exact two-sided McNemar tests without correction for multiple tests. `informed.csv` stores top-1
  extinction-group outcomes for the six models released with InformedXRD on RRUFF-473.

`../01_opxrd/figure1_profiles.csv` holds the mean of the last five frames of LBNL-A runs 0 and 39,
for Figure 1c and d.

## Overlay tables in `../01_opxrd/overlay/`

Angles are in degrees and wavelengths in Å. An empty cell means that no value applies. "Cu" stands
for the scale computed at 1.54439 Å and "native" for the 10 keV scale at 1.23984 Å.

`patterns.csv` has one row for each of the 71,362 records in eight subsets.

|Column|Meaning|
|---|---|
|`file`|Record name in the opXRD archive|
|`representative`|First record with the same angles and intensities, the record itself if none came before|
|`pattern_sha256`|SHA-256 hash of the angle and intensity arrays|
|`file_sha256`|SHA-256 hash of the original JSON file|

`runs.csv` has one row for each of the 85 series in LBNL-A and LBNL-B.

|Column|Meaning|
|---|---|
|`subset`, `run`|Subset and series number|
|`entries`, `new_distinct`|Frames, and frames that do not repeat an earlier record|
|`declared`|Wavelength stored in the archive|
|`axis_wavelength`|Wavelength that belongs to the stored angles, empty if open|
|`action`|`recover_q` (compute q at 1.54439 Å), `retain` (keep 1.23984 Å) or `review` (open)|
|`format`|Original file format|
|`n_angles`, `first_angle`, `last_angle`|Size and ends of the angle grid|
|`grid_sha256`|SHA-256 hash of the angle grid|
|`endpoint_representative`, `distinct_endpoint`|First series with the same endpoint frames, and whether that is the series itself|
|`q_error_beam`, `q_error_ka1`, `q_error_mean`, `q_error_ka2`|Largest deviation from a six-decimal q grid (Å⁻¹) at 1.23984 Å, at 1.54056 Å, at the 2:1 mean of the copper lines and at 1.54439 Å|
|`replay_error_deg`|Largest difference between the stored angles and those the parser formula gives from the rounded q|
|`roundtrip_error`|Largest change in q (Å⁻¹) after converting to 10 keV angles and back|
|`grid`|Result of the grid test, `Cu` or `angular` (uniform in 2θ)|
|`window`|Number of frames in the endpoint mean|
|`cu_angle`, `native_angle`|Most prominent endpoint peak in the copper window (13.85–15.1) and in the 10 keV window (11.1–12.2)|
|`cu_score`, `native_score`|Prominence of those peaks in units of point-to-point noise|
|`peak`|Call from the endpoint peaks, `Cu`, `10keV` or `unresolved`|
|`strict_peak`, `last5_peak`, `all_frame_peak`|The same call with the window edges excluded, from the last five frames of the endpoint mean, and from the mean of all frames|
|`blocks_Cu`, `blocks_native`, `blocks_unresolved`|The same call counted over complete blocks of 50 distinct frames, from the end backwards|
|`classification`|Final scale. A copper grid decides, otherwise the endpoint peak|

`empa.csv` has one row for each distinct EMPA pattern in the six blocks compared.

|Column|Meaning|
|---|---|
|`index`, `block`|Record number and block of record numbers|
|`role`|`candidate` (four mixed lead-halide blocks), `negative` (block 216–240) or `positive` (perovskite block 41–81)|
|`label`, `sg`|Deposited compositions and space groups|
|`hit`, `pairs`|Whether a peak pair passes the test, and how many do|
|`low`, `high`|Angles of the most prominent pair|
|`offset_deg`|Angle of the upper peak minus the second-order angle predicted from the lower one, in degrees|
|`other_squared_orders`|Values of h² + k² + l² among 2, 3, 5, 6, 8 and 9 for which another peak fits the same cubic cell|
|`pbi2`|Whether a peak lies within 0.2 of 12.7, near the first PbI₂ line|

`usc.csv` has one row for each of the 95 USC patterns whose aluminium label carries space group 25.
Peaks were sought on a logarithmic intensity scale unless stated otherwise.

|Column|Meaning|
|---|---|
|`index`|Record number|
|`action`|Always `review`. The deposited label is kept|
|`deposited_al_spacegroup`, `al_fraction`|Deposited space group and phase fraction of aluminium|
|`host_composition`, `host_spacegroup`, `host_a_A`|Deposited composition, space group and cubic cell edge (Å) of the other phase|
|`peak_111_deg`|The single peak between 42.5 and 43.5|
|`fcc_a_from_43`|Cell edge (Å) if that peak is an fcc 111 line measured with copper Kα₁|
|`fcc_other_hits`|Other lines of that cell with a peak within 0.30|
|`n_al`, `al_111` to `al_400`|Number of fcc aluminium lines with a peak within 0.30, and the result for each line|
|`coincidences`|Angles of the peaks that match an aluminium line|
|`linear_hits`|Aluminium lines matched in a second search on the linear intensity scale|
|`near_si400`|Whether a peak lies within 0.30 of the silicon 400 line|
|`near_33`, `near_43`, `near_45_8`, `near_50`, `near_61_7`, `near_89`, `near_94`|Whether a peak lies within 0.5 of 33, 43, 45.8, 50.08, 61.7, 89.15 and 94.29|
|`breaks`|Number of places where the angle steps back or repeats between scan segments|
|`peaks`|Angles of all peaks found|

## Source terms and attribution

The tables are modified selections and summary statistics. Two measured opXRD means and one
COD profile are included for the figures. No other profiles, structures, third-party code,
papers or model weights are included. [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)
applies to the following deposits and their respective contributions.

* Hollarek and Friederich with the opXRD contributors, [opXRD](https://doi.org/10.5281/zenodo.15298026).
* Srivastava, [RealBind](https://doi.org/10.5281/zenodo.23142866), and Paschapur,
  [evaluation cohort](https://doi.org/10.5281/zenodo.24844357).
* Garel and Parouty, [alloy library](https://doi.org/10.5281/zenodo.8025653).
  Bickmore, Terry and Eberl, [mineral mixtures](https://doi.org/10.5281/zenodo.23692859).
  Fei, McDermott, Rom, Wang and Ceder, [DARA](https://doi.org/10.5281/zenodo.17410051).
  Morales-Cantero et al., [LC3 cement](https://doi.org/10.5281/zenodo.7761337).
  Edelman et al., [P2 series](https://doi.org/10.5281/zenodo.21443806).
* Friedman et al., [InformedXRD benchmarks](https://huggingface.co/datasets/informedxrd/informedxrd-benchmarks).
  Underlying patterns retain their source terms.

Jiang et al., [CrystalDB v1.0](https://doi.org/10.5281/zenodo.24652819),
specifies per-source rights in RIGHTS_AND_LICENSES.md. Its opXRD and DARA
contributions use CC BY 4.0. [COD](https://www.crystallography.net/cod/) is
[CC0](https://creativecommons.org/publicdomain/zero/1.0/). COD numbers identify
the corresponding structure publications. COD 1575052 belongs to L. Liu et al.,
[Nanoscale 17, 11049 (2025)](https://doi.org/10.1039/D5NR00443H). CrystalDB documents
citation guidance for the [RRUFF Project](https://www.rruff.net/about/) and no clear
redistribution grant. [POWBASE](https://www.cristal.org/powbase/add.html) specifies
noncommercial use, no data massaging and citation. For these two sources the tables hold only
anonymous screen results, test outcomes and group codes.

Software and models used upstream include Szymanski's
[XRD-AutoAnalyzer](https://github.com/njszym/XRD-AutoAnalyzer/blob/main/LICENSE)
(MIT for software, no separate grant assumed for example spectra),
[XRDBench](https://github.com/compasszzn/XRDBench) and
[InformedXRD checkpoints](https://huggingface.co/informedxrd/informedxrd-checkpoints)
(MIT), and UChicago Argonne's
[OpenAlphaDiffract](https://huggingface.co/linked-liszt/OpenAlphaDiffract)
(BSD 3-Clause).

---

*This page is fully AI-generated.*
