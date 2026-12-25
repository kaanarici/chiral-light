# Sources and data of article 05

This page covers the folders `05_hardware` and `05_restack`. From the repository root, run
`python3 -B repro/05_hardware/verify.py`. It computes the tilt grid, the predictions of Table 3,
the cavity roots with the second permittivity and the polymer ratios, and compares them with
`results.json`. Separate tests check the propagation code against an Airy slab, a Fresnel
calculation, energy balance, reciprocity and symmetry.

## Data in the release

|File|Content|Source and licence|
|---|---|---|
|`05_restack/inputs/mo_source.npz`|Permittivity (Fig. 1b) and workbooks of Figs. 3d–g and 4c,d|[Chen, figshare 31180018 v1](https://doi.org/10.6084/m9.figshare.31180018.v1), CC BY 4.0, converted|
|`05_restack/inputs/mo_single.npz`|Workbook of Fig. 2, single flakes|The same deposit, CC BY 4.0, converted|
|`05_restack/inputs/cnt.npz`|Eight sheets of the source data: Figs. 2a–c and 3a–e|[Doumani et al. (2023)](https://doi.org/10.1038/s41467-023-43199-x), CC BY 4.0, converted|
|`pedot_ccby.npz`|Contrast of three-layer polymer stacks in 5 nm bins|[Source data](https://doi.org/10.5281/zenodo.13318776) of [Duan, Chen and Jonsson (2025)](https://doi.org/10.1002/adma.202417024), Zenodo, registered creator "Yulong, Duan", CC BY 4.0, binned and normalized|
|`second_tensor_and_pedot.py`|Oscillator parameters of Table S1|Cited from [Margaryan et al. (2026)](https://doi.org/10.1038/s41699-026-00681-6), an article under CC BY-NC-ND 4.0|
|`fits.py`|Dispersion coefficients of quartz|Cited from [Ghosh (1999)](https://doi.org/10.1016/S0030-4018(99)00091-7)|
|`05_restack/cnt_field.py`|Dispersion coefficients of fused silica|Cited from [Malitson (1965)](https://doi.org/10.1364/JOSA.55.001205)|

`pedot_ccby.npz` comes from the folder of Figure 3a. The stacks hold three stretched PEDOT:Sulf films,
80 nm each, with axes at 0, θ and 2θ. We averaged the repeated scans of each hand in bins from 450 to
850 nm. `extinction` is the normalized transmission contrast (T_L − T_R)/(T_L + T_R), named after its
folder, whose files hold percent transmittance. `reflection` is the same ratio for reflected light after
subtracting the background of each hand. Both are dimensionless. `pedot_witness.json` holds one fit per
selected wavelength: five sheet parameters, eight single shifts in degrees, a zero shift and the largest
shift. No program in the release makes these two files. The check tests the fits against the data.

For the permittivity of Margaryan et al. we use the usual plus sign in the damping term of the
Tauc–Lorentz oscillators, where their supplement prints a minus sign. The plus sign makes the crystal passive.

## Articles that allow no derivatives

[Zhang et al.](https://doi.org/10.1038/s41467-026-77478-0), [Chu et al.](https://doi.org/10.1038/s41467-025-65310-0),
[Feng et al.](https://doi.org/10.1038/s41467-025-57649-1) and [Margaryan et al.](https://doi.org/10.1038/s41699-026-00681-6)
are published under [CC BY-NC-ND 4.0](https://creativecommons.org/licenses/by-nc-nd/4.0/). The release holds
none of their figures, files or digitized curves. For the first three it gives summary numbers and the
individual readings quoted in the article: four contrasts at ±45° and two at 0°, all from Supplementary Fig. S20
of Zhang et al.

Several intermediate results would return the readings, because a fitted curve with the shift of every point,
or the multipliers of an inequality, fixes the data behind them. Extraction writes `mo_fig4.csv`, `mo_s20.csv`
and `mo_s20_spectra.csv` to `external/zhang` on the user's computer. The rebuild writes the others, such as
`band_full.csv`, `moves.json`, `dual.json` and `twist.json`, to a temporary copy.
A script run on its own writes them to `external/zhang`. None is part of the release.

## Repeating the analysis

* Follow the publisher download and `--extract` commands printed by `bash verify.sh --full`. Keep the
  original supplementary PDF beside the extracted directory. `bash repro/05_restack/reproduce_restack.sh --rebuild`
  then regenerates the results of `05_restack` and draws the six figures. The mirror test is the exception:
  its stored points are used, and `python3 -B repro/05_restack/mirror_theorem.py --full` repeats it.
* `python3 -B repro/05_hardware/verify.py --refit` checks the hashes of the extracted files, reads S19 locally
  with Poppler, reruns the fits stored under `zhang` in up to six processes, and compares them and the
  predictions. Allow several minutes. Use the pinned NumPy and SciPy versions for comparison of local optima.
* Download **Source Data** from [Chu et al.](https://doi.org/10.1038/s41467-025-65310-0) and run
  `python3 -B repro/05_hardware/verify.py --mof external/41467_2025_65310_MOESM3_ESM.zip`. The script checks the
  digest of the ZIP and reads Fig. 3a and Supplementary Figs. 15b and 16 directly.

## How the printed curves are read

The curves of S20b,c are assigned to angles by colour, and the markers of S20d–g by their position on the angle
axis. The spread of ink in a pixel window gives an interval. Obscured readings are left out. The comparison is
retrospective, and wavelengths do not count as separate samples.

## Reading the results

* `tilt` samples every 5 nm from 500 to 675 nm, incidence azimuths in 10° steps, two film orders and three
  out-of-plane permittivities. The NA 0.85 cone uses six tilt azimuths and the 70/230 nm order. These are sampled
  maxima and not a bound over all directions.
* `prediction` uses four beam models with two starting seeds each. The m45 and p45 fields give signed contrast at
  600 nm for the −45° and +45° stacks. The even arrays use 500, 550, 600 and 650 nm in order. Single-flake swings
  are peak-to-peak differences in 15° steps. `even_after_90_average` averages the contrasts at 0° and 90° azimuth.
  `even_after_90_power_average` averages the powers of each hand first.
* In `fits.json`, `zhang.sweep` lists each candidate of Supplementary Table S7. The first integer selects the
  first (1) or wider (2) range. The ranges are our assumptions. For shared effects, the second selects a fixed (0) or
  turning (1) first film, followed by the switching element. Each pair gives the fraction of even squared error
  removed and the residual even RMS. Five opposite-angle pairs enter these scores. The optimization also uses 0° and
  −90°. `panels` gives the 0° residual RMS and the fraction removed over all seven columns.
* `controls` includes the limits of the two plate coefficients in degrees, held-out fractions in both spectral
  directions, and free-film and rotating fits. Linear-share scans give the pair for the published permittivity
  followed by the free-film pair. The two retardance parameters constrain the intercept and slope separately. Their
  sum at a band edge can exceed either limit. The 60 `scatter` fractions use seeds 100–159.
* `planted` gives the winning single-effect fit, by rounded chi-square, for data with a known error. Four of five
  planted errors were recovered. A planted gain of 0.02 was read as a polarizer error, and the set without any error
  was read as a wave-plate error. The article therefore names no cause.
* `chu.ranges` gives the lowest and highest value over 500, 550, 600, 650, 700 and 750 nm, in degrees: movement with
  the labelled zero, movement with a free zero, the fitted zero, and movement with the ±45° labels swapped. The zero
  is fitted separately at each wavelength. The tolerance uses the measured spread and the single-film floor, rounded
  to 0.0542 of the contrast plus the contrast of 5.72 mdeg. The Zhang marker comparison uses the same relative term
  with an absolute allowance of 0.001. These are numerical searches. `shared` holds one zero fitted to 73 selected
  wavelengths from 440 to 800 nm, with the RMS misfit before and after.
* `archived_only` names quantities that no program in the release regenerates: the S20a image measurements, the
  flake-order fits, three fits with free sample azimuth and the nanowire numbers. The edge angles are given after an
  aspect correction of 1.46 or 1.55 and an offset of −4.49° or −3.17°.
* `joint.json` gives the scores of the ten full joint fits with a fixed or turning entrance flake in Supplementary
  Table S8. `plate` and `pol` name the element switched between hands, and `wide_` marks the wider range for the
  metallic axis. `joint_fits.csv` lists all 140 fits of this kind. Its `zero`, `minus90` and `overall` columns are
  root-mean-square misfits, and `even` and `even_removed` describe the even part. All are scored on six left-out
  blocks of wavelengths, with the full-spectrum fit as one of the starting points.

---

*This page is fully AI-generated.*
