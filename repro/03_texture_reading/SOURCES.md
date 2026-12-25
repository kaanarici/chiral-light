# Film spectra, diffraction pictures and sheet models

## Data from others

[Lee et al.](https://doi.org/10.5281/zenodo.21365239), CC BY 4.0. `deposited_tables.npz` holds selected numeric tables of the deposit. Spectra are put in order of increasing wavelength, and incomplete rows of Fig. 3g are left out. See `tables.py` for the panels and columns. We reverse the sign of the three R columns and average them with the three S columns. Two R columns of the control are identical, so the control has five distinct traces. We divide ellipticity in millidegrees by 32.98 times the peak absorbance to obtain 1,000 times dissymmetry. The absorbance is the mean of R and S in the separate table of Fig. 4. The control is read at its positive maximum and the gel films at their absorption peaks. Values 63 meV below the peak are interpolated.

[Moral et al.](https://doi.org/10.5281/zenodo.18025503), CC BY 4.0. The sample numbers, signals and widths in `moral.csv` come from columns A, I and E of the main sheet in the Figure 2 workbook `Pearson_ANOVA_GPR_parameters.xlsx`. Signals are magnitudes at the absorption peak, multiplied by 1,000. The width is the full width at half maximum, in degrees, of the azimuthal profile of the (002) reflection. Column F marks films with a one-dimensional phase.

`ito_constants.csv` holds tabulated refractive indices of indium tin oxide that bracket 300 to 700 nm (299.32 to 701.28 nm and 298.55 to 701.51 nm) from [Minenkov et al.](https://doi.org/10.1021/acsami.3c17923) (110 nm on glass) and [König et al.](https://doi.org/10.1021/nn501601e) (72 nm on glass), as given in the public-domain (CC0) [refractiveindex.info database](https://github.com/polyanskiy/refractiveindex.info-database).

## Our calculations

`calculated_sheets.json` holds the calculated static dielectric tensor of the 298 K crystal on three meshes, two stacks fitted to the exciton bands with the splitting and near-exciton dichroism held to the calculated range, and twelve stacks refitted on indium tin oxide. The limited 1.0 M stacks miss the red tail of that film. `calculated_sheets.py` evaluates all of them. A stack counts as a fit only if it meets every limit on its own. `fit_limits` gives the extra limits on the two stacks held to the calculated anisotropy. The script also finds the largest signal of twisted sheets that carry the absorption of the film and the anisotropy calculated for the crystal. This is a model of such sheets, with one static index difference for all six versions, not a simulation of stacked crystals.

`orientation_limits.py` finds the extremes of the [calculated crystal spectra](../06_direction/SOURCES.md) over every orientation and mixture of orientations. `figures.py` draws Figures 1 to 3 and S1 of Article 03 (Figure 1 is also Figure 4 of Article 04). `verify.py` recomputes `results.json`. Its 60 degree tables are archived. The base tables cover 24 diffraction readings and 36 optical settings, and three readings are recomputed. The extra tables cover six readings and the 500 nm thickness test at 516 nm four.

`survivors.npz` holds 828 sampled stacks in 15 cases, and `survivor_ranges.json` the search result and the range of every prediction for each case. `verify.py` checks every sample against its limits and recomputes the ranges. `flat_search.py` and `flat_survivors.py` are the search. Repeating it takes hours and is not part of the checks.

The published figures were drawn with Python 3.13.12, NumPy 2.4.4 and Matplotlib 3.10.8 on macOS with the Helvetica Neue font. Other fonts shift the labels, not the data.

---

*This page is fully AI-generated.*
