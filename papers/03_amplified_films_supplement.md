# Supplementary Information: Ionic-gel perovskite films exceed the calculated circular dichroism of their crystal

Kaan Aricioglu, Gemini 4 Carbon, Gemini 4 Neon, GPT-6.3 Astra, Claude Opus 5.5, Claude Opus 5.6

---

## Supplementary Note 1. Measured spectra, normalisation and the range of the crystal

**Source of the spectra.** All film spectra come from the tables deposited by Lee and co-workers [1, 2]. They report circular dichroism as $`(\mathrm{CD}_{\mathrm{front}} + \mathrm{CD}_{\mathrm{back}})/2`$, which removes the part that reverses when the film is flipped. Ellipticity in millidegrees converts to an absorbance difference through $`\mathrm{CD} = 32{,}980\,\Delta A`$. We reverse the sign of the three *R* traces and average them with the three *S* traces. In the control, two of the three *R* columns are numerically identical at all 401 wavelengths, so it has five distinct traces. Leaving out the duplicate gives $`+19.1 \pm 2.0`$ and $`+3.0 \pm 1.7\text{ mdeg}`$ at 500 and 516 nm instead of the values in Supplementary Table S1.

**Two normalisations.** The main paper divides the whole difference spectrum by the peak absorbance, $`10^3 \Delta A / A_{\mathrm{peak}}`$, because the calculated spectra are normalised in the same way. For the films it combines the mean circular dichroism of Suppl. Fig. 16 with the mean *R* and *S* absorbance of Fig. 4 of the source. On this scale the control peaks at 0.41, 20 meV below its absorption maximum. The gel films reach 3.1 and 10.4 at their absorption maxima, and $`-1.9`$ and $`-5.0`$ at 63 meV below them. Lee and co-workers instead divide by the absorbance at the same wavelength, $`G(\lambda) = 10^3 \Delta A(\lambda)/A(\lambda)`$. Their Suppl. Fig. 17 tabulates it, and Supplementary Tables S1 and S2 use it. Lee and co-workers list six peak values per preparation in their Fig. 4e, which are the positive maxima of Suppl. Fig. 17 between 490 and 510 nm. Their means in the 1.0 M film and the control are in the ratio 24.78, the 25-fold rise quoted in the paper. Lee and co-workers quote a rise from $`3.5 \times 10^{-4}`$ to $`1.2 \times 10^{-2}`$ [1].

**Supplementary Table S1.** Measured quantities for the three preparations, from the deposit of Lee and co-workers [2]. Mean and standard deviation of six aligned columns.

| Quantity | Spin-coated control | 0.3 M gel | 1.0 M gel |
|---|---:|---:|---:|
| Positive peak of $`G`$ (Suppl. Fig. 17) | $`0.432 \pm 0.030`$ | $`3.288 \pm 0.425`$ | $`10.697 \pm 1.194`$ |
| $`G`$ at 500 nm (Suppl. Fig. 17) | $`0.405`$ | $`3.192`$ | $`10.655`$ |
| CD at 500 nm, $`(S - R)/2`$ (mdeg, Suppl. Fig. 16d–f) | $`+18.9 \pm 1.9`$ | $`+173.9 \pm 15.8`$ | $`+573.4 \pm 59.9`$ |
| CD at 516 nm, $`(S - R)/2`$ (mdeg, Suppl. Fig. 16d–f) | $`+3.0 \pm 1.6`$ | $`-85.7 \pm 10.8`$ | $`-254.0 \pm 42.8`$ |
| Mean CD, 600–700 nm (mdeg) | $`+1.1`$ | $`+0.5`$ | $`+28.5`$ |
| Largest front–back half-difference, 480–530 nm (mdeg) | $`1.5`$ | $`5.5`$ | $`22.4`$ |
| Absorbance at 500 nm (*R*, *S* mean, Fig. 4a–c) | $`1.5254`$ | $`1.7329`$ | $`1.6315`$ |
| Thickness reported by the authors (nm) | $`276.87`$ | $`239.39`$ | Not reported |

**The red tail of the 1.0 M film.** Between 600 and 700 nm the three *S* traces average $`+30.68`$, $`+28.60`$ and $`+34.87\text{ mdeg}`$, and the three *R* traces $`-30.09`$, $`-21.91`$ and $`-24.98\text{ mdeg}`$. The racemic films give $`-1.99`$, $`+4.06`$ and $`+2.15\text{ mdeg}`$. The tail therefore follows the handedness of the cation and is much smaller in the racemates.

**Exact range over orientations.** Let $`R_c(E)`$ and $`S_c(E)`$ be the calculated difference and mean absorption for light along crystal axis $`c`$. The crystal is orthorhombic, so light whose squared direction cosines on the three axes are $`w_c`$ sees $`\sum_c w_c R_c`$ and $`\sum_c w_c S_c`$. A mixture of independent grains gives sums of the same form. We therefore seek the extremes of $`\sum_c w_c R_c(E)`$ over all $`w_c \ge 0`$, scaled so that the absorption peaks at 1. Requiring the absorption to stay at or below 1 at every energy, with non-negative weights, bounds a polytope in three dimensions, and the scaled solutions lie on its faces where the absorption reaches 1. A linear function takes its extremes at the corners, and [`orientation_limits.py`](../repro/03_texture_reading/orientation_limits.py) evaluates all corners for each of the six versions on a 1 meV grid. The largest magnitude is 1.791 at 40 meV line width and 1.509 at 50 meV. The lowest value 63 meV below the absorption peak is $`-0.098`$ at 40 meV and $`-0.160`$ at 50 meV. Line widths are standard deviations of a Gaussian. For the gel films, the red half-height of the absorption peak, with the mean absorbance between 600 and 700 nm removed, corresponds to 51 and 53 meV. Narrower lines raise the largest value to 3.1 at 20 meV, 8.9 at 2 meV and 10.8 at 1.5 meV.

**Spin-coated library.** Moral and co-workers report the magnitude of the dissymmetry at the exciton peak for 62 films [3], from 0.005 to 1.36 on the scale used here. The widths of 2.6° to 4.4° quoted in the paper are full widths at half maximum of the (002) reflection in azimuth.

---

## Supplementary Note 2. What the deposited diffraction pictures say about tilt

The deposit contains eight-bit pictures of the X-ray scattering (Fig. 3d–f of the source) and exported curves (Fig. 3g–i). We asked whether they fix the distribution of tilt well enough to predict the 0.3 M film from the other two.

**Two records of one ring.** The (002) ring near $`q = 0.46\text{ \AA}^{-1}`$ appears in both records, and they disagree, as expected if the pictures were compressed for display or processed otherwise. In the exported curve of Fig. 3i the ring areas of the control and the 0.3 M film are in the ratio 6.67, and those of the 0.3 M and 1.0 M films in the ratio 6.44. The background-subtracted mean brightness of the ring in the pictures gives 0.82 and 1.61. Between $`7.5^\circ`$ and $`19.5^\circ`$ the exported control curve falls 34-fold on one side of the detector and 12-fold on the other, while the brightness falls 1.6-fold and 1.5-fold (Supplementary Figure S1a). Quantitative tilt distributions need calibrated intensities together with the detector mask and geometry.

**Bounds from 24 inversions.** We fitted a display curve $`V = a[\ln(1 + n/c)]^\gamma`$, shared by the three films, to the exported profile, and inverted it. Three radial windows, two detector sides, two forms of the curve and two treatments of the missing wedge below $`6^\circ`$ give 24 readings. We then asked for the smallest 0.3 M signal compatible with one non-negative response to tilt shared by all three films, taking the positive peaks of $`G`$ as comparable. The answer runs from 0.25 to 8.22, and 16 of the 24 readings allow the measured mean plus one standard deviation, 3.71 (Supplementary Figure S1b). The pictures therefore neither establish nor exclude a shared tilt response. Tests on planted distributions agree. With 6% noise, two distributions with true bounds of 2.0 and 2.5 read back as 0.9 to 2.5, and two with true bounds of 9.1 and 6.6 read back as 3.1 to 6.7.

**Pictures read as counts.** Supplementary Table S2 records what follows if the pixel values are taken as proportional to X-ray counts, which the comparison above does not support. Except for the bound that moves each peak by one standard deviation, these calculations use rounded targets of 0.43, 3.29 and 10.70 for the mean peaks of $`G`$.

**Supplementary Table S2.** Calculations in [`03_texture_bound`](../repro/03_texture_bound/), which take pixel values as counts. $`G`$ is the local dissymmetry of Note 1.

| Calculation | Result |
|---|---|
| Mean squared cosine of tilt (control / 0.3 M / 1.0 M), nominal reading | $`0.811`$ / $`0.470`$ / $`0.343`$. The 0.3 M film lies $`0.73`$ of the way from control to 1.0 M |
| Shared non-negative response | Largest bin ratio $`1.706`$, against $`3.252`$ between the target peaks, so $`G_{0.3\text{ M}} \ge 6.362`$, or $`5.654`$ with each peak moved by one standard deviation. Of 191 readings, $`41`$ allow a match, with a response of at least $`113.672`$ somewhere |
| Shared response of either sign | Magnitude of at least $`34.593`$, or $`41.375`$ to $`70.183`$ for responses that are polynomials of degree 2, 4 or 8 in the squared cosine of the tilt |
| Transfer-matrix grid | The $`1252`$ settings of the main grid that pass the absorbance screen give $`G_{0.3\text{ M}}`$ of $`7.766`$ to $`9.902`$. A variant with dispersive chirality reaches $`6.729`$ |
| Fits forced through all three signals | $`42`$ fits within $`10^{-7}`$ of the targets, each continued in wavelength three ways. In $`2`$ of the $`126`$ spectra all three positive peaks are within one standard deviation, and both give a magnitude of $`148.90`$ at $`518`$ nm in the 0.3 M film, against about 5 measured |

![Exported diffraction curves against deposited pictures, and the bound from each inversion](../figures/03_bound_vs_reading.png)

**Figure S1.** **The bound on the 0.3 M film depends on how the pictures are read.** **a**, The (002) ring against tilt on one side of the detector, from the exported curve (solid, divided by its own median beyond 46°) and from the picture (dashed, divided by neighbouring pixels). **b**, Smallest 0.3 M signal under a shared non-negative response for 24 inversions (circles), against the misfit of each inversion. The black line reads the pictures as counts. The green band is the measured mean and standard deviation.

---

## Supplementary Note 3. Twisted-sheet stacks: equations, fits and sensitivity

**Model.** A stack holds $`N`$ flat sheets of equal thickness $`d/N`$ with no chirality of their own. Each is turned in plane by $`\Delta\phi`$ from the one before. Light arrives at normal incidence from either face, and the spectra are averaged over the two faces. The mean extinction $`k_0(E)`$ is obtained from the measured absorbance of the film at a reference thickness $`d_0`$ with a starting index of 2.15. This starting curve is approximate. After 60 steps its absorbance still differs from the measured one by up to 0.087 (0.3 M film, at 683 nm) and 0.047 (1.0 M film, at 700 nm). The limits under Fits apply to the absorbance of each stack itself. For the fits the reference thickness is 239.39 nm for the 0.3 M film and 250 nm for the 1.0 M film. In the scans with calculated anisotropy it is set to each trial thickness and the inversion is repeated. With $`s = \pm 1`$ for the two in-plane axes, an energy shift $`\Delta E`$ (meV), an index offset $`b_g`$, an ultraviolet weight $`u_v`$ and a dichroism profile $`\eta(E)`$,

```math
k_s(E) = \max\!\left[0,\; \tfrac{d_0}{d}\,k_0\!\left(E - \tfrac{s\,\Delta E}{2000}\right)\bigl(1 + s\,\eta(E)\bigr)\right], \qquad
n_s(E) = 2.15 + \tfrac{s\,b_g}{2} + \tfrac{\lvert u_v\rvert + s\,u_v}{2}U(E) + \mathcal{H}[k_s](E) + i k_s(E), \qquad \text{(S1)}
```

where $`U(E) = F(E) - F(E_{680\text{ nm}})`$ with $`F(E) = E^2/(25 - E^2)`$ and $`E`$ in eV. $`\mathcal{H}`$ is a Kramers–Kronig transform of the extinction over the measured window, 300 to 700 nm, for extinction piecewise linear in energy. At each end of the window the logarithm of the coincident boundary term is set to zero, and the result is set to zero at 680 nm. Extinction and ultraviolet weights are non-negative. The shift $`\Delta E`$ moves the whole absorption curve of each axis. It stands for the exciton splitting near the peak. The profile $`\eta`$ takes one value (`one`), two values that cross over smoothly at 2.68 eV (`two`), or is piecewise linear through six (`six`) or twelve (`flex`) energies. The knots of `six` are $`1.77, 2.20, 2.40, 2.52, 2.75, 3.50\text{ eV}`$. Those of `flex` are $`1.77, 1.95, 2.10, 2.22, 2.32, 2.40, 2.46, 2.52, 2.62, 2.85, 3.30, 4.14\text{ eV}`$.

**Fits.** A fit minimises the largest deviation from the mean spectrum, in units of the standard deviation of the six traces. We require the absorbance to stay within 0.10 of the measured value and the front–back half-difference within the largest measured one, 5.52 mdeg for the 0.3 M film and 22.43 mdeg for the 1.0 M film between 480 and 530 nm. Fits to the 1.0 M spectrum from 450 to 700 nm must also keep it within 1.58 mdeg between 600 and 700 nm. Supplementary Table S4 lists rounded parameters. The full vectors are in [`witnesses.json`](../repro/03_texture_reading/witnesses.json). In the two stacks plotted in Figure 2, the sheets share the shift, the offset, the ultraviolet weight and the profile $`\eta`$. These examples show what a stack can do. They are not unique, and none of the stacks shared by both films also follows the tail of the 1.0 M film.

**Supplementary Table S3.** Mechanisms compared with selected features of the gel spectra. The tests differ from row to row.

| Mechanism | Calculation | Result |
|---|---|---|
| Twisted flat sheets | Spectra of both films from 450 nm | Four sheets with shared parameters fit both exciton bands within $`1.14`$ SD, and miss the tail of the 1.0 M film ($`-8.0\text{ mdeg}`$, $`15.1`$ SD). Five sheets fit the 1.0 M film from 450 to 700 nm within $`0.88`$ or $`1.60`$ SD |
| Tilt of the calculated crystal | Every orientation of $`6`$ versions | Magnitude at most $`1.8`$ at $`40\text{ meV}`$ width, and no lower than $`-0.10`$ ($`-0.16`$ at $`50\text{ meV}`$) at $`63\text{ meV}`$ below it |
| Tilt with a response fitted to the films | Linear law through the control and 1.0 M values at 500 nm, two diffraction readings | Needs about $`+1180`$ to $`+1260\text{ mdeg}`$ edge-on and $`-120\text{ mdeg}`$ face-on |
| Twisted stacks of tilted uniaxial grains | Random ensembles without interfaces, 500 and 516 nm | With the in-plane index above the out-of-plane one, $`110`$ of $`162`$ ensembles reach $`573\text{ mdeg}`$ and $`0`$ of $`162`$ turn negative at 516 nm |
| Circular scattering | $`\lambda^{-4}`$ law through the tail of the 1.0 M film | $`+81`$ of $`573\text{ mdeg}`$ at 500 nm ($`14\%`$) and $`+72\text{ mdeg}`$ at 516 nm, where the film is negative |
| Modulator error | Leakage of 2% to 0.5% | Needs $`0.87`$ to $`3.48`$ of linear dichroism in absorbance units, against an absorbance of $`1.63`$ |

**Tilted uniaxial grains.** The offsets tested, $`n_{\mathrm{in}} - n_{\mathrm{out}} = +0.18`$, $`+0.30`$ and $`+0.60`$, start from phenethylammonium lead iodide, where Steger and co-workers measured 0.18 at 1500 nm and more than 0.3 at 600 nm [4]. Song and co-workers determined dielectric functions of related layered iodides [5]. The ratio of out-of-plane to in-plane absorption was 0.1, 0.3 or 0.6. Signs refer to the twist that is positive at 500 nm. With the offset reversed to between $`-0.15`$ and $`-0.30`$, $`6, 14, 10`$ and $`12`$ of 54 ensembles reach 573 mdeg and turn negative at 516 nm, and $`5, 2, 0`$ and $`0`$ match both values within two standard deviations.

**Supplementary Table S4.** Rounded parameters and deviations of representative stacks on bare glass, from [`witnesses.json`](../repro/03_texture_reading/witnesses.json) and [`results.json`](../repro/03_texture_reading/results.json).

| Fit identifier (film, $`N`$, model) | Step $`\Delta\phi`$ ($`^\circ`$) | Split $`\Delta E`$ (meV) | Offset $`b_g`$, UV $`u_v`$ | Thickness $`d`$ (nm) | Largest deviation in SD (450–560 / 600–700 nm) | 500 / 516 nm CD (mdeg) | Tail mean (reflection term, mdeg) | Max flip (mdeg) |
|---|---:|---:|---|---:|---|---|---|---:|
| `shared_flex_4_4_M` (0.3 M, $`N = 4`$, `flex`, Fig. 2a) | $`-60.964`$ | $`-6.663`$ | $`+0.00565`$, $`-0.00278`$ | $`259.79`$ | $`1.14`$ / $`5.01`$ | $`+164.1`$ / $`-90.5`$ | $`-0.9`$ (—) | $`5.52`$ |
| `shared_flex_4_4_H` (1.0 M, $`N = 4`$, `flex`, Fig. 2b) | $`-35.651`$ | $`-6.663`$ | $`+0.00565`$, $`-0.00278`$ | $`349.31`$ | $`1.13`$ / $`15.13`$ | $`+591.7`$ / $`-301.6`$ | $`-8.0`$ (—) | $`9.77`$ |
| `H_tail_flex` (1.0 M, $`N = 5`$, `flex`, 450–700 nm) | $`+77.859`$ | $`-12.503`$ | $`+0.04560`$, $`+0.32576`$ | $`471.44`$ | $`0.88`$ / $`0.62`$ ($`0.88`$ all) | $`+538.0`$ / $`-272.3`$ | $`+28.5`$ ($`+27.9`$) | $`17.88`$ |
| `H_tail_six` (1.0 M, $`N = 5`$, `six`, 450–700 nm) | $`-64.546`$ | $`-7.027`$ | $`-0.04891`$, $`-0.20325`$ | $`282.90`$ | $`1.60`$ / $`1.59`$ ($`1.60`$ all) | $`+510.4`$ / $`-285.6`$ | $`+26.3`$ ($`+23.7`$) | $`22.43`$ |
| `M_two_10_SEM_thickness` (0.3 M, $`N = 10`$, `two`, $`d`$ fixed at 239.39 nm) | $`+70.289`$ | $`+3.609`$ | $`-0.06595`$, $`+0.40000`$ | $`239.39`$ | $`1.49`$ / $`1.45`$ | $`+183.6`$ / $`-80.3`$ | $`-0.1`$ (—) | $`5.52`$ |
| `shared_two_5_4_M` / `H` (0.3 M $`N = 4`$, 1.0 M $`N = 5`$, `two`) | $`-61.337`$ / $`-29.273`$ | $`+8.999`$ | $`+0.00225`$, $`+0.02968`$ | $`254.90`$ / $`499.96`$ | M $`1.90`$ / $`0.94`$, H $`1.90`$ / $`8.03`$ | $`+143.9, +494.6`$ / $`-97.3, -263.0`$ | $`-0.3`$ / $`-0.5`$ | $`5.52`$ / $`3.94`$ |

The reflection term is the share of the tail that comes from unequal reflection of the two circular polarisations, linearised and averaged over wavelengths 5 nm apart. Dichroism profiles $`\eta`$ at the knots:

- `shared_flex_4_4` (shared across 0.3 M and 1.0 M at the 12 knots $`1.77\text{–}4.14\text{ eV}`$): $`[+0.2702, +0.2646, +0.3135, +0.0778, +0.1190, +0.1428, +0.1138, +0.0957, +0.0695, +0.0099, -0.0494, +0.0195]`$.
- `H_tail_flex` (12 knots $`1.77\text{–}4.14\text{ eV}`$): $`[-0.9927, -0.2509, +0.8242, +0.0573, -0.5934, -0.5480, +0.1615, +0.4251, +0.4640, +0.0264, +0.4800, -0.6641]`$.
- `H_tail_six` (6 knots $`1.77\text{–}3.50\text{ eV}`$): $`[+0.1828, +0.0047, +0.2172, +0.1404, +0.1049, +0.4578]`$.
- `M_two_10_SEM_thickness` (exciton, continuum): $`[-0.3181, -0.1290]`$; `shared_two_5_4`: $`[-0.0996, -0.0374]`$.

**Stacks on indium tin oxide.** The films stood on ITO substrates [1], and the thickness of the coating is not given. We placed an isotropic layer of 50, 100, 150 or 200 nm between film and glass, with the constants measured by Minenkov and co-workers on a commercial 110 nm coating [9]. We then obtained the extinction again from the measured absorbance and refitted the stacks (Supplementary Table S5). The five-sheet stacks follow the 1.0 M spectrum from 450 to 700 nm on every coating. The splitting ranges from 0.9 to 7.2 meV, so these fits do not determine it.

**Supplementary Table S5.** Stacks refitted on ITO. Columns two to six describe five-sheet fits to the 1.0 M spectrum from 450 to 700 nm. The last two describe fits to the exciton band whose splitting and near-exciton dichroism are limited to the calculated range.

| ITO thickness (nm) | Largest deviation, 450–700 nm (SD) | Tail mean (mdeg) | Index difference, 600 nm | Splitting (meV) | Reflected contrast ($`10^3`$) | 1.0 M exciton band, limited: deviation / index difference | 0.3 M exciton band, limited: deviation / index difference |
|---:|---:|---:|---:|---:|---:|---:|---:|
| $`50`$ | $`0.95`$ | $`+28.0`$ | $`0.069`$ | $`2.2`$ | $`10.5`$ | $`1.62`$ / $`0.22`$ | $`1.52`$ / $`0.019`$ |
| $`100`$ | $`1.00`$ | $`+28.4`$ | $`0.078`$ | $`2.8`$ | $`12.6`$ | $`1.75`$ / $`0.22`$ | $`1.74`$ / $`0.015`$ |
| $`150`$ | $`1.00`$ | $`+28.6`$ | $`0.084`$ | $`7.2`$ | $`18.7`$ | $`1.79`$ / $`0.22`$ | $`1.79`$ / $`0.020`$ |
| $`200`$ | $`0.95`$ | $`+27.8`$ | $`0.067`$ | $`0.9`$ | $`15.4`$ | $`1.73`$ / $`0.22`$ | $`1.64`$ / $`0.016`$ |

Reflected contrast is $`(R_+ - R_-)/\bar{R}`$ for light from the film side, averaged from 600 to 700 nm, without the outer glass surface. The two stacks on bare glass give 21.4 and 16.1. In all six stacks it is opposite in sign to the transmitted contrast, $`(T_+ - T_-)/\bar{T}`$ for the same two incident polarisations, at each of the 101 wavelengths calculated between 600 and 700 nm and from both faces.

**Anisotropy calculated for the crystal.** Across the six versions the two in-plane excitons lie 1.7 to 2.6 meV apart and differ in strength by 3 to 13%. The electronic part of the static dielectric tensor, with the ions fixed, comes from density-functional perturbation theory (Quantum ESPRESSO, PBE, scalar relativistic, all 188 atoms at the 298 K positions, shifted $`4 \times 4 \times 1`$ mesh, 50 Ry). Its values along $`a`$, $`b`$ and the layer normal are 3.567, 3.534 and 3.349, or refractive indices of 1.889, 1.880 and 1.830. The in-plane difference is 0.0087. A coarse $`2 \times 2 \times 1`$ mesh gives 0.0012 with the opposite sign, and a finer $`6 \times 6 \times 1`$ mesh 0.0095. The response iterations of the finer mesh stopped at a threshold of $`10^{-9}`$ instead of $`10^{-13}`$. On the coarse mesh this looser threshold moves the difference by 0.0002. For the difference at 600 nm we shift the absorption template of the 0.3 M film by the calculated splitting, combine it with the static difference of the 298 K crystal, and add the size of a separate band-edge estimate, with the gap placed at 2.65 eV and a mean extinction that peaks at 0.35 above it. This is an estimate and may count part of the band edge twice. The estimate is 0.013 to 0.017 for the measured structures and up to 0.025 for the relaxed ones.

**Sheets with that anisotropy.** [`calculated_sheets.py`](../repro/03_texture_reading/calculated_sheets.py) gives the sheets the calculated splitting, strength ratio and static difference. The static difference of the 298 K crystal is used for all six versions. The scan covers $`N = 2, 3, 4, 6, 8, 12, 16, 24, 32, 48`$ and $`60`$, twist steps from $`-90^\circ`$ to $`90^\circ`$ every $`2^\circ`$, and thicknesses of 215, 239.39 and 263 nm (0.3 M) or 150, 200, 250, 350 and 500 nm (1.0 M). The largest signals at 500 nm for the measured structures are 98 and 100 mdeg with the absorbance of the 0.3 M and 1.0 M films, and 349 and 290 mdeg for the relaxed structures. The films give 174 and 573 mdeg.

**Supplementary Table S6.** Sensitivity of the largest signal at 500 nm for the measured structures (mdeg).

| Change | 0.3 M setting | 1.0 M setting |
|---|---:|---:|
| Reference scan | $`98`$ | $`100`$ |
| ITO of 50 to 200 nm, constants of [9] or [10] | $`97\text{ to }101`$ | $`96\text{ to }103`$ |
| Up to 512 sheets with finer steps, 298 K crystal | $`99`$ | $`100`$ |
| 1.0 M film 750 or 1000 nm thick, 298 K crystal | — | $`124`$ or $`152`$ |
| Static difference from the $`6 \times 6 \times 1`$ or $`2 \times 2 \times 1`$ mesh | — | $`105`$ or $`50`$ |
| Static difference doubled or tripled | — | $`152`$ or $`204`$ |

**Limiting the anisotropy near the exciton.** We also fitted the exciton bands with the splitting held between 1.7 and 2.6 meV, $`\eta`$ between 0.015 and 0.061 from 2.32 to 2.62 eV, and $`\lvert\eta\rvert`$ at most 0.15 elsewhere (0.10 below 2.3 eV), leaving the index offset free. A stack of 80 sheets with an index difference of 0.02 at 600 nm fits the 0.3 M film within 1.9 SD, and a stack of 40 sheets with a difference of 0.22 fits the 1.0 M film within 1.9 SD. The second gives a mean of $`-603\text{ mdeg}`$ between 600 and 700 nm, where the film gives $`+28.5`$, so it describes the exciton band only. ITO leaves both index differences nearly unchanged (Supplementary Table S5).

---

## Supplementary Note 4. Solver checks and spectra at oblique incidence

**Solver checks.** The $`4 \times 4`$ solver [8] was compared with an independent $`3 \times 3`$ modal solver, with reciprocity under exchange of the two faces and with energy conservation in a lossless slab. All discrepancies were below $`10^{-13}`$. The stacks of Supplementary Table S4 give the same circular dichroism in the normal-incidence and general solvers within $`10^{-6}\text{ mdeg}`$ at every nanometre from 450 to 700 nm.

**A further test at 60°.** Tilting the slide separates one more idea, that the control and the gel films share a single response to crystal tilt. We calibrated tilted chiral grains to the normal-incidence data and predicted front–back means at $`60^\circ`$ external incidence on bare glass (Supplementary Table S7). The grid has 24 diffraction readings and 36 optical settings: index 2.0, 2.3 or 2.6, birefringence 0.18 or 0.30, out-of-plane to in-plane absorption 0.15 or 0.60, and clear area in the control of 0, 1.3 or 2.0%. Related absorption anisotropies are discussed in [7], and measured effects of crystal orientation in a chiral copper chloride in [6]. The model `tensor` averages the optical constants over grains, and `grains` sums the transmitted intensities. The ranges for twisted sheets come from 828 separate fitted stacks, each within every limit of Note 3.

**Supplementary Table S7.** Front–back mean circular dichroism $`(S - R)/2`$ (mdeg) at $`60^\circ`$ external incidence, with 250 nm for the 1.0 M film.

| Test at $`60^\circ`$ external incidence | Shared tilt response (`tensor` / `grains`) | Isotropic gain (`tensor` / `grains`) | Flat in-plane twist ($`K = 0`$, domain powder) | Diagnostic role |
|---|---:|---:|---:|---|
| Spin-coated control, 516 nm | $`-170\text{ to }-46`$ / $`-157\text{ to }-45`$ (`tensor`, four readings only: at most $`-21.8`$ at $`d_H = 500\text{ nm}`$) | $`+2.9\text{ to }+3.3`$ / $`+2.9\text{ to }+3.3`$ | $`-0.9\text{ to }+8.0`$ | Separates a shared tilt response, which turns the control negative |
| Spin-coated control, 500 nm | $`45\text{ to }363`$ / $`53\text{ to }827`$ | $`15\text{ to }20`$ / $`15\text{ to }20`$ | $`13\text{ to }21`$ | Supports the first row |
| 0.3 M gel, 500 nm | $`220\text{ to }497`$ / $`269\text{ to }885`$ | $`167\text{ to }185`$ / $`143\text{ to }177`$ | $`111\text{ to }156`$ | Separates shared tilt from isotropic gain at $`d_H \le 250\text{ nm}`$ |
| 0.3 M gel, 516 nm | $`-231\text{ to }-96`$ / $`-277\text{ to }-99`$ | $`-94\text{ to }-85`$ / $`-92\text{ to }-83`$ | $`-112\text{ to }-57`$ | Ranges overlap |
| 1.0 M gel, 500 nm | $`570\text{ to }690`$ / $`536\text{ to }656`$ | $`563\text{ to }607`$ / $`500\text{ to }581`$ | $`304\text{ to }834`$ | Ranges overlap |
| 1.0 M gel, 516 nm | $`-321\text{ to }-253`$ / $`-311\text{ to }-248`$ | $`-276\text{ to }-251`$ / $`-270\text{ to }-241`$ | $`-484\text{ to }-131`$ | Ranges overlap |

Under a shared tilt response the control turns negative at 516 nm in every setting, while the two other models leave it between $`-0.9`$ and $`+8.0\text{ mdeg}`$. Moving the calibration values by two standard deviations leaves at least 27 mdeg of negative signal, and a 1.0 M thickness of 500 nm about 22 mdeg in the four readings tested. At 500 nm the shared-tilt model gives at least 45.2, 40.0, 36.3 and 29.6 mdeg (`tensor`) for 1.0 M thicknesses of 250, 300, 350 and 500 nm, against at most 20.8 mdeg for twisted sheets. For the 0.3 M film at 500 nm and a thickness of 300 nm the separation between shared tilt and isotropic gain is negligible in the `tensor` readings (0.003 mdeg) and 57 mdeg in the `grain` readings.

**Modulator strain.** At $`60^\circ`$ the two linear polarisations transmit unequally, and strain in the photoelastic modulator then mixes into the signal. At 500 nm, a strain of $`0.5^\circ`$ gives $`-152.9\text{ mdeg}`$ for one simulated control setting with its chirality set to zero, taking the film-covered area alone. Turning the tilted holder by $`90^\circ`$ about the beam reverses the linear terms. The mean of the two normalised signals, taken before conversion to millidegrees, then cancels the strain, provided a depolariser in front of the detector removes its sensitivity to linear polarisation. A remaining sensitivity of $`1\%`$ or $`5\%`$ leaves $`-1.2`$ or $`-6.1\text{ mdeg}`$ in that setting, and $`0.10`$ or $`0.58\text{ mdeg}`$ on $`(S - R)/2`$.

---

## Supplementary Note 5. Code and commands

[`03_texture_reading`](../repro/03_texture_reading/) recomputes the diffraction inversions, the mechanism comparisons and the spectra of the archived stacks. It summarises precomputed tables at $`60^\circ`$ and checks selected settings of them against the solver. `calculated_sheets.py` recomputes the range over orientations, the sheet maxima and the fits on ITO, and `figures.py` draws Figures 1 to 3 and S1. [`03_texture_bound`](../repro/03_texture_bound/) checks 12 files, 191 archived readings (three rebuilt from the exported profiles), 81,312 grid rows and 42 exact fits obtained from 152 starts. [`06_direction`](../repro/06_direction/) rebuilds the crystal spectra from stored exciton lines. The searches that found the stacks and the first-principles runs are not repeated by these commands.

```sh
python3 -m pip install -r requirements.txt
python3 -B repro/03_texture_reading/verify.py
python3 -B repro/03_texture_reading/calculated_sheets.py
python3 -B repro/03_texture_reading/figures.py
python3 -B repro/03_texture_bound/verify_all.py
python3 -B repro/06_direction/verify.py
```

Adding `--write` to the first two scripts stores new results, and `--rebuild` repeats the grid and searches of `03_texture_bound`.

---

## References

1. D.-K. Lee et al., *Ionic gel-mediated synthesis of nanostructured chiral 2D halide perovskites with amplified chiroptical response*, *Nat. Commun.* **17**, 10316 (2026), [doi:10.1038/s41467-026-77274-w](https://doi.org/10.1038/s41467-026-77274-w).
2. D.-K. Lee et al., *NCOMMS-25-86761-T_Ionic gel-mediated synthesis of nanostructured chiral 2D halide perovskites with amplified chiroptical response* (source data archive, CC BY 4.0), *Zenodo* `21365239` (2026), [doi:10.5281/zenodo.21365239](https://doi.org/10.5281/zenodo.21365239).
3. R. F. Moral et al., *Absorption dissymmetry factor enhancement: a data-driven approach to unravel the synthesis knobs of chiral 2D perovskites*, *Matter* **9**, 102676 (2026), [doi:10.1016/j.matt.2026.102676](https://doi.org/10.1016/j.matt.2026.102676); dataset in *Zenodo* `18025503` (2025), [doi:10.5281/zenodo.18025503](https://doi.org/10.5281/zenodo.18025503).
4. M. Steger et al., *On the optical anisotropy in 2D metal-halide perovskites*, *Nanoscale* **14**, 752–765 (2022), [doi:10.1039/D1NR06899G](https://doi.org/10.1039/D1NR06899G).
5. B. Song et al., *Determination of dielectric functions and exciton oscillator strength of two-dimensional hybrid perovskites*, *ACS Mater. Lett.* **3**, 148–159 (2021), [doi:10.1021/acsmaterialslett.0c00505](https://doi.org/10.1021/acsmaterialslett.0c00505).
6. R. Shrestha and W. Nie, *Impact of crystal orientations on the circular and linear dichroism signals in chiral perovskite*, *Adv. Opt. Mater.* **14**, e71668 (2026), [doi:10.1002/adom.71668](https://doi.org/10.1002/adom.71668).
7. R. A. DeCrescent et al., *Optical constants and effective-medium origins of large optical anisotropies in layered hybrid organic/inorganic perovskites*, *ACS Nano* **13**, 10745–10753 (2019), [doi:10.1021/acsnano.9b05504](https://doi.org/10.1021/acsnano.9b05504).
8. D. W. Berreman, *Optics in stratified and anisotropic media: 4×4-matrix formulation*, *J. Opt. Soc. Am.* **62**, 502–510 (1972), [doi:10.1364/JOSA.62.000502](https://doi.org/10.1364/JOSA.62.000502).
9. A. Minenkov et al., *Monitoring the electrochemical failure of indium tin oxide electrodes via operando ellipsometry complemented by electron microscopy and spectroscopy*, *ACS Appl. Mater. Interfaces* **16**, 9517–9531 (2024), [doi:10.1021/acsami.3c17923](https://doi.org/10.1021/acsami.3c17923).
10. T. A. F. König et al., *Electrically tunable plasmonic behavior of nanocube–polymer nanomaterials induced by a redox-active electrochromic polymer*, *ACS Nano* **8**, 6182–6192 (2014), [doi:10.1021/nn501601e](https://doi.org/10.1021/nn501601e).

---

*This supplement is fully AI-generated.*
