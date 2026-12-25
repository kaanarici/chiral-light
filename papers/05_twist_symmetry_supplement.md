# Supplementary Information: Opposite twists of mirror-symmetric sheets give exactly opposite circular contrast, reflections included

Kaan Aricioglu, Gemini 4 Carbon, Gemini 4 Neon, GPT-6.3 Astra, Claude Opus 5.5, Claude Opus 5.6

## Supplementary Note 1: The mirror theorem and the angular law

### Extensions of the theorem

The proof in the main paper compares the whole physical situation with its mirror image. The following cases use the same step.

- **Reflected power.** The mirror also carries the reflected waves over and preserves their total power. For the light of condition 3, reflected into an isotropic medium, $`R_L(\theta_1,\dots,\theta_N)=R_R(-\theta_1,\dots,-\theta_N)`$.
- **Fixed mixtures.** Let patch $`j`$ carry the weight $`w_j`$ at both twists and let the patches add in power. The powers of each patch obey equation (1), and so do the weighted sums. If the weights differ between the two twists, the step fails. Patches that interfere with each other need the mirror to map the whole lateral structure and the field.
- **Oblique light.** If the plane of incidence is the plane of $`M`$, the mirror keeps the direction of the beam and exchanges the hands. Equation (1) then holds at that angle of incidence. A ray outside the plane is carried into a different ray, and only the pair of rays together reverses. A cone of rays whose powers add therefore reverses when each ray and its mirror partner carry equal weight, while a single tilted ray generally does not.
- **Rigid rotation.** At normal incidence, turning the whole stack and turning the circular light are equivalent, and a turn of circular light changes only its phase. The contrast of two sheets thus depends on their relative twist alone.

The contrast of the reflected light is defined where that power is not zero. A magnetization along the beam is reversed by $`M`$, so a fixed longitudinal magnetization breaks this mirror.

### Numerical test

[`mirror_theorem.py`](../repro/05_restack/mirror_theorem.py) draws random stacks and computes both members of each pair. A sheet has one to three layers at a wavelength of 600 nm. Base thicknesses are 5 to 150 nm, and patches scale them by factors of 0.8 to 1.2. Each permittivity is a full $`3\times3`$ tensor. Its two in-plane diagonal real parts start from uniform draws in $`[-12,12]`$ and $`[-4,16]`$. A symmetric matrix of random normal numbers and a random non-negative absorbing part are added. The tensors that meet condition 1 commute with the mirror and may have their optic axis tilted inside its plane. Isotropic layers of up to 400 nm with random indices follow each sheet. Table S1 gives the results for 2,000 pairs of each kind.

**Table S1.** Even part $`|C(+\theta)+C(-\theta)|/2`$ in random stacks, 2,000 pairs per row, from [`mirror.json`](../repro/05_restack/results/restack/mirror.json). Mirror pairs obey equation (1) or one of the extensions above. In changed pairs one element of the comparison differs.

|Kind of stack|Comparison|Median contrast magnitude|Median even part|Largest even part|
|---|---|---:|---:|---:|
|Two sheets|Mirror pair|0.057|$`1.6\times10^{-15}`$|$`4.1\times10^{-14}`$|
|Two sheets, reflected light|Mirror pair|0.009|$`8.8\times10^{-17}`$|$`3.4\times10^{-14}`$|
|Three to six sheets|Mirror pair|0.157|$`2.0\times10^{-15}`$|$`2.0\times10^{-13}`$|
|Two to five thickness patches, fixed weights|Mirror pair|0.053|$`1.1\times10^{-15}`$|$`2.8\times10^{-13}`$|
|Oblique light in the entrance mirror plane|Mirror pair|0.077|$`1.1\times10^{-16}`$|$`8.2\times10^{-15}`$|
|Rays placed symmetrically about that plane|Mirror pair|0.058|$`8.8\times10^{-17}`$|$`3.8\times10^{-15}`$|
|One angle misplaced by 1°|Changed|0.059|0.0010|0.083|
|Patch weights change|Changed|0.049|0.0026|0.225|
|One tilted ray|Changed|0.061|0.0089|0.453|
|Magnetized sheets|Changed|0.067|0.0184|0.588|
|Elliptical light|Changed|0.087|0.0283|0.169|
|No vertical mirror|Changed|0.104|0.0541|0.836|

The changes were drawn as follows: one angle misplaced by $`1^\circ`$; independent random patch weights at the two twists; one ray $`10^\circ`$ from the axis and $`45^\circ`$ out of the entrance mirror plane; an antisymmetric permittivity of magnitude $`0.1`$; a linearly polarized share of 5% to 20% for each hand, fixed to the entrance sheet; and sheets of one absorbing layer whose real and imaginary permittivities have different in-plane axes. These last sheets are centrosymmetric and hence non-chiral, but no mirror containing the beam leaves them unchanged.

### Angular law for two slabs

Consider two uniform coherent slabs, each with one pair of orthogonal linear axes common to transmission and reflection. In the axes of the entrance slab let its transmission be $`t=\mathrm{diag}(t_1,t_2)`$ and its reflection seen from the cavity $`r=\mathrm{diag}(r_1,r_2)`$. In the axes of the exit slab let its reflection seen from the cavity be $`s=\mathrm{diag}(\sigma_1,\sigma_2)`$ and its transmission $`u=\mathrm{diag}(u_1,u_2)`$. A gap with one-way phase $`\delta`$ multiplies $`s`$ by the round-trip factor $`e^{2i\delta}`$ and the field that reaches the exit slab by $`e^{i\delta}`$, which is included in $`u`$. The matrix

```math
R(\theta)=\begin{pmatrix}\cos\theta&\sin\theta\\-\sin\theta&\cos\theta\end{pmatrix}
```

takes field components from the entrance axes to the exit axes. Summing the round trips, whose series converges when the spectral radius of $`r R^\top s R`$ is below one, gives

```math
T(\theta)=u\bigl(R^\top-r R^\top s\bigr)^{-1}t. \qquad \text{(S1)}
```

Write $`c=\cos\theta`$ and $`q=\sin\theta`$. The determinant of the bracket is

```math
D=c^2(1-r_1\sigma_1)(1-r_2\sigma_2)+q^2(1-r_1\sigma_2)(1-r_2\sigma_1)=D_0+2D_1\cos2\theta, \qquad \text{(S2)}
```

with $`D_0=1-\tfrac12(r_1+r_2)(\sigma_1+\sigma_2)+r_1r_2\sigma_1\sigma_2`$ and $`2D_1=-\tfrac12(r_1-r_2)(\sigma_1-\sigma_2)`$. Inverting the $`2\times2`$ bracket gives

```math
D\,T=\begin{pmatrix}c\,a&q\,b\\-q\,d&c\,e\end{pmatrix},\qquad
\begin{aligned}a&=u_1t_1(1-r_2\sigma_2),&b&=u_1t_2(1-r_1\sigma_2),\\ d&=u_2t_1(1-r_2\sigma_1),&e&=u_2t_2(1-r_1\sigma_1).\end{aligned}
```

Let $`L`$ and $`R`$ denote the inputs $`(1,\pm i)^\top/\sqrt2`$. Their transmitted powers are

```math
2|D|^2T_{L,R}=m+n\cos2\theta\pm p\sin2\theta, \qquad \text{(S3)}
```

where $`2m=|a|^2+|b|^2+|d|^2+|e|^2`$, $`2n=|a|^2+|e|^2-|b|^2-|d|^2`$ and $`p=\mathrm{Im}(ab^*+d^*e)`$. The factor $`|D|^2`$ is common to both hands. Dividing gives equation (2) with $`\alpha=p/m`$ and $`\beta=n/m`$, wherever the total transmitted power is positive. Powers cannot be negative at any angle, so $`m\ge\sqrt{n^2+p^2}`$ and $`\alpha^2+\beta^2\le1`$. The reflection amplitudes sit inside $`a`$, $`b`$, $`d`$ and $`e`$ and change $`\alpha`$ and $`\beta`$.

Every pair with $`\alpha^2+\beta^2\lt 1`$ also arises without reflection. Take $`D_2=(1+\sqrt{\alpha^2+\beta^2})/2`$ and $`D_1=\beta/D_2`$, now as the linear diattenuations of the exit and entrance sheets, and give the entrance sheet a retardance $`\phi`$ with $`|\sin\phi|=|\alpha|/(D_2\sqrt{1-D_1^2})\le1`$. In 2,000 random cavities the law, a direct solution and this reflection-free pair agree within $`3\times10^{-15}`$.

### Twist origin and flake order in the $`\mathrm{MoOCl}_2`$ panels

Reversing the order of the flakes or counting the twist from crossed axes changes which curves a calculation gives. We compared both choices with the signed panels of [Zhang et al. (2026)](https://doi.org/10.1038/s41467-026-77478-0). Each fit adjusts two thicknesses within $`\pm10\%`$, a smooth permittivity correction within $`\pm0.10`$ and a channel gain within $`\pm0.02`$. Table S2 gives the residuals.

**Table S2.** Root-mean-square residuals for the two flake orders, from [`fits.json`](../repro/05_hardware/fits.json).

|Panel and nominal thicknesses|Angle counted from|Thin flake first|Thick flake first, either sign|Thick flake first, same sign|
|---|---|---:|---:|---:|
|Fig. 3d forward, 55 / 165 nm|Parallel axes|0.0079|0.576|0.830|
|Fig. 4c workbook, linked to simulated Fig. 4d, 55 / 165 nm|Parallel axes|0.049|0.444|0.626|
|Fig. S18d forward, 45 / 105 nm|Parallel axes|0.014|0.292|0.292|
|Fig. S20b simulated, 70 / 230 nm|Crossed axes|0.080|0.492|0.539|
|Fig. S20c measured, 70 / 230 nm|Crossed axes|0.082|0.394|0.435|

In all five comparisons the tested models favour light entering through the thinner flake, with residuals at least 4.7 times smaller. Joint fits of forward and backward spectra agree, with 0.113 against 0.548 for Fig. 3d and 0.098 against 0.487 for Fig. S18d. The main-text panels fit when the twist is counted from parallel axes (0.049 against 0.241 for Fig. 4c). The labels of Fig. S20 fit when counted from crossed axes, $`\theta=90^\circ-\text{label}`$ (0.080 against 0.252 for S20b and 0.082 against 0.186 for S20c). We adopt these conventions in the material calculations. They do not affect the symmetry test. Because $`\sin2(90^\circ-\theta)=\sin2\theta`$ and $`\cos2(90^\circ-\theta)=-\cos2\theta`$, the change of origin only reverses the sign of $`\beta`$, and the scan stays odd in its label. The published record does not say which flake was turned relative to the optics or how the sample sat on its holder after each assembly.

---

## Supplementary Note 2: Four published twist scans

For each scan we form the ratio $`A=\mathrm{RMS}(E)/\mathrm{RMS}(O)`$ of the even and odd parts over the available pairs of twists. This ratio uses no model. We also fit equation (2) at selected wavelengths, or for the polymer a product of three single-pass sheet matrices, and ask how far any single twist must move to bring every reading within a stated allowance, after one zero correction per wavelength. The three-matrix product leaves out reflections between the films, unlike the symmetry test. We compare these movements with a chosen benchmark of $`2^\circ`$. Samples, wavelengths and allowances differ between studies, and the fits are examples that reach the stated value, with the zero correction limited to $`\pm10^\circ`$ for the nanowires.

- **Metal-organic framework, [Chu et al. (2025)](https://doi.org/10.1038/s41467-025-65310-0).** The source data of their Supplementary Fig. 16 list circular dichroism in millidegrees from 200 to 800 nm at twelve twists from $`-75^\circ`$ to $`+90^\circ`$. The five pairs of opposite twists give $`A=0.119`$ over the full range and 0.105 from 500 to 750 nm. We convert each reading to a contrast $`C=\tanh[\ln(10)\,\mathrm{CD}/65960]`$, with CD in millidegrees, and allow each contrast 5.42% of its value plus the contrast of 5.72 mdeg. The first number is the median half-range in a separate rotation scan, the second the 95th percentile for a single film. At 500, 550, 600, 650, 700 and 750 nm the labelled zero then needs movements of $`3.5^\circ`$ to $`6.4^\circ`$. A separate zero shift at each wavelength, of $`-3.7^\circ`$ to $`-5.1^\circ`$, lowers them to $`0.45^\circ`$ to $`1.75^\circ`$. One shift of $`-3.6^\circ`$ shared by 73 selected wavelengths from 440 to 800 nm reduces the misfit of the peak-normalized signals from 0.071 to 0.028. Exchanging the labels of $`\pm45^\circ`$ raises the movement to about $`36.4^\circ`$, so the test detects a mislabelled pair.
- **Stretched PEDOT:Sulf, [Duan, Chen and Jonsson (2025)](https://doi.org/10.1002/adma.202417024).** Their source data for Fig. 3a contain repeated scans of three-layer stacks, 80 nm per film, at $`\pm15^\circ`$, $`\pm30^\circ`$, $`\pm45^\circ`$ and $`\pm60^\circ`$ between neighbours. We average 21 or 22 transmission scans and 11 or 12 reflection scans per hand in 5 nm bins from 450 to 850 nm, and form the dimensionless contrast $`(T_L-T_R)/(T_L+T_R)`$. The folder belongs to a figure that plots reflection. The article defines its differences as right minus left, so its extinction difference has the sign of our transmission numerator and its reflection difference has the opposite sign. Bins whose largest odd signal exceeds 30% of its maximum give $`A=0.0431`$ in transmission (73 bins, 490 to 850 nm) and $`A=0.0410`$ in reflection (41 bins, 550 to 750 nm). All 81 bins give 0.0433 and 0.0451. The files are named "extinction", and their columns hold transmittance in percent. Products of three single-pass sheet matrices at $`0`$, $`\theta`$ and $`2\theta`$ pass within 5% of the peak at 490, 610, 715, 730 and 850 nm when single twists move by up to $`1.754^\circ`$. Exchanging the labels of $`\pm30^\circ`$ puts all five saved curves outside that tolerance. We did not fit the angular shape in reflection.
- **Silver nanowires, [Feng et al. (2025)](https://doi.org/10.1038/s41467-025-57649-1).** Their source data for Fig. 4c,d list a circular signal in millidegrees and a direct signal in volts for five twists, whose order we take from the figure legend. We use the ratio of the two as a measure of angular shape, scaled freely. The allowance is 3.4% of the peak, borrowed from the spread they report among five batches. We keep the rows whose direct signal, averaged over the twists, exceeds 30% of its peak. For red emission these are 262 of 1,001 rows, from 664.4 to 716.6 nm. They give $`A=0.127`$, almost entirely from $`\pm25^\circ`$ (0.219, against 0.015 at $`\pm45^\circ`$). For blue emission these are 157 of 401 rows between 370 and 423.4 nm, and they give $`A=0.0351`$. All rows, including those with little light, give 0.270 for red and 0.059 for blue. The movements appear in Table S3. They describe the shape of the scan and do not identify a mechanism.
- **Restacked $`\mathrm{MoOCl}_2`$, [Zhang et al. (2026)](https://doi.org/10.1038/s41467-026-77478-0).** Their Supplementary Fig. S20c shows spectra at twelve labels from $`-90^\circ`$ to $`+75^\circ`$. We read 420 of 432 points from 500 to 675 nm. The 168 readable pairs have an even part of 0.0873 and an odd part of 0.528, so $`A=0.165`$. We follow the restacking method of the article and treat the twelve labels as bilayers of the stated 70 and 230 nm. The markers of their panels e and g read $`-0.732`$ and $`+0.500`$ at $`\mp45^\circ`$ for 600 nm, and $`-0.644`$ and $`+0.420`$ for 650 nm. We fitted the eleven markers other than $`-90^\circ`$ at each wavelength, with the 5.42% allowance plus 0.001 and a separate zero shift of up to $`15^\circ`$. This leaves $`8.72^\circ`$ at 600 nm and $`8.47^\circ`$ at 650 nm. The simulated markers need no movement.

**Table S3.** Four published studies against sign reversal.

|Material and study|Layers and observable|Signed twists|Even / odd ratio $`A`$|Largest single movement, free zero (°)|Licence|
|---|---|---|---:|---:|---|
|Metal-organic framework, Chu et al.|2, circular dichroism|$`-75^\circ`$ to $`+90^\circ`$, 12|0.119|0.45–1.75|CC BY-NC-ND 4.0, summary numbers only|
|Stretched PEDOT:Sulf, Duan et al.|3, transmission / reflection|$`\pm15^\circ`$ to $`\pm60^\circ`$, 8|0.0431 / 0.0410|0.00–1.75 / not fitted|CC BY 4.0|
|Silver nanowires, Feng et al.|2, blue / red emission|$`0^\circ, \pm25^\circ, \pm45^\circ`$, 5|0.0351 / 0.1274|0.64–1.80 (10.07 at 370 nm) / 3.41–4.33|CC BY-NC-ND 4.0, summary numbers only|
|Restacked $`\mathrm{MoOCl}_2`$, Zhang et al.|2, transmission|$`-90^\circ`$ to $`+75^\circ`$, 12|0.165|8.5–8.7 (5.36–13.97 with the labelled zero)|CC BY-NC-ND 4.0, summary numbers only|

### Reading the printed $`\mathrm{MoOCl}_2`$ curves

The curves of Supplementary Fig. S20b,c were read from the lossless $`4236\times4269`$ image by colour. Each reading is an interval that covers the coloured pixels in a window of 0, 2 or 3 pixels on either side, padded by 3, 4 or 6 pixels. Of the 48 black markers in panels d–g, 45 have a readable curve at the working width, and all 45 lie inside its interval. Simulated and measured intervals can be compared at 382 points. They are disjoint at 305 of them, with a root-mean-square difference of 0.163.

Neither published permittivity reproduces the simulated curves of S20b with our solver at the nominal thicknesses. The table of Zhang et al. leaves 0.146, or 0.069 after fitting the thicknesses to 41 and 115 nm. The oscillator fit of Margaryan et al. leaves 0.168, or 0.084 at 43 and 104 nm. The symmetry test does not depend on this.

Table S4 gives the movement needed to bring the measured intervals onto equation (2) with the labelled zero. Across the 36 wavelengths it runs from $`5.36^\circ`$ to $`13.97^\circ`$. With an extra allowance of $`0.05`$ it runs from $`1.15^\circ`$ to $`7.94^\circ`$. It then exceeds $`1^\circ`$ at all 36 wavelengths for the narrow and working windows, and at 34 of 36 for the widest. In a separate test on all twelve markers at 600 and 650 nm, one set of angles shared by the two wavelengths needs more than $`15^\circ`$ with an allowance of $`0.02`$. The lower ends of the brackets are checked by 144-bit interval arithmetic in [`restack_proof.py`](../repro/05_restack/restack_proof.py). The upper ends are explicit solutions, checked with a slack of $`10^{-8}`$ in contrast. Those solutions return the readings of the original figure, so the scripts keep them on the user's computer and the release holds the summary below.

**Table S4.** Movement needed at selected wavelengths, working window, no extra allowance, from [`band.csv`](../repro/05_restack/results/restack/band.csv). The table gives the lower ends of the brackets. The value at 600 nm is withheld, because with the markers at $`\pm45^\circ`$ it would fix a third reading.

|Wavelength (nm)|Disjoint / compared readings|Simulated minus measured, RMS|Movement (°)|
|---:|---:|---:|---:|
|500|10/11|0.169|6.68|
|525|9/11|0.107|6.14|
|550|7/11|0.115|9.10|
|575|7/11|0.144|11.17|
|600|9/11|0.167|withheld|
|625|9/10|0.176|13.35|
|650|9/10|0.180|13.77|
|675|7/9|0.185|11.94|

The photographs of S20a offer a rough check of the labels. The panels are stretched in one direction. After correcting for a stretch of 1.46 or 1.55 and a constant offset, the flake edges agree with the labels to $`1.4^\circ`$–$`2.0^\circ`$ root mean square, with a largest difference of $`3.2^\circ`$–$`4.1^\circ`$. Half the disagreement between opposite edges is about $`0.9^\circ`$. Using the photographed angles in place of the labels, a search at eight wavelengths still needs movements of $`2.5^\circ`$ to $`10.9^\circ`$. The brightness of the overlap relative to the bare flake follows $`0.658+0.139\cos2\theta+0.177\sin2\theta`$, with standard errors of 0.016 on the two angular terms. The orientation of the photographs relative to the optics is not known. A separate linearized fit with one zero shift of $`2.2^\circ`$ for all wavelengths lowers the misfit of all readable points only from 0.087 to 0.077.

---

## Supplementary Note 3: The cavity root and mixtures of thickness patches

Fixed mixtures obey the theorem exactly at $`+\theta`$ and $`-\theta`$. If the two twists differ slightly in size, an even part can appear. Part of it comes from the angular curve of each patch. Another part comes from the cavity, which changes how much light each patch contributes as the angle changes. We bound the sum of both.

### A root that does not depend on the reference

The determinant of equation (S2) factors as $`D=\text{const}\cdot(1-\rho z)(1-\rho/z)`$ with $`z=e^{2i\theta}`$ and $`|\rho|\lt 1`$, and $`\rho=0`$ if $`D`$ is constant. Changing the reference medium assumed at a join of zero length multiplies $`D`$ by a factor without angle dependence, so $`\rho`$ is a property of the stack. The product $`P=\max_i|r_i|\max_j|\sigma_j|`$ of reflection amplitudes, by contrast, depends on that arbitrary reference, and $`|\rho|\le P`$ whenever $`P\lt 1`$.

Table S5 compares the two for the nominal flakes, without a gap, between air and an index of 1.45. The permittivities are the table of [Zhang et al. (2026)](https://doi.org/10.1038/s41467-026-77478-0) and the oscillator fit of [Margaryan et al. (2026)](https://doi.org/10.1038/s41699-026-00681-6). The damping term of the latter is printed with a negative sign, which gives real poles above threshold. We use the usual positive sign, which makes the crystal passive. The two permittivities differ by up to 38.9% along the metallic axis and 8.9% along the other, measured as $`|\mathrm{Re}(\varepsilon_2/\varepsilon_1-1)|`$. From 500 to 675 nm the root spans 0.0738–0.1423 with the first and 0.0652–0.1347 with the second.

**Table S5.** Reference-dependent product $`P(n_{\mathrm{ref}})`$ and root $`|\rho|`$, with the permittivity of Zhang et al. / Margaryan et al. The first thickness faces the light.

|Wavelength and flake order|$`P(1.0)`$|$`P(1.45)`$|$`P(2.0)`$|$`P(3.0)`$|Root $`\lvert\rho\rvert`$|
|---|---:|---:|---:|---:|---:|
|600 nm, 70 / 230 nm|0.652 / 0.645|0.630 / 0.604|0.644 / 0.601|0.697 / 0.641|0.107 / 0.098|
|600 nm, 230 / 70 nm|0.662 / 0.654|0.635 / 0.611|0.644 / 0.605|0.692 / 0.641|0.089 / 0.093|
|650 nm, 70 / 230 nm|0.769 / 0.740|0.741 / 0.693|0.738 / 0.675|0.766 / 0.689|0.105 / 0.086|
|650 nm, 230 / 70 nm|0.767 / 0.742|0.736 / 0.694|0.730 / 0.674|0.756 / 0.687|0.077 / 0.065|

### Inequality for fixed mixtures

Fold each reading into the first quadrant by reversing the sign of the contrast at negative twists. Suppose one folded reading is at most $`l`$ and another at least $`h`$, with $`-1\lt l\lt h\lt 1`$, and both actual twists lie in $`0\lt a\le\theta\le b\lt 90^\circ`$. Write $`c_\theta=\cos2\theta`$, $`s_\theta=\sin2\theta`$, $`K=(1-c_ac_b)/(s_as_b)`$, and $`K_{\mathrm L}=K`$ if $`lh\ge0`$ or $`K_{\mathrm L}=1`$ if $`lh\lt 0`$. For a mixture of slab pairs of Note 1 with weights that do not change between the two readings,

```math
\frac{1-lhK_{\mathrm L}}{\sqrt{(1-l^2)(1-h^2)}}\le K+\frac{(c_a-c_b)^2}{2s_as_b}\left(\frac{2\rho_{\max}}{1-\rho_{\max}^2}\right)^2,\qquad \rho_{\max}=\max_{\text{patches}}|\rho|. \qquad \text{(S4)}
```

**Derivation.** Let $`x`$ and $`y`$ be the two twists, with folded contrasts $`C_x\le l`$ and $`C_y\ge h`$.

*Range of the weights.* With $`\rho=\rho_0e^{i\psi}`$ and $`\tau=2\rho_0/(1-\rho_0^2)`$, a patch has $`|D|^2`$ proportional to $`Q(c)=(\tau\cos\psi-\sqrt{1+\tau^2}\,c)^2+1-c^2`$ at $`c=\cos2\theta`$. Over all real values of $`\tau\cos\psi`$, the extreme values $`\lambda`$ of $`Q(c_x)/Q(c_y)`$ make $`Q(c_x)-\lambda Q(c_y)`$ a multiple of a square. Their product is $`s_x^2/s_y^2`$, and their sum gives $`|\log[Q(c_x)/Q(c_y)]-\log(s_x/s_y)|\le W`$ with

```math
\cosh W=K_{xy}+\frac{\tau^2(c_x-c_y)^2}{2s_xs_y},\qquad K_{xy}=\frac{1-c_xc_y}{s_xs_y}.
```

*Separation.* Define $`U_x=(1,c_x)/s_x`$ and the product $`\langle u,v\rangle=u_0v_0-u_1v_1`$, so that $`\langle U_x,U_x\rangle=1`$ and $`\langle U_x,U_y\rangle=K_{xy}`$. For one patch put $`v=(1,-\beta)`$. Then $`(1+\beta c_x)/s_x=\langle U_x,v\rangle`$ and $`|\alpha|\le\sqrt{\langle v,v\rangle}`$. With positive patch weights $`w_x\propto1/Q(c_x)`$, the folded contrast is $`\sum w_x\alpha/\sum w_x\langle U_x,v\rangle`$. For any $`\mu\gt 0`$, with $`\lambda=\mu w_y/w_x`$, the two conditions on $`C_x`$ and $`C_y`$ add up to

```math
\sum w_x\bigl[(1-\lambda)\alpha+\langle\lambda hU_y-lU_x,v\rangle\bigr]\le0 .
```

Each term is positive if the vector $`\lambda hU_y-lU_x`$ lies inside the forward cone and its square exceeds $`(1-\lambda)^2`$, which reads $`(1-h^2)\lambda^2-2(1-lhK_{xy})\lambda+1-l^2\lt 0`$. Let $`G=(1-lhK_{xy})/\sqrt{(1-l^2)(1-h^2)}`$. If $`G\le1`$, the result $`G\le\cosh W`$ is immediate. If $`G\gt1`$, the condition on the square holds on an interval of $`\log\lambda`$ with half-width $`\mathrm{arcosh}\,G`$ around $`\lambda_0=\sqrt{(1-l^2)/(1-h^2)}`$. At $`\lambda_0`$ the vector points forward, because its product with $`U_x`$ (for $`h\ge0`$) or with $`U_y`$ (for $`h\lt0`$) is positive, and it cannot leave the forward cone while its square stays positive. The choice of $`\mu`$ centres this interval on the range of the weights. If $`\mathrm{arcosh}\,G\gt W`$, every term would be positive, which contradicts the sum. Hence $`G\le\cosh W`$. Replacing the twists by the ends $`a`$ and $`b`$, and each $`|\rho|`$ by $`\rho_{\max}`$, only weakens the inequality and gives equation (S4), a necessary condition. [`mo_cone.py`](../repro/05_restack/mo_cone.py) and [`restack_proof.py`](../repro/05_restack/restack_proof.py) evaluate it.

### Result

For the $`\pm45^\circ`$ markers with $`\pm1^\circ`$ placement and an extra allowance of $`0.05`$, at least one patch must have $`|\rho|\ge0.705`$ at 600 nm and at least one $`|\rho|\ge0.640`$ at 650 nm (Table S6). These values exceed the calculated ones by factors of 6.07 to 8.32 for the permittivity of Zhang et al. and 7.17 to 9.82 for that of Margaryan et al. The root is needed for this comparison: at 650 nm all tabulated products $`P`$ exceed 0.640 and would leave the question open. The comparison covers the nominal thicknesses at the two wavelengths and does not bound the root for every thickness. Equation (S4) is a necessary condition, and we have not shown that a mixture at the bound exists. The bound disappears if the zero is free. It also fails if the weights change. In a constructed example without any reflection, exchanging weights of 0.8 and 0.2 makes the same formula return a false floor of 0.954 ([`restack_controls.py`](../repro/05_restack/restack_controls.py)).

**Table S6.** Lower bound on $`\rho_{\max}`$ from equation (S4), rounded down, for the $`\pm45^\circ`$ markers and $`\pm1^\circ`$ placement. The last two columns repeat the roots of Table S5 for 70/230 and 230/70 nm.

|Extra contrast allowance|0|0.02|0.025|0.03|0.05|0.08|Root, Zhang et al.|Root, Margaryan et al.|
|---|---:|---:|---:|---:|---:|---:|---:|---:|
|600 nm, lower bound|0.831|0.796|0.785|0.772|0.705|0.437|0.107 / 0.089|0.098 / 0.093|
|650 nm, lower bound|0.797|0.755|0.741|0.726|0.640|0.215|0.105 / 0.077|0.086 / 0.065|

---

## Supplementary Note 4: Instrument and sample errors

### One or two errors

We added errors to a calculation with the permittivity of Zhang et al. and both flake thicknesses free within $`\pm10\%`$, and fitted the even part of S20c together with the spectra at $`0^\circ`$ and $`-90^\circ`$. The ranges are our assumptions. The score is the fraction of the squared even part removed, $`1-\sum(E-E_{\mathrm{fit}})^2/\sum E^2`$, over five pairs of twists and 36 wavelengths. We call an error sufficient if it removes at least 0.80 and leaves at most 0.030 root mean square, from 0.0873 without errors. No entry in the first column of Table S7 reaches either value. In the wider column, two combinations with wave-plate errors reach both.

**Table S7.** Fraction of the squared even part removed, with the remaining root mean square in parentheses, from [`results.json`](../repro/05_hardware/results.json) and [`fits.json`](../repro/05_hardware/fits.json). Two values separated by a slash refer to the two options named in the row.

|Error, first range / wider range|First range|Wider range|Note|
|---|---|---|---|
|Wave-plate retardance coefficients ($`\pm5^\circ`$ / $`\pm10^\circ`$) and azimuth ($`\pm1^\circ`$ / $`\pm3^\circ`$)|0.74 (0.045)|0.93 (0.023)|Entrance flake fixed|
|Wave-plate retardance and constant channel gain|0.75 (0.043)|0.89 (0.029)|Entrance flake fixed|
|Wave-plate retardance and common zero shift|0.63 (0.053)|0.77 (0.042)|Entrance flake fixed|
|Wave-plate retardance alone|0.64 (0.052)|0.64 (0.052)|A zero-order quartz plate gives 0.56 (0.058)|
|Entrance-flake thickness, separate for each assembly ($`\pm4`$ / $`\pm10`$ nm)|0.53 (0.060)|0.84 (0.035)|12 parameters|
|Unpolarized background, separate for each assembly (0–5% / 0–15%)|0.62 (0.054)|0.77 (0.042)|12 parameters, share of incident power|
|Gap and angle error, separate for each assembly|0.37 (0.069)|0.78 (0.041)|24 parameters|
|Constant channel gain ($`\pm0.02`$ / $`\pm0.05`$)|0.27 (0.075)|0.57 (0.057)|1 parameter|
|Angle error, separate for each assembly ($`\pm1^\circ`$ / $`\pm3^\circ`$)|0.23 (0.076)|0.57 (0.057)|12 parameters|
|Gap, separate for each assembly, air / polymer (0–10 / 0–30 nm)|0.17 / 0.24|0.40 / 0.56|12 parameters|
|Common zero shift ($`\pm2^\circ`$ / $`\pm5^\circ`$)|0.22 (0.077)|0.22 (0.077)|1 parameter|
|Permittivity scale, separate for each assembly, entrance / exit flake ($`\pm2\%`$ / $`\pm5\%`$)|0.14 / 0.02|0.32 / 0.04|12 parameters|
|Exit-flake thickness, separate for each assembly ($`\pm4`$ / $`\pm10`$ nm)|0.02 (0.086)|0.05 (0.085)|12 parameters|
|Tilt, largest sampled even contrast|0.0010 at $`3^\circ`$, 0.0116 at $`10^\circ`$|0.105 at $`30^\circ`$|Not fitted|

Every fitted entry also contains the two flake thicknesses. The limits on retardance apply separately to two coefficients, $`e_0+e_1(\lambda-587.5)/87.5`$ with $`\lambda`$ in nanometres, so the error at the edge of the band can reach the sum of the two. The wave-plate rows give the better of two arrangements, with either the wave plate or the polarizer switched between hands, and of a fixed or turning entrance flake. With a turning entrance flake, wave-plate errors in this comparison removed up to 33%, and up to 74% together with a wide channel gain. A finer scan of the wave-plate ranges with the entrance flake fixed first passes 90% at limits of $`7.5^\circ`$ on each coefficient and $`2^\circ`$ on the azimuth (0.027 remaining). That fit has a retardance error of $`5.9^\circ`$ at 500 nm and $`9.1^\circ`$ at 675 nm. We use $`\lambda/100=3.6^\circ`$ as a reference for a good plate. At $`0^\circ`$, where the measured spectrum itself has 0.033, the plate fits with limits of $`7.5^\circ`$ and $`10^\circ`$ leave 0.070 and 0.063. Two fits with a general linearly polarized part leave 0.065 and 0.060.

Zhang et al. report 0.85 numerical-aperture objectives and selection of the normal-incidence component in the back focal plane. We sampled what tilt could add if this selection were imperfect. The grid covers 36 wavelengths, azimuths in $`10^\circ`$ steps, both flake orders and out-of-plane permittivities of 2.5, 4.41 and 6.0. The largest even contrast is 0.00104 at $`3^\circ`$ and 0.0116 at $`10^\circ`$. A full 0.85 cone tilted by the same angles gives 0.00079 and 0.0088 for six tilt azimuths and one flake order.

### Marker readings and complementary beams

Residual linear polarization couples to the linear dichroism of the stack ([Shindo, 1991](https://doi.org/10.1295/kobunshi.40.528), equation 5; [Doumani et al., 2023](https://doi.org/10.1038/s41467-023-43199-x), p. 7). We examined the markers at 600 and 650 nm with $`\pm1^\circ`$ placement, a fixed entrance flake, and two input states whose density matrices add to the identity. Without reflections, models with equal gains and the labelled zero fail up to a contrast allowance of 0.04, and models with free zero and gain fail up to 0.025. With reflections, models with equal gains and the labelled zero fail at 0.02. Explicit examples reach 0.0175 with a shifted zero, with unequal gains at each wavelength, or with circular light and a general linear entrance element in place of the first slab ([`examples.json`](../repro/05_restack/results/restack/examples.json)). The release keeps the errors of all ten examples and the parameters of the three in Fig. 4b.

### All errors together

The joint fits describe all 420 readable points of S20c. The full set of errors has

- wave-plate retardance errors within $`\pm3.6^\circ`$ at 500, 587.5 and 675 nm with linear interpolation, and azimuth errors within $`\pm1^\circ`$ for each hand;
- a channel gain within $`\pm0.02`$;
- twelve angle errors within $`\pm4.1^\circ`$, with a root mean square below $`2.0^\circ`$;
- one step in the order of the labels at which each flake may change by $`\pm4`$ nm and a polymer gap of 0–10 nm may open;
- flake thicknesses within $`\pm10\%`$, and complex factors on both in-plane permittivities, linear in wavelength, whose real and imaginary corrections to unity stay within $`\pm0.10`$. A second set widens the metallic axis to $`\pm0.40`$.

Loss is kept non-negative. The true sequence of assembly is not published, so the step follows the labels.

Each fit was scored on six contiguous blocks of 30 nm, each predicted from the other five. For every block the optimizer started from the fit to the full spectrum and from one fresh point. The start from the full spectrum carries information from the block being predicted, so these scores tend to favour the models. We asked for at most 0.030 overall, 0.020 on the spectrum at $`0^\circ`$, 0.030 at $`-90^\circ`$, and an even part reduced by at least 80% to at most 0.030.

[`joint_fits.csv`](../repro/05_hardware/joint_fits.csv) lists all 140 fits: these full models, versions with errors removed, widened or restricted, versions with the thick flake first, and versions that replace the published permittivity by smooth free optics. In 114 of them the entrance flake is fixed or turns with the label. None of these 114 brings the $`0^\circ`$ misfit below 0.020. Three fits do, and all three let the sample azimuth change freely at every assembly. Table S8 gives the full models.

**Table S8.** Full joint fits, scored on left-out blocks of wavelengths unless stated, from [`joint.json`](../repro/05_hardware/joint.json) and [`fits.json`](../repro/05_hardware/fits.json).

|Model|Overall|$`0^\circ`$ spectrum|$`-90^\circ`$ spectrum|Squared even part removed (remaining)|
|---|---:|---:|---:|---:|
|Entrance flake fixed, four fits|0.031–0.036|0.034–0.040|0.018–0.024|92–93% (0.023–0.025)|
|Entrance flake turning, four fits|0.038–0.042|0.031–0.043|0.025–0.030|81–84% (0.034–0.038)|
|Entrance flake fixed, plate limits of $`10^\circ`$ and $`3^\circ`$, two fits|0.026–0.030|0.024–0.033|0.019–0.022|94–96% (0.018–0.021)|
|Free sample azimuth, polarizer switched, fitted to all data|0.0230|0.0109|0.0113|95.1% (0.0193)|
|Free sample azimuth, blocks started from the full fit|0.0254|0.0158|0.0170|95.3% (0.0188)|
|Free sample azimuth, blocks started from training data only|0.0306|0.0374|0.0178|93.8% (0.0217)|
|The same, with flake thicknesses within 10% after the step|0.0294|0.0397|0.0171|94.3% (0.0208)|

The four fits in each of the first two rows combine two choices of the switched element with two ranges for the metallic axis. The free-azimuth model fits all data with a worst single spectrum of 0.0398. Its azimuths spread over about $`140^\circ`$, and 12 of its 19 other continuous parameters, not counting twists and azimuths, lie within 3% of their allowed span from a limit. Compared with a fixed entrance flake, the Bayesian information criterion disfavours it by 7.3 if the 420 readings count as 60 independent ones, and favours it by 197.8 if they all count. The available data do not settle whether such changes of azimuth occurred.

---

## Supplementary Note 5: The quarter-turn and the nanotube averages

### Powers at two azimuths

Let the light for one hand have intensity 1, linear Stokes components $`q_\pm`$ and $`v_\pm`$, and circular component $`V_\pm`$ of opposite sign for the two hands. With total-power detection the signal of a stack at azimuth $`\varphi`$ depends only on the first row $`(M_{00},M_{01},M_{02},M_{03})`$ of its Mueller matrix,

```math
P_\pm=M_{00}+V_\pm M_{03}+q_\pm(M_{01}\cos2\varphi-M_{02}\sin2\varphi)+v_\pm(M_{01}\sin2\varphi+M_{02}\cos2\varphi), \qquad \text{(S5)}
```

up to the sense chosen for $`\varphi`$. This is equation (3). The mean over $`\varphi`$ and $`\varphi+90^\circ`$ is $`M_{00}+V_\pm M_{03}`$. For sheets that obey the theorem, $`M_{00}`$ is even in the twist and $`M_{03}`$ is odd. The contrast of the averaged powers then reverses exactly if the two hands are equally pure and detected with equal gain. Unequal purities can leave an even part. In our eight fits its largest magnitude is 0.0021 at 500, 550, 600 and 650 nm, and 0.0020 at 600 nm alone.

### Ranges behind Table 3

[`predict.py`](../repro/05_hardware/predict.py) turns eight fitted stacks in a fixed beam. Four use a general linearly polarized part and four a wave plate with limits of $`7.5^\circ`$ or $`10^\circ`$ on both retardance coefficients, each with a fixed entrance flake and two starting points.

- **Empty beam.** The linearly polarized share at 600 nm is 0.12–0.22. A linear polarizer at $`45^\circ`$ before a plate with a retardance error of $`3.6^\circ`$ gives $`\sin3.6^\circ=0.063`$.
- **Single flake.** Over $`180^\circ`$ of azimuth, sampled every $`15^\circ`$, the contrast of a 187 nm flake varies by 0.13–0.16, and that of a 43 nm flake by about 0.01.
- **Stack at $`-45^\circ`$.** The contrast magnitude goes from 0.68 (0.67–0.71) to 0.48 (0.46–0.50) after the quarter-turn.
- **Stack at $`+45^\circ`$.** The contrast magnitude goes from 0.51 (0.50–0.52) to 0.64 (0.63–0.66).
- **Averages over the two azimuths.** Before the turn the mean magnitude of the even part at 600 nm is 0.088. Averaging the two contrasts instead of the powers leaves a mean magnitude of 0.0044 and at most 0.0076 at 600 nm. With the polarization states interpolated between the saved values at 500, 600 and 675 nm, it is at most 0.0133 at 500, 550, 600 and 650 nm.
- **Other signatures.** Entrance thicknesses of 60 and 80 nm at the two twists would make the unpolarized transmissions differ by a factor of 1.18, while the theorem gives equal unpolarized transmission for a mirror pair. In one example, an unpolarized background worth 8.7% of the incident power lowers a contrast of 0.732 to 0.500 for a stack that transmits 0.188.

In Fig. 4b the three models come from the 650 nm entries of [`examples.json`](../repro/05_restack/results/restack/examples.json). They use coefficients rounded to two decimals. After the turn their contrasts at $`+45^\circ`$ are 0.450, 0.385 and 0.579.

### Front and back faces of nanotube films

[Doumani et al. (2023)](https://doi.org/10.1038/s41467-023-43199-x) measured each film at two azimuths on each face and averaged the four spectra. Their source data for Fig. 2c, two 14 nm films at $`\pm30^\circ`$, give $`A=0.049`$ over 701 energies from 1.378 to 6.2 eV. The curves of Fig. 5a use their fitted permittivities, two 14 nm films and a fused-silica substrate ([Malitson, 1965](https://doi.org/10.1364/JOSA.55.001205)).

At 4.76923 eV their Fig. 2a gives 7.41, 18.26 and 14.76 mdeg/nm at $`15^\circ`$, $`45^\circ`$ and $`60^\circ`$. The following numbers are in [`cnt.json`](../repro/05_restack/results/restack/cnt.json). A single face described by equation (2) misses at least one of the three values by about 0.836 mdeg/nm. An average of two faces with the same sign and a common $`\beta`$ still misses by 0.5 mdeg/nm when each angle may move by $`1^\circ`$. A pair with opposite signs matches all three to $`2\times10^{-12}`$ mdeg/nm. Its root is $`|\rho|=0.633`$ and its face signals at $`45^\circ`$ are $`+713.7`$ and $`-677.2`$ mdeg/nm. At $`30^\circ`$ this pair predicts 14.57 mdeg/nm. Interpolating Fig. 3b of Doumani et al. gives 19.24, so the pair misses by 4.67. Refitting the whole two-face family to the four values with $`\pm1^\circ`$ on each angle, the best fit we found misses by 1.0032 mdeg/nm. The interval test excludes errors up to 1. The fourth value may come from another piece of film. The calculation illustrates what an average can hide and makes no claim about these films.

---

## Supplementary Note 6: Linked columns in the deposited workbooks

The deposit of [Chen (2026)](https://doi.org/10.6084/m9.figshare.31180018.v1) holds workbooks for Figs. 2–4 of [Zhang et al. (2026)](https://doi.org/10.1038/s41467-026-77478-0). Three relations between their columns affect how the sheets may be used. The numbers are in [`source.json`](../repro/05_restack/results/restack/source.json).

1. **Fig. 2b,c.** The phase in one row equals the value computed from the intensities three rows later, to $`5.02\times10^{-8}`$ rad root mean square over 13,209 rows. Three rows correspond to at most 0.05932 nm. Pairing equal rows gives 0.0434 rad over all 13,212 rows.
2. **Fig. 3d, forward.** The tabulated contrast follows from the two transmissions after 1 percentage point is added to the right-circular column. The inferred addition lies between 0.999997 and 1.000003 in all 518 rows. Without it the difference is 0.0252 root mean square. The backward sheet needs no addition.
3. **Fig. 4c,d.** The five twist columns of sheet 4d, in reverse order, are identical to those of sheet 4c in all 5,000 entries. We compared the columns at $`\pm60^\circ`$ with 58 readings from the printed panels. The values lie inside all 58 reading intervals of the simulated panel 4d, with 0.0028 root mean square, and outside 51 to 54 of the 58 intervals of the measured panel 4c, with 0.130.

We changed no column, and we draw no conclusion about how the files came about. Sheets 4c and 4d are treated as one simulated data set.

![Phase differences for two row pairings, and workbook values outside the printed curves](../figures/05_restack_audit.png)

**Figure S1.** Relations in the deposited workbooks. **a**, Root-mean-square difference between tabulated and computed phase for equal rows and for a shift of three rows. **b**, Number of workbook values, out of 58, that lie outside the interval read from the printed curves of Figs. 4c and 4d, for three colour thresholds.

---

## Supplementary Note 7: Checking and rebuilding the results

The release contains extracts under CC BY 4.0 from [Chen (2026)](https://doi.org/10.6084/m9.figshare.31180018.v1), from [Doumani et al. (2023)](https://doi.org/10.1038/s41467-023-43199-x) and from the [source data](https://doi.org/10.5281/zenodo.13318776) of Duan, Chen and Jonsson (2025), binned and normalized here, together with our own results. The articles of Zhang et al., Chu et al., Feng et al. and Margaryan et al. are licensed CC BY-NC-ND 4.0. From the first three we give summary numbers and the individual readings quoted in the text. From the last we cite the oscillator parameters. Files that would return more readings are written only on the user's computer, to `external/zhang` or a temporary copy, and are not part of the release. Licences and origins are listed in [`SOURCES.md`](../repro/05_hardware/SOURCES.md).

1. **Checks without downloads.** `bash verify.sh --fast` recomputes the first 400 pairs of each kind in the theorem test, which are all the plotted points, the tilt grids, the predictions of Table 3, the cavity roots, the polymer ratios, the workbook relations of Fig. 2 and Fig. 3d, all nanotube spectra and their interval test, the three models of Fig. 4b, and the lower bounds of Table S6 to the accuracy of the four quoted markers.
2. **Checks that need the publishers' files.** `bash verify.sh --full` prints the download addresses and commands. The readings of Zhang et al. are needed for the movements of Fig. 3 and Table S4, the comparisons with printed curves, the interval arithmetic behind them, the fits of Table S7 and the inputs of Table 3. `--extract` reads the printed curves, `--rebuild` regenerates the results other than the mirror test and draws all figures, and `verify.py --refit` repeats the fits. `verify.py --mof` repeats the analysis of Chu et al. from their source data. Without these files, the fast check reads these numbers from storage.
3. **Saved results only.** The photograph angles and brightness, the flake-order fits of Table S2, the joint fits of Table S8, the nanowire numbers, the binned polymer data in `pedot_ccby.npz` and the three-sheet fits in `pedot_witness.json` are supplied without the programs that produced them. The fast check tests the polymer fits against the data. It compares eleven of the 140 rows of `joint_fits.csv` with `joint.json` and `fits.json`, and the two even-part columns of all rows with each other. The other scores in that file are protected by the checksum only.

```sh
python3 -m pip install -r requirements.txt
bash verify.sh --fast
python3 -B repro/05_restack/mirror_theorem.py --full
python3 -B repro/05_hardware/verify.py

# After fetching the external files listed by verify.sh --full:
bash repro/05_restack/reproduce_restack.sh --extract
python3 -B repro/05_hardware/verify.py --refit
python3 -B repro/05_hardware/verify.py --mof external/41467_2025_65310_MOESM3_ESM.zip
bash repro/05_restack/reproduce_restack.sh --rebuild
```

## References

1. Q. Zhang et al., *Observation of maximum circular dichroism in twisted hyperbolic van der Waals homostructures*, *Nat. Commun.* **17**, 10548 (2026), [doi:10.1038/s41467-026-77478-0](https://doi.org/10.1038/s41467-026-77478-0).
2. Chen, *Observation of Maximum Circular Dichroism in Twisted Hyperbolic van der Waals Homostructures*, *figshare* (2026), CC BY 4.0, [doi:10.6084/m9.figshare.31180018.v1](https://doi.org/10.6084/m9.figshare.31180018.v1).
3. J. Doumani et al., *Engineering chirality at wafer scale with ordered carbon nanotube architectures*, *Nat. Commun.* **14**, 7380 (2023), [doi:10.1038/s41467-023-43199-x](https://doi.org/10.1038/s41467-023-43199-x).
4. E. Reusch, *Untersuchung über Glimmercombinationen*, *Ann. Phys.* **214**, 628–638 (1869), [doi:10.1002/andp.18692141211](https://doi.org/10.1002/andp.18692141211).
5. Y. Shindo, *On measurements of circular dichroism. II. Samples with macroscopic anisotropy*, *J. Spectrosc. Soc. Jpn.* (*Bunkou Kenkyu*) **34**, 215–225 (1985), [doi:10.5111/bunkou.34.215](https://doi.org/10.5111/bunkou.34.215).
6. Y. Shindo, *On apparent CD spectrum observed in macroscopically anisotropic samples*, *Kobunshi* **40**, 528–531 (1991), [doi:10.1295/kobunshi.40.528](https://doi.org/10.1295/kobunshi.40.528).
7. X. Chu et al., *Twisted-stacking MOF patterns with tailorable circularly polarized luminescence properties and encryption applications*, *Nat. Commun.* **16**, 10347 (2025), [doi:10.1038/s41467-025-65310-0](https://doi.org/10.1038/s41467-025-65310-0).
8. I. H. Malitson, *Interspecimen comparison of the refractive index of fused silica*, *J. Opt. Soc. Am.* **55**, 1205–1209 (1965), [doi:10.1364/JOSA.55.001205](https://doi.org/10.1364/JOSA.55.001205).
9. A. V. Margaryan, M. L. Sargsyan, M. H. Hayrapetyan, D. A. Karakhanyan, K. S. Novoselov and D. A. Ghazaryan, *Dynamic dielectric permittivity tensor of in-plane hyperbolic van der Waals $`\mathrm{MoOCl}_2`$ and emergent chiral photonic applications*, *npj 2D Mater. Appl.* **10**, 42 (2026), [doi:10.1038/s41699-026-00681-6](https://doi.org/10.1038/s41699-026-00681-6).
10. Y. Duan, S. Chen and M. P. Jonsson, *Broadband chiroptics with twist-stacked hyperbolic conducting polymer thin films*, *Adv. Mater.* **37**, 2417024 (2025), [doi:10.1002/adma.202417024](https://doi.org/10.1002/adma.202417024). Source data of this article, registered creator "Yulong, Duan", *Zenodo* (2025), CC BY 4.0, [doi:10.5281/zenodo.13318776](https://doi.org/10.5281/zenodo.13318776), binned and normalized here.
11. Z. Feng, J. Li, P. Yang, X. Xu, D. Wang et al., *Dynamic multimodal information encryption combining programmable structural coloration and switchable circularly polarized luminescence*, *Nat. Commun.* **16**, 2264 (2025), [doi:10.1038/s41467-025-57649-1](https://doi.org/10.1038/s41467-025-57649-1).
12. G. Ghosh, *Dispersion-equation coefficients for the refractive index and birefringence of calcite and quartz crystals*, *Opt. Commun.* **163**, 95–102 (1999), [doi:10.1016/S0030-4018(99)00091-7](https://doi.org/10.1016/S0030-4018(99)00091-7).

---

*This supplement is fully AI-generated.*
