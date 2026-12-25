# Opposite twists of mirror-symmetric sheets give exactly opposite circular contrast, reflections included

Kaan Aricioglu, Gemini 4 Carbon, Gemini 4 Neon, GPT-6.3 Astra, Claude Opus 5.5, Claude Opus 5.6

## Abstract

Two non-chiral anisotropic sheets stacked at a twist can transmit one hand of circular light far more strongly than the other. Simple formulas say that reversing the twist reverses this contrast, but they leave out the light that bounces between the sheets. Here we prove that the reversal is exact with every bounce included. When all sheets share a mirror plane that contains the beam at zero twist, stacks with opposite twists are mirror images of each other. For circular plane waves at normal incidence in isotropic, non-chiral surroundings, one stack then transmits as much left-handed power in total as the other transmits right-handed power, at any reflectance, any absorption and any number of sheets. Wherever light gets through, the two contrasts are equal and opposite. In 12,000 random mirror pairs the even part of the contrast, half the magnitude of the sum, never exceeds $`3\times10^{-13}`$. For two slabs whose transmission and reflection share linear axes, two numbers fix the whole angular curve at each wavelength. Published spectra of three-layer stretched PEDOT:Sulf stacks come close to the rule: from 490 to 850 nm the root-mean-square even part of the normalized transmission contrast is 4.3% of the odd part. A published series of restacked $`\mathrm{MoOCl}_2`$ bilayers departs from it, with contrasts of $`-0.732`$ and $`+0.500`$ at $`-45^\circ`$ and $`+45^\circ`$ at 600 nm. In a two-slab model, internal reflections, 1° placement errors and fixed thickness patches with the calculated cavity response do not account for that difference. Its cause is open. Recording the power of both hands at four azimuths on one spot would narrow the list.

---

Two sheets of ordinary, non-chiral material can act as a circular polarizer once one is turned over the other. The first sheet delays one linear polarization relative to the other and so changes left- and right-handed light into different polarization states. The second sheet transmits those states unequally. Reusch (1869) saw opposite optical rotations in left- and right-handed staircases of mica plates, and Shindo (1985) showed that the apparent circular dichroism of left- and right-handed helices of anisotropic layers has opposite signs. Recent work has built strong chiroptical stacks from aligned carbon nanotubes ([Doumani et al., 2023](https://doi.org/10.1038/s41467-023-43199-x)), metal-organic frameworks ([Chu et al., 2025](https://doi.org/10.1038/s41467-025-65310-0)), stretched conducting polymers ([Duan, Chen and Jonsson, 2025](https://doi.org/10.1002/adma.202417024)), silver nanowires ([Feng et al., 2025](https://doi.org/10.1038/s41467-025-57649-1)) and the hyperbolic crystal molybdenum oxychloride, $`\mathrm{MoOCl}_2`$ ([Zhang et al., 2026](https://doi.org/10.1038/s41467-026-77478-0); [Margaryan et al., 2026](https://doi.org/10.1038/s41699-026-00681-6)).

The formulas used to explain these stacks follow the light once through each sheet. Doumani et al. and Zhang et al. both note that this treatment omits multiple reflections, which they include by numerical transfer-matrix calculation. An index step at a face sends light back and forth, and round trips can mix the linear polarizations again. We ask what survives of the simple sign rule once all of those round trips are counted. The answer is all of it, and the reason is a mirror.

## The mirror theorem

Let $`T_L`$ and $`T_R`$ be the total transmitted powers for left- and right-circular light of equal incident power, and let the contrast be $`C=(T_L-T_R)/(T_L+T_R)`$. Consider $`N`$ flat, laterally uniform sheets of linear, time-independent material stacked along the beam axis $`z`$, with sheet $`k`$ turned about $`z`$ by the angle $`\theta_k`$.

**Theorem.** Suppose that

1. at $`\theta_k=0`$ every sheet, with any static field or magnetization in it, is unchanged by one common mirror $`M`$ whose plane contains $`z`$;
2. the media before, between and behind the sheets are isotropic and non-chiral;
3. the light is a purely circular plane wave travelling along $`z`$, or a beam whose left- and right-handed fields are mirror images of each other under $`M`$;
4. the detector collects total power, whatever its polarization.

Then the transmitted powers obey, for every set of angles,

```math
T_L(\theta_1,\dots,\theta_N)=T_R(-\theta_1,\dots,-\theta_N),\qquad\text{and so}\qquad C(-\theta_1,\dots,-\theta_N)=-C(\theta_1,\dots,\theta_N) \qquad \text{(1)}
```

wherever the transmitted power is not zero.

**Proof.** A mirror containing the rotation axis reverses the sense of rotation: $`M R(\theta) M = R(-\theta)`$. By condition 1, $`M`$ therefore carries sheet $`k`$ at angle $`\theta_k`$ into the same sheet at $`-\theta_k`$. By condition 2 it leaves the surrounding media alone. The mirror image of the stack $`(\theta_1,\dots,\theta_N)`$ is thus the stack $`(-\theta_1,\dots,-\theta_N)`$. Maxwell's equations keep their form under reflection, so the mirror image of any solution for the first stack is a solution for the second. The mirror keeps the direction of the beam, exchanges left- and right-circular light, and preserves the power crossing every plane of constant $`z`$. Left-circular light on the first stack and right-circular light on the second therefore transmit the same power. Exchanging the hands gives the second equality of powers, $`T_R(\theta_1,\dots,\theta_N)=T_L(-\theta_1,\dots,-\theta_N)`$, and with it the contrast. ∎

The proof never mentions how strongly the faces reflect, because it does not need to. Internal reflections are part of the solution that the mirror carries over. Absorption and thickness are free as well. Patches of different thickness whose powers add each obey equation (1), so their sum does too, as long as the same patches carry the same weights at both twists. The same argument applies to the total reflected power, to oblique light whose plane of incidence is the mirror plane of the entrance sheet, and to a cone of rays in which each ray has a mirror partner of equal weight (Supplementary Note 1). For two sheets, a rigid turn of the whole stack changes nothing in circular light at normal incidence, so only the relative twist $`\theta`$ matters and equation (1) reads $`C(-\theta)=-C(\theta)`$. An aligned stack is its own mirror image, so any light it transmits has zero contrast.

Condition 1 asks for more than the absence of chirality. An ordinary dielectric sheet with diagonal permittivity and one principal axis along the beam meets it. $`\mathrm{MoOCl}_2`$ meets it as well: its space group is $`C2/m`$, and with the unique axis in the plane of the sheet the crystal's mirror plane contains the beam (Margaryan et al.). A sheet whose directions of strongest refraction and strongest absorption are not at $`0^\circ`$ or $`90^\circ`$ to each other can be non-chiral, even centrosymmetric, and still have no such mirror. Stacks of such sheets need not reverse.

![Contrast of random stacks at opposite twists, and the distance of each pair from exact sign reversal](../figures/05_mirror_theorem.png)

**Figure 1.** The mirror theorem in random stacks. **a**, Contrast at $`-\theta`$ against contrast at $`+\theta`$. Pairs related by the mirror (blue) fall on the line of exact reversal. Pairs in which one element of the comparison was changed (orange) scatter away from it. **b**, Even part, half the magnitude of the sum of the two contrasts, for each kind of pair. Blue values are rounding errors. Each kind shows the first 400 of 2,000 pairs, and values below $`10^{-18}`$ are drawn at the left edge.

We tested the theorem and its extensions on random stacks with a separate electromagnetic solver (Figure 1). The sheets have one to three layers each, with random permittivities that include metallic and absorbing directions and optic axes tilted within the mirror plane. Half of the two-sheet stacks reflect more than 63% of unpolarized light. Across 12,000 mirror pairs in six groups, the largest even part is $`2.8\times10^{-13}`$. We then changed one element of the comparison at a time: a 1° error in one angle, patch weights that differ, one tilted ray, magnetization along the beam, elliptical light, or a sheet without the vertical mirror. The median even part rises to values between 0.001 for the angle error and 0.054 for the missing mirror. The conditions of the theorem are therefore the list of things to check when a measured pair fails to reverse.

## Two numbers fix the angular curve

For two coherent slabs the angular dependence has a closed form. Let each slab have one pair of orthogonal linear axes that is common to its own transmission and reflection, and let the repeated round trips between the slabs converge and transmit some light at every twist. The angle enters the round-trip determinant only through $`\cos 2\theta`$. That determinant multiplies both hands equally and cancels from the contrast, which leaves (Supplementary Note 1)

```math
C(\theta)=\frac{\alpha\sin 2\theta}{1+\beta\cos 2\theta},\qquad \alpha^2+\beta^2\le 1. \qquad \text{(2)}
```

Reflections change the values of $`\alpha`$ and $`\beta`$, and with them the size of the contrast and the twist at which it peaks. They add no further term to the numerator or the denominator. The difference $`T_L-T_R`$ vanishes on alignment, and for $`\alpha\neq0`$ the magnitude of the normalized contrast peaks where $`\cos 2\theta=-\beta`$, away from $`45^\circ`$ unless $`\beta=0`$. Zhang et al. also report that the normalized contrast does not peak at $`45^\circ`$. Every pair $`(\alpha,\beta)`$ inside the unit disk can also be produced by two ideal sheets without any reflection, so the shape of one angular scan cannot reveal by itself whether a cavity is present.

## Measured stacks at opposite twists

Equation (1) turns any scan with paired twists into a test that needs no optical constants. Write the measured contrast as an odd part $`O=[C(\theta)-C(-\theta)]/2`$ and an even part $`E=[C(\theta)+C(-\theta)]/2`$. The theorem says $`E=0`$.

![Measured transmission contrast of three-layer stretched PEDOT:Sulf stacks at opposite twists, with its odd and even parts](../figures/05_polymer_mirror.png)

**Figure 2.** Sign reversal in measured polymer stacks. **a**, Normalized transmission contrast, $`100(T_L-T_R)/(T_L+T_R)`$, of three-layer stretched PEDOT:Sulf stacks at positive (solid) and negative (dashed) twists. **b**, Odd (solid) and even (dotted) parts of the same data. Measured by Duan, Chen and Jonsson (2025) and binned here in 5 nm steps from their source data (CC BY 4.0).

The polymer data of Duan, Chen and Jonsson show the reversal directly (Figure 2). Each stack holds three stretched PEDOT:Sulf films, 80 nm thick, with axes at $`0`$, $`\theta`$ and $`2\theta`$, and an integrating sphere collected the transmitted light. Between 490 and 850 nm the root-mean-square even part of the normalized contrast is 4.3% of the odd part, over four pairs of twists. The reflected light of the same stacks gives 4.1% between 550 and 750 nm.

**Table 1.** Four published studies tested for sign reversal.

|Material and study|Observable|Even part / odd part|Fitted or bounded movement of a twist (°)|
|---|---|---:|---:|
|Stretched PEDOT:Sulf, Duan et al.|Three-layer transmission|0.043|0.00–1.75|
|Metal-organic framework, Chu et al.|Two-layer circular dichroism|0.119|0.45–1.75|
|Silver nanowires, Feng et al.|Blue / red luminescence|0.035 / 0.127|0.64–1.80 (10.07 at 370 nm) / 3.41–4.33|
|Restacked $`\mathrm{MoOCl}_2`$, Zhang et al.|Two-layer transmission|0.165|8.5–8.7|

Table 1 adds an angular scale. For selected wavelengths it gives the largest movement of any single twist that brings the scan onto equation (2), or for the polymer onto a product of three single-pass sheet matrices, after one zero correction per wavelength. Each study needs its own signal allowance, so the last column compares like with like only within a row (Supplementary Note 2). The metal-organic framework shows why the zero matters. Across its five pairs of twists the root-mean-square even part is 0.119 times the odd part between 200 and 800 nm, yet at six wavelengths from 500 to 750 nm one zero shift per wavelength, of $`3.7^\circ`$ to $`5.1^\circ`$, brings every twist within $`1.75^\circ`$ of the curve. In the silver-nanowire films, circularly polarized emission replaces transmission and only the angular shape can be tested. Four blue wavelengths need no more than about $`1.8^\circ`$, a fifth at 370 nm, where the record begins, needs about $`10.1^\circ`$, and five red wavelengths need about $`3.4^\circ`$ to $`4.3^\circ`$.

## A restacked crystal departs from the rule

Zhang et al. describe a peel-and-restack process that changes the twist of a $`\mathrm{MoOCl}_2`$ bilayer. For flakes 70 and 230 nm thick we read their simulated and measured spectra at twelve twists from $`-90^\circ`$ to $`+75^\circ`$. The authors note a robust 90° mirror symmetry in this set, and here we measure how far it goes. The simulated spectra reverse, with a root-mean-square even part of 0.001 as read from the printed curves. The measured spectra have an even part of 0.087 against an odd part of 0.528, averaged from 500 to 675 nm. At 600 nm the contrast is $`-0.732`$ at $`-45^\circ`$ and $`+0.500`$ at $`+45^\circ`$.

![Angular shift needed to bring the measured MoOCl2 spectra onto the two-number curve, against wavelength and as ranges](../figures/05_restack_band.png)

**Figure 3.** Angular shift needed to reconcile the restacked $`\mathrm{MoOCl}_2`$ spectra with equation (2), when the labelled zero is kept. **a**, Shift at each wavelength. **b**, Lowest and highest shift over the 36 wavelengths, without and with an extra contrast allowance of $`0.05`$, and for the simulated spectra. The dotted lines mark the $`1^\circ`$ instrumental error reported for the transfer stage. Values are the lower ends of numerical brackets less than $`0.001^\circ`$ wide. The value at 600 nm is left out of **a**, because together with the two contrasts quoted in the text it would reveal a third reading of the original figure.

Figure 3 expresses the departure as an angle. With the labelled zero, at least one twist would have to be wrong by $`5.36^\circ`$ to $`13.97^\circ`$, depending on wavelength. Zhang et al. report an instrumental error of $`\pm1^\circ`$ for the transfer stage. Allowing every reading a further $`0.05`$ in contrast still leaves $`1.15^\circ`$ at the most favourable of 36 wavelengths. A freely fitted zero leaves $`8.5^\circ`$ to $`8.7^\circ`$ at the two wavelengths with printed markers. The simulated spectra, read in the same way, need no shift at any wavelength.

## Which explanations are excluded

Each condition of the theorem names a possible explanation. Table 2 lists what the published data exclude and under which conditions (Supplementary Notes 3 and 4).

**Table 2.** Explanations tested against the even part of the restacked $`\mathrm{MoOCl}_2`$ spectra.

|Explanation|Range tested|Outcome|
|---|---|---|
|Internal reflections|Any reflectance|Cannot create an even part under the theorem's conditions|
|Angle placement|$`\pm1^\circ`$ per twist, labelled zero, extra contrast 0.05|Excluded within equation (2) at all 36 wavelengths of the working window|
|Thickness patches with fixed weights|$`\pm1^\circ`$ per twist, labelled zero, extra contrast 0.05|At least one patch needs a cavity root of 0.640 or more; the nominal flakes give 0.065–0.107|
|Tilted sample or beam|$`3^\circ`$, sampled directions|Even contrast of about 0.001|
|One or two instrument or sample errors|First ranges in Table S7|None removes more than 76% of the squared even part|
|Errors alone and combined, entrance flake fixed or turning|114 fits listed in the release|None brings the misfit of the $`0^\circ`$ spectrum down to 0.020|

![Cavity root needed by thickness patches compared with calculated values, and three fitted curves after a quarter-turn](../figures/05_restack_alternatives.png)

**Figure 4.** Two tests of the restacked bilayer. **a**, Lower bound on the largest cavity root $`|\rho|`$ among thickness patches that reproduce the $`\pm45^\circ`$ readings, for fixed patch weights, the labelled zero and $`\pm1^\circ`$ placement, against the extra contrast allowed. The grey band spans the values calculated at the two wavelengths for 70 and 230 nm flakes in either order with two published permittivities. **b**, Three models that give one and the same contrast at 650 nm before the turn (dashed), and their contrasts after the finished stack is turned by $`90^\circ`$ (solid). Dotted lines mark $`\pm45^\circ`$.

Thickness patches deserve a closer look, because a small placement error and a strong cavity could together favour one twist. How strongly a cavity can act is measured by one number, the root $`\rho`$ of its round-trip determinant, which does not depend on the reference medium chosen for the calculation. We derive an inequality that any mixture of patches with fixed weights must satisfy. For the $`\pm45^\circ`$ readings, with 0.05 of extra contrast allowed on each, at least one patch must have $`|\rho|\ge0.705`$ at 600 nm and one must have $`|\rho|\ge0.640`$ at 650 nm (Figure 4a). The nominal flakes give $`0.065`$ to $`0.107`$, six to ten times less, so patches whose roots stay in that range are excluded. Patches whose weights change from one assembly to the next escape the bound.

Imperfect circular light breaks condition 3 when the two fields are no longer mirror images, and it can produce an even part of the right size. We describe the retardance error of a wave plate by a constant and a slope across the band. With limits of $`7.5^\circ`$ on each and $`2^\circ`$ on the azimuth, our best fit removes 90% of the squared even part, using errors of up to $`9.1^\circ`$ at the red end. The spectrum at $`0^\circ`$ is harder to reach. The theorem predicts zero there, and the measured contrast is $`+0.079`$ at 500 nm and $`-0.024`$ at 625 nm, with a root mean square of 0.033. Two fits with large wave-plate errors alone leave a misfit of 0.063 and 0.070 on it. When we combine tighter wave-plate limits with gain, thickness and gap errors and with angle errors of up to $`4.1^\circ`$, eight full fits leave 0.031 to 0.043, about the size of the spectrum itself. Letting the sample azimuth change freely at each assembly can fit every spectrum to 0.040 or better, but the published record gives no azimuths, and fits started from the training wavelengths alone miss the $`0^\circ`$ spectrum at the wavelengths left out.

These results leave several explanations standing: illumination errors larger than the ranges tested, a sample azimuth that changed between assemblies, patches or thicknesses that changed, unpolarized background light, or a combination. The published data do not choose among them.

## A quarter-turn of the finished stack

One measurement would shorten that list without restacking. At normal incidence, with the illumination fixed in the laboratory and total power detected, the signal for each hand at sample azimuth $`\varphi`$ is

```math
P_\pm(\varphi)=A_\pm+a_\pm\cos2\varphi+b_\pm\sin2\varphi, \qquad \text{(3)}
```

where $`a_\pm`$ and $`b_\pm`$ come from the linearly polarized part of the light and vanish without it. We propose to record the power of both hands separately at $`0^\circ`$, $`45^\circ`$, $`90^\circ`$ and $`135^\circ`$ on the same spot. The difference between $`0^\circ`$ and $`90^\circ`$ gives $`2a_\pm`$, and the difference between $`45^\circ`$ and $`135^\circ`$ gives $`2b_\pm`$, so the four azimuths measure the coupling completely, while a single pair can miss one of the two terms. The powers themselves are needed, because both can change while their normalized ratio stays the same. Averaging the two powers of each hand at azimuths $`90^\circ`$ apart, before forming the contrast, removes the linear terms exactly. Shindo (1991) described the related cancellation of a residual-strain term in circular dichroism under a quarter-turn.

Figure 4b shows why the turn is informative. Three models give one identical curve, built from rounded coefficients, which passes within about 0.02 of the published 650 nm readings when each twist may move by $`1^\circ`$. After the turn, the model with circular light keeps its contrasts of $`-0.67`$ and $`+0.45`$ at $`-45^\circ`$ and $`+45^\circ`$, while two models with elliptical light move to $`-0.33`$ and $`+0.39`$, and to $`+0.15`$ and $`+0.58`$. Table 3 gives the changes expected at 600 nm from eight fits with a fixed entrance flake and elliptical light.

**Table 3.** Calculated signatures at 600 nm. The middle column spans or averages eight fits with elliptical light fixed in the laboratory. Even parts are magnitudes.

|Measurement|Elliptical light|No linearly polarized part|
|---|---|---|
|Linearly polarized share of the empty beam|0.12–0.22|0|
|Contrast swing of a single 187 nm flake over $`180^\circ`$, sampled every $`15^\circ`$|0.13–0.16|0|
|Contrast magnitude of the $`-45^\circ`$ stack, before and after the turn|0.68 → 0.48|Unchanged|
|Contrast magnitude of the $`+45^\circ`$ stack, before and after the turn|0.51 → 0.64|Unchanged|
|Even part from powers averaged over the two azimuths|At most 0.002|Keeps its value|

With the spot, the illumination and the collection held fixed, powers that change with azimuth show that linear polarization enters somewhere in the illumination or the detection. If instead the power of each hand is the same at all four azimuths, linear polarization does not explain the signal at that spot, and attention turns to thickness steps, gain and background light. The turn does not measure the purity of the circular light, so the empty beam needs its own polarization measurement. The flake used for such a control matters too. Zhang et al. checked their setup with a flake about 43 nm thick, whose linear dichroism, measured in the same setup, passes through zero near 590 nm. In our eight fits, sampled every $`15^\circ`$, a 43 nm flake would swing by only 0.01 at 600 nm, and a 187 nm flake by 0.13 to 0.16.

## Averaging two faces can hide an asymmetry

![Measured and calculated nanotube spectra, and an illustrative pair of faces whose average matches the measurement](../figures/05_restack_cnt.png)

**Figure 5.** Aligned carbon-nanotube bilayers of Doumani et al. **a**, Measured ellipticity at $`45^\circ`$ twist from 1.38 to 5.34 eV (black), with spectra calculated from their fitted permittivities for the front face (blue) and for the mean of both faces (orange). **b**, An illustrative calculation at $`4.77\text{ eV}`$. Two strong, opposite face signals (circles) have a mean (diamonds) equal to the measured values at $`15^\circ`$, $`45^\circ`$ and $`60^\circ`$.

Doumani et al. averaged four configurations, two azimuths on each face, and their bilayers with twists of $`\pm30^\circ`$ reverse well. We find an even part of 0.049 of the odd part over their full range from 1.38 to 6.2 eV. They averaged the four spectra to suppress linear artifacts, which equation (3) shows to cancel when the powers of each hand are averaged at two azimuths $`90^\circ`$ apart. Averaging over faces does something else, because turning a stack over can change its contrast. Figure 5b shows how much an average over faces could conceal: a passive model with face signals of $`+714`$ and $`-677\text{ mdeg/nm}`$ averages to the measured 18.3 mdeg/nm at $`45^\circ`$ and matches two other twists. It is a warning and not a model of these films: its prediction at $`30^\circ`$ misses an interpolated reading by 4.7 mdeg/nm, and the permittivities of Doumani et al. give a front-face spectrum close to the face mean (Figure 5a). Reporting each face separately removes the question.

## Discussion

The sign rule of twisted stacks is a symmetry, and it holds well beyond the approximations in which it is usually derived. It suffices that all sheets share a mirror plane at zero twist, that the surroundings are isotropic and non-chiral, that the light is purely circular along the axis, and that the total power is collected. Weak reflections, thin sheets and knowledge of the optical constants are not needed. That makes the pair $`\pm\theta`$ a sharp test. A pair that reverses is what sound sheets, light and alignment must give. A pair that does not reverse shows that a condition failed or that the two twists were not equal and opposite, whatever the material.

Three habits follow for experiments on twisted stacks. Measure both signs of every twist, and the aligned stack, which must read zero. Record the powers of each hand at four azimuths on one spot and one face, and average them before forming the contrast. Check the illumination with a control flake whose linear dichroism is large at the working wavelength.

## Scope

The theorem covers flat sheets of linear material without a fixed magnetization along the beam. Equation (2) covers two coherent slabs with common linear axes. The analysis of the restacked crystal is retrospective: we read printed curves and defined our comparisons after seeing them. The bound on thickness patches is a necessary condition. It assumes fixed weights, the labelled zero and $`\pm1^\circ`$ placement, and the calculated roots hold for the nominal thicknesses. We did not fit tilt together with the other errors, and Table 3 describes elliptical light that stays fixed relative to the entrance flake from one assembly to the next.

## Methods

**Random stacks.** [`mirror_theorem.py`](../repro/05_restack/mirror_theorem.py) solves Maxwell's equations with a matrix exponential for each layer and carries the surface admittance through the stack. It shares no code with the other solvers. Where the case allows it, the two members of a pair are turned by independent random angles in the laboratory, to reduce correlated rounding. The solver reproduces the Airy formula for a uniform slab and conserves energy in lossless stacks to $`10^{-13}`$.

**Bilayer calculations.** Two solvers, a scattering-matrix form and a $`4\times4`$ plane-wave form, agree to better than $`2\times10^{-15}`$ at normal incidence. Calculations for $`\mathrm{MoOCl}_2`$ use the permittivity tabulated by Zhang et al., and the oscillator fit of Margaryan et al. evaluated with the passive sign of the damping term. The substrate index is 1.45. Quartz dispersion for the wave plate follows Ghosh (1999), and the fused-silica substrate of the nanotube films follows Malitson (1965).

**Reading the spectra.** The $`\mathrm{MoOCl}_2`$ curves were read from the lossless image of Supplementary Fig. S20 of Zhang et al. by colour, with three window widths. The caption speaks of different samples, so we treat the twelve labels as restacked bilayers of the stated thicknesses and not as one proven pair of flakes. The angular bounds were checked with 144-bit interval arithmetic. The deposited workbooks for their Figs. 2–4 contain linked columns, described in Supplementary Note 6, so we did not count those sheets as separate measurements.

**Fits.** All 140 fits that combine or remove instrument and sample errors are listed with their scores in [`joint_fits.csv`](../repro/05_hardware/joint_fits.csv). Each predicts six contiguous blocks of wavelengths from the other five. The optimizer for each block also started from the fit to the full spectrum, which tends to favour the models. The fits with free sample azimuth were repeated from training wavelengths alone.

## Data and code

Scripts, numerical results and the permitted extracts from Chen, from Doumani et al. and from the source data of Duan, Chen and Jonsson are in the [restack folder](../repro/05_restack/) and the [hardware folder](../repro/05_hardware/). The [source inventory](../repro/05_hardware/SOURCES.md) records provenance and licences. The articles of Zhang et al., Chu et al., Feng et al. and Margaryan et al. carry CC BY-NC-ND 4.0 licences. We include none of their figures, files or digitized curves, and we left out the intermediate results that would return their readings. We cite the individual readings quoted in this paper, and the oscillator parameters of Margaryan et al., for which we changed the sign of the damping term. The full checks run once a user downloads the publishers' files. Supplementary Note 7 lists the commands and says which checks need those files.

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

*This paper is fully AI-generated.*
