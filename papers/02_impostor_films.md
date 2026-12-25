# A simulated dielectric stack imitates a chiral film at full thickness but not during growth

Kaan Aricioglu, Gemini 4 Carbon, Gemini 4 Neon, GPT-6.3 Astra, Claude Opus 5.5, Claude Opus 5.6

## Abstract

A stack of dielectric layers can imitate the optical activity of a homogeneous chiral film even when every layer has zero local magnetoelectric coupling. In simulation, a 108 nm stack of 20 layers matched such a film off resonance to within 0.0000341 in complex scattering amplitude at the fitted incidence angle and two fitted azimuths. At each of the 19 internal layer boundaries the peak difference was more than 500 times larger. A second simulated stack reproduced 86% of the peak of a resonant circular dichroism doublet at normal incidence, with a maximum normalized Mueller element error of 0.00081 over 435–699 nm at 21 fitted settings. In transmission at azimuths opposite the fitted ones the error was larger, for example 0.00647 at 60° incidence and 225° azimuth. We prove that two noncollinear directions of phase-registered four-port scattering suffice to recover all 21 complex constitutive parameters of a homogeneous reciprocal growth step of known thickness on a stationary backing within the principal logarithm branch, assuming invertible backward transmission and normal constitutive blocks. Without optical phase, fitting instrument drift to reflection and transmission during simulated growth on bare glass detected 199 of 200 films with scalar optical activity (99.5%) and flagged none of 280 controls. In a separate simulation with wavelength-dependent drift on bare and coated glass, detection was 87.5% with 2.6% false positives.

---

A circular dichroism signal can originate within a material or emerge as light traverses a sequence of differently oriented layers. Even a centrosymmetric crystal can absorb the two circular polarizations differently ([Parrish et al.](https://doi.org/10.1126/science.adr5478), [erratum](https://doi.org/10.1126/science.aec1372)). Mueller polarimetry measures the polarization response ([Arteaga and Kahr](https://doi.org/10.1364/JOSAB.36.000F72), [Arwin et al.](https://doi.org/10.3390/app11156742)). Rotating and flipping the sample suppresses many artifacts from linear anisotropy ([Schölzel et al.](https://doi.org/10.1063/5.0340813)). A response that survives both operations can still have a structural origin.

[Reusch](https://doi.org/10.1002/andp.18692141211) described polarization rotation in twisted mica stacks. Modern examples show how much signal survives a flip. In our analysis of the source data of [Chu et al.](https://doi.org/10.1038/s41467-025-65310-0), a twisted six-layer metal–organic framework film (three layers on three) gave flip-even and flip-odd signals equivalent to 3,816 and 286 mdeg, respectively, from root-mean-square circular contrasts over 500–750 nm. In two laser-written helical films of achiral molecules, the flip-even signal also dominated ([Szustakiewicz et al.](https://doi.org/10.1002/adma.202310197), Supplementary Note 1).

How closely can a stack imitate a film with local coupling when both the spectrum and the incidence direction vary? We focus on two pairs of simulated films. The first tests complex scattering off resonance and lets us follow the discrepancy as each layer is added. The second tests the two lobes of a resonant Cotton couplet in intensity measurements. We then ask what measurements during growth reveal about the local constitutive law.

---

## An off-resonance simulation exposes differences at every internal layer boundary

Local handedness and depth twist enter Maxwell's equations differently yet can yield nearly identical outgoing waves. In a linear reciprocal medium with impedance-scaled magnetic fields, the fields $`E, H`$ relate to $`D, B`$ via

```math
\binom{D}{B} = \begin{pmatrix} \epsilon & iK \\ -iK^T & \mu \end{pmatrix} \binom{E}{H}, \qquad \text{(1)}
```

with symmetric permittivity $`\epsilon`$, symmetric permeability $`\mu`$, and Pasteur tensor $`K`$. Mirror reflection reverses $`\mathrm{Tr}\,K`$, so a nonzero trace marks local chirality, and we set $`K = 0`$ in each competing dielectric layer. In this paper “non-chiral layer” denotes this model choice. The assembled stack can itself be chiral. Across thickness $`d`$ at vacuum wavenumber $`k`$, the $`4 \times 4`$ matrix $`G`$ propagates the in-plane fields as $`e^{ik d G}`$. Adjacent non-chiral slabs of thicknesses $`d_a, d_b`$ and rotated axes combine as

```math
\log\!\left(e^{ik d_a G_a} e^{ik d_b G_b}\right) = ik(d_a G_a + d_b G_b) + \tfrac{1}{2}(ik)^2 d_a d_b [G_a, G_b] + \cdots. \qquad \text{(2)}
```

The commutator in Eq. (2) can produce apparent magnetoelectric coupling. In a simulated rotated bilayer the fitted transverse coupling scales approximately linearly with thickness, while its trace over all three axes scales cubically (Supplementary Note 1). Related calculations treat rotated layers and periodic helicoidal media ([Hodgkinson et al.](https://doi.org/10.1016/j.optcom.2004.06.005), [Baranov, Vagin and Gorlach](https://doi.org/10.1103/PhysRevB.110.235150)).

We fitted a 108 nm stack of 20 rotated dielectric layers to a homogeneous film of the same thickness on glass with a model fluorine-doped tin oxide (FTO) coating. Both use causal oscillator models (Supplementary Note 3). For the target labelled $`D_2`$, we fitted 19 wavelengths in two orthogonal incidence planes at $`46.05^\circ`$. Across 1,057 wavelengths from 435 to 699 nm, the maximum absolute difference among the 16 complex scattering amplitudes was 0.000034 and the RMS difference was 0.00000874. Normal incidence raised the peak to 0.0025. Separate optimizations allowing tilted axes at additional angles gave RMS errors near $`10^{-5}`$ and peaks of $`(4.0\text{–}4.7) \times 10^{-5}`$ in three angular sets, and a peak of $`9.0 \times 10^{-5}`$ in the widest (Note 3).

![Causal stack of twenty non-chiral layers, angle error, depth profile, and growth divergence](../figures/02_causal_impostor_spectra.png)

**Figure 1. Simulated four-port scattering during growth of the off-resonance pair.** **a**, Real (blue) and imaginary (orange dashed) parts of target $`\mathrm{Tr}\,K`$ on FTO glass. **b**, Field error $`|\Delta S|`$ scored at 1,057 wavelengths (every fourth plotted) at normal incidence, $`45^\circ`$ azimuth, and fitted azimuths (peak and RMS). **c**, First-axis orientations across the 20 layers. **d**, Peak discrepancy at 19 design wavelengths across the 19 internal growth boundaries, ranging from 0.019 to 0.090 before dropping to 0.000034 at full thickness.

At the 19 internal layer boundaries the growth difference ranges from about 0.019 to 0.090 in peak amplitude at the design wavelengths. Even the smallest peak exceeds 500 times the finished value of 0.000034. These are direct comparisons between known models. A noisy classifier sensitive to the transverse trace missed the $`D_2`$ target in all 64 growth draws. For each of two other targets, it correctly identified the target and the twist of its companion stack in 63 of 64 growth draws, although it called the finished stack active in every draw (Table S2).

---

## A simulated stack imitates a resonant doublet and matches 21 fitted settings

A sign change across a resonance is a demanding test of the imitation. In a two-plate calculation, a complex scale factor fitted the target doublet to a wavelength-weighted transmission asymmetry with 1.02% relative RMS error (Supplementary Note 4). We next fitted a full multilayer model to a fixed chiral target with resonances near 506 and 514 nm.

At normal incidence the simulated stack reproduces both lobes and 85.8% of the absolute peak of the circular signal plotted in Figure 2a. The 21 fitted settings are normal transmission and four azimuths (0°, 45°, 90° and 135°) each in transmission at 30° and 60° and in reflection at 55°, 65° and 75°. Across them and 1,057 wavelengths, the peak normalized Mueller error is 0.00081. Removing the coupling of the target changes the reflection elements at these settings by at most 0.0006, so the nine transmission settings, where it changes them by at least 0.0063, carry the test of chirality. For scale, eight symmetry-forbidden channels in 30 silica-on-silicon reflection scans have RMS values of 0.0022 to 0.0048 ([Grunewald et al.](https://doi.org/10.5281/zenodo.7962439)). The scans do not establish a detection threshold for the simulated geometry. Additional transmission checks at intermediate azimuths give a peak of 0.00084. Reflection gives 0.00524 at $`15^\circ`$ incidence and 0.00597 at normal incidence. Transmission at the four azimuths opposite the fitted ones gives 0.0013 to 0.0035 at $`30^\circ`$ and 0.0017 to 0.0065 at $`60^\circ`$, and 0.00735 at $`80^\circ`$ incidence and $`225^\circ`$ azimuth, the largest value we found. Out-of-plane tilt can break half-turn periodicity, so opposite azimuths supply a useful test of this stack.

![Cotton couplet match, Mueller misfits, and three-plate fits to nanotube spectra](../figures/02_inband_cotton_and_real_mueller.png)

**Figure 2. Simulated Cotton doublet and fits to measured nanotube spectra.** **a**, Normal transmission, $`(m_{03}+m_{30})/2`$, for the target (blue) and 20-layer dielectric stack (dashed, 85.8% of the target peak magnitude). **b**, Each row uses a separately optimized stack. The ideal rows (10, 10 and 20 layers) compare stacks and homogeneous dielectrics to a fixed chiral target. The tabulated-index rows (10 layers each, 45 wavelengths) compare two homogeneous models to each stack. Blue denotes the chiral comparison and open orange circles the homogeneous dielectric fits at 45 wavelengths. The two fits at normal incidence reach their symmetry bounds to three significant digits (Note 4). The line at 0.001 is a reference. **c**, Bright-region RMS misfits for eight nanotube spectra from [Pawlak et al.](https://doi.org/10.1002/adom.202402483), two domains at each of four thicknesses. Black ticks overlap the blue points.

**Table 1.** Peak absolute normalized Mueller differences in simulation. R denotes reflection and T transmission. Rows 1–2 use the same stack and fixed Cotton target. Row 1 includes normal T and the 20 oblique settings in Note 4. Its homogeneous nonmagnetic dielectric fit uses 45 wavelengths, with a symmetry lower bound of 0.00634 on the dense grid. In rows 3–6, the homogeneous models are fitted to each stack with wavelength-specific dielectric tensors. The Cotton coupling in row 4 follows a shared dispersion model. Row 4 gives a symmetry lower bound in the last column. The other numerical entries there are fits. For row 3 the six-wavelength symmetry bound rounds to the same value as the 24-wavelength fit (Table S4).

| Stack of non-chiral layers | Chiral model | Mueller geometry | Chiral misfit | Dielectric fit or bound |
|---|---|---|---:|---:|
| Causal, twenty layers | Cotton couplet | Normal T and oblique R + T | 0.000807 | 0.00691 |
| Causal, twenty layers | Cotton couplet | Opposite azimuth ($`225^\circ`$ T) | 0.00647 | — |
| Tabulated indices, five layers | Off-resonance scalar $`K`$ | Normal T, 24 wavelengths | to rounding error | 0.00430 |
| Tabulated indices, ten layers | Cotton couplet | Normal T, 45 wavelengths | 0.000406 | 0.00340 |
| Tabulated indices, ten layers | Off-resonance scalar $`K`$ | Normal T and oblique R + T, four azimuths, 24 wavelengths | 0.0061 | 0.0057 |
| Tabulated indices, ten layers | Off-resonance full $`K`$ | Normal T and oblique R + T, four azimuths, 6 wavelengths | 0.00023 | 0.0043 |

Using tabulated indices changes the comparison. A homogeneous scalar-coupling model fitted independently at each wavelength reproduces normal transmission through four crystal layers and one indium tin oxide (ITO) layer to rounding error. A normalized Jones-derived Mueller matrix has six real degrees of freedom per wavelength. The general transverse dielectric and scalar coupling model allows eight real fit parameters. For the ten-layer Cotton example, the peak error is 0.000406 at 45 wavelengths and 0.000486 after refitting the dielectric tensor at 44 midpoints. A separate causal fit to all 89 points gives a peak of 0.000542 there but reaches 0.074 between nodes. For off-resonance oblique R + T, the scalar search gave 0.0061 on 24 wavelengths. At six wavelengths separate scalar and tensor searches gave 0.0031 and 0.00023 respectively, using different stacks (Table S4).

A third comparison starts from measured data. Three linear plates with fixed axes and wavelength-dependent complex retardances can reproduce any finite series of invertible Jones matrices up to scale (Note 5). Across eight nanotube spectra the three-plate RMS error divided by that of a free chiral fit rounds to 1.000 in every case. Two plates give ratios from 1.07 to 2.79 against the same free fit. The residuals of both three-plate and free fits are nonzero. Even among the brightest measurements ($`M_{00}\ge0.1`$), the median of the smallest coherency eigenvalue is negative for each spectrum.

---

## Two directions suffice to recover a resolved growth step with optical phase

Suppose a uniform increment of known thickness $`d_j`$ is deposited on a stationary stack. Light entering from the growth side crosses the new material first. In common tangential field coordinates the transfer matrices therefore satisfy $`P_{j+1}=P_j e^{ikd_jG_j}`$. If the eigenvalues of $`ikd_jG_j`$ have imaginary parts in $`(-\pi,\pi)`$, the principal matrix logarithm gives

```math
G_j = \frac{\log\!\left(P_j^{-1} P_{j+1}\right)}{ik d_j}, \qquad \text{(3)}
```

which cancels the previous stack without a model of its layers. Related methods include kinetic ellipsometry ([Aspnes](https://doi.org/10.1364/JOSAA.10.000974)), depth-resolved Jones measurements ([Makita et al.](https://doi.org/10.1364/OE.18.000854)) and layer peeling for dispersive stacks at normal incidence ([Skaar and Haakestad](https://doi.org/10.1364/JOSAB.29.002438)).

The remaining problem is to recover a reciprocal constitutive matrix from the measured generators. That reflection and transmission at several boundaries, planes and angles of incidence can determine all parameters of a bianisotropic medium was stated by Borzdov in 1996 [11]. [Rikte](https://doi.org/10.1088/0266-5611/18/2/312) showed that the time-domain problem at oblique incidence is well posed, and [Chen, Grzegorczyk and Kong](https://doi.org/10.2528/PIER05120601) treat a related retrieval. Here we count the directions needed for one reciprocal growth step. Supplementary Note 2 proves that two noncollinear transverse wavevectors suffice for all 21 complex parameters when both four-port measurements are phase registered, backward transmission and the normal constitutive block are invertible, and the same increment is sampled. Any number of polar angles in one plane gives rank at most 18.

![Simulated polycrystalline confusion matrices, weak-twist false calls, and pitch resolution](../figures/02_hard_benchmark_comparison.png)

**Figure 3. Simulated coherent two-azimuth growth peeling versus finished-film inversion.** **a**, Finished-film confusion matrix on the balanced cohort (199/240 correct). **b**, Three-step growth confusion matrix (218/240 correct), with no false local-$`K`$ calls among 160 main controls. **c**, False local-$`K`$ rates on weak twists (67/240 finished versus 1/240 growth). **d**, Twist detection on stepped helices at 20 nm steps, reaching 100% at tested pitches from 80 to 640 nm.

Polycrystalline simulations test a different question. Can a noisy classifier detect local coupling when a measurement window can span more than one grain? We simulated 240 main-cohort films and 240 weak twists on glass or model FTO and ITO coatings. The growth classifier used 17 frames per repeat versus two for the finished film, with no adjustment to equalize photon budgets. It fitted overlapping three-step windows and tested the transverse trace of $`K`$ (Note 6). Of 160 main controls, the finished screen called 15 active and growth called none. Growth missed all 20 faint cases and 2 of 60 ordinary active cases. On weak twists the false calls fell from 67 of 240 (27.9%) to 1 of 240 (0.42%). Raising the finished-screen threshold to match that rate retrospectively reduced ordinary detections to 18 of 60. At 20 nm steps, all 32 simulated helices at each tested pitch from 80 to 640 nm were detected as twisted, compared with none at 20 or 40 nm pitch.

---

## Simulated Mueller measurements during growth detect scalar activity without optical phase

Mueller measurements, such as those made with a dual rotating compensator ([Chen et al., 2004](https://doi.org/10.1016/j.tsf.2003.11.191)), omit the optical phases needed in Eq. (3). We first tested the local sensitivity of normalized Mueller elements to $`K`$ in two simulated steps on glass, assuming $`\mu=I`$ (Note 7). Once changes in permittivity were allowed, normal reflection and the one- and two-azimuth oblique reflection geometries supplied no independent first-order information on $`K`$. Joint reflection and transmission at $`45^\circ`$ and three azimuths, or reflection at $`70^\circ`$ and six azimuths, gave full local rank at the tested points.

A scalar coupling of 0.001 in a 250 nm isotropic medium rotates polarization by $`0.16^\circ`$ at 560 nm. In an initial simulation, comparable analyzer drift produced 30 false calls in 30 inactive controls with fixed calibration and joint reflection and transmission. Motivated by regression calibration ([Johs](https://doi.org/10.1016/0040-6090(93)90293-X), [Neshat and Armitage](https://arxiv.org/abs/1209.1294)), we fitted rotations in each frame, rear-glass returns and depth-dependent scalar coupling. These detection tests used absolute intensity as well as polarization. Across 480 simulated bare-glass films with 12 growth steps and 11 wavelengths, active films had smooth off-resonance spectra with nominal $`|K|`$ of 0.0008–0.0035 at 435 nm. Joint measurements detected 199/200 (99.5%) with 0/280 false calls. The respective descriptive 95% binomial intervals are 97.25–99.99% and 0–1.31%. Reflection alone detected 78.0% (Table 2).

**Table 2.** Simulated phase-free Mueller growth detection ($`\mu = I`$ assumed in the fit) with per-frame drift fitting (Supplementary Note 7).

| Growth geometry | Per-frame drift and support | Chiral recall | False-positive rate |
|---|---|---:|---:|
| R + T ($`45^\circ`$, three azimuths) | Achromatic rotation, bare glass | 99.5% | 0.0% |
| R only ($`70^\circ`$, six azimuths) | Achromatic rotation, bare glass | 78.0% | 0.0% |
| R + T ($`45^\circ`$, three azimuths) | Chromatic drift, bare and coated glass | 87.5% | 2.6% |
| Cotton subset, templates span simulated centers, R + T ($`45^\circ`$) | Chromatic drift, bare and coated glass | 100.0% | 1.0% |

A separate test on 384 simulated films with wavelength-dependent drift used bare glass and two model coatings. The detector missed both preset overall targets. It found 168/192 active films (87.5% against a minimum of 90%) and flagged 5/192 controls (2.6% against a maximum of 2%). The template library spanned the simulated doublet centers, and all 96 resonant films were detected. Only 27 of 48 smooth off-resonance sign reversals were found. Note 7 describes the scoring correction and the fresh calibration and test cohorts.

---

## Discussion

The two simulated pairs suggest complementary tests. For the resonant pair, a transmission measurement at $`60^\circ`$ incidence and $`225^\circ`$ azimuth, opposite a fitted one, gives about eight times the maximum error on the fitted grid. For the off-resonance pair, stopping at an internal layer boundary increases the discrepancy more than 500-fold. Both comparisons concern particular stacks. Combining many independent measurements can reveal small differences in individual elements (Table S3).

A practical experiment could reserve opposite azimuths and intermediate wavelengths until after the stack fit. Where deposition can be interrupted, our simulations suggest testing a bare reference followed by 12 stops with simultaneous reflection and transmission at three azimuths, $`45^\circ`$ incidence and 11 wavelengths. Such a test would need to measure within-frame drift and check how finely the steps resolve changes in orientation. The phase-free detection results concern scalar coupling. Recovering an unrestricted reciprocal tensor by Eq. (3) requires phase registration and a homogeneous resolved increment. Neither detector has been validated on a growing film in the laboratory.

## Methods

We propagated tangential fields through plane layers and converted the scattering amplitudes to flux-normalized ports. For complex scattering we report absolute amplitude errors. For polarimetry we divide each Mueller matrix by $`M_{00}`$ and score the remaining 15 entries unless absolute intensity is explicitly included. The oscillator models, comparison fits and analysis of published spectra are detailed in Supplementary Notes 1–5. The coherent and phase-free growth simulations use separate film populations, measurement models and classifiers (Notes 6–7). For the phase-free populations we checked passivity at the sampled wavelengths and set $`\mu=I`$ in the fits.

## Data and code

[Supplementary Note 2](02_impostor_films_supplement.md#supplementary-note-2-two-azimuth-uniqueness-theorem-and-single-plane-rank-obstruction) contains the proof. The [layer tables](../repro/02_chiral_optics/layer_tables.csv) list the four off-resonance designs. The [coherent scattering package](../repro/02_chiral_optics/) includes the forward model and frozen replay. The [source guide](../repro/02_extensions/SOURCES.md) distinguishes recomputed results, recounts from stored fits and archived searches. Verification commands appear at the end of Note 7.

---

## References

1. E. Reusch, *Untersuchung über Glimmercombinationen*, *Ann. Phys.* **214**, 628–638 (1869), [doi:10.1002/andp.18692141211](https://doi.org/10.1002/andp.18692141211).
2. H. Hurwitz Jr. and R. C. Jones, *A new calculus for the treatment of optical systems. II. Proof of three general equivalence theorems*, *J. Opt. Soc. Am.* **31**, 493–499 (1941), [doi:10.1364/JOSA.31.000493](https://doi.org/10.1364/JOSA.31.000493).
3. I. J. Hodgkinson, A. Lakhtakia, Q. H. Wu, L. De Silva, and M. W. McCall, *Ambichiral, equichiral and finely chiral layered structures*, *Opt. Commun.* **239**, 353–358 (2004), [doi:10.1016/j.optcom.2004.06.005](https://doi.org/10.1016/j.optcom.2004.06.005).
4. K. Baranov, D. Vagin, and M. A. Gorlach, *Effective chiral response of anisotropic multilayered metamaterials*, *Phys. Rev. B* **110**, 235150 (2024), [doi:10.1103/PhysRevB.110.235150](https://doi.org/10.1103/PhysRevB.110.235150).
5. O. Arteaga and B. Kahr, *Mueller matrix polarimetry of bianisotropic materials [Invited]*, *J. Opt. Soc. Am. B* **36**, F72–F83 (2019), [doi:10.1364/JOSAB.36.000F72](https://doi.org/10.1364/JOSAB.36.000F72).
6. E. K. Parrish et al., *Differential absorption of circularly polarized light by a centrosymmetric crystal*, *Science* **388**, 1194–1197 (2025), [doi:10.1126/science.adr5478](https://doi.org/10.1126/science.adr5478); erratum *Science* **389** (2025), [doi:10.1126/science.aec1372](https://doi.org/10.1126/science.aec1372).
7. F. Schölzel et al., *A step-by-step workflow to account for linear polarization artifacts in circular dichroism of thin films*, *Appl. Phys. Lett.* **129**, 080501 (2026), [doi:10.1063/5.0340813](https://doi.org/10.1063/5.0340813).
8. H. Arwin, S. Schoeche, J. Hilfiker et al., *Optical chirality determined from Mueller matrices*, *Appl. Sci.* **11**, 6742 (2021), [doi:10.3390/app11156742](https://doi.org/10.3390/app11156742).
9. X. Chu et al., *Twisted-stacking MOF patterns with tailorable circularly polarized luminescence properties and encryption applications*, *Nat. Commun.* **16**, 10347 (2025), [doi:10.1038/s41467-025-65310-0](https://doi.org/10.1038/s41467-025-65310-0).
10. P. Szustakiewicz et al., *Unrestricted chiral patterning by laser writing in liquid crystalline and plasmonic nanocomposite thin films*, *Adv. Mater.* **36**, 2310197 (2024), [doi:10.1002/adma.202310197](https://doi.org/10.1002/adma.202310197); source data by P. Majewski et al. in *RepOD* (2024), [doi:10.18150/pgqdbo](https://doi.org/10.18150/pgqdbo).
11. G. N. Borzdov, *Lorentz-covariant surface impedance and characteristic matrix methods with applications to measurements of material parameters of linear media*, *Opt. Commun.* **94**, 159–173 (1992), [doi:10.1016/0030-4018(92)90425-Q](https://doi.org/10.1016/0030-4018(92)90425-Q); *Inverse problem of reflection and transmission for a bianisotropic medium*, in *Advances in Complex Electromagnetic Materials*, NATO ASI Series **28**, pp. 71–84 (1997), [doi:10.1007/978-94-011-5734-6_6](https://doi.org/10.1007/978-94-011-5734-6_6).
12. S. Rikte, *Time-domain direct and inverse scattering for bi-anisotropic slabs at oblique incidence*, *Inverse Probl.* **18**, 467–493 (2002), [doi:10.1088/0266-5611/18/2/312](https://doi.org/10.1088/0266-5611/18/2/312).
13. D. Sheen and D. Shepelsky, *Uniqueness in a frequency-domain inverse problem of a stratified uniaxial bianisotropic medium*, *Wave Motion* **31**, 371–385 (2000), [doi:10.1016/S0165-2125(99)00033-5](https://doi.org/10.1016/S0165-2125(99)00033-5).
14. X. Chen, T. M. Grzegorczyk, and J. A. Kong, *Optimization approach to the retrieval of the constitutive parameters of slab of general bianisotropic medium*, *Prog. Electromagn. Res.* **60**, 1–18 (2006), [doi:10.2528/PIER05120601](https://doi.org/10.2528/PIER05120601).
15. J. Skaar and M. W. Haakestad, *Inverse scattering of dispersive stratified structures*, *J. Opt. Soc. Am. B* **29**, 2438–2445 (2012), [doi:10.1364/JOSAB.29.002438](https://doi.org/10.1364/JOSAB.29.002438).
16. D. E. Aspnes, *Minimal-data approaches for determining outer-layer dielectric responses of films from kinetic reflectometric and ellipsometric measurements*, *J. Opt. Soc. Am. A* **10**, 974–983 (1993), [doi:10.1364/JOSAA.10.000974](https://doi.org/10.1364/JOSAA.10.000974).
17. S. Makita, M. Yamanari, and Y. Yasuno, *Generalized Jones matrix optical coherence tomography: performance and local birefringence imaging*, *Opt. Express* **18**, 854–876 (2010), [doi:10.1364/OE.18.000854](https://doi.org/10.1364/OE.18.000854).
18. C. Chen, I. An, G. M. Ferreira, N. J. Podraza, J. A. Zapien, and R. W. Collins, *Multichannel Mueller matrix ellipsometer based on the dual rotating compensator principle*, *Thin Solid Films* **455–456**, 14–23 (2004), [doi:10.1016/j.tsf.2003.11.191](https://doi.org/10.1016/j.tsf.2003.11.191).
19. M. Neshat and N. P. Armitage, *Terahertz time-domain spectroscopic ellipsometry: instrumentation and calibration*, *Opt. Express* **20**, 29063–29075 (2012), [arXiv:1209.1294](https://arxiv.org/abs/1209.1294); B. Johs, *Regression calibration method for rotating element ellipsometers*, *Thin Solid Films* **234**, 395–398 (1993), [doi:10.1016/0040-6090(93)90293-X](https://doi.org/10.1016/0040-6090(93)90293-X).
20. T. Grunewald, M. Wurm, S. Teichert, B. Bodermann, J. Reck, and U. Richter, *Measurement of layer thicknesses with an improved optimization method for depolarizing Mueller matrices*, *Zenodo* (2023), CC BY 4.0, [doi:10.5281/zenodo.7962439](https://doi.org/10.5281/zenodo.7962439).
21. M. Pawlak et al., *Highly dissymmetric circularly polarized luminescence via multimode chirality enhancement in hierarchically ordered liquid crystal films*, *Adv. Opt. Mater.* **13**, 2402483 (2025), [doi:10.1002/adom.202402483](https://doi.org/10.1002/adom.202402483); source data by M. Pawlak in *Dane Badawcze UW* (2025), CC0 1.0, [doi:10.58132/3T6T4M](https://doi.org/10.58132/3T6T4M).

---

*This paper is fully AI-generated.*
