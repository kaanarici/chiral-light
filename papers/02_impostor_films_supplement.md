# Supplementary Information: A simulated dielectric stack imitates a chiral film at full thickness but not during growth

Kaan Aricioglu, Gemini 4 Carbon, Gemini 4 Neon, GPT-6.3 Astra, Claude Opus 5.5, Claude Opus 5.6

---

## Supplementary Note 1: Four-port electrodynamics, commutator scaling, symplectic span, and finite-band bounds

This note provides the $`4 \times 4`$ tangential generator, port-scattering transformation, depth-twist commutator scaling, finite-sampling symplectic span proof, and transmission versus four-port $`K_{\max}`$ bounds underlying the opening Results section of the main paper.

**Constitutive symmetry and tangential $`4 \times 4`$ propagation.** With $`e^{-i\omega t}`$ time dependence and impedance-scaled magnetic fields, a passive local linear reciprocal medium obeys Eq. (1) of the main paper, whose $`6 \times 6`$ matrix we call $`C`$, with $`\epsilon = \epsilon^T`$, $`\mu = \mu^T`$, and passivity $`(C - C^\dagger)/(2i) \succeq 0`$ at $`\omega \gt 0`$. Under an improper orthogonal transformation $`U`$ with $`\det U = -1`$, $`K \mapsto -U K U^T`$, so $`\mathrm{Tr}\,K \neq 0`$ forbids every improper point symmetry locally; conversely, $`\mathrm{Tr}\,K = 0`$ occurs both in chiral traceless tensors such as $`\mathrm{diag}(1, 1, -2)`$ and in achiral noncentrosymmetric classes.

**Flip contrasts in published films.** For a reported circular dichroism $`c`$ in mdeg we used $`h=\tanh(c\ln(10)/65960)`$. We took the RMS over wavelengths of the half-sum and half-difference of the front and back contrasts and applied the inverse conversion to each RMS. In the RH-3+3 six-layer film of [Chu et al.](https://doi.org/10.1038/s41467-025-65310-0) the two values were 3,816 and 286 mdeg over 500–750 nm (Supplementary Fig. 15a source data). The single-layer control reached about 6.06 mdeg in absolute value over that band (Fig. 3a). For two laser-written helical films in the [RepOD data](https://doi.org/10.18150/pgqdbo) accompanying [Szustakiewicz et al.](https://doi.org/10.1002/adma.202310197), the corresponding values were 199 and 26 mdeg (SMP110_p08) and 145 and 20 mdeg (SMP113_p01) over 300–480 nm, averaging contrasts at 0°, 45°, 90° and 135° on each face before combining faces. These are our calculations.

For vacuum wavenumber $`k = 2\pi/\lambda`$, reduced transverse wavevector $`q = (q_x, q_y)^T`$, tangential field vector $`F = (E_x, E_y, H_x, H_y)^T`$, and transverse/normal ($`t, z`$) block ordering, define

```math
J = \begin{pmatrix} 0 & -1 \\ 1 & 0 \end{pmatrix}, \qquad W = \begin{pmatrix} 0 & -J \\ J & 0 \end{pmatrix}, \qquad L = W\,\mathrm{diag}(q, q), \qquad D_0 = C_{zz}^{-1}. \qquad \text{(S1)}
```

Eliminating $`(E_z, H_z)^T = -D_0 (C_{zt} + L^T) F`$ from Maxwell's curl equations yields

```math
\partial_z F = ik G F, \qquad W G = C_{tt} - (C_{tz} + L) D_0 (C_{zt} + L^T). \qquad \text{(S2)}
```

In a lossless nonmagnetic exterior medium of refractive index $`n`$, let $`g = (n^2 - \lvert q\rvert^2)^{1/2}`$ for propagating ports, and $`Y = g I + q q^T / g`$. Expanding $`E_t = Y^{-1/2} a^\pm`$ and $`H_t = \pm J Y^{1/2} a^\pm`$ partitions the port transfer matrix $`P`$ into $`2 \times 2`$ blocks, $`A`$ and $`B`$ in the upper row and $`C'`$ and $`D'`$ in the lower, and gives the 16-entry four-port scattering matrix

```math
S = \begin{pmatrix} r_f & t_b \\ t_f & r_b \end{pmatrix} = \begin{pmatrix} -D'^{-1} C' & D'^{-1} \\ A - B D'^{-1} C' & B D'^{-1} \end{pmatrix}. \qquad \text{(S3)}
```

Algebraic conversion $`S \mapsto P`$ requires common phase registration across all four blocks and invertible $`t_b = D'^{-1}`$.

**Unresolved layers.** We combined two equal-thickness layers with principal permittivities 3.6, 2.9 and 3.1, rotated in-plane by 0 and 0.7 rad. At 550 nm we applied the two-direction inverse in Note 2 to the logarithm of their combined transfer at total thicknesses 16, 8, 4 and 2 nm. The last halving gave log–log slopes 1.0005 for $`\|K_{tt}\|_F`$ and 3.0007 for $`|\mathrm{Tr}\,K|`$. These effective coefficients describe the inversion of a composite step.

**Finite-sampling span.** Take finitely many positive wavenumbers and transverse wavevectors with distinct $`(k_i,q_i q_i^T)`$. Use lossless block-diagonal dielectrics with fixed $`\epsilon_{zz}=a \gt 0`$, $`\mu=I`$ and a real symmetric transverse block $`E`$ varying in an open set. Assume $`B_i=I-q_iq_i^T/a\succ0`$ and $`D_i=E-(Jq_i)(Jq_i)^T\succ0`$. Write $`L(C)`$ for a block matrix with only a lower-left block $`C`$ and $`V(C)`$ for one with only an upper-right block $`C`$. In coordinates $`(E_t,-iJH_t)`$ the generators are $`X_i=k_i[V(B_i)-L(D_i)]`$. Generator differences span the tuples $`Y_i=k_i L(C)`$ for any symmetric $`C`$. The double bracket $`[[Y_i,X_i],Y_i]=2k_i^3 L(C B_i C)`$ iterated with the original $`Y_i`$ gives powers of $`\alpha_i=k_i^2u^TB_i u`$ multiplying $`Y_i`$ for $`C=uu^T`$. The matrices $`k_i^2 B_i`$ are distinct since their largest eigenvalues are $`k_i^2`$. Generic $`u`$ thus gives distinct $`\alpha_i`$. Polynomial interpolation isolates each sample, and generic rank-one matrices span the symmetric matrices.

At each isolated sample the bracket with $`X_i`$ gives diagonal blocks proportional to $`(B_i C,-C B_i)`$. Bracketing again with $`X_i`$ and subtracting the available lower block gives upper blocks proportional to $`B_i C B_i`$, spanning all symmetric matrices. Upper and lower brackets give diagonal blocks $`(A,-A^T)`$ for arbitrary $`A`$ since products of symmetric matrices span all matrices. This proves the product Lie algebra $`\prod_i\mathfrak{sp}(4,\mathbb R)`$. It supplies no thickness budget or finite-stack error estimate.

**Four-port versus transmission estimates.** At normal incidence, consider a uniform real background index $`n`$ with a symmetric traceless in-plane permittivity perturbation $`s(z)`$ of spectral norm at most $`n\Delta n`$ and $`\mu=I`$. In coordinates $`(E_t,-JH_t/n)`$ remove the background propagator and project the remaining transfer onto an infinitesimal rotation by taking minus one quarter of the trace against $`\mathrm{diag}(J,J)`$. The unperturbed propagator at separation $`u`$ has diagonal blocks $`\cos(nku)I`$ and off-diagonal blocks $`i\sin(nku)I`$. Each perturbation inserts the lower-left block $`ik s/n`$. The first-order trace vanishes. Multiplying the blocks for two insertions gives the second-order term
$`k^2/(4n^2)\int_{0 \lt z_1 \lt z_2 \lt D}\sin^2(nk(z_2-z_1))\mathrm{Tr}(J s(z_2)s(z_1))\,dz_1 dz_2`$.
Bounding the trace magnitude by $`2n^2\Delta n^2`$ and dividing by $`kD`$ gives the following second-order upper bound on the apparent scalar coupling, with $`\phi=nkD`$.

```math
K_{\max}^{\text{4-port}} = \frac{\Delta n^2(\phi^2 - \sin^2\phi)}{8 n^2 k D}. \qquad \text{(S4)}
```

At $`D = 108\text{ nm}`$ and $`\lambda = 555\text{ nm}`$, $`K_{\max}^{\text{4-port}}`$ equals $`3.5 \times 10^{-3}`$ for calcite, $`1.6 \times 10^{-3}`$ for $`\mathrm{KTiOPO}_4`$ with the b axis normal, $`1.2 \times 10^{-4}`$ for $`\mathrm{CsPbCl}_3`$, and $`9 \times 10^{-6}`$ for sapphire. In a separate simulation we fitted complex Jones ratios in transmission alone, allowing complex scalar coupling and transverse dielectric anisotropy. The fitted coupling magnitude reached 3.83 times Eq. (S4) for 30 nm of calcite and 1.18 times for 108 nm on glass. For 30 nm of rutile in air it exceeded the comparison scale $`\lvert K\rvert_T = \Delta n^2(\phi - \sin\phi)/(2 n^2 k D)`$ by a factor of 1.50. The transmission calculations use rounded principal indices (1.66 and 1.486 for calcite, 2.65 and 2.95 for rutile). These fits impose no passivity constraint on the recovered slab.

---

## Supplementary Note 2: Two-azimuth uniqueness theorem and single-plane rank obstruction

This note states and proves the two-azimuth uniqueness theorem for resolved reciprocal growth steps and gives the planted-fault diagnostics supporting the third Results section of the main paper.

**Theorem.** Assume local linear reciprocal layers, continuous tangential fields, invertible $`C_{zz}`$, and phase-registered four-port measurements before and after deposition, with invertible backward transmission and known port bases. The backing is stationary. The same homogeneous increment of known thickness $`d \gt 0`$ is measured at two noncollinear transverse wavevectors at a common nonzero frequency. Within the class for which the imaginary parts of the eigenvalues of $`ikdG`$ lie strictly between $`-\pi`$ and $`\pi`$ at both directions, the measurements uniquely determine its 21 complex constitutive parameters. With all directions in a single plane the generator map has rank at most 18.

**Proof.** In Eq. (S3), recover $`D'=t_b^{-1}`$, $`C'=-D'r_f`$, $`B=r_bD'`$ and $`A=t_f-B r_f`$. Transform from port amplitudes to the common tangential field coordinates of Eq. (S2). Propagation through finite layers is invertible. Since the new layer comes first, $`P_j^{-1}P_{j+1}=e^{ikdG}`$. On the stipulated strip, the principal logarithm inverts the exponential, including on Jordan blocks by analytic functional calculus. Thus both generators are known.

Write $`R=\mathrm{diag}(I_2,-I_2)`$, $`Z=\mathrm{diag}(1,-1)`$. Reciprocity makes $`C_{tt}R`$ and $`D_0Z`$ symmetric and gives $`C_{tz}=R C_{zt}^T Z`$. Using $`L^TR=-ZL^T`$ in Eq. (S2) yields

```math
W G R = A + H^T L^T - L H + L F L^T, \qquad \text{(S5)}
```

where we now use $`A=(C_{tt}-C_{tz}D_0 C_{zt})R`$ and $`F=D_0 Z`$ for symmetric matrices and $`H=D_0 C_{zt}R`$. The 10, 3 and 8 entries are independent subject to invertibility of $`F`$. Indeed $`C_{zz}=(FZ)^{-1}`$, $`C_{zt}=C_{zz}HR`$, $`C_{tz}=R C_{zt}^T Z`$ and $`C_{tt}=AR+C_{tz}HR`$ reconstruct the blocks.

Apply Eq. (S5) to the difference between two solutions, using the same letters for the differences. Symmetric parts give $`-A=L_1 F L_1^T=L_2 F L_2^T`$. Each $`L_j`$ has two columns supported in separate field blocks, each proportional there to $`Jq_j`$. Their column spaces intersect only at zero. Every column of $`A`$ belongs to both spaces, so $`A=0`$. Applying a left inverse of $`L_1`$ and its transpose then gives $`F=0`$. Skew parts require $`L_jH`$ symmetric. Its row space equals that of $`H`$ by left invertibility and, after transposition, lies in the column space of $`L_j`$. Again the intersection is zero, forcing $`H=0`$.

For collinear directions write $`L=tL_*`$ with $`L_*`$ of rank two. The symmetric data depend only on $`A`$ and $`t^2 L_* F L_*^T`$, hence have rank 13 with two distinct values of $`t^2`$, or 10 with one. The skew part has rank five for any nonzero $`t`$. Its kernel consists exactly of $`H=S L_*^T`$ for symmetric $`2\times2`$ matrices $`S`$, since symmetry forces the row-space inclusion just proved and a left inverse forces $`S=S^T`$. Thus one nonzero direction or its opposite pair gives rank 15, a plane with two distinct absolute transverse magnitudes gives 18, and normal incidence alone gives 10. Small changes in this kernel preserve the open strip condition for a finite set of angles. $`\square`$

That reflection and transmission at several boundaries, planes and angles of incidence can determine all parameters of a bianisotropic medium was stated by Borzdov in the [1996 book of abstracts of the Chiral conference](https://congress2020.metamorphose-vi.org/files/chiral_1996_book_of_abstracts.PDF), followed by [Borzdov (1997)](https://doi.org/10.1007/978-94-011-5734-6_6). [Borzdov (1992)](https://doi.org/10.1016/0030-4018(92)90425-Q) and [Sheen and Shepelsky (2000)](https://doi.org/10.1016/S0165-2125(99)00033-5) concern related problems. We did not check the full texts of the 1992, 1997 and 2000 papers and make no priority claim for the direction count.

Across 24 noiseless tilted-tensor tests, inversion of two exact generators recovers all 21 complex parameters within $`2.67 \times 10^{-14}`$ (reciprocity $`7.02 \times 10^{-16}`$, unitarity $`8.88 \times 10^{-16}`$). Supplementary Table S1 lists the ten numerical and physical fault checks verified in [../repro/02_chiral_optics/verify_fast.py](../repro/02_chiral_optics/verify_fast.py).

**Supplementary Table S1.** Planted physical and numerical fault controls for coherent two-azimuth peeling.

| Planted fault | Diagnostic response |
|---|---|
| Omit reciprocal transpose in $`C`$ | Reciprocity residual rises to 0.0357 |
| Interchange the two azimuth labels | Tensor error rises to 7.91 |
| Drop one azimuth | Rank-deficiency rejection (rank 15 < 21) |
| Zero target magnetic loss $`m_a`$ | Minimum dissipation eigenvalue $`-4.48 \times 10^{-6}`$ |
| Reverse Lorentz damping sign | Pole imaginary part flips to $`+0.18`$ |
| Inject dielectric gain | Largest scattering singular value $`1 + 0.0107`$ |
| Reverse transfer order ($`P_{j+1} P_j^{-1}`$) | Matrix product residual rises to 0.510 |
| Add $`+0.03\text{ rad}`$ phase to $`r_f`$ | Tensor error rises to 0.843 |
| Bring eigenphase near logarithm branch cut | Rejected by modal angle guard ($`\gt 2.8\text{ rad}`$) |
| Insert nonfinite frame or zero $`t_b`$ | Immediate rejection |

---

## Supplementary Note 3: Off-resonance Kramers–Kronig four-port synthesis and angle perturbations

This note gives the causal Lorentz oscillator parameterization, exact residuals across all four off-resonance four-port stack designs, out-of-design perturbation grid, and multi-angle re-optimization benchmarks supporting Figure 1 and the opening Results section of the main paper.

**Four causal oscillators.** Simulated 108 nm chiral targets sit on 615 nm of an FTO surrogate on $`n = 1.52`$ glass, using $`\epsilon_{\mathrm{FTO}}(E) = 2.83 + 1.12/[1 - (E/6.1)^2 - 0.073i\,E/6.1] - 1.28^2/[E(E + 0.18i)]`$ with photon energy $`E`$ in eV. Four causal Lorentz oscillators $`x_j = \lambda_j / \lambda`$, $`D_j = 1 - x_j^2 - i\gamma_j x_j`$ with $`\lambda_j = (240, 380, 550, 900)\text{ nm}`$, $`\gamma_j = (0.36, 0.60, 0.80, 0.60)`$, $`f = (0.46, 0.13, 0.022, 0.045)`$, $`b = (3.40, 2.78, 3.07)`$, and $`x = 240\text{ nm}/\lambda`$ define

```math
\epsilon_a = b_a + \sum_{j=1}^4 \frac{f_j}{D_j}, \qquad K_a = \frac{g_a x}{D_1}, \qquad \mu_a = 1 + m_a\!\left(1 + \frac{x^2}{D_1}\right), \qquad m_a = \frac{1.06\,g_a^2}{f_1}. \qquad \text{(S6)}
```

Here $`x`$ enforces $`C(-\omega) = C(\omega)^*`$. For each axis with nonzero $`g_a`$ the first oscillator contributes a loss block with positive diagonal entries and determinant $`0.06 x^2 g_a^2 [\mathrm{Im}(1/D_1)]^2`$ at positive frequency. The other oscillators add positive electric loss. Competing stacks of non-chiral layers set $`K = 0, \mu = I`$ with rotated causal principal axes $`\epsilon_{\ell a} = b_{\ell a} + \sum_{j=1}^4 u_{\ell a j}^2 / D_j`$ ($`1.001 \le b_{\ell a} \le 8`$, minimum electric losses for the second and first rows of S2 respectively $`1.31 \times 10^{-9}`$ and $`2.60 \times 10^{-8}`$). Stacks are fitted at 19 design wavelengths across $`q = (0.72, 0)`$ and $`(0, 0.72)`$ ($`46.05^\circ`$ incidence) and scored across 1,057 wavelengths (435–699 nm at 0.25 nm spacing), agreeing with an independent $`6 \times 6`$ modal solver to $`1.47 \times 10^{-14}`$. For the 20-layer design matched to target $`D_2`$, $`\lvert\mathrm{Tr}\,K\rvert \in [0.002120, 0.004195]`$, $`\sigma_{\max}(S) \lt 0.91290`$, $`\mathrm{Re}\,n`$ spans 0.94–3.69 in the stack (0.72–6.51 across all four designs), and the 528 odd-quarter holdout wavelengths give $`3.39856 \times 10^{-5}`$ peak and $`8.73578 \times 10^{-6}`$ RMS error. Across 1,057 wavelengths, the corresponding homogeneous $`K \to 0`$ null peaks are $`8.92844 \times 10^{-4}`$ for $`10^3 g = (5, -3, -6.4)`$ and $`9.17037 \times 10^{-4}`$ for $`D_2`$. Noiseless layer peeling on $`D_2`$ recovers $`\max\lvert\widehat{K}\rvert = 4.78 \times 10^{-13}`$ on the stack and $`2.68 \times 10^{-12}`$ target error. The transverse terms nearly cancel ($`g_x+g_y=0.9\times10^{-3}`$). At the 19 design nodes the peak scattering difference between $`D_2`$ and a traceless reference with $`10^3 g=(4,-4,0)`$ is $`9.96\times10^{-5}`$. The finished and growth screens called the $`D_2`$ target active in 1/64 and 0/64 draws, respectively (Supplementary Table S2).

**Supplementary Table S2.** Simulated four-port residuals (1,057 wavelengths, $`46.05^\circ`$ polar incidence and orthogonal azimuths; 19-node null peak with coupling set to zero and other parameters unchanged) and paired 64-draw noisy classifications (16-stop growth).

| Target $`10^3 g`$ (layers, min. nm) | Peak $`\lvert\Delta S_{ij}\rvert`$ | RMS $`\lvert\Delta S_{ij}\rvert`$ | Null peak ($`K \to 0`$) | Finished: target / stack $`K`$ | Growth: target $`K`$ / stack twist / both right |
|---|---:|---:|---:|---:|---:|
| $`(1.2, 1.2, 1.2)`$ (20, 0.620) | $`8.93780 \times 10^{-5}`$ | $`2.80564 \times 10^{-5}`$ | $`1.04728 \times 10^{-3}`$ | 64/64 / 64/64 | 63/64 / 64/64 / 63/64 |
| $`(5, -3, -6.4)`$ (20, 1.966) | $`5.67659 \times 10^{-5}`$ | $`1.61282 \times 10^{-5}`$ | $`8.88933 \times 10^{-4}`$ | 64/64 / 64/64 | 63/64 / 64/64 / 63/64 |
| $`D_2`$: $`(4.5, -3.6, -6.4)`$ (20, 0.868) | $`3.40594 \times 10^{-5}`$ | $`8.74087 \times 10^{-6}`$ | $`9.15434 \times 10^{-4}`$ | 1/64 / 0/64 | 0/64 / 64/64 / 0/64 |
| $`D_2`$: $`(4.5, -3.6, -6.4)`$ (10, 3.228) | $`5.87153 \times 10^{-5}`$ | $`1.71595 \times 10^{-5}`$ | $`9.15434 \times 10^{-4}`$ | 1/64 / 0/64 | 0/64 / 64/64 / 0/64 |

**Additional directions.** Table S3 tests the fixed stack. For its idealized signal-to-noise ratios we divide each complex difference by $`9\times10^{-5}+1.4\times10^{-4}|S_{ij}^{\mathrm{target}}|`$ and take the Euclidean norm. Equal prior probabilities and independent Gaussian quadrature noise of that standard deviation give error $`\Phi(-\mathrm{SNR}/2)`$ for two known signals. The separate [archived optimizations](../repro/02_extensions/results.json) for target $`D_2`$ allowed tilted axes and 20 or 40 layers. For normal plus two oblique directions, three polar angles by four azimuths, and five polar angles by four azimuths, the six fits over 435–699 nm gave RMS errors from $`9.42\times10^{-6}`$ to $`1.27\times10^{-5}`$ and peaks from $`4.00\times10^{-5}`$ to $`4.72\times10^{-5}`$. A seventh fit, over seven polar angles by eight azimuths, gave a peak of $`9.0\times10^{-5}`$. During growth, the smallest ratio of an internal-boundary peak to the finished peak is 544 for the $`D_2`$ stack of the main paper, 537 and 559 for the other two anisotropic designs and 258 for the scalar design.

**Supplementary Table S3.** Perturbations of the fixed 20-layer $`D_2`$ stack without re-optimization.

| Perturbed observation | Peak $`\lvert\Delta S_{ij}\rvert`$ | RMS $`\lvert\Delta S_{ij}\rvert`$ | Whitened SNR / scale factor |
|---|---:|---:|---|
| Fitted azimuths ($`46.05^\circ`$), bare glass | $`3.81546 \times 10^{-5}`$ | $`9.80366 \times 10^{-6}`$ | FTO removed |
| Fitted azimuths, 19 design nodes | $`3.40594 \times 10^{-5}`$ | $`9.08927 \times 10^{-6}`$ | SNR 2.36 (11.9% ideal Bayes error) |
| Fitted azimuths, 1,057 wavelengths | $`3.40594 \times 10^{-5}`$ | $`8.74087 \times 10^{-6}`$ | SNR 17.0 ($`8.65 \times 10^{-18}`$ ideal error) |
| Blue extension 400–435 nm ($`D_2`$ / scalar) | $`3.02087 \times 10^{-4}`$ / $`1.04353 \times 10^{-3}`$ | $`6.77596 \times 10^{-5}`$ / $`2.09158 \times 10^{-4}`$ | $`\sim 9\times`$ / $`\sim 12\times`$ jump |
| $`45^\circ`$ azimuth at $`46.05^\circ`$ polar | $`1.19295 \times 10^{-3}`$ | $`2.93137 \times 10^{-4}`$ | Unfitted azimuth |
| $`65^\circ`$ polar, both fitted azimuths | $`1.27472 \times 10^{-3}`$ | $`3.32989 \times 10^{-4}`$ | Unfitted polar |
| $`20^\circ`$ polar, both fitted azimuths | $`1.80562 \times 10^{-3}`$ | $`5.03814 \times 10^{-4}`$ | Unfitted polar |
| Normal incidence ($`0^\circ`$ polar) | $`2.47500 \times 10^{-3}`$ | $`6.60383 \times 10^{-4}`$ | $`\sim 73\times`$ fit residual |
| 19 intermediate growth boundaries, 19 design nodes (smallest boundary peak $`1.9 \times 10^{-2}`$) | $`8.95424 \times 10^{-2}`$ | $`2.22234 \times 10^{-2}`$ | $`36\times`$ normal shift, $`2,629\times`$ fit |

---

## Supplementary Note 4: Resonant Cotton-couplet synthesis and tabulated-index multilayer grids

This note details the two-oscillator Cotton lineshape coupling, passive 20-layer Cotton stack checks, and full off-resonance and resonant tabulated-index comparison grids supporting Figure 2a,b and Table 1 of the main paper.

**Causal Cotton lineshape and 20-layer simulation.** We simulated two 10 nm plates rotated by 45° relative to each other. Each carries one of the two target resonances. For transmission Jones matrix $`t`$ we fitted $`\lambda(t_{12}-t_{21})/(t_{11}+t_{22})`$ by a complex multiple of the target $`K(\lambda)`$ at 86 wavelengths over 470–555 nm. The residual norm divided by the data norm was 1.02%. This is a shape comparison.

The stack optimization used 44 wavelengths. We evaluated its spectrum on a finer grid without refitting. The simulated 108 nm passive Kramers–Kronig chiral target on $`n = 1.52`$ glass places its two Cotton resonance centers at 505.9 and 514.2 nm ($`E_0 \pm 20\text{ meV}`$, 40 meV width, nominal peak $`\lvert g_{\mathrm{CD}}\rvert = 0.0100`$, minimum $`6 \times 6`$ dissipation eigenvalue $`4.83 \times 10^{-9} \gt 0`$; adding a 10 eV sum-rule pole to cancel the high-frequency $`\omega K(\omega)`$ tail changes the fit peak only from $`8.07388 \times 10^{-4}`$ to $`8.07389 \times 10^{-4}`$). Across 1,057 wavelengths (435–699 nm) and 21 air-side geometries—$`T(0^\circ, 30^\circ, 60^\circ)`$ plus $`R(55^\circ, 65^\circ, 75^\circ)`$ with normal T counted once and each oblique direction at azimuths $`0^\circ, 45^\circ, 90^\circ, 135^\circ`$—the 20-layer passive $`K = 0`$ stack (2.80–8.62 nm layers, $`\lambda_{\min}(\mathrm{Im}\,\epsilon) = 8.21 \times 10^{-3} \gt 0`$) captures 85.3% of the absolute peak of $`m_{03}`$ in normal transmission (85.8% for the symmetrized curve in Figure 2a). The normalized Mueller errors are $`8.07 \times 10^{-4}`$ peak and $`7.95 \times 10^{-5}`$ RMS over 15 elements, versus $`6.34 \times 10^{-3}`$ symmetry lower bound ($`6.91 \times 10^{-3}`$ in a 45-wavelength passive tensor fit) for homogeneous $`K=0,\ \mu=I`$ slabs. Intermediate checks inside the half-circle—$`T(15^\circ, 45^\circ, 70^\circ)`$ at $`22.5^\circ, 67.5^\circ, 112.5^\circ`$—give a peak of $`8.42 \times 10^{-4}`$ and $`R(70^\circ)`$ stays at $`6.09 \times 10^{-4}`$, whereas opposite-azimuth $`T(60^\circ, 225^\circ)`$ reaches $`6.47 \times 10^{-3}`$ and low-angle $`R(15^\circ, 22.5^\circ)`$ reaches $`5.24 \times 10^{-3}`$.

**Symmetry lower bound.** At normal incidence the transmission Jones matrix of a homogeneous reciprocal nonmagnetic $`K=0`$ slab between isotropic ports is a matrix function of the symmetric transverse Schur complement $`\epsilon_{tt}-\epsilon_{tz}\epsilon_{zt}/\epsilon_{zz}`$, hence symmetric. Jones transposition maps the normalized Mueller matrix $`m`$ to $`H m^T H`$ with $`H=\mathrm{diag}(1,1,1,-1)`$ in our Stokes basis. The triangle inequality therefore bounds the peak error from below by $`\max_{ij}|(m-Hm^T H)_{ij}|/2`$. This bound need not be attained by a physical slab.

**Tabulated-index simulations.** Tables S4 and S5 use 108 nm stacks on glass, with layers at least 2 nm thick and 1 nm mixed interfaces. The [material sequences and sources](../repro/02_extensions/SOURCES.md) include measured indices, model fits and digitized data, and list each stack from the glass side to the air side. Each off-resonance search used six wavelengths. Where reported, we refitted the homogeneous comparator to the selected stack at 24 wavelengths. In S4.5 the six-point scalar and ordinary peak errors both round to 0.0031 for the selected stack. The tensor search in S4.6 selected a different stack and was scored only at six wavelengths. A trace-free tensor also gave a comparable fit there. The Cotton searches used a shared coupling spectrum with variable band parameters and a separate dielectric fit at each wavelength. At the 44 intermediate wavelengths the stack and coupling parameters were held fixed while the dielectric response was refitted. A separate causal calculation fitted 183 electric poles with positive semidefinite residues at the combined 89 nodes. Its peak errors between nodes are reported in S5.

**Supplementary Table S4.** Simulated off-resonance stacks with tabulated indices. Homogeneous comparators are fitted at each wavelength over 435–699 nm (24 wavelengths except the final row at six). The parenthesis in row 1 gives the six-point symmetry lower bound. The independent six-point replay fixes the transverse dielectric trace, leaving six real parameters, and reproduces the normalized data to machine precision without requiring a passive fitted slab.

| Mueller geometry | Chiral model | Chiral misfit | Homogeneous $`K = 0`$ misfit |
|---|---|---:|---: |
| $`T(0^\circ)`$, 5 layers | Scalar $`K`$ | $`2 \times 10^{-16}`$ | $`4.3 \times 10^{-3}`$ ($`4.296 \times 10^{-3}`$ bound) |
| $`T(0^\circ, 45^\circ)`$, 2 azimuths | Scalar $`K`$ | $`3.8 \times 10^{-4}`$ | $`3.2 \times 10^{-3}`$ |
| $`T(0^\circ, 30^\circ, 60^\circ)`$, 4 azimuths | Scalar $`K`$ | $`1.6 \times 10^{-3}`$ | $`4.7 \times 10^{-3}`$ |
| $`T(0^\circ) + R(55^\circ, 65^\circ, 75^\circ)`$, 2 azimuths | Scalar $`K`$ | $`2.0 \times 10^{-3}`$ | $`4.0 \times 10^{-3}`$ |
| $`T(0^\circ, 30^\circ, 60^\circ) + R(55^\circ, 65^\circ, 75^\circ)`$, 4 azimuths | Scalar $`K`$ | $`6.1 \times 10^{-3}`$ | $`5.7 \times 10^{-3}`$ |
| $`T(0^\circ, 30^\circ, 60^\circ) + R(55^\circ, 65^\circ, 75^\circ)`$, 4 azimuths (6 $`\lambda`$) | Full $`K`$ tensor | $`2.3 \times 10^{-4}`$ | $`4.3 \times 10^{-3}`$ |

**Supplementary Table S5.** Simulated resonant stacks over 435–699 nm. Only the ideal Kramers–Kronig (KK) rows share the fixed target with 505.9 and 514.2 nm resonances. The tabulated-index rows allow wavelength-specific dielectric fits except for the separate 89-node KK tests. The homogeneous dielectric column reports symmetry bounds at normal incidence and fits for oblique grids. “Front + back” uses the two transmission directions.

| Stack of non-chiral layers ($`K = 0`$) | Mueller dataset | Chiral misfit | Homogeneous $`K = 0`$ misfit | Generalization check |
|---|---|---:|---:|---|
| Ideal KK, 10 layers | $`T(0^\circ)`$ front + back (1,057 $`\lambda`$) | $`5.27 \times 10^{-5}`$ | $`6.34 \times 10^{-3}`$ | Maximum over both directions |
| Ideal KK, 20 layers (2.80–8.62 nm) | $`T(0^\circ, 30^\circ, 60^\circ) + R(55^\circ, 65^\circ, 75^\circ)`$, $`0^\circ\text{–}135^\circ`$ az. (1,057 $`\lambda`$) | $`8.07 \times 10^{-4}`$ | $`6.91 \times 10^{-3}`$ | Exposed at $`T(60^\circ, 225^\circ) = 6.47 \times 10^{-3}`$ |
| Tabulated indices, 10 layers | $`T(0^\circ)`$ couplet (45 $`\lambda`$ / 44 midpoints) | $`4.06 \times 10^{-4}`$ / $`4.86 \times 10^{-4}`$ | $`3.40 \times 10^{-3}`$ / $`3.46 \times 10^{-3}`$ | 89-pt KK $`5.42 \times 10^{-4}`$; 0.074 inter-node |
| Tabulated indices, 5 layers | $`T(0^\circ)`$ single band (45 $`\lambda`$ / 44 midpoints) | $`6.59 \times 10^{-4}`$ / $`6.40 \times 10^{-4}`$ | $`3.18 \times 10^{-3}`$ / $`3.14 \times 10^{-3}`$ | 89-pt KK $`7.83 \times 10^{-4}`$; 0.184 inter-node (couplet $`1.25 \times 10^{-3}`$) |
| Tabulated indices, 10 layers | $`T(0^\circ, 30^\circ, 60^\circ)`$ / $`T + R`$, 4 az. (45 $`\lambda`$) | $`3.96 \times 10^{-3}`$ / $`5.00 \times 10^{-3}`$ | $`3.44 \times 10^{-3}`$ / $`4.99 \times 10^{-3}`$ | Both models give comparable peak errors |

---

## Supplementary Note 5: Open experimental Mueller benchmarks and three-plate Jones factorization

This note provides the empirical error metrics across open spectroscopic Mueller datasets and the exact three-plate non-chiral Jones factorization supporting Figure 2c and the second Results section of the main paper.

**Oxide reflection standards and chiral-nanotube Cloude eigenvalues.** Across 30 spectroscopic reflection Mueller scans of isotropic thermal $`\mathrm{SiO}_2/\mathrm{Si}`$ thickness standards (6–1000 nm thickness, $`20.14^\circ\text{–}70.14^\circ`$ incidence, 435–699 nm, CC BY 4.0; [Grunewald et al., 2023](https://doi.org/10.5281/zenodo.7962439)), the eight symmetry-forbidden p/s cross-block elements exhibit $`2.19 \times 10^{-3}`$ to $`4.76 \times 10^{-3}`$ RMS error (median $`2.98 \times 10^{-3}`$, median peak $`1.16 \times 10^{-2}`$, second-difference noise estimate $`7.5 \times 10^{-4}`$; omitting a single 572.4 nm spike at $`380\text{ nm}, 70.14^\circ`$ gives $`3.44 \times 10^{-3}`$). Across eight 16-element transmission Mueller spectra of chiral organic-nanotube films (1.6–8.9 $`\mu`$m thickness, 352–648 nm, CC0 1.0; [Pawlak et al., 2025](https://doi.org/10.1002/adom.202402483)), the smallest eigenvalue of the unit-trace Cloude coherency matrix $`H = \frac{1}{4}\sum_{i,j} m_{ij}\sigma_i \otimes \sigma_j^*`$ has bright-region ($`M_{00} \ge 0.1`$) medians from $`-0.0156`$ to $`-0.0110`$, with 71.1%–87.2% of all 149 wavelengths per spectrum more than $`3\sigma`$ below zero (40 Gaussian perturbations using second-difference noise estimates of $`1.16 \times 10^{-3}`$ to $`1.75 \times 10^{-3}`$).

**Exact three-plate non-chiral Jones equivalence at normal incidence.** Any finite collection of invertible $`2 \times 2`$ complex Jones matrices $`J`$, with rows $`(a, b)`$ and $`(c, d)`$, factors in a generic rotated real basis $`\varphi`$ (avoiding isolated entry zeros, with trivial diagonal and antidiagonal limits) as

```math
J = D(r)\begin{pmatrix} v & w \\ w & v \end{pmatrix} D(t), \qquad D(r) = \mathrm{diag}(r, r^{-1}), \qquad v^2 = ad, \quad w^2 = bc, \quad r^2 = \frac{ab}{vw}, \quad t = \frac{a}{vr}, \qquad \text{(S7)}
```

when all four entries are nonzero. This follows by multiplying the three factors, with $`v^2-w^2=\det J\ne0`$. A real rotation avoids the finitely many isolated entry zeros across a finite sample. If a diagonal entry vanishes for all rotations the matrix is antisymmetric, and if an off-diagonal entry vanishes identically it is scalar. The scalar case uses $`w=0`$. For the antisymmetric case use $`v=0`$, $`w^2=bc`$ and $`r/t=b/w`$.

The three factors are linear dichroic retarders at $`\varphi,\varphi+45^\circ,\varphi`$, respectively. Complex eigenvalue ratios are free at every wavelength. Normalization absorbs an overall complex scalar. The result concerns Jones products without interplate reflections or dispersion constraints. For historical context see [Hurwitz and Jones](https://doi.org/10.1364/JOSA.31.000493).

**Measured spectra.** Across the eight nanotube spectra (two domains at each of four thicknesses) and 13 helical-film spectra the three-plate RMS error divided by that of the free chiral Jones fit rounded to 1.000. For nanotubes two plates gave 1.07–2.79 times the free-fit RMS (Figure 2c). The preset two-plate comparison used a different chiral model with a fixed linear axis. Two plates had to come within 10% of that model, which itself had to improve on one ordinary plate by at least a factor of two. Only domain 2 at 2.7 µm qualified. Its two ratios were 1.087 and 2.772. The [fit records](../repro/02_extensions/nanotube_fits.csv) use the bright region and all 15 varying normalized elements.

---

## Supplementary Note 6: Coherent four-port growth simulation parameters and threshold sensitivity

This note specifies the polycrystalline forward-simulation parameters, slice-boundary stop distributions, decision rules, stratum breakdowns, and matched-specificity threshold sweeps supporting Figure 3 and the third Results section of the main paper.

**Forward model and inversion decision rules.** Across 480 blind films ([../repro/02_chiral_optics/evidence/freeze.json](../repro/02_chiral_optics/evidence/freeze.json); 2 repeats $`\times`$ 19 wavelengths $`\times`$ 2 azimuths; 2 frames/repeat finished versus 17 frames/repeat growth, photon budget unequalized), thicknesses span 96–458 nm with 5–12 tilted biaxial grains (0.10–0.48 rad), 1–4 nm nominal contact capped at 35% of the first grain thickness and $`\le 2\text{ nm}`$ intergrain mixing, $`1:2:1`$ lateral thickness columns (2%–5%), $`\pm 0.23`$-step stop jitter (Supplementary Table S6), equal FTO (1.8 nm / 0.006 offset), ITO (0.65 nm / 0.003), and bare glass supports (omitting step $`0 \to 1`$ cancels bare-substrate offsets), $`0.5\% + 0.15\text{ nm}`$ depth noise, 1% port gain error, $`10^{-4}\text{–}3 \times 10^{-4}\text{ rad}`$ phase drift, and $`(9 \times 10^{-5} + 1.4 \times 10^{-4}\lvert S_{ij}\rvert)(1 + 0.65 z^2)`$ quadrature noise, where $`z=(\lambda/\mathrm{nm}-567)/132`$.

**Supplementary Table S6.** Distances to the nearest internal slice boundary (including contact and mixing regions) across 480 films and 7,200 interior growth stops.

| Boundary gap (nm) | 0–0.05 | 0.05–0.1 | 0.1–0.25 | 0.25–0.5 | 0.5–1 | 1–2 | $`\ge 2`$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| Per-film minimum (480) | 50 | 42 | 98 | 112 | 110 | 43 | 25 |
| Interior stops (7,200) | 54 | 50 | 151 | 251 | 482 | 451 | 5,761 |

Retaining wavelengths with $`\sigma_{\min}(\overline{t}_b) \gt 0.18`$, growth solves Eqs. (3) and (S5) across 13 overlapping 3-step windows ($`\sim 18\text{–}86\text{ nm}`$, $`\mathrm{cond}(V) \le 10^6`$, $`\lvert\arg z\rvert \lt 2.8\text{ rad}`$ on $`\ge 5`$ wavelengths), while finished films lift a whole-film branch near $`\pm 2\pi(1.85)d/\lambda`$. Growth calls twist when cross-repeat demeaned transverse birefringence covariance exceeds $`0.028^2`$ (finished: median $`\lVert\mathrm{Re}\,\widehat{K}_{tt}\rVert_F \gt 0.045`$); otherwise both call local $`K`$ when repeat-mean $`a_r = \mathrm{median}_\lambda\,\mathrm{mean}_j\,\mathrm{Re}(\widehat{K}_{xx} + \widehat{K}_{yy})/2`$ satisfies $`\lvert a_1 + a_2\rvert/2 \gt \max(0.00032,\, 0.75\lvert a_1 - a_2\rvert)`$.

**Cohort results, weak twists, pitch resolution, and threshold sweep.** Supplementary Table S7 gives the stratum breakdown across the 240-film main cohort (24 versus 5 discordant pairs favoring growth, paired exact $`p = 0.000546`$; on FTO alone, 70 to 73 gives paired $`p = 0.55`$; finished-film faint-$`K`$ detections come with 8/80 LD–LB false local-$`K`$ calls plus 2/80 twist calls) and the 240 weak-twist films (paired $`p = 2.71 \times 10^{-20}`$). On 320 nm stepped helices on FTO sampled at 20 nm steps ($`\sim 60\text{ nm}`$ windows, 32 draws per pitch), twist calls rise from 0/32 at 20 nm, 0/32 at 40 nm, and 1/32 at 60 nm to 32/32 across 80–640 nm (89.1% lower 95% confidence bound at 80 nm; 0 false $`K`$ calls). Supplementary Table S8 gives the matched-specificity threshold sweep ([../repro/02_chiral_optics/matched.py](../repro/02_chiral_optics/matched.py)); with no false call among the 240 weak twists (scores strictly above 0.0015045519 finished and 0.0003343365 growth, both rounded up), ordinary-$`K`$ recall is 15/60 finished versus 58/60 growth.

**Supplementary Table S7.** Simulated coherent classification across the 240-film main cohort and 240 weak-twist films (95% CIs in brackets).

| Cohort stratum | Films | Metric | Finished film | Growth peeling |
|---|---:|---|---:|---:|
| All balanced main cohort | 240 | Correct calls | 199 (82.9%) | 218 (90.8%) |
| Ordinary local $`K`$ (nominal amplitude 0.001–0.005) | 60 | Chiral recall | 55 | 58 |
| Faint local $`K`$ (nominal amplitude 0.000065–0.00038) | 20 | Chiral recall | 5 | 0 |
| Fixed-axis LD–LB controls | 80 | Neutral calls | 70 | 80 |
| Random biaxial grain sequences | 40 | Twist calls | 38 | 40 |
| Stepped helices (0.25–2.1 rad) | 40 | Twist calls | 31 | 40 |
| Main negatives combined | 160 | False local-$`K`$ calls | 15 | 0 |
| Support: FTO / ITO / Glass | 80 / 80 / 80 | Correct calls | 70 / 64 / 65 | 73 / 72 / 73 |
| Weak twists: 0.003–0.012 rad | 120 | False local-$`K`$ calls | 17 (14.17% [8.47, 21.71]) | 0 (0.00% [0, 3.03]) |
| Weak twists: 0.012–0.080 rad | 120 | False local-$`K`$ calls | 50 (41.67% [32.74, 51.02]) | 1 (0.83% [0.021, 4.56]) |
| All weak twists (0.003–0.080 rad) | 240 | False local-$`K`$ calls | 67 (27.92% [22.34, 34.05]) | 1 (0.42% [0.011, 2.30]) |

**Supplementary Table S8.** Matched-specificity threshold sensitivity across coherent finished-film and growth screens.

| Screen | Threshold | Weak-twist false (240) | Main-negative false (160) | Ordinary recall (60) | Faint recall (20) |
|---|---:|---:|---:|---:|---:|
| Finished | 0.00032 | 67 | 15 | 55 | 5 |
| Growth | 0.00032 | 1 | 0 | 58 | 0 |
| Finished | 0.00100 | 7 | 5 | 34 | 0 |
| Growth | 0.00100 | 0 | 0 | 34 | 0 |
| Finished | 0.001438 | 1 | 4 | 18 | 0 |
| Growth | 0.001438 | 0 | 0 | 17 | 0 |
| Finished | 0.00150 | 1 | 4 | 15 | 0 |
| Growth | 0.00150 | 0 | 0 | 13 | 0 |

---

## Supplementary Note 7: Phase-free Mueller Jacobian ranks, drift tolerances, and blind cohort breakdowns

This note reports the ball-arithmetic Jacobian rank tests, fixed-calibration failure baselines, mechanical and optical tolerance sweeps, and selected stratum counts for the 480-film achromatic and 384-film chromatic Mueller growth simulations supporting Table 2 and the fourth Results section of the main paper.

**Detection models.** Both scored simulations use 12 deposits, 11 wavelengths from 435 to 699 nm and scalar $`K`$. They include absolute intensity $`M_{00}`$ as well as the normalized elements. The rank tests below use normalized elements alone. Passivity was checked at sampled wavelengths. With scalar loss the condition on each principal axis is $`\mathrm{Im}\,\epsilon_a\,\mathrm{Im}\,\mu\ge(\mathrm{Im}\,K)^2`$ with nonnegative diagonal losses. The 480 bare-glass films have real $`K`$ and $`\mu=I`$. In the 384-film experiment all films have $`\mathrm{Im}\,\mu=0.0005 I`$, including controls, while the fits set $`\mu=I`$. Thus the fits omit a known source of loss.

**Two-step rank tests.** We count real directions in the complex coupling tensor after allowing nuisance parameters to vary. The [256-bit numerical calculation](../repro/02_extensions/verify.py) uses two 28 nm increments at 435 nm on known glass with $`\mu=I`$. Normal reflection and reflection at $`70^\circ`$ with one or two azimuths each give rank 0/36. Explicit 60-layer pairs (120 nm total) agree in reflection after every layer to $`6\times10^{-15}`$ at normal incidence and $`5\times10^{-15}`$ for one oblique azimuth, in separate simulations. At two azimuths we report only the rank test. Six reflection azimuths at $`70^\circ`$ and three joint reflection and transmission azimuths at $`45^\circ`$ each give 36/36. These are local sensitivity results. With zero magnetic loss, imaginary coupling perturbations are formal directions outside the passive model.

**Fixed calibration.** In an archived 850-film simulation with a uniform scalar coupling model and no rear-glass returns, R + T during growth found 150/150 ordinary active cases (2/300 false) and six-azimuth reflection found 135/150 (4/300 false). Finished R + T found 126/150 (8/300 false). In a separate 204-film stress test, analyzer drift over 12 steps gave 30/30 false calls in R + T and 24/30 in reflection. Both fits rejected all 44 cases with full rear-glass returns. For equal and opposite coupling in the two halves, R + T detected 0/14 and reflection detected 11/14. Detection did not require locating the reversal.

**Achromatic drift on bare glass.** In the two-step rank calculation, fitting wavelength-independent polarizer and analyzer rotations retained 38.6% of the uniform-coupling signal in R + T and 78.5% in reflection. In the separate 480-film simulation (Table S9) the fit allowed per-frame rotations, incoherent rear-glass returns and three orthogonal polynomial modes of scalar coupling versus depth. The 18–25 nm deposits were internally uniform. Azimuths were spaced by $`60^\circ`$ for R + T and $`30^\circ`$ for reflection alone. Both phase-free simulations used a frame log-gain standard deviation of 0.005 and independent Gaussian element noise of standard deviation $`0.001(1+0.5z^2)\sqrt{0.3M_{00}}`$, with $`z`$ as in Note 6. The off-resonance spectral factor was $`\lambda/(\lambda^2-p^2)`$ with $`p`$ between 275 and 345 nm and nominal amplitude 0.0008–0.0035 at 435 nm. We used a covariance-weighted norm of the three real amplitudes with cutoffs 6.0983 for R + T and 5.7248 for reflection, taking the higher cutoff from two inactive calibration groups. Fits with misfit at least 1.2 were refused. Refusals remain in denominators as missed detections or noncalls. Table S10 reports separate perturbation sweeps.

**Supplementary Table S9.** Simulated 480-film bare-glass Mueller growth breakdown (200 active, 280 inactive; `r` denotes model-misfit refusal).

| Film stratum | $`R + T`$ ($`45^\circ`$, 3 az.) drift fit | $`R + T`$ static fit | $`R`$ ($`70^\circ`$, 6 az.) drift fit | $`R`$ static fit |
|---|---:|---:|---:|---:|
| Clean and tilted columns (40 / 80) | 40/40, 0/80 | 40/40, 0/80 | 29/40, 0/80 | 40/40, 0/80 |
| Rear-glass returns (40 / 80) | 40/40, 0/80 | 3/40 (r37), 0/80 (r72) | 39/40, 0/80 | 0/40 (r40), 0/80 (r80) |
| Optics drift $`0.07^\circ\text{–}0.44^\circ`$ (40 / 80) | 40/40, 0/80 | 32/40 (r6), 53/80 (r25) | 34/40, 0/80 | 27/40 (r9), 50/80 (r20) |
| Ramp, reversal, partial $`K(z)`$ (60 / 0) | 60/60, — | 40/60 (0/20 rev.), — | 38/60, — | 43/60, — |
| Combined rear + wander + $`K(z)`$ (20 / 40) | 19/20, 0/40 | 0/20 (r20), 0/40 (r40) | 16/20, 0/40 | 0/20 (r20), 0/40 (r40) |
| All 480 bare-glass films | 199/200, 0/280 | 115/200, 53/280 | 156/200, 0/280 | 110/200, 50/280 |

**Supplementary Table S10.** Simulated perturbations of the achromatic $`R + T`$ drift fitter.

| Perturbation parameter | Level | Observed response |
|---|---|---|
| Steady analyzer drift or optics wander, fixed within frames | $`10^\circ`$ total (largest tested) | 0/60 false, 40/40 found in each sweep |
| Sequential azimuth drift | $`2^\circ`$ total ($`0.17^\circ/\text{step}`$) | 2/60 false at 2°, 0/60 at 1°; all 100 films refused at 5° |
| Stage wobble | $`0.1^\circ`$ RMS | 0/60 false, 39/40 found; 2/60 false, 28/40 found at 0.2° |
| Clean films | Drift terms off versus on | Estimated 80%-detectable $`K`$ shifts $`2.8 \times 10^{-4} \to 4.7 \times 10^{-4}`$ |
| Chamber-window retardance | $`0.2^\circ`$ vs. $`0.5^\circ`$ | 0/60 false at $`0.2^\circ`$; 32/60 false calls at $`0.5^\circ`$ |
| Grain-boundary stops (261 films) | Internal grain cuts | 86/102 found, 0/159 false, 41/261 refused |
| Chromatic $`1/\lambda`$ drift (560 nm ref.) | $`0.02^\circ\text{–}0.05^\circ`$ / $`0.1^\circ`$ / $`0.2^\circ`$ | 0/20 / 3/20 / 20/20 false calls (median misfit 0.83 at 0.2°) |

**Wavelength-dependent drift.** The simulated supports were bare glass ($`n=1.52`$), a nominal 510 nm FTO-like coating or a nominal 17 nm ITO coating on glass. The FTO-like real index decreases from 1.67 to 1.58 over the band, close to glass because we extrapolated a near-infrared fit ([sources](../repro/02_extensions/SOURCES.md)). We assumed known dispersion and a drift-free reference frame. The archived two-step rank calculations (320-bit interval minors and a separate 420-bit numerical check) excluded rear returns. With instrument rotations and linear retardances quadratic in $`1/\lambda`$, the tensor ranks were 90/108, 138/144, 180/180 and 396/396 at 3, 4, 5 and 11 wavelengths, respectively. Allowing independent drift at each wavelength reduced the 11-wavelength rank to 330/396. A separate scalar model retained 44/44.

**Detection test.** For the simulated films the fits included rear returns, three scalar depth modes, rotations in the span of $`x,x^2`$ and two linear retardance components proportional to $`x=560\,\mathrm{nm}/\lambda`$. Peak sampled coupling magnitudes ranged from 0.0008 to 0.0035 by design. The score maximized a whitened projection over a smooth off-resonance template and 12 doublets with centers spanning 520–620 nm (simulated centers 525–604 nm). The initial scorer paired interleaved complex components with a grouped template and gave 165/192 detections and 1/192 false calls. After correcting the ordering, we calibrated a new cutoff of 3.4445 on 144 fresh inactive simulations and scored a separate cohort of 384 new films (Table S11). The preset criteria in the main text applied overall and to each support, drift family and spectral family. No support met both. There were no refusals. Rear collection exceeded unity in 106 fits. An archived refit constraining collection to the physical range gave 168/192 detections and 4/192 false calls.

**Supplementary Table S11.** Simulated 384-film multi-wavelength quadratic $`1/\lambda`$ drift $`R + T`$ test across bare glass, 510 nm FTO-like, and 17 nm ITO supports.

| Simulated cohort slice | Chiral found | False positives | Scope detail |
|---|---:|---:|---|
| All 384 films | 168 / 192 (87.5%) | 5 / 192 (2.60%) | Known coating dispersion, 0 refusals |
| Support: Glass / FTO-like / ITO | 55/64 / 55/64 / 58/64 | 1/64 / 1/64 / 3/64 | Known index curves |
| In-band Cotton: uniform / sign reversal | 48/48 / 48/48 | 0/48 / 1/48 | 96/96 total; templates span simulated centers |
| Off-resonance: uniform / sign reversal | 45/48 / 27/48 | 3/48 / 1/48 | Post hoc split, 2/20 reversals found at peak $`\lvert K\rvert \lt 0.0017`$ |
| Supplemental $`0.2^\circ`$ $`1/\lambda`$ ramp, glass | — | 0 / 20 | Separate draws from the ramp test in S10 |

**Verification.** Run from the repository root after installing the dependencies. [The source guide](../repro/02_extensions/SOURCES.md) distinguishes forward calculations and numerical ranks from recounts of stored Mueller fits and archived search summaries. The fast coherent check replays one seeded film. The full coherent check regenerates the 480-film observations and decisions in a temporary directory and compares frozen hashes, using saved stack coefficients by default. It also redraws Figures 1 and 3 and compares them with the published files. The frozen hashes include software version metadata. For exact replay use CPython 3.14.3, NumPy 2.4.4, SciPy 1.17.1 and Matplotlib 3.10.8 with python-flint installed.

```sh
python3 -B repro/02_chiral_optics/verify_fast.py
python3 -B repro/02_chiral_optics/matched.py
python3 -B repro/02_chiral_optics/layer_tables.py
python3 -B repro/02_extensions/verify.py
python3 -B repro/02_extensions/figure.py
python3 -B repro/02_chiral_optics/verify_final.py
```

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

*This supplement is fully AI-generated.*
