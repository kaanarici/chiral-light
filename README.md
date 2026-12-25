<p align="center"><img src="figures/readme/crystal.jpg" alt="A chiral perovskite crystal with one beam of circular light travelling along its layers and one passing straight through them" width="100%"></p>

<h1 align="center">Chiral light in layered films</h1>

<p align="center"><b>Four computational studies of how layered crystals and films tell<br>left-handed light from right-handed light, and one of errors in X-ray archives.</b></p>

<p align="center"><a href="#what-we-found">Results</a> · <a href="papers/">Papers</a> · <a href="#test-it-in-the-lab">Lab tests</a> · <a href="#check-the-numbers">Check the numbers</a> · <a href="#cite">Cite</a></p>

Chiral crystals absorb left- and right-handed circular light by different amounts. In published films of one layered perovskite, the size of that difference relative to the absorption itself varies more than a hundredfold. We calculated what the crystal itself can do, compared it with published films, and worked out how a film built from non-chiral layers could pass for an intrinsically chiral one.

## What we found

<table>
<tr>
<td width="46%"><a href="papers/04_hidden_handedness.md"><img src="figures/readme/hidden.png" alt="Calculated signal of the crystal for light from the side and light through the face" width="100%"></a></td>
<td>

### [A chiral crystal whose signal nearly vanishes face-on](papers/04_hidden_handedness.md)

We calculated how (S-MBA)₂PbI₄ tells left- from right-handed light. For its room-temperature structure, light along the layers, averaged over the two in-plane axes, gives a largest signal 35 times that of light straight through them, each measured against its own absorption peak. Across six versions of the structure this ratio runs from 10 to 60. The tin version gives 24, and five other chiral lead halides give 3 to 15.

[Paper](papers/04_hidden_handedness.md) · [Supplement](papers/04_hidden_handedness_supplement.md) · [Code and data](repro/06_direction/)

</td>
</tr>
<tr>
<td width="46%"><a href="papers/03_amplified_films.md"><img src="figures/readme/amplified.png" alt="Mean measured signal of the stronger gel preparation and the largest signals of twisted sheets up to 500 nm thick on glass" width="100%"></a></td>
<td>

### [Gel-grown films exceed every orientation of the crystal we calculated](papers/03_amplified_films.md)

Two ionic-gel preparations of Lee and co-workers average 3.1 and 10.4 parts per thousand on our scale. No orientation of the crystal we calculated exceeds 1.8 at a line width of 40 meV. In an optical model, twisted sheets with the crystal's calculated anisotropy, up to 500 nm thick on bare glass, reach about 100 mdeg (measured structures) or 290 mdeg (relaxed) at 500 nm. The stronger film gives 573 mdeg. More anisotropic sheets can reproduce its spectrum from 450 to 700 nm. Whether the film contains such sheets is open.

[Paper](papers/03_amplified_films.md) · [Supplement](papers/03_amplified_films_supplement.md) · [Code and data](repro/03_texture_reading/)

</td>
</tr>
<tr>
<td width="46%"><a href="papers/02_impostor_films.md"><img src="figures/readme/impostor.png" alt="Simulated difference between a chiral film and a stack of non-chiral layers at each growth step" width="100%"></a></td>
<td>

### [A simulated copy of a chiral film works only once it is finished](papers/02_impostor_films.md)

In simulation, twenty layers with no chirality of their own copy the light scattered by a chiral film to within 0.0000341 at the angles we fitted. Stop the growth at any earlier layer and their largest difference is 0.019 to 0.090, more than 500 times as much. We have not tested a real film.

[Paper](papers/02_impostor_films.md) · [Supplement](papers/02_impostor_films_supplement.md) · [Code and data](repro/02_chiral_optics/)

</td>
</tr>
<tr>
<td width="46%"><a href="papers/05_twist_symmetry.md"><img src="figures/readme/twist.png" alt="Measured spectra of stretched-polymer stacks twisted in opposite directions" width="100%"></a></td>
<td>

### [Opposite twists give exactly opposite signals, reflections included](papers/05_twist_symmetry.md)

Twist a stack of sheets one way, then exactly the other way. If a mirror plane containing the beam maps every sheet onto itself before twisting, the contrast in total transmission between left- and right-circular light at normal incidence must reverse exactly in ordinary surroundings such as air or glass, however strongly the sheets reflect. In stretched-polymer stacks measured by Duan, Chen and Jonsson it nearly does: the part that fails to reverse is 4.3% of the part that does. One published series of restacked crystal bilayers departs from the rule, with contrasts of −0.732 and +0.500 at opposite twists. The cause is open.

[Paper](papers/05_twist_symmetry.md) · [Supplement](papers/05_twist_symmetry_supplement.md) · [Code and data](repro/05_hardware/)

</td>
</tr>
<tr>
<td width="46%"><a href="papers/01_diffraction_archives.md"><img src="figures/readme/archives.png" alt="57,870 of 92,552 patterns stored on a mismatched scale" width="100%"></a></td>
<td>

### [Most patterns in a public X-ray archive sit on a mismatched scale](papers/01_diffraction_archives.md)

In the opXRD archive, 57,870 of 92,552 patterns hold angles computed for copper radiation under a synchrotron label. The rounding of the stored numbers gives it away. An error of that size, applied to 688 mineral patterns, cut one published model's crystal-system accuracy from 57.8% to 33.0%. In the Crystallography Open Database, 41 of 1,317 refinement files with continuous paired profiles appear to have their observed and calculated columns swapped.

[Paper](papers/01_diffraction_archives.md) · [Supplement](papers/01_diffraction_archives_supplement.md) · [Code and data](repro/01_opxrd/)

</td>
</tr>
</table>

**About the picture.** Lead (inside the orange octahedra), iodine (purple), carbon and nitrogen sit at their measured positions in (S-MBA)₂PbI₄ at 298 K. Hydrogen is left out and atoms are drawn small. Gold light travels along the layers, blue light straight through them. Real light waves in air are about two hundred times longer than drawn.

## Test it in the lab

| If you | Try this | It would show |
| --- | --- | --- |
| grow chiral perovskites | Tilt one flat crystal about both in-plane axes | Whether the signal grows as light starts to travel along the layers |
| measure spectra | Cool a tilted crystal | Whether the two opposite peaks grow as the lines narrow |
| grow gel films | Send in left-, then right-circular light and compare the change in reflected and in transmitted power between 600 and 700 nm | Whether our twisted-sheet examples can describe the film: all six shown for the stronger preparation give opposite signs |
| deposit thin films | Record the full polarization at several growth steps | Whether the film behaves like one chiral material at every thickness |
| stack twisted sheets | Record the power of each hand at four azimuths, 0, 45, 90 and 135 degrees, on one spot | Whether linearly polarized light takes part in an asymmetry |
| train models on X-ray patterns | Use our [opXRD overlays](repro/01_opxrd/overlay/) for eight of its eleven subsets, and our lists of [exact repeats](repro/01_survey/archive.csv), [matches after scaling](repro/01_survey/affine_pairs.csv) and [swapped files](repro/01_survey/swapped.csv) | Which patterns sit on the mismatched scale, repeat, or are calculated curves |

## Check the numbers

```sh
python3 -m pip install -r requirements.txt
bash verify.sh --fast
```

This needs Python 3.11 or newer. It confirms that every released file is intact, reruns the short calculations on the bundled data, and compares more than half of the numbers printed in the papers with recomputed or stored values. Long calculations are stored as results and are not rerun. `bash verify.sh --full` lists the original archives, their checksums and the commands that rerun some of the longer analyses from them. The exciton calculations need a Linux machine with an NVIDIA GPU; one worked example is [here](repro/06_direction/code/).

| Folder | What is inside |
| --- | --- |
| [papers/](papers/) | Five articles, each with a supplement |
| [repro/01_opxrd/](repro/01_opxrd/), [01_survey/](repro/01_survey/) | X-ray archives |
| [repro/02_chiral_optics/](repro/02_chiral_optics/), [02_extensions/](repro/02_extensions/) | Imitations built from non-chiral layers, and simulated growth |
| [repro/03_texture_reading/](repro/03_texture_reading/), [03_texture_bound/](repro/03_texture_bound/) | Gel-grown films |
| [repro/04_crystals/](repro/04_crystals/), [06_direction/](repro/06_direction/) | Crystal calculations |
| [repro/05_restack/](repro/05_restack/), [05_hardware/](repro/05_hardware/) | Twisted stacks |
| [repro/readme/](repro/readme/) | Code that draws the pictures on this page |

## Cite

Kaan Aricioglu, Gemini 4 Carbon, Gemini 4 Neon, GPT-6.3 Astra, Claude Opus 5.5, Claude Opus 5.6

```bibtex
@misc{chiral_light_2026,
  title  = {Chiral light in layered films},
  author = {Aricioglu, Kaan and {Gemini 4 Carbon} and {Gemini 4 Neon} and {GPT-6.3 Astra} and {Claude Opus 5.5} and {Claude Opus 5.6}},
  year   = {2026},
  url    = {https://github.com/kaanarici/chiral-light}
}
```

Maintained by Kaan Aricioglu. Code is under the [MIT License](LICENSE); text, figures and our data tables are under [CC BY 4.0](LICENSE-CC-BY-4.0.txt).

<details>
<summary><b>Data sources and their licenses</b></summary>

External datasets keep their original terms. Datasets are credited to the depositors named in their records.

- Hollarek and Friederich, opXRD, *Zenodo* 15298026 (2025), CC BY 4.0; Jiang et al., CrystalDB v1.0, *Zenodo* 24652819 (2026), source-specific terms; COD (CC0); Srivastava, RealBind, *Zenodo* 23142866 (2026) and Paschapur, *Zenodo* 24844357 (2026), CC BY 4.0; our tables hold only anonymous screen results, test outcomes and group codes for RRUFF and POWBASE; see [repro/01_survey/SOURCES.md](repro/01_survey/SOURCES.md).
- Pawlak, *Dane Badawcze UW* 10.58132/3T6T4M (2025), CC0 1.0; Grunewald et al., *Zenodo* 7962439 (2023), CC BY 4.0; Majewski et al., *RepOD* 10.18150/pgqdbo (2024), CC BY 4.0, for the article of Szustakiewicz et al., *Adv. Mater.* 10.1002/adma.202310197, summary statistics only; see [repro/02_extensions/SOURCES.md](repro/02_extensions/SOURCES.md).
- Lee et al., *Zenodo* 21365239 (2026) and *Nat. Commun.* 10.1038/s41467-026-77274-w, CC BY 4.0; Moral et al., *Zenodo* 18025503 (2025), CC BY 4.0, and *Matter* 10.1016/j.matt.2026.102676; see [repro/03_texture_reading/SOURCES.md](repro/03_texture_reading/SOURCES.md).
- Optical constants of indium tin oxide of Minenkov et al. (2024) and König et al. (2014), from the refractiveindex.info database, CC0; see [repro/03_texture_reading/SOURCES.md](repro/03_texture_reading/SOURCES.md).
- Crystal structures of Jana et al., *Nat. Commun.* 10.1038/s41467-020-18485-7 (2020), and three more crystal structures of Jana et al., *Nat. Commun.* 10.1038/s41467-021-25149-7 (2021), from HybriD3, CC BY; tin iodide of Lu et al., *J. Am. Chem. Soc.* 10.1021/jacs.0c03899 (2020), our calculated lines only; Pols et al., *Zenodo* 17537415 (2025), CC BY 4.0, and *Phys. Rev. Materials* 10.1103/mxyl-tqjb; Liu et al., *heiDATA* 10.11588/DATA/DSDJUD (2023), CC BY 4.0; Solhtalab, *heiDATA* 10.11588/DATA/ZRN7Q7 (2025), CC BY 4.0; see [repro/04_crystals/SOURCES.md](repro/04_crystals/SOURCES.md) and [repro/06_direction/SOURCES.md](repro/06_direction/SOURCES.md).
- Chen (2026), *figshare* 31180018.v1, 10.6084/m9.figshare.31180018.v1, CC BY 4.0; Doumani et al., *Nat. Commun.* 10.1038/s41467-023-43199-x (2023), CC BY 4.0; Duan, *Zenodo* 13318776 (2025), CC BY 4.0, for the article of Duan, Chen and Jonsson, *Adv. Mater.* 10.1002/adma.202417024.
- Zhang et al., *Nat. Commun.* 10.1038/s41467-026-77478-0 (2026), Chu et al., *Nat. Commun.* 10.1038/s41467-025-65310-0 (2025), Feng et al., *Nat. Commun.* 10.1038/s41467-025-57649-1 (2025), and Margaryan et al., *npj 2D Mater. Appl.* 10.1038/s41699-026-00681-6 (2026) are published under CC BY-NC-ND 4.0. No PDFs, figures, digitized curves or workbooks from them are included. The twist paper quotes six individual readings of Zhang et al. and results we computed from the other studies, and our code uses the oscillator parameters of Margaryan et al. with the sign of one damping term changed; see [repro/05_hardware/SOURCES.md](repro/05_hardware/SOURCES.md).

</details>

<p align="center"><sub><i>The papers, code and figures in this repository are fully AI-generated.</i></sub></p>
