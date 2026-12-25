# Supplementary Information: Numerical fingerprints expose a wavelength mismatch in 57,870 open diffraction patterns and swapped columns in refinement files

Kaan Aricioglu, Gemini 4 Carbon, Gemini 4 Neon, GPT-6.3 Astra, Claude Opus 5.5, Claude Opus 5.6

## Supplementary Note 1. Angle scales of the synchrotron series

This note gives the evidence behind Table 1 and Figure 1.

**Conversion code.** In `xrdpattern` 0.9.7 [3], [`csv_parser.py`](https://github.com/aimat-lab/xrdpattern/blob/0fdce76db0f0406b8b27692ccc6be15825065b69/xrdpattern/parsing/csv/csv_parser.py#L11-L46) reads the axis row of a horizontal `.csv` file. If its largest value is below 60, the row is taken as $`q`$ and converted to $`2\theta = 2\arcsin(q\lambda/4\pi)`$ with `copper_xray_info.primary_wavelength`. That wavelength comes from a lookup table that lists copper as (1.54439, 1.54056) Å, so the conversion uses $`K\alpha_2`$. [`dat_parser.py`](https://github.com/aimat-lab/xrdpattern/tree/0fdce76db0f0406b8b27692ccc6be15825065b69) passes the `twotheta` column through unchanged. The opXRD script [`contribs.py`](https://github.com/aimat-lab/opXRD/blob/4f6ac334e5f1b1407be0e3264580ff5882c8e478/processors/contribs.py#L28-L46) then sets the wavelength of LBNL-A and LBNL-B to 1.23984 Å and does not touch the angles. On 22 December 2026 the same ingestion script and lookup table were on GitHub `main`, and the lookup table and the $`q`$ conversion were also in `xrdpattern` 0.9.9 on PyPI.

**Size of the error.** Reading 1.54439 Å angles at 1.23984 Å multiplies $`q`$ by 1.2456 and $`d`$ by 0.8028, a change of +24.56% and −19.72%.

**Decimal test.** For a trial wavelength $`\lambda`$ we compute $`q_\lambda(x_i) = (4\pi/\lambda)\sin(x_i/2)`$ from the stored angles and take

```math
R(\lambda) = \max_i \left| q_\lambda(x_i) - \mathrm{round}\left(q_\lambda(x_i),\, 6\right) \right| .
```

The 85 series use 11 distinct grids. On the eight `.csv` grids $`R(1.54439) \lt 2 \times 10^{-15}\text{ \AA}^{-1}`$. At 1.23984 Å, at $`K\alpha_1`$ (1.54056 Å) and at the unrounded 2:1 mean of the copper lines (about 1.54184 Å), $`R \gt 4.9 \times 10^{-7}\text{ \AA}^{-1}`$, close to the largest value a six-decimal rounding error can take. A sweep of 200,001 wavelengths from 0.50000 to 2.50000 Å in steps of 0.00001 Å, with a threshold of $`10^{-12}\text{ \AA}^{-1}`$, accepts only 1.54439 Å on every `.csv` grid and nothing on the three `.dat` grids. Rounding the recovered $`q`$ to six decimals and applying the parser formula reproduces the stored angles to within $`1.43 \times 10^{-14}`$ degrees. The `.dat` grids are uniform in $`2\theta`$ with a step of 0.02°.

**Peak positions.** Endpoint peaks were sought between 13.85° and 15.1° for the copper scale and between 11.1° and 12.2° for the 10 keV scale, which both correspond to spacings of about 5.85–6.40 Å. A series is assigned when the peak in one window rises more than five times above the point-to-point noise and is more than three times as prominent as any in the other. The exact half and third of 1.54439 Å lie between the steps of the sweep. They pass the decimal test by arithmetic, and they would put the first perovskite reflection at 3.20 Å or less. Read at 1.54439 Å, the endpoint peaks correspond to 5.904–6.299 Å in LBNL-B and 6.236–6.397 Å in LBNL-A. Read at 1.23984 Å, those of LBNL-B would correspond to 4.740–5.057 Å. LBNL-B films are $`\mathrm{MAPb(I}_{1-x}\mathrm{Br}_x)_3`$ [2], and reported cubic lattice constants for this family run from 6.27 to 5.93 Å [12]. The comparison takes the selected peak as the pseudocubic 100 reflection. Endpoint peaks place 29 of 31 LBNL-A `.csv` series and all 36 LBNL-B series on the copper scale. For the other two, A26 and A30, we averaged complete blocks of fifty frames, counted back from the end and leaving out frames that repeat an earlier run. The copper-scale peak appears in 4 of 19 and 8 of 16 blocks, and the 10 keV peak in none. The grid test and the peaks therefore agree on all 67 series. These hold 57,870 of 92,552 patterns (62.53%), of which 56,123 are distinct.

**Series in `.dat` format.** Thirteen of the 18 series show the perovskite peak at 11.10°–11.66°, a spacing of 6.103–6.410 Å at 1.23984 Å. The lowest of these, in A48, lies on the edge of the search window. Five series have no decisive endpoint peak. Each shares its angle grid, bit for bit, with series that do show the 10 keV peak: A32 with A45 and A47, and A31 and A42–A44 with A33, A46 and A48. In A32, 404 of 429 frames contain a set of lines compatible with a cubic perovskite at 10 keV and 58 contain one compatible with 1.54059 Å. The two tests are separate and can overlap. Two illustrative oxide line lists, SnO2-like and ITO-like, fit none of the five better than the upper 5% of 199 random line lists. We keep the deposited label of these five series and leave their axis wavelength blank.

Ten `.dat` series (5,004 frames) triggered the floored-baseline screen. In every one of these frames the zeros form a solid block of 33–125 points at the low-angle end and one of 38–357 points at the high-angle end, with at most 11 zeros elsewhere. This is what padding at the edges of the recorded range would produce.

**Supplementary Table S1.** Angle scale of all 85 series ([`overlay/runs.csv`](../repro/01_opxrd/overlay/runs.csv)). Distinct counts exclude repeats of earlier patterns.

|Runs and format|Series|Entries|Distinct|Evidence|Overlay entry|
|---|---:|---:|---:|---|---|
|LBNL-A 0–30 (`.csv`)|31|29,105|27,358|5 rounded $`q`$ grids; 29/31 endpoint peaks at 13.866°–14.226°; A26, A30 from earlier frames|`recover_q` (1.54439 Å)|
|LBNL-B 0–35 (`.csv`)|36|28,765|28,765|3 rounded $`q`$ grids; 36/36 endpoint peaks at 14.082°–15.031°|`recover_q` (1.54439 Å)|
|LBNL-A 33–41, 45–48 (`.dat`)|13|8,026|8,026|3 uniform angle grids; 13/13 endpoint peaks at 10 keV positions, 11.10°–11.66°|`retain` (1.23984 Å)|
|LBNL-A 31, 32, 42–44 (`.dat`)|5|2,426|2,426|2,600 or 2,850 points, same grids as 10 keV series; no decisive peak|`review` (label 1.23984 Å kept, axis blank)|
|All|85|68,322|66,575|67 series on the copper scale (57,870) and 18 `.dat` series (10,452)|—|

## Supplementary Note 2. Use of the affected patterns and classifier tests

**Who used them.** Earlier studies recorded parts of this picture. InformedXRD [4] lists 68,322 opXRD entries with wavelength (1.23984, none) and 3,040 with (1.54439, 1.54056) in its archive summary. RealBind [5] used the smaller stored wavelength and compared it with a fit to the known structure on a grid starting at 0.4 Å. Yadav [6] corrected reversed copper pairs. Paschapur [9] used the tabulated $`K\alpha_1`$ line whenever the stored values matched a laboratory anode. The opXRD records selected by these benchmarks, 98 in InformedXRD, 698 in RealBind and 667 in the Paschapur cohort, come from the CNRS and HKUST subsets only. None is an LBNL-A or LBNL-B pattern.

The affected angles do appear in two other places. In the opXRD article [2], two panels of Figure 4 summarize angular resolution and the last recorded angle. We applied the bin definitions of the published plotting code to the affected series, before and after moving them to a 10 keV scale. The move shifts 37,504 of the 57,870 patterns to another resolution bin and all 57,870 to another bin of the last angle. The bins of the two-dimensional map beside them do not change. The public pipeline [`pxrd-ml-crystal-structure`](https://github.com/ArchiteuthisDuxDux/pxrd-ml-crystal-structure) publishes a summary table with rounded ranges and clustered step sizes. Three of its groups of opXRD patterns at 1.23984 Å fit the copper-scale grids. They contain 21,233, 20,366 and 14,524 patterns, 56,123 in total, equal to the number of distinct affected patterns.

**OpenAlphaDiffract.** We scored the released checkpoint [7] on RRUFF patterns distributed with CrystalDB [8], multiplying the nominal wavelength of 1.541838 Å by a chosen factor before resampling. At the nominal wavelength it reaches 57.9% in crystal system and 38.9% in space group accuracy on 689 RRUFF scans, close to the 60.35% and 38.28% on its [model card](https://huggingface.co/linked-liszt/OpenAlphaDiffract). (The ten-model ensemble of the paper reaches 81.7% and 66.2% on its own RRUFF selection.) The commonest crystal system makes up 32.85% of the 688 scans that can be evaluated with the largest error. On those 688 scans in 495 reference structures, the opXRD error lowers crystal-system accuracy by 24.85 points (57.85% to 32.99%, or 227 correct against 226 for the commonest system, 32.85%) and space-group accuracy by 32.41 points (38.81% to 6.40%).

We also tested twelve smaller errors between −10% and +10% in wavelength, and hence in spacing, each on the 686–689 scans that could still be evaluated ([`planted.csv`](../repro/01_survey/planted.csv)). At −1% (689 scans) the space-group accuracy changes by −3.34 points (nominal $`p = 0.022`$). At −2% (689 scans) crystal system and space group change by −5.81 and −7.40 points, and at +5% (688 scans) by −6.98 and −7.99 points, all with nominal $`p \lt 0.003`$. These are exact two-sided McNemar tests on paired patterns, uncorrected for the 24 comparisons.

Replacing the nominal wavelength by either copper line changes accuracy by about 0.87 points at most, with $`p \ge 0.36`$. Among the 782 single-phase opXRD patterns the model could score, ten have a reversed pair. Reading them at the shorter line gains one correct crystal system and loses one. Removing eight repeated patterns lowers both accuracies by 0.01 points.

**InformedXRD models.** The six XRDBench-type models released with InformedXRD [4] reach a top-1 accuracy of 8.67%–12.47% on the 473 RRUFF patterns of that benchmark. The target there is the extinction group, which joins space groups with the same systematic absences, and the largest class holds 12.9% (61 of 473). With the opXRD error they score 8.46%–13.32%, and no paired change is significant ($`p \ge 0.28`$). Models at that level cannot show whether the error matters.

**Supplementary Table S2.** Accuracy of OpenAlphaDiffract with corrected and altered wavelengths ([`results.json`](../repro/01_survey/results.json)). Intervals, where given, are 95%, from 4,000 bootstrap draws of whole reference structures.

|Comparison|Patterns ($`n`$, structures)|Crystal system|$`\Delta`$, points (95% CI)|Space group|$`\Delta`$, points (95% CI)|
|---|---|---|---|---|---|
|Synchrotron label, natural error|LBNL-A/B (57,870; 0 labelled)|No label to score|—|No label to score|—|
|Reversed pairs, corrected → as stored|opXRD (782, 777; 10 reversed)|36.32% → 36.32%|0.00 (−0.38 to +0.38)|23.66% → 23.66%|0.00 (0.00 to 0.00)|
|Repeats, all → distinct|opXRD (782 → 774; changes from unrounded values)|36.32% → 36.30%|−0.01|23.66% → 23.64%|−0.01|
|Applied error, −19.72% in spacing|RRUFF (688, 495; commonest system 32.85%)|57.85% → 32.99%|−24.85 (−30.30 to −19.16)|38.81% → 6.40%|−32.41 (−36.87 to −27.77)|
|Copper $`K\alpha_2`$ for the weighted mean|RRUFF (689, 496)|57.91% → 57.04%|−0.87 (−2.64 to +0.86)|38.90% → 39.48%|+0.58 (−0.73 to +1.94)|

## Supplementary Note 3. Copies and stored wavelength pairs in opXRD

**What was read.** We streamed the complete `opxrd.zip` from Zenodo. Its MD5 checksum, e8e9800a8ecd2b7f01a764fdf77d5c53, matches the published one. All 92,552 JSON records were decoded, all are marked `is_simulated = false`, and the angle array, the intensity array and the pair of both were hashed with SHA-256 ([`archive.csv`](../repro/01_survey/archive.csv)). For the 71,362 records of eight subsets we also hashed the JSON files themselves ([`overlay/patterns.csv`](../repro/01_opxrd/overlay/patterns.csv)). In those subsets, every repeated pair of arrays also has an identical file.

**Copies.** The archive contains 88,484 distinct pairs of arrays and 4,068 exact repeats. Another 41 patterns, all in INT, match one other pattern on the same angle grid after a least-squares fit of scale and offset. Their residuals are below $`10^{-4}`$ of the local noise, and their intensity ranges differ by less than two parts in $`10^{7}`$ ([`affine_pairs.csv`](../repro/01_survey/affine_pairs.csv)). Together these are 4,109 of 92,552 patterns (4.44%). No pattern repeats across subsets.

- **LBNL-D.** Group 1 repeats all 674 patterns of group 0.
- **LBNL-A.** Run 18 repeats all 876 frames of run 16. Run 26 begins with the 870 frames of run 13. In run 17, frame 710 repeats frame 709.
- **EMPA and IKFT.** EMPA records 164–204 repeat 123–163, and IKFT record 32 repeats record 22.
- **CNRS.** The full subset has 22 repeats in 20 groups. In the single-phase selection of InformedXRD [4], 13 groups repeat and 6 of them carry conflicting symmetry labels.
- **INT.** There are 1,583 exact repeats. A further 203 patterns repeat an earlier intensity array on a slightly different angle array.

INT also contains 27 patterns with clipped peak tops and 5 that are too short or flat to screen. LBNL-C stores no wavelength in any of its 342 records.

**Supplementary Table S3.** Census of all 92,552 opXRD records ([`overlay/patterns.csv`](../repro/01_opxrd/overlay/patterns.csv), [`archive.csv`](../repro/01_survey/archive.csv)). Wavelengths are stored (primary, secondary) pairs in Å.

|Subset|Entries|Distinct|Exact repeats|Notes|
|---|---:|---:|---:|---|
|LBNL-A|39,557|37,810|1,747|29,105 on copper grids; 5,004 `.dat` frames with zero blocks at the edges; (1.23984, `None`)|
|LBNL-B|28,765|28,765|0|28,765 on copper grids; (1.23984, `None`)|
|LBNL-D|1,348|674|674|Copper grid at 1.54439; (1.54439, 1.54056)|
|EMPA|770|729|41|(1.54439, 1.54056); 137/163 mixed-halide patterns with a peak pair|
|USC|338|338|0|(1.54439, 1.54056); 95 Al labels in space group 25|
|HKUST-A|21|21|0|(1.54439, 1.54056)|
|HKUST-B|499|499|0|(1.54439, 1.54056); 414 scaled to 100 with a zero floor|
|IKFT|64|63|1|(1.54439, 1.54056)|
|Eight subsets|71,362|68,899|2,463|File hashes agree with array hashes|
|INT|19,796|18,213|1,583|+41 after scale and offset; 9,578 pairs in descending order; 27 clipped; 5 short or flat; 9,838 ordered Cu pairs, 71 ordered Mo pairs, 296 without wavelength|
|CNRS|1,052|1,030|22|38 records equal to the observed column of swapped COD files; 110 ordered Cu pairs, 4 ordered Mo pairs, 192 without wavelength|
|LBNL-C|342|342|0|1 short or flat; 342 without wavelength|
|Total|92,552|88,484|4,068|+41 after scale and offset (4,109, 4.44%); 0 across subsets|

**Pairs in descending order.** A total of 12,618 records store two wavelengths with the primary one longer than the secondary (Supplementary Table S4), not counting six INT records whose secondary value is zero. In 3,040 of them the pair is exactly the copper entry of the lookup table in [`xray.py`](https://github.com/aimat-lab/xrdpattern/blob/0fdce76db0f0406b8b27692ccc6be15825065b69/xrdpattern/xrd/xray.py#L8-L27) [3]. That table lists the longer $`K\alpha_2`$ line first for all six anodes, with the values of the `pymatgen` table [21], whereas the metadata reader in the same package assigns `ALPHA1` to the primary field. The other 9,578 records are INT files read by [`stoe_parser.py`](https://github.com/aimat-lab/xrdpattern/tree/0fdce76db0f0406b8b27692ccc6be15825065b69), which takes the primary wavelength from byte 326 and the secondary from byte 322. Ten of these hold copper, cobalt or molybdenum pairs, with the $`K\alpha_2`$ value first. The remaining 9,568 hold 1.20839 and 1.20793 Å. The opXRD article reports a STOE diffractometer with a gallium-jet source and gallium $`K\beta`$ radiation for this subset [2]. Which of the two values the instrument treats as primary would have to come from its own file specification or from the laboratory, and we propose no change to these records. The two values differ by 0.038%.

**Supplementary Table S4.** Wavelength pairs stored in descending order. The difference is that between the two values of the pair. The last row lists pairs that occur only in the lookup table.

|Pair|Where|Primary, secondary (Å)|Ascending order (Å)|Difference|Records|
|---|---|---|---|---:|---:|
|Cu|Lookup table, STOE reader|1.54439, 1.54056 (INT: 1.54060)|1.54056, 1.54439 (INT: 1.54060)|+0.249% (INT: +0.246%)|3,043 (3,040 + 3 INT)|
|1.208 Å pair|STOE reader|1.20839, 1.20793|1.20793, 1.20839|+0.038%|9,568 (INT)|
|Co|STOE reader|1.79285, 1.78896|1.78896, 1.79285|+0.217%|5 (INT)|
|Mo|STOE reader|0.71359, 0.70930|0.70930, 0.71359|+0.605%|2 (INT)|
|Cr, Fe, Ag|Lookup table only|(2.29361, 2.28970), (1.93998, 1.93604), (0.563813, 0.559421)|Reversed|+0.171%–0.785%|0|

**When reordering is safe.** Where the angles were recorded directly with a $`K\alpha`$ doublet and the primary field is meant to hold $`K\alpha_1`$, reordering restores that convention. On angles computed from $`q`$, the wavelength used in the conversion must be kept. For the 1,348 patterns of LBNL-D the decimal test gives $`R(1.54439) \lt 2 \times 10^{-15}\text{ \AA}^{-1}`$. Reading them at 1.54056 Å would change every spacing by −0.248%.

A fit of the peak shapes does not replace this information on coarse grids. Our doublet screen, run on ten subsets (72,756 records, all but INT), found a doublet in 12 of the 80 LBNL-A/B series with an assigned axis, although these were measured with monochromatic radiation. All 12 are among the 67 `.csv` series, and seven were assigned to silver, four to molybdenum and one to copper. In simulated copper patterns with pseudo-Voigt peaks the screen identifies 16, 2 and 0 of 16 at steps of 0.012°, 0.068° and 0.14°. With Voigt peaks it identifies 16, 0 and 0 of 16 at 0.020°, 0.068° and 0.14° ([`peak_fits/results.json`](../repro/01_opxrd/peak_fits/results.json)).

## Supplementary Note 4. Screens, survey of other collections, and column order in the COD

**Error rates of the screens.** Thresholds were set on one half of a calibration set and scored on the other (Supplementary Table S5, [`calibration.csv`](../repro/01_survey/calibration.csv), [`scale.csv`](../repro/01_survey/scale.csv)). Positive examples were made by planting faults in stored patterns or, for the smooth-profile screen, by taking calculated columns from the COD. Presumed-good examples are the patterns as deposited, simulated repeat scans for the two copy screens, and observed columns from the COD. The rates therefore measure disagreement with these labels, and the intervals treat records as independent. We report counts only for screens that flag at most 2% of the presumed-good examples and miss at most 10% of the faults.

Three files used to score the smooth-profile screen, COD 7232574, 7249693 and 7718265, are among the 41 with swapped columns. By the column test described below, their observed column holds the calculated curve, so the screen was right to flag it as smooth. We left both columns of these files out of the rates. Counted by their deposited labels, they would give 4 flags in 154 observed columns and 14 misses in 153 calculated ones. Two more swapped files, COD 1575052 and 7232572, sat in the half used to set the threshold. For this reason the smooth-profile screen only selects candidates, and so does the floored-baseline screen, which exceeds the 2% limit.

In the test of structure against wavelength, the one flag is RRUFF R060070, whose reference cell differs from the cell recorded for the sample (see below). The two misses are planted errors for which the test gave no clear verdict. It called none of the planted errors consistent.

**Supplementary Table S5.** Performance on the scoring half, with 95% Wilson intervals per record ([`results.json`](../repro/01_survey/results.json)).

|Screen|Flagged among presumed-good (95% CI)|Faults missed (95% CI)|Use|
|---|---|---|---|
|Rounded $`q`$ grid, 4–6 decimals|0/250 (0.00%, 0–1.51)|0/248 (0.00%, 0–1.53)|Counted|
|Structure against wavelength|1/222 (0.45%, 0.08–2.51)|2/442 (0.45%, 0.12–1.63)|Counted; 38 of 260 calibration records gave no verdict|
|Copy after scale and offset|0/154 (0.00%, 0–2.43)|0/250 (0.00%, 0–1.51)|Counted|
|Copy on another grid|0/154 (0.00%, 0–2.43)|1/250 (0.40%, 0.07–2.23)|Not applied to the collections|
|Clipped peak top|0/250 (0.00%, 0–1.51)|3/250 (1.20%, 0.41–3.47)|Counted|
|Smooth profile|1/151 (0.66%, 0.12–3.66)|11/150 (7.33%, 4.14–12.65)|Candidates only; three swapped files left out|
|Floored baseline|10/250 (4.00%, 2.19–7.21)|12/240 (5.00%, 2.88–8.53)|Candidates only|

**Wavelength against structure.** The test asks at which wavelength the lines of the stored structure best match the pattern. In CrystalDB it gave a verdict for 629 COD patterns and flagged two, which are also CNRS records 159 and 571 of opXRD. For COD 7204814 the structure fits a wavelength 1.8% longer than the stated 1.2982 Å, and RealBind [5] excluded the same record. For COD 7227721 it fits about 0.71 Å, against a stated synchrotron wavelength of 0.7753 Å. The archived files do not show the cause. Our test agrees with RealBind on 326 records whose wavelength RealBind confirmed, and it differs on COD 4517560 (0.22542 Å), which lies below the range RealBind searched. The RRUFF records name copper as the anode and give no numerical wavelength, so we assumed 1.541838 Å. Two of 558 patterns were flagged, chlorargyrite R050360 and fluorapatite R060070. Their reference cells differ from the cells in the sample headers (5.47 against 5.621 Å, and $`a = 9.224`$ against 9.370 Å, the latter reference measured at 4.72 GPa). Differences of this size can explain the flags without a wavelength error, although they do not exclude one.

**Other collections.** The 766 patterns of six further deposits are multinary alloys [14] (412), mineral mixtures [15] (37), multiphase oxides from Dara [16] (70), example patterns from XRD-AutoAnalyzer [17] (8), laboratory patterns of LC3 cement [18] (20) and a $`\mathrm{P2}\text{-}\mathrm{Na}_x\mathrm{Ni}_{1/3}\mathrm{Mn}_{2/3}\mathrm{O}_2`$ battery cathode series [19] (219). They have no stored structures, so the wavelength test does not apply. None was flagged for a rounded $`q`$ grid, a smooth or floored profile, clipping or copies. The order of the emission lines could be read in 482 of them and was never reversed. In CrystalDB, 121 patterns from the POWBASE collection and 70 from Dara also gave no flag, the latter overlapping with the separate Dara deposit. The 3,758 CrystalDB records we screened hold 3,460 distinct intensity arrays, which leaves 298 repeats, and 789 opXRD records among them list 1.54439 Å as their reference wavelength.

**Supplementary Table S6.** Survey counts with 95% Wilson intervals ([`results.json`](../repro/01_survey/results.json)). "Tested" counts the patterns with a verdict, except for the column order, where it counts all eligible files, including those left undecided.

|Collection|Screen|Tested|Flagged|Found|Share (95% CI)|Notes|
|---|---|---:|---:|---:|---|---|
|COD in CrystalDB|Structure against wavelength|629|2|2|0.32% (0.09–1.15)|542 of 1,171 records gave no verdict|
|COD in CrystalDB|Smooth profile, then column order|1,147|73|41|3.57% (2.65–4.81)|Swaps per screened profile, paired or not. 73 smooth profiles: 41 swapped, 21 undecided, 9 correctly ordered, 2 reflection lists|
|COD, continuous paired profiles|Observed and calculated columns swapped|1,317|—|41|3.11% (2.30–4.20)|1,320 files less 3 reflection lists; 266 undecided; 0 of 270 files outside CrystalDB called swapped, 83 of them undecided|
|COD in CrystalDB|Clipped peak top|1,171|0|0|0.00% (0.00–0.33)|—|
|RRUFF in CrystalDB|Structure against wavelength|558|2|0|0.00% (0.00–0.68)|Wavelength assumed. Both flags have a reference cell unlike the sample's and establish no wavelength error; 504 gave no verdict|
|RRUFF in CrystalDB|Copies; clipped peak tops|1,062; 1,062|2; 2|2; 2|0.19% (0.05–0.68), each|2 of 1,056 profiles are smooth and unresolved|
|CrystalDB v1.0|Repeated intensity arrays|3,758|298|298|7.93% (7.11–8.84)|298 repeats beyond the first occurrence; 2 RRUFF records with fewer than 50 points left out|
|POWBASE; Dara in CrystalDB|Grid, noise, clipping|121; 70|0; 0|0; 0|0.00% (0–3.08; 0–5.20)|No structures stored|
|Six other deposits|Grid, line order, noise, clipping, copies|766|0|0|0.00%|Line order readable in 482, 0 reversed (0–0.79)|

**Column order in the COD.** We fetched all 5,329 COD entries whose method is given as powder diffraction, and the linked reflection files of the 531 entries that list one and showed no pair themselves. A pair qualifies if it has at least 200 finite points and neither column is constant. This gave 1,320 files with paired observed and calculated profiles in 1,426 loops ([`columns.csv`](../repro/01_survey/columns.csv)). Three files (7707495, 7707496 and 7707497) hold lists of discrete reflections. This leaves 1,317 files with 1,423 loops. In this study the observed column is the one under a `_pd_meas_` or `_pd_proc_` intensity tag. In all 41 swapped files the two tags are `_pd_proc_intensity_total` and `_pd_calc_intensity_total`.

Two votes decide the order. The first goes to a column in which more than 99% of the nonzero values are whole numbers when the other has fewer than half. The second compares the variance of the point-to-point scatter, estimated from fourth differences and divided by the intensity. Counting noise has a variance equal to its mean, so this ratio should be near 1 for a slowly varying signal with enough counts. The vote goes to the column with the larger ratio if that lies between 0.1 and 5 and the other is more than fifty times smaller. A loop is called swapped only if at least one vote says so and none says the opposite, the observed column is smooth and the calculated column is not. One such loop marks the file.

The rule calls 41 files swapped, 1,010 correctly ordered and 266 undecided. All 41 are in CrystalDB, 3.92% of the 1,047 continuous files there, and they are 3.11% of all files (41/1,317, or 1.56–4.96% when whole publications are resampled). They hold 40 distinct profiles, come from 20 of 515 publications (3.88%, counting each of the six files without a DOI separately), and fall into 6 groups linked by shared authors, two of which account for 29 of the 41.

A second reader of the raw files, written independently, gave the same verdict on all 264 saved files. When the columns of 40 correctly ordered files with a smooth calculated profile were swapped on purpose, all 40 were found, and none of the 40 originals was called swapped.

**Least-squares weights.** For every loop with varying stored weights $`w`$ and at least 200 points at which $`w`$ and both intensities are positive, we tested whether $`w I`$ or $`w \sqrt{I}`$ is constant, with $`I`$ from either column, and recorded the median relative deviation. We count a match if the better column stays below 2%, and assign it to that column. Matches occur in 464 correctly ordered files, and the better column is always the observed one. They occur in 35 of the swapped files, and the better column is always the calculated one. In 134 of the 464 and 3 of the 35 the other column also stays below 2%, because the two profiles are close to each other. Some programs weight by the calculated intensity, so a match supports the call without proving it. The other six swapped files have looser matches (three) or no usable weights (three). Among undecided files, 43 match the observed column and 11 the calculated one. Those 11 share one further feature with 36 of the swapped files, the same sequence of five data columns. It occurs in 51 files, of which 36 are called swapped, 14 undecided and one, COD 2107266, correctly ordered.

**Quality of fit.** We used the stored weights in 38 files and Poisson weights in the three without usable ones. In COD 1559589 the stored values follow $`1/\sqrt{I}`$ and were squared first. $`R_{wp}`$ in the two orders then differs by a median of 0.008 percentage points across the 41 files, and by 0.101 in the largest case. Either order comes within 0.5 points of the reported value in 38 files. In the 23 files with whole-number counts, the median Poisson-weighted squared residual per point is 5.24 in the corrected order and 5.34 as stored. Baseline noise estimated from the observed column is too low by a median factor of 2,259, with a smallest factor of 13.

**Software.** We read the refinement field and the file-creation field. They name TOPAS in 83 files and hold another entry in 938. The remaining 296 have both fields empty, except COD 7221650, whose creation field names X'Pert Plus and which we kept in this group. We called columns swapped in 9 of the 83 TOPAS files, in none of the 938 others, of which 203 are undecided, and in 32 of the 296, all with both fields empty. Counted by publication, the figures are 5 of 41 (12.20%, 95% CI 5.32%–25.54%) and 0 of 337 (0–1.13%), with Fisher exact $`p = 1.2 \times 10^{-5}`$.

**Reuse.** We compared the observed column of each of the 41 files with all 1,052 CNRS records. In 38 records the angles and the intensities both equal those of a swapped file, value for value. They are 3.61% of the subset (95% CI 2.64%–4.92%) and hold 37 distinct profiles. COD 7232572 and 7232574 share one profile, which CNRS stores twice, as records 160 and 300. Three of the 41 files, COD 1575052, 7249693 and 7718265, have no copy there. The links are listed in [`swapped.csv`](../repro/01_survey/swapped.csv). RealBind lists 28 of these records among 698 from opXRD, and the Paschapur cohort lists 28 among 667. The 98 opXRD patterns of InformedXRD contain none. Both RealBind and the Paschapur cohort also list CNRS 179 and 343, which are the reflection lists COD 7707497 and 7707495 rather than continuous scans. RealBind excludes RRUFF profiles marked as calculated, and AlphaDiffract [7] counts 59 such profiles among its 734 RRUFF patterns.

**Not covered.** RRUFF was read through CrystalDB and InformedXRD, because its website asks for human verification. COD entries without a stated method were not read. Simulated collections and two-dimensional detector images were not part of the survey.

## Supplementary Note 5. HKUST-B profiles and labels in EMPA and USC

**HKUST-B.** The opXRD article describes these 499 patterns as powder diffraction data from open-access publications and collaborating institutions [2], and all are marked as experimental. A later collection [13] contains 261 of them. Its description says that its patterns were selected for low noise and narrow peaks and had a linear background subtracted. That description belongs to the later collection, and we found no processing history for the individual opXRD records.

In 414 of the 499 patterns the maximum is exactly 100, the intensities are stored in steps of 0.001, and at least three consecutive points on the scan are exactly zero. The other 85 have none of these zero runs and no maximum of 100. For each scan we also compute a roughness, the median absolute second difference of the intensity at points in its lowest quarter, divided by the maximum. It is zero in 403 scans. The 79 other scans with steadily increasing angles have roughness from 0.038% to 5.54% and up to about 0.62% zeros. In six scans the angle steps back during the scan.

To test the peak shapes we selected up to 12 windows per scan from the full profile, around peaks whose estimated width is below the copper line splitting. In each window two Gaussians with a 2:1 height ratio and a common width were fitted to every second point. A window passes if the fitted splitting matches copper and the largest error at the other points is below 0.002 on the scale of 100. Of the 499 scans, 154 have at least three passing windows, 1,036 windows in all. If the height ratio is then left free, it stays between 0.499867 and 0.500143. In the 127 scans with four or more windows, a Caglioti curve describes the widths with a median largest error of 0.022%, and 0.11% in scan 0. Adding counting noise to scan 0 leaves no passing window. A separate analysis that used windows bounded by zeros, with no limit on peak width, found at least three passing windows in 387 scans.

**Supplementary Table S7.** HKUST-B scans grouped by the number of passing windows ([`peak_fits/results.json`](../repro/01_opxrd/peak_fits/results.json)).

|Group|Scans|Maximum 100, steps of 0.001, zero floor|Zero roughness|$`\gt 30\%`$ exact zeros|
|---|---:|---:|---:|---:|
|Three or more windows|154|154|154|154|
|One or two windows|94|94|94|83|
|No window, maximum 100|166|166|155|67|
|No window, other scale|79|0|0|0|
|Angle steps back|6|0|0|0|
|All|499|414|403|304|

**EMPA.** The subset has 770 records, 729 of them distinct. The 163 distinct patterns in question lie in the blocks 0–40, 123–163, 241–281 and 323–363 and are labelled `PbI2+PbBr2` or `PbBr2+PbCl2`. Record 339 in the last block has no label. We subtract the 20th percentile and look for a peak between 13.5° and 16.5° with a partner within 0.25° of its second order, each with a prominence of at least 8% of the maximum. The pair appears in 137 of the 163 patterns, in 0 of 25 patterns of another `PbI2+PbBr2` block (216–240), and in all 41 patterns of the perovskite block 41–81. Reference powder patterns [22] list $`\mathrm{PbBr}_2`$ reflections at 14.37° (110) and 28.96° (220) and $`\mathrm{PbCl}_2`$ reflections at 15.17° (110) and 30.64° (201, 220). The first line of each is very weak in a random powder, 3 and 1 on a scale of 100, so orientation or another phase would be needed to explain its strength here. The pair is therefore not specific to a perovskite, and we do not assign it.

**USC.** Of the 338 patterns, 169 record an aluminium fraction and 125 carry space-group labels. In 95 of these the aluminium phase is given space group 25, with fractions from 0.0722 to 0.2819. A lost first digit would turn 225 into 25, but we have no record that this happened. Four of the 95 name the other phase as copper in space group 225, and 91 give it a cubic cell without a name. Searching for face-centred cubic aluminium (4.0495 Å in our code, 4.04958 Å in the reference [24]) gives no match to the 111 line and no pattern with two matching lines. The search on a logarithmic intensity scale gives one isolated match, the 220 line in scan 181. A search on the linear scale also gives isolated matches to the 200 line in 24 patterns.

Every one of the 95 patterns has a single peak between 42.5° and 43.5°. If it is the 111 line of a face-centred cubic cell measured with copper $`K\alpha_1`$, the cell edge ranges from 3.630 to 3.676 Å and follows

```math
a = 3.6146 + 0.2114\,x_{\mathrm{Al}}\ \text{\AA}, \qquad r = 0.971,
```

where $`x_{\mathrm{Al}}`$ is the labelled aluminium fraction. The standard error of the intercept is 0.0009 Å, and the reference value for copper is 3.6150 Å [23]. In 67 of the 95 patterns at least one more line of the same cell is present. The trend is consistent with aluminium dissolved in copper. Strain, preferred orientation and the meaning of the labelled fraction have not been tested. The table [`overlay/usc.csv`](../repro/01_opxrd/overlay/usc.csv) marks all 95 entries `review`, keeps the deposited space group and proposes no replacement.

## Supplementary Note 6. Using and checking the tables

The tables describe the archives and do not modify them.

1. **Momentum transfer.** For the 67 `recover_q` series in [`overlay/runs.csv`](../repro/01_opxrd/overlay/runs.csv), compute $`q = (4\pi/1.54439)\sin(x/2)`$. Do the same for LBNL-D. For the 13 `retain` series use 1.23984 Å. The five `review` series have no assigned axis.
2. **Splits.** Keep every run whole. Join runs or records that share an `xy` code in [`archive.csv`](../repro/01_survey/archive.csv) or a pair in [`affine_pairs.csv`](../repro/01_survey/affine_pairs.csv). Records with equal `intensity` codes share an intensity array.
3. **Column order.** [`columns.csv`](../repro/01_survey/columns.csv) holds the votes for each COD loop, and [`verify.py`](../repro/01_survey/verify.py) combines them into the 41 calls. [`swapped.csv`](../repro/01_survey/swapped.csv) lists those 41 files with the CNRS records that hold the same profile, and [`crystal.csv`](../repro/01_survey/crystal.csv) links the other COD numbers. Leave out CNRS 179 and 343 as reflection lists.
4. **Noise models.** Leave out the 414 HKUST-B scans with a zero floor and the 38 CNRS records listed in [`swapped.csv`](../repro/01_survey/swapped.csv).
5. **Labels for review.** The 95 entries of [`overlay/usc.csv`](../repro/01_opxrd/overlay/usc.csv) are flags for the contributor. [`overlay/empa.csv`](../repro/01_opxrd/overlay/empa.csv) lists the EMPA peak pairs by block.

The scripts were run with CPython 3.14.3, NumPy 2.4.4, SciPy 1.17.1 and Matplotlib 3.10.8.

- [`01_survey/verify.py`](../repro/01_survey/verify.py) recomputes the counts, rates, intervals and tests in [`results.json`](../repro/01_survey/results.json) from the tables. The tables store screen verdicts, votes and predictions, and the script does not repeat those steps from raw profiles or models. The exception is COD 1575052, whose bundled profile is used to repeat both votes, the scatter and the weight comparison.
- [`01_opxrd/verify_fast.py`](../repro/01_opxrd/verify_fast.py) checks the overlay tables against each other and against the stored summaries, and refits the USC cell edges. It also finds the peaks of the two bundled profiles of Figure 1 again. Apart from these two and COD 1575052, no diffraction pattern is read without the archive.
- With `opxrd.zip` from Zenodo, `reproduce_all.py` recomputes the eight-subset census, the grid sweep, and the EMPA and USC measurements, together with planted-fault and sensitivity checks. `peak_fits/fit_peaks.py` recomputes the HKUST-B fits and the doublet screen on ten subsets. `make_figures.py` draws Figures 1, 2 and 4, the first two from bundled tables alone.
- In [`columns.csv`](../repro/01_survey/columns.csv), the two scatter columns shown in Figure 2b are stored results. Apart from COD 1575052, `verify.py` checks only that every column marked smooth lies below the limit of $`5 \times 10^{-5}`$, and the file checksum protects the rest.
- Some values come from the analysis of the original files and are recorded here without a bundled recomputation. They are the $`R_{wp}`$ and noise comparisons, the check with a second file reader, the histogram shifts for the opXRD article, the class share of RRUFF-473, the 387-scan result, the zero blocks of the `.dat` series, the comparison of angles behind `swapped.csv` and the wavelength fits of COD 7204814 and 7227721.

```sh
python3 -m pip install -r requirements.txt
python3 -B repro/01_survey/verify.py
(cd repro/01_opxrd && python3 -B verify_fast.py)
python3 -B repro/01_opxrd/make_figures.py

# With opxrd.zip from Zenodo record 15298026 in external/
python3 -B repro/01_opxrd/reproduce_all.py --archive external/opxrd.zip --archived-context
python3 -B repro/01_opxrd/make_figures.py --archive external/opxrd.zip
python3 -B repro/01_opxrd/peak_fits/fit_peaks.py --archive external/opxrd.zip
```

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

*This supplement is fully AI-generated.*
