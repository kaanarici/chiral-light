# Band-edge signals without electron–hole attraction

Each file in `lines/` contains a gap `Eg` in eV and a table `L`. Its columns are energy relative to the gap in eV, signed optical weight in eV squared and absorption weight in eV squared per ångström. The weights include the sampling and volume factors. Run `python3 -B repro/04_crystals/verify.py` from the release folder to integrate the signed column with a Gaussian of standard deviation 40 meV between −0.55 and +0.30 eV. The results are in millionths of an eV squared.

The iodide files use the [298 K structure](https://materials.hybrid3.duke.edu/materials/dataset/1585) of [Jana et al.](https://doi.org/10.1038/s41467-020-18485-7), with measured coordinates (`full`), adjusted C–H and N–H distances (`hn`) or relaxed atoms in the measured cell (`rel`). The bromide files (`nea`) use the [S-NPB structure](https://materials.hybrid3.duke.edu/materials/dataset/1583) of the same article (CCDC 2015618). Both calculations use PBE with spin–orbit coupling and a 25 hartree cutoff on a 32 × 32 in-plane mesh. The iodide is orthorhombic, and its symmetry reduces the mesh to one quadrant. The bromide is monoclinic, and its lines sample half the plane, both signs of k along x. The `cs` files place caesium at the ammonium nitrogen sites. Only calculated lines are included. The other six iodide integrals in Supplementary Table 3 are stored in [../06_direction/runs.json](../06_direction/runs.json) and are not recomputed.

---

*This page is fully AI-generated.*
