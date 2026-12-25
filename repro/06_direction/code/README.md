# Example of a first-principles run

The full solver needs a Linux machine with an NVIDIA GPU and CUDA 12 support. The checks on the supplied lines need only a CPU, and they do not use this folder. We tested the run records, the symmetry sampling and the input files without a GPU, and have not repeated a full calculation with the files in this form. Work in a separate copy of `06_direction`: setup and the runs create folders (`mm`, `bin`, `pp`, `structs`, `runs` and others) that the inventory check of the release rejects. Run the commands from the top of that copy. Setup downloads software and checks the hashes of the PseudoDojo potentials.

Place the [source structures](../SOURCES.md) under `inputs/` as `1585.cif`, `1586/files/S-MBA2PbI4_200K.cif`, `1587/files/S-MBA2PbI4_100K.cif`, `1635/files/geometry.in` and `S-MBA2PbI4_SCAN.vasp`. For example, to compute the room-temperature iodide run:

```sh
bash code/setup.sh
mm/envs/py/bin/python code/build.py
mm/envs/py/bin/python code/job.py t298 25 "2 2 1 1 1 0" t298 extra=60 keep=1 soc=1 cd=0
mm/envs/py/bin/python code/bse.py t298 nk=20 eps=6 out=fix20
```

`job.py` refuses a tag that is already in use. With `resume=1` it continues a run whose settings, structure and potentials match the recorded ones. `post.py`, `edge3.py` and `bse.py` stop if any of these has changed since.

The last command writes `runs/t298/bse_fix20.json`. The released `lines.npz` collects the entries `lines` of such files, `spectra_298K.npz` its 40 meV spectra and `film_spectra.npz` the 10 meV spectra of `br3` and `nea`. The script that collected them is not included. Use the mesh, bands, screening and momentum step in `runs.json` for other runs. The builder covers the parent iodide. Crystal files and pseudopotentials are external inputs. The optional SG15 comparison requires matching potentials in `pp_sg15/`.

For the other compounds run `mm/envs/py/bin/python code/build_family.py` with the CIF files `1583`, `1879`, `1880`, `1883`, `23899972` and `S_3BrMBA2PbI4` (each with the `.cif` extension) under `inputs/`. It writes `nea`, `clbr`, `mha`, `dai`, `snr` and `br3`; the two later steps are the same with that name in place of `t298`.

The band-edge spectra without electron–hole attraction come from two more steps after `job.py`:

```sh
mm/envs/py/bin/python code/post.py t298 brief=1
mm/envs/py/bin/python code/edge3.py t298 nk=64
```

The sampling follows the symmetry stored with each structure. The two monoclinic crystals (`nea`, `br3`) use half the in-plane mesh and a fourth-order fit of the nonlocal potential. Their archived values used `tol=2e-3 maxit=16` in `post.py`, except `br3` with its original hydrogens (`tol=1.5e-3 maxit=20`).

The static dielectric tensor used in Article 03 comes from the two inputs in `dielectric/`. In the working copy, run `mm/envs/qe/bin/mpirun -np 8 mm/envs/qe/bin/pw.x -i code/dielectric/scf.in` and then `mm/envs/qe/bin/mpirun -np 8 mm/envs/qe/bin/ph.x -i code/dielectric/ph.in`. Our run took about five hours on eight processor cores. These inputs use the shifted 4 × 4 × 1 mesh. For the coarse-mesh tensor in `calculated_sheets.json`, change the last line of `scf.in` from `4 4 1 1 1 0` to `2 2 1 1 1 0` and run both again.

---

*This page is fully AI-generated.*
