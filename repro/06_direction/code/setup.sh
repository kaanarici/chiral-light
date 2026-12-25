#!/usr/bin/env bash
# Run from the direction folder on a Linux GPU host.
set -euo pipefail
export W="$PWD" MAMBA_ROOT_PREFIX="$PWD/mm"
mkdir -p bin pp pp_sg15 dl runs logs structs inputs
curl -fsSL https://micro.mamba.pm/api/micromamba/linux-64/latest | tar xj bin/micromamba
./bin/micromamba create -y -n qe -c conda-forge qe=7.6
./bin/micromamba create -y -n py -c conda-forge python=3.12 numpy scipy h5py threadpoolctl gemmi pip
mm/envs/py/bin/pip install "cupy-cuda12x[ctk]"
curl -fsSL -o dl/a.tgz https://www.pseudo-dojo.org/pseudos/nc-fr-04_pbe_standard_upf.tgz
tar xzf dl/a.tgz -C dl
cp dl/nc-fr-04_pbe_standard/{Pb,Sn,I,Br,Cl,C,N,H,Cs}.upf pp/
grep '  pp/' code/pp.sha256 | sha256sum -c -
