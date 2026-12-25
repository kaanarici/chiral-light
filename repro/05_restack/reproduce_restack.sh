#!/usr/bin/env bash
# Rebuild in isolation and compare against the archived results.
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1 PYTHONHASHSEED=0 MPLBACKEND=Agg
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
unset PYTHONOPTIMIZE
py=${PYTHON:-python3}
unset PYTHONPATH
"$py" -c 'import sys; sys.exit(sys.version_info < (3,11))' 2>/dev/null || {
    echo "Python 3.11+ required. Activate your virtual environment or set PYTHON." >&2; exit 2; }
"$py" -c 'import numpy, scipy, matplotlib, PIL, flint, openpyxl' 2>/dev/null || {
    echo "Install dependencies from the root with python3 -m pip install -r requirements.txt" >&2; exit 2; }
case "${1:---fast}" in
  --fast) ;;
  --rebuild)
    "$py" - <<'END'
from moo_data import LOCAL, ROOT, local_inputs
from tempfile import TemporaryDirectory
import os, shutil, subprocess, sys
from pathlib import Path

if not local_inputs():
    sys.exit('Run --extract first. See bash verify.sh --full from the repository root.')
with TemporaryDirectory() as scratch:
    work = Path(scratch)/'repro'/ROOT.name
    shutil.copytree(ROOT, work, ignore=shutil.ignore_patterns('results'))
    (work/'results/restack').mkdir(parents=True)
    # faults.json is the reference of restack_controls.py. mirror_theorem.py --full checks its own two files.
    for name in ('faults.json', 'mirror.json', 'mirror_points.csv'):
        shutil.copyfile(ROOT/'results/restack'/name, work/'results/restack'/name)
    (Path(scratch)/'repro/05_hardware').mkdir()
    for name in ('pedot_ccby.npz', 'results.json'):
        shutil.copyfile(ROOT.parent/'05_hardware'/name, Path(scratch)/'repro/05_hardware'/name)
    shutil.copytree(LOCAL, Path(scratch)/'external'/'zhang')
    os.environ['MPLCONFIGDIR'] = scratch
    # The first six programs do not depend on each other. The proof reads what three of them write.
    for group in (('restack_band', 'twist_fits', 'restack_duals', 'restack_source', 'restack_optics', 'restack_cnt'),
                  ('restack_proof',), ('restack_figures',)):
        jobs = [subprocess.Popen([sys.executable, name+'.py'], cwd=work) for name in group]
        assert not any([job.wait() for job in jobs]), group
    assert ({p.name for p in (ROOT/'results/restack').iterdir()} == {p.name for p in (work/'results/restack').iterdir()})
    for path in (ROOT/'results/restack').iterdir():
        assert path.read_bytes() == (work/'results/restack'/path.name).read_bytes(), path
    figures = list((ROOT.parents[1]/'figures').glob('05_*.png'))
    assert len(figures) == 6
    for path in figures:
        assert path.read_bytes() == (Path(scratch)/'external/restack-figures'/path.name).read_bytes(), path
    print('PASS regenerated restack results and figures (mirror test: stored points, repeated by mirror_theorem.py --full)')
END
    ;;
  --extract)
    command -v pdfimages >/dev/null || { echo "Install Poppler (pdfimages) to extract the publisher PDFs." >&2; exit 2; }
    # Original downloads in external/ are checked before extraction.
    "$py" - <<'PY'
from mo_lines import source, s20, measure, fig4
from mo_single import extract_single
from moo_data import extract
from cnt_data import extract as nanotubes, load
import numpy as np
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

raw = Path("../../external")
for name in ("mooraw.zip", "moo_si.pdf", "moo.pdf", "41467_2023_43199_MOESM6_ESM.xlsx"):
    if not (raw/name).is_file():
        raise SystemExit(f"Missing {name}. See bash verify.sh --full at repository root.")
extract(raw/"mooraw.zip")
extract_single(raw/"mooraw.zip")
arrays = nanotubes(raw/"41467_2023_43199_MOESM6_ESM.xlsx")
saved = load()
for key, values in arrays.items():
    np.testing.assert_array_equal(values, saved[key])
with TemporaryDirectory(dir=raw) as folder:
    def image(name, kind, page, fmt):
        path = source(raw/name, kind)
        prefix = Path(folder)/kind
        subprocess.run(["pdfimages", "-f", page, "-l", page, fmt, path, prefix], check=True)
        return Path(str(prefix)+"-000."+("png" if fmt == "-png" else "jpg"))
    markers = image("moo_si.pdf", "si", "28", "-png")
    s20(markers)
    measure(markers)
    fig4(image("moo.pdf", "doc", "6", "-j"))
PY
    ;;
  *) echo "Use --fast, --extract or --rebuild" >&2; exit 2 ;;
esac
"$py" restack_controls.py
"$py" compute_rho_gap.py
"$py" mirror_theorem.py
