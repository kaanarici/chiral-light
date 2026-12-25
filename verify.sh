#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
if [[ $# != 1 || ( $1 != --fast && $1 != --full ) ]]; then
  echo "Usage: bash verify.sh --fast | --full" >&2
  exit 2
fi
unset PYTHONOPTIMIZE PYTHONPATH
export PYTHONDONTWRITEBYTECODE=1 PYTHONHASHSEED=0 MPLBACKEND=Agg
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1
py=${PYTHON:-python3}
"$py" -c 'import sys; sys.exit(sys.version_info < (3,11))' 2>/dev/null || {
  echo 'Python 3.11+ required. Activate your virtual environment or set PYTHON.' >&2
  exit 2
}
"$py" -B -u - "$1" <<'PY'
import hashlib
import json
import os
import re
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory

if not __debug__:
    raise RuntimeError('Assertions must be enabled')
files = [Path(name) for name in ('README.md','requirements.txt','verify.sh','.gitignore','LICENSE',
                                 'LICENSE-CC-BY-4.0.txt')]
for root in (Path('repro'), Path('figures'), Path('papers')):
    if root.is_symlink() or not root.is_dir():
        sys.exit(f'Missing or linked directory: {root}')
    for path in root.rglob('*'):
        if '__pycache__' in path.parts:
            continue
        if path.is_symlink():
            sys.exit(f'Unexpected symlink: {path}')
        if path.is_file():
            files.append(path)
digests = {}
for p in sorted(files):
    if p.is_symlink() or not p.is_file():
        sys.exit(f'Missing or linked release file: {p}')
    if p.stat().st_size >= 50_000_000:
        sys.exit(f'File too large: {p}')
    with p.open('rb') as f:
        digests[p] = hashlib.file_digest(f, 'sha256').hexdigest()
actual = [f'{value}  {p}' for p, value in digests.items()]
expected = Path('CHECKSUMS.sha256').read_text().splitlines()
if actual != expected:
    for line in sorted(set(actual) ^ set(expected)):
        print('Mismatch:', line, file=sys.stderr)
    sys.exit('FAIL inventory or SHA-256 mismatch')
print(f'PASS {len(files)} released files match their SHA-256 checksums')

manifest = json.loads(Path('repro/EXTERNAL_DATA_MANIFEST.json').read_text())
if manifest['upstream']['checksum'] != 'md5:e8e9800a8ecd2b7f01a764fdf77d5c53':
    sys.exit('Unexpected opXRD checksum for Zenodo 15298026')
if sys.argv[1] == '--full':
    print('Full replay instructions only. No downloads or full runs performed.')
    print('Use Python 3.11+ and python3 -m pip install -r requirements.txt. Install Poppler (pdfimages) for --extract.')
    print('Use the reference environment for byte comparisons. Run each command from the root.')
    for note in manifest['notes']:
        print(note)
    zipfile = manifest['upstream']
    print(zipfile['credit'])
    print(f"01  {zipfile['url']}  {zipfile['bytes']} bytes  {zipfile['checksum']}")
    print(f"mkdir -p external && curl -fL '{zipfile['url']}' -o external/opxrd.zip")
    print("""python3 -c "import hashlib; f=open('external/opxrd.zip','rb'); assert f.seek(0,2)==%d; f.seek(0); assert hashlib.file_digest(f,'md5').hexdigest()=='%s'" """ % (zipfile['bytes'],zipfile['checksum'].split(':')[1]))
    print('Stop on any failure. The original ZIP replaces all five local extracts.')
    print('01 reruns the opXRD checks and recounts the stored survey results.')
    print('python3 -B repro/01_survey/verify.py')
    print('python3 -B repro/01_opxrd/reproduce_all.py --archive external/opxrd.zip --archived-context')
    print('python3 -B repro/01_opxrd/make_figures.py --archive external/opxrd.zip')
    print('python3 -B repro/01_opxrd/peak_fits/fit_peaks.py --archive external/opxrd.zip')
    print('python3 -B repro/02_chiral_optics/verify_final.py')
    print('python3 -B repro/02_extensions/verify.py')
    print('python3 -B repro/03_texture_reading/verify.py')
    print('python3 -B repro/03_texture_reading/calculated_sheets.py')
    print('python3 -B repro/03_texture_bound/verify_all.py --rebuild')
    print('python3 -B repro/04_crystals/verify.py')
    print('python3 -B repro/06_direction/verify.py')
    print('python3 -B repro/06_direction/check_pair_equations.py')
    print('python3 -B repro/claims.py')
    print('05 requires local extraction from the original publisher files for a full rebuild:')
    print('mkdir -p external')
    for item in manifest['files']:
        if item['kind'] == 'optional raw extraction':
            print(f"curl -fL '{item['url']}' -o external/{item['name']}")
    print('bash repro/05_restack/reproduce_restack.sh --extract')
    print('python3 -B repro/05_hardware/verify.py --refit')
    print('For the Chu twist scan, save the Source Data ZIP as described in repro/05_hardware/SOURCES.md.')
    print('python3 -B repro/05_hardware/verify.py --mof external/41467_2025_65310_MOESM3_ESM.zip')
    print('05 rebuild after extraction:')
    print('bash repro/05_restack/reproduce_restack.sh --rebuild')
    print('The extraction writes readings of licensed figures to external/zhang. Keep that folder private.')
    print('The rebuild uses the stored mirror test. To repeat that test: python3 -B repro/05_restack/mirror_theorem.py --full')
    print('Figures: python3 -B repro/03_texture_reading/figures.py; python3 -B repro/06_direction/figures.py; python3 -B repro/readme/cards.py')
    print('SHA-256 of external assets:')
    for item in manifest['files']:
        print(item['sha256'], item['name'], item['kind'], item['url'] or '')
    sys.exit(0)

from importlib.util import find_spec
missing = [m for m in ('numpy','scipy','matplotlib','PIL','openpyxl','flint') if not find_spec(m)]
if missing:
    sys.exit(f"Missing {', '.join(missing)}. Run {sys.executable} -m pip install -r requirements.txt")
from PIL import Image
used = {name for doc in Path('papers').glob('*.md')
        for name in re.findall(r'\.\./figures/([\w.-]+\.png)', doc.read_text())}
images = {p.name for p in Path('figures').glob('*.png')}
if used != images:
    sys.exit(f'Figure references differ from the supplied files: {sorted(used ^ images)}')
for p in Path('figures').rglob('*.*g'):
    with Image.open(p) as im:
        im.verify()
if not Path('external/zhang').exists():
    print('SKIP Zhang Fig. 4/S20 raster checks and fresh angle and mixture proofs. '
          'Using archived bounds. See bash verify.sh --full for local extraction with Poppler.')
# These checks read only bundled tables, even if optional local inputs are present.
for folder in ('01_survey', '02_extensions', '04_crystals', '06_direction', '05_hardware'):
    subprocess.run([sys.executable, '-B', f'repro/{folder}/verify.py'], check=True)
subprocess.run([sys.executable, '-B', 'repro/06_direction/check_pair_equations.py'], check=True)
with TemporaryDirectory() as tmp:
    base = Path(tmp).resolve()
    work = base/'repro'
    for p in files:
        if p.parts[0] == 'repro':
            dst = base/p
            dst.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(p,dst)
    local = Path('external/zhang')
    if local.exists():
        for p in local.glob('mo*.csv'):
            dst = base/p
            dst.parent.mkdir(parents=True,exist_ok=True)
            shutil.copyfile(p,dst)
    os.environ.update(HOME=str(base), TMPDIR=str(base), MPLCONFIGDIR=str(base/'.mpl'),
                      XDG_CACHE_HOME=str(base/'.cache'), PYTHON=sys.executable)
    for folder in ('01_opxrd', '02_chiral_optics', '03_texture_bound'):
        script = 'verify_all.py' if folder.startswith('03') else 'verify_fast.py'
        subprocess.run([sys.executable, '-B', script], cwd=work/folder, check=True)
    subprocess.run([sys.executable, '-B', 'verify.py'], cwd=work/'03_texture_reading', check=True)
    subprocess.run([sys.executable, '-B', 'calculated_sheets.py'], cwd=work/'03_texture_reading', check=True)
    subprocess.run(['bash', 'reproduce_restack.sh', '--fast'], cwd=work/'05_restack', check=True)
if subprocess.run([sys.executable,'-B','repro/claims.py']).returncode:
    sys.exit('FAIL printed results differ from numerical outputs')
print('PASS all fast checks')
PY
