"""Compare fresh results with a stored copy, strictly.

Stored numbers keep a fixed count of significant digits. A stored value agrees only if the fresh, unrounded value lies
within half a unit of its last stored digit (plus a millionth of that for rounding ties). Keys, list lengths,
text, integers, true/false and missing values must match exactly."""
import csv
import json
import math
from pathlib import Path


def rounded(x, digits=6):
    """The same structure as plain JSON types, with every float at the given number of significant digits."""
    if hasattr(x, 'tolist'): x = x.tolist()
    if isinstance(x, dict): return {str(k): rounded(v, digits) for k, v in x.items()}
    if isinstance(x, (list, tuple)): return [rounded(v, digits) for v in x]
    return float(f'%.{digits}g' % x) if isinstance(x, float) else x


def differences(fresh, stored, digits=6, at=''):
    if hasattr(fresh, 'tolist'): fresh = fresh.tolist()
    if isinstance(fresh, dict):
        fresh = {str(k): v for k, v in fresh.items()}
        if not isinstance(stored, dict) or fresh.keys() != stored.keys(): return [f'{at}: keys differ']
        return [e for k in fresh for e in differences(fresh[k], stored[k], digits, f'{at}/{k}')]
    if isinstance(fresh, (list, tuple)):
        if not isinstance(stored, list) or len(fresh) != len(stored): return [f'{at}: lengths differ']
        return [e for i, (a, b) in enumerate(zip(fresh, stored)) for e in differences(a, b, digits, f'{at}/{i}')]
    if isinstance(fresh, float):
        if type(stored) not in (int, float) or not math.isfinite(fresh) or not math.isfinite(stored): ok = False
        elif stored == 0 or fresh == 0: ok = stored == fresh
        else:
            unit = 10.**(math.floor(math.log10(abs(stored)))+1-digits)
            ok = abs(fresh-stored) <= .5*unit*(1+1e-6) and float(f'%.{digits}g' % stored) == stored
    else: ok = type(fresh) is type(stored) and fresh == stored
    return [] if ok else [f'{at}: {fresh} against {stored}']


def sizes(folder, *names):
    """Arrays (or columns) and values in each input file. A shortened input changes its count."""
    import numpy as np
    def leaves(x): return sum(map(leaves, x.values() if isinstance(x, dict) else x)) if isinstance(x, (dict, list)) else 1
    out = {}
    for name in names:
        path = Path(folder)/name
        if path.suffix == '.npz':
            with np.load(path) as z: out[name] = [len(z.files), int(sum(z[k].size for k in z.files))]
        elif path.suffix == '.csv':
            with path.open(newline='') as f: rows = list(csv.reader(f))
            out[name] = [len(rows[0]), sum(map(len, rows[1:]))]
        else:
            x = json.loads(path.read_text()); out[name] = [len(x), leaves(x)]
    return out
