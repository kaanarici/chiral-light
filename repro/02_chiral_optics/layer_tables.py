"""Layer tables of the four off-resonance designs, generated from evidence/causal.json.

python3 -B repro/02_chiral_optics/layer_tables.py          # check layer_tables.csv
python3 -B repro/02_chiral_optics/layer_tables.py --write  # write it

Layer 1 touches the electrode and the last layer faces air. The angle turns the first dielectric axis from +x toward +y
and is given modulo 180 degrees in [-90, 90). Each stack totals 108 nm. All layers have mu = 1 and K = 0. The dielectric
coefficients are in evidence/causal.json, and decode() in evidence/causal_impostor.py turns them into tensors."""
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
DESIGNS = ('scalar', 'D2b', 'D2', 'short')


def table():
    designs = json.loads((HERE/'evidence'/'causal.json').read_text())
    assert set(designs) == set(DESIGNS)
    out = ['design,target_K_coefficients_1e3,layer_from_electrode,thickness_nm,top_of_layer_nm,first_axis_deg']
    for name in DESIGNS:
        x = np.array(designs[name]['parameters'])
        depth = np.exp(x[:, -1])
        depth *= 108/depth.sum()
        angle = (np.degrees(x[:, -2])+90) % 180-90
        k = ' '.join('%g' % (1000*v) for v in designs[name]['coupling'])
        out += [f'{name},{k},{i},{d:.6f},{z:.6f},{a:.5f}' for i, (d, z, a) in enumerate(zip(depth, depth.cumsum(), angle), 1)]
    return '\n'.join(out)+'\n'


if __name__ == '__main__':
    path = HERE/'layer_tables.csv'
    if sys.argv[1:] == ['--write']:
        path.write_text(table())
    elif sys.argv[1:] or path.read_text() != table():
        sys.exit('layer_tables.csv differs from the designs')
    print('Layer tables of four designs match evidence/causal.json')
