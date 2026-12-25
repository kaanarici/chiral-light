"""Recompute results.json from the deposited tables, the archived fits and the archived 60 degree tables (spot-checked against the
solver). --write replaces results.json. figures.py draws the figures."""
import os, sys
sys.dont_write_bytecode = True
if not __debug__:
    sys.exit('Assertions required')
for key in ('VECLIB_MAXIMUM_THREADS', 'OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS'):
    os.environ[key] = '1'
import json
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import texture as tx, mechanisms as me, twist, berreman_three_way as b3
from tables import HERE

from printed.stored import differences, rounded, sizes
OBS = json.loads((HERE.parent/'03_texture_bound'/'observations.json').read_text())['data']
UPPER = OBS['peak_mean'][1]+OBS['peak_sd'][1]                     # 0.3 M, mean of the positive peaks of G plus one standard deviation

rows = tx.readings()
floors = np.array([r['floor'] for r in rows])
position = np.array([r['position'] for r in rows])
out = dict(
    input_sizes=sizes(HERE, 'deposited_tables.npz', 'textures.npz', 'table_tensor_base.npz', 'table_tensor_extra.npz', 'table_grains_base.npz',
                      'table_grains_extra.npz', 'survivors.npz', 'survivor_ranges.json', 'witnesses.json', 'moral.csv'),
    ring_ratios_pictures=tx.ring_ratios(), control_fall=tx.control_fall(), readings=rows,
    summary=dict(readings=len(rows), floor=[floors.min(), floors.max()], measured_mean_plus_sd=UPPER, at_or_below_it=int((floors <= UPPER).sum()),
                 best_four=sorted(r['floor'] for r in sorted(rows, key=lambda r: r['misfit'])[:4]),
                 misfit=[min(r['misfit'] for r in rows), max(r['misfit'] for r in rows)],
                 position=[position.min(), position.max()], position_fits=int(((position >= .251) & (position <= .406)).sum())),
    planted=tx.planted(), solver=tx.solver_check(), measured=me.measured(), position_needed=me.position_needed(),
    singles=me.singles(), gaps_alone=me.gaps_alone(), bic=me.ranking(), oblique_60=me.oblique([rows[0]['cos2'], rows[2]['cos2']]), twist=twist.summary(),
    berreman_three_way=b3.summary())
if sys.argv[1:] == ['--write']:
    (HERE/'results.json').write_text(json.dumps(rounded(out), indent=1, allow_nan=False)+'\n')
elif sys.argv[1:]:
    sys.exit('Usage: python3 -B verify.py [--write]')
else:
    wrong = differences(out, json.loads((HERE/'results.json').read_text()))
    if wrong: sys.exit('Results differ from results.json:\n'+'\n'.join(wrong[:20]))
s, w, bw = out['summary'], out['twist'], out['berreman_three_way']
c516_t = bw['oblique_envelopes']['tensor']['516']['A_C']
c500_t = bw['oblique_envelopes']['tensor']['500']['A_C']
print(f"PASS 03 reading: floor {s['floor'][0]:.2f} to {s['floor'][1]:.2f}, {s['at_or_below_it']}/{s['readings']} at or below {UPPER:.2f}; "
      f"Berreman C@60 deg 516 nm {c516_t[0]:.1f} to {c516_t[1]:.1f} mdeg (500 nm {c500_t[0]:.1f} to {c500_t[1]:.1f}); "
      f"flat-twist witnesses H(450-700) {bw['flat_twist_witnesses']['H_tail_flex']['zall']:.2f} SD, shared(M,H) {bw['flat_twist_witnesses']['shared_flex_4_4_M']['z450']:.2f} SD")
