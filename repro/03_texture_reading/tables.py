"""Tables deposited by Lee et al., Zenodo 21365239 (CC BY 4.0), selected columns in one compressed file, with the
spectra put in order of increasing wavelength and incomplete rows of Fig. 3g left out.
panels: Fig. 3d-f pixels. fig3g: angle, C, M, H. A_*, CD_*: Fig. 4a-c, columns racemic, R, S.
rep_*, flip_*: Suppl. Fig. 16d-f and 16g-i; two of the three R columns of the control are identical. All spectra run from 300 to 700 nm in 1 nm steps."""
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent
with np.load(HERE/'deposited_tables.npz') as z:
    T = {k: z[k] for k in z.files}
nm = T['nm']
I500, I516 = 200, 216
assert nm[I500] == 500 and nm[I516] == 516
A = {k: T['A_'+k][:, 1:].mean(1) for k in 'CMH'}                      # mean of R and S
aligned = {k: np.c_[-T['rep_'+k][:, 4:7], T['rep_'+k][:, 7:10]] for k in 'CMH'}   # three R (sign flipped), three S
mean = {k: v.mean(1) for k, v in aligned.items()}
sd = {k: v.std(1, ddof=1) for k, v in aligned.items()}
