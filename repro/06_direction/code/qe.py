"""Quantum ESPRESSO input text and electron counts, imported by job.py. Not a command."""
import os
MASS = dict(Pb=207.2, I=126.9, Cs=132.9, C=12.011, N=14.007, H=1.008, Br=79.904, Cl=35.45, Sn=118.71)
NV = dict(Pb=14, I=7, Cs=9, C=4, N=5, H=1, Br=7, Cl=7, Sn=14)


def deck(d, ecut, kpts, calc="scf", nbnd=None, soc=True, conv=1e-9, extra="", ndim=2, maxstep=60, mix=0.4, diag=None, solver="david"):
    sp = list(dict.fromkeys(d["el"]))
    ne = sum(NV[e] for e in d["el"])
    lines = [f"&control\n calculation='{calc}', prefix='x', outdir='./out', pseudo_dir='{os.environ.get('W', os.getcwd())}/{os.environ.get('PPDIR', 'pp')}', disk_io='low', verbosity='high'\n/",
             f"&system\n ibrav=0, nat={len(d['el'])}, ntyp={len(sp)}, ecutwfc={2*ecut}, ecutrho={8*ecut}"
             + (", noncolin=.true., lspinorb=.true." if soc else "") + (f", nbnd={nbnd}" if nbnd else "") + f"\n {extra}\n/",
             f"&electrons\n conv_thr={conv*ne}, mixing_beta={mix}, diagonalization='{solver}', diago_david_ndim={ndim}, electron_maxstep={maxstep}"
             + (f", diago_thr_init={diag}" if diag else "") + "\n/",
             "ATOMIC_SPECIES", *[f" {s} {MASS[s]} {s}.upf" for s in sp],
             "CELL_PARAMETERS angstrom", *["  %.10f %.10f %.10f" % tuple(v) for v in d["cell"]],
             "ATOMIC_POSITIONS angstrom", *[f" {e} %.10f %.10f %.10f" % tuple(x) for e, x in zip(d["el"], d["xyz"])]]
    if isinstance(kpts, str):
        lines += ["K_POINTS automatic", kpts]
    else:
        lines += ["K_POINTS crystal", str(len(kpts)), *["%.12f %.12f %.12f 1.0" % tuple(k) for k in kpts]]
    return "\n".join(lines) + "\n"


def nocc(d, soc=True):
    n = sum(NV[e] for e in d["el"])
    return n if soc else n // 2
