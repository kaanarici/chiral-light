"""One structure end to end: SCF, node spinors, CD.  python job.py NAME ECUT_HA "nx ny nz sx sy sz" TAG [k=v ...]
A tag that is already in use is refused. With resume=1 the run continues if the settings, structure and potentials equal
the recorded ones."""
import json, os, shutil, subprocess, sys, time
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).parent))
import qe, re
from qe import deck, nocc
from record import digest, same, write
W = Path(os.environ.get("W", str(Path.cwd()))); QE = os.environ.get("QEBIN", str(W/"mm/envs/qe/bin"))
os.environ["W"] = str(W.resolve())
name, ecut, mesh, tag = sys.argv[1], float(sys.argv[2]), sys.argv[3], sys.argv[4]
o = dict(a.split("=", 1) for a in sys.argv[5:])
np_ = int(o.get("np", os.environ.get("QE_NP", 8))); nk = int(o.get("nk", 32)); extra = int(o.get("extra", 60)); start = o.get("start"); vol = o.get("vol")
soc = o.get("soc", "1") == "1"
d = json.load(open(W / f"structs/{name}.json")); os.environ["PPDIR"] = o.get("pp", "pp")
qe.NV.update({s: round(float(re.search(r'z_valence="\s*([\d.]+)', (W / os.environ["PPDIR"] / f"{s}.upf").read_text()).group(1))) for s in set(d["el"])}); n = nocc(d)      # valence from the files in use
run = W / "runs" / tag; here = dict(name=name, ecut=ecut, mesh=mesh, nocc=n, options={k: v for k, v in o.items() if k not in ("np", "resume", "keep", "cd")}, structure=digest(W / f"structs/{name}.json"),
    potential_folder=os.environ["PPDIR"], potentials={s: digest(W / os.environ["PPDIR"] / f"{s}.upf") for s in sorted(set(d["el"]))})
if run.exists() and any(run.iterdir()):
    if o.get("resume") != "1": sys.exit(f"Run tag {tag} is in use. Choose another tag, or add resume=1 to continue the same calculation.")
    same(run / "inputs.json", here, f"Run {tag}")
else: run.mkdir(parents=True, exist_ok=True); write(run / "inputs.json", here)
os.chdir(run)
env = dict(os.environ, PATH=QE + ":" + os.environ["PATH"], OMP_NUM_THREADS="1", OMPI_ALLOW_RUN_AS_ROOT="1", OMPI_ALLOW_RUN_AS_ROOT_CONFIRM="1", HDF5_USE_FILE_LOCKING="FALSE")
def pw(stem, text, ok):
    """Run pw.x. It must exit with 0, finish its output and report ok."""
    Path(stem + ".in").write_text(text); t = time.time()
    with open(stem + ".out", "w") as f:
        code = subprocess.run(["mpirun", *(["--use-hwthread-cpus"] if np_ > 4 else []), "-np", str(np_), "pw.x", "-i", stem + ".in"], stdout=f, stderr=subprocess.STDOUT, env=env).returncode
    s = Path(stem + ".out").read_text()
    if code or ok not in s or "JOB DONE" not in s: sys.exit(f"FAILED {tag} {stem} (exit code {code}): " + s[-600:])
    return time.time() - t
tm = {}; saved_run = Path("scf.done").exists() and Path("scf.save").is_dir() and Path("vtot.dat").exists()      # resume skips the ground state only if it finished and its files are still here
if not saved_run:
    Path("scf.done").unlink(missing_ok=True); shutil.rmtree("scf.save", ignore_errors=True); shutil.rmtree("out", ignore_errors=True)
    tm["scf"] = pw("scf", deck(d, ecut, mesh, conv=float(o.get("conv", 1e-10)), nbnd=(n + extra) // (1 if soc else 2), soc=soc, solver=o.get("solver", "rmm-davidson")), "convergence has been achieved")
    Path("pp.in").write_text("&inputpp\n prefix='x', outdir='./out', filplot='vtot.dat', plot_num=1\n/\n")
    with open("pp.out", "w") as f: subprocess.run(["pp.x", "-i", "pp.in"], stdout=f, stderr=subprocess.STDOUT, env=env, check=True)
    if not Path("vtot.dat").exists(): sys.exit(f"FAILED {tag}: pp.x wrote no potential")
    shutil.copytree("out/x.save", "scf.save"); write("scf.done", dict(scf_output=digest("scf.out"), potential=digest("vtot.dat")))
if "test" in o: tm["bands"] = pw("bands", deck(d, ecut, json.loads(o["test"]), calc="bands", nbnd=n + extra), "End of band structure calculation")
print("TIMES", tag, tm, flush=True)
write("job.json", dict(name=name, ecut=ecut, mesh=mesh, tag=tag, nocc=n, soc=soc, nk=nk, times=tm, opts={k: v for k, v in o.items() if k != "resume"}))
if o.get("cd", "1") == "1":
    subprocess.run([os.environ.get("PYBIN", str(W/"mm/envs/py/bin/python")), str(Path(__file__).parent / "post.py"), tag], check=True, env=dict(os.environ, OMP_NUM_THREADS="8", OMP_WAIT_POLICY="PASSIVE", KMP_BLOCKTIME="0", CD_SP=o.get("sp", "1")))
if o.get("keep", "0") == "0": [shutil.rmtree(x, ignore_errors=True) for x in ("out", "scf.save")]
