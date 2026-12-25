"""Which inputs made a run or a saved model. A run folder or a model is reused only if its record matches exactly."""
import hashlib, json, sys
from pathlib import Path


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def write(path, value):
    """Write under a temporary name first, so an interrupted run never leaves a finished-looking file."""
    path = Path(path); part = path.with_name(path.name+".part"); part.write_text(json.dumps(value, indent=1, sort_keys=True)+"\n"); part.replace(path)


def same(path, value, what):
    """Stop unless the record at path exists and equals value."""
    path = Path(path)
    if not path.exists(): sys.exit(f"{what} has no record {path.name}. Use a new tag.")
    old = json.loads(path.read_text()); new = json.loads(json.dumps(value))
    if old != new:
        sys.exit(f"{what} was made with other inputs: " + ", ".join(k for k in sorted(old.keys() | new.keys()) if old.get(k) != new.get(k)) + ". Use a new tag.")


def run_inputs(W, run, job):
    """Stop unless the structure and potentials on disk are still those of the finished ground state."""
    if not (run/"scf.done").exists(): sys.exit(f"{run.name}: the ground state is not finished")
    r = json.loads((run/"inputs.json").read_text())
    now = dict(structure=digest(W/f"structs/{job['name']}.json"), potentials={s: digest(W/r["potential_folder"]/f"{s}.upf") for s in r["potentials"]})
    if now != {k: r[k] for k in now}: sys.exit(f"{run.name}: the structure or a potential changed after the ground state. Use a new tag.")
    return r


def saved(files, record, value, what):
    """True if every file is there with a matching record, False if none is there. Anything in between stops the run."""
    there = [Path(f).exists() for f in files]
    if not any(there) and not Path(record).exists(): return False
    if not all(there): sys.exit(f"{what} is incomplete. Delete {', '.join(Path(f).name for f in files)} and {Path(record).name}, or use a new tag.")
    same(record, value, what); return True
