"""Integrate the transition lines for both crystals and their caesium replacements."""
import json
import math
from pathlib import Path
import sys

import numpy as np

if not __debug__:
    sys.exit("Assertions required")
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from printed.stored import sizes  # noqa: E402

LINES = HERE / "lines"
cdf = np.vectorize(lambda t: 0.5 * math.erf(t / math.sqrt(2.0)))


def integral(L, lo=-0.55, hi=0.30, sigma=0.04):
    """Signed weight between lo and hi (eV from the gap) after Gaussian broadening, in 1e-6 eV^2."""
    return float(np.sum(L[:, 1] * (cdf((hi - L[:, 0]) / sigma) - cdf((lo - L[:, 0]) / sigma))) * 1e6)


def lines(name):
    with np.load(LINES / f"{name}.npz") as z:
        return z["L"]


if __name__ == "__main__":
    saved = json.loads((HERE / "results.json").read_text())
    names = sorted(p.stem for p in LINES.glob("*.npz"))
    actual = {k: round(integral(lines(k)), 4) for k in names}
    counts = sizes(LINES, *(f"{k}.npz" for k in names))
    if sys.argv[1:] == ["--write"]:
        saved = dict(actual, input_sizes=counts)
        (HERE / "results.json").write_text(json.dumps(saved, indent=1) + "\n")
    assert len(actual) == 6 and saved == dict(actual, input_sizes=counts), (actual, saved)
    # The same integration must notice a reversed sign convention and a shifted window.
    L = lines("nea_intact")
    assert round(integral(L * [1, -1, 1]), 4) == -saved["nea_intact"]
    assert abs(integral(L, lo=-0.535, hi=0.315) - saved["nea_intact"]) > 5
    print("PASS band-edge integrals", actual)
