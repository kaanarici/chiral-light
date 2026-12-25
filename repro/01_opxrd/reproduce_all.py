#!/usr/bin/env python3
"""Offline opXRD check. Use --archive opxrd.zip from Zenodo and --archived-context for the public bundle."""

import argparse
import ast
import csv
import hashlib
import io
import json
import math
import platform
import re
import struct
import tarfile
import zipfile
import zlib
from collections import Counter, defaultdict
from importlib.metadata import version
from pathlib import Path

import numpy as np
import scipy
from scipy.signal import find_peaks

ROOT = Path(__file__).resolve().parent
OUTPUT = ROOT.parents[1] / "external" / "opxrd-rebuilt"
DATA, SRC = ROOT / "data", ROOT / "sources"
A, B, D = "LBNL-A", "LBNL-B", "LBNL-D"
CU_SETS = ("EMPA", "USC", "HKUST-A", "HKUST-B", "IKFT", D)
# Kα1, Kα2 in Å, rounded as in the software. See Supplementary Table S4.
LINES = {
    "Cu": (1.54056, 1.54439),
    "Mo": (0.70930, 0.71359),
    "Cr": (2.28970, 2.29361),
    "Fe": (1.93604, 1.93998),
    "Co": (1.78896, 1.79285),
    "Ag": (0.559421, 0.563813),
}
KA1, KA2 = LINES["Cu"]
BEAM = 1.23984
CANDIDATES = (BEAM, KA1, (2 * KA1 + KA2) / 3, KA2)
TOL = 1e-12
# Reference cell used for the Al search, 4.0495 Å (COD 9008460 lists 4.04958 Å).
AL_HKL = ("111", "200", "220", "311", "222", "400")
AL = 2 * np.degrees(
    np.arcsin(KA1 * np.sqrt([sum(int(i) ** 2 for i in h) for h in AL_HKL]) / (2 * 4.0495))
)
PROM = 0.35 / 3
BLOCKS = [(0, 40), (123, 163), (241, 281), (323, 363), (216, 240), (41, 81)]
HALIDES = {("PbI2", "PbBr2"), ("PbBr2", "PbCl2")}


def require(condition, why):
    if not condition:
        raise ValueError(why)


def sha(b):
    return hashlib.sha256(b).hexdigest()


def dump_csv(filename, rows):
    (OUTPUT / "overlay").mkdir(parents=True, exist_ok=True)
    with (OUTPUT / "overlay" / filename).open("w", newline="") as fp:
        w = csv.DictWriter(fp, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


def source_check():
    # Parse the source as text and literals only. Do not import third-party code.
    package = SRC / "xrdpattern-0.9.7.tar.gz"
    require(
        sha(package.read_bytes()) == "e81f85aa6462063ce067fd7256d9e7611b8af192a5f57a9bc5e9649c34218097",
        "PyPI source mismatch",
    )
    with tarfile.open(package) as tar:

        def extract(path):
            return tar.extractfile("xrdpattern-0.9.7/xrdpattern/" + path).read().decode()

        xray = extract("xrd/xray.py")
        require(xray == (SRC / "xray.py").read_text(), "XrayInfo version drift")
        csv_src = extract("parsing/csv/csv_parser.py")
        dat_src = extract("parsing/dat/dat_parser.py")
        db = ast.parse(extract("pattern/db.py"))
        setter = next(t for t in ast.walk(db) if isinstance(t, ast.FunctionDef) and t.name == "set_xray")
        require(
            ast.unparse(setter.body[0])
            == "for p in self.patterns:\n    p.powder_experiment.xray_info = xray_info"
            and len(setter.body) == 1,
            "set_xray changes more than metadata",
        )
        require(
            "primary_wavelength=get_float('ALPHA1'), secondary_wavelength=get_float('ALPHA2')"
            in extract("parsing/master.py"),
            "field convention",
        )
    lib = next(n for n in ast.parse(xray).body if isinstance(n, ast.ClassDef) and n.name == "XrayInfo")
    fields = [n.target.id for n in lib.body if isinstance(n, ast.AnnAssign)]
    table = next(ast.literal_eval(n) for n in ast.walk(lib) if isinstance(n, ast.Dict))
    require(
        fields == ["primary_wavelength", "secondary_wavelength"]
        and "return cls(*MATERIAL_TO_WAVELNGTHS[element])" in xray,
        "anode constructor",
    )
    require(
        table.keys() == LINES.keys() and all(table[k] == v[::-1] for k, v in LINES.items()),
        "unexpected line ordering",
    )
    c = (SRC / "contribs.py").read_text().splitlines()
    checks = {
        31: f"primary_wavelength={BEAM}, secondary_wavelength=None",
        32: "perovskite_db.set_xray(xray_info=xray_info)",
        35: "self._parse_LBNL_B(xray_info=xray_info)",
        45: "db_B.set_xray(xray_info=xray_info)",
    }
    require(all(v in c[i - 1] for i, v in checks.items()), "ingestion source mismatch")
    paper = (SRC / "opxrd.txt").read_text()
    require(f"10 keV (λ = {BEAM} Å)" in paper, "published beam record")
    require(
        "MAX_Q_VALUE = 60" in csv_src
        and "copper_xray_info  = XrayInfo.from_anode(element=XrdAnode.Cu)" in csv_src,
        "CSV conversion origin",
    )
    require(
        "self.cu_xray : XrayInfo = XrayInfo.copper_xray()" in (SRC / "final.py").read_text(),
        "Cu source",
    )
    for src in [csv_src, (SRC / "csv_parser.py").read_text()]:
        require(
            all(
                x in src
                for x in (
                    "copper_xray_info.primary_wavelength",
                    "max(x_axis_row) < CsvParser.MAX_Q_VALUE",
                    "math.asin(q*copper_wavelength/(4*math.pi))",
                    "qvalues_to_copper_angles(qvalues=x_axis_row)",
                )
            ),
            "CSV parsing source",
        )
    require(
        "data_dict['twotheta']" in dat_src and "two_theta_values=pattern_angles" in dat_src,
        "DAT source",
    )
    return {
        "package": "0.9.7",
        "setter_lines": [setter.lineno, setter.end_lineno],
        "ingestion_lines": checks,
        "primary_secondary": {k: table[k] for k in LINES},
        "cu_d_bias_percent": 100 * (table["Cu"][0] / KA1 - 1),
    }


class Tail(io.BytesIO):
    """Expose the original ZIP64 offsets while holding only the central directory and tail."""

    def __init__(self, data):
        super().__init__(data)
        self.delta = struct.unpack_from("<Q", data, -34)[0] + 98 - len(data)

    def tell(self):
        return super().tell() + self.delta

    def seek(self, pos, whence=0):
        super().seek(pos if whence else pos - self.delta, whence)
        return self.tell()


def subset(name):
    return name.split("/")[-2]


def indices(name):
    return tuple(map(int, re.findall(r"\d+", name.split("/")[-1])))


class Archive:
    def __init__(self, path):
        if path:
            with path.open("rb") as fp:
                fp.seek(-16_000_000, 2)
                tail = fp.read()
        else:
            tail = (DATA / "central.tail").read_bytes()
        require(
            sha(tail) == "92effda0f0f5d03cfe306994426c1e1344610d199ffb82ba736729546c1e50d3",
            "central directory mismatch",
        )
        with zipfile.ZipFile(Tail(tail)) as z:
            entries = [i for i in z.infolist() if not i.is_dir()]
        self.index = {i.filename: i for i in entries}
        require(
            len(entries) == len(self.index) and all(n.endswith(".json") for n in self.index),
            "archive entries",
        )
        self.sizes = Counter(subset(n) for n in self.index)
        self.z = zipfile.ZipFile(path or DATA / "selected.zip")
        self.ranges = {}
        if path:
            require(
                len(self.z.namelist()) == len(set(self.z.namelist()))
                and {i.filename for i in self.z.infolist() if not i.is_dir()} == self.index.keys(),
                "different archive",
            )
        else:
            for s in (A, "HKUST-B"):
                files = [i for i in entries if subset(i.filename) == s]
                start = min(i.header_offset for i in files)
                p = DATA / (s + ".range")
                require(
                    p.stat().st_size == max(i._end_offset for i in files) - start,
                    "incomplete " + s,
                )
                self.ranges[s] = start, p.open("rb")

    def read(self, name):
        it = self.index[name]
        if subset(name) in self.ranges:
            start, fp = self.ranges[subset(name)]
            fp.seek(it.header_offset - start)
            head = fp.read(30)
            n, e = struct.unpack_from("<HH", head, 26)
            require(
                head[:4] == b"PK\x03\x04" and fp.read(n).decode() == name and it.compress_type == 8,
                name,
            )
            fp.seek(e, 1)
            raw = zlib.decompress(fp.read(it.compress_size), -15)
            if name in self.z.NameToInfo:
                require(self.z.read(name) == raw, "separate endpoint mismatch " + name)
        else:
            raw = self.z.read(name)
        require(
            zlib.crc32(raw) == it.CRC and len(raw) == it.file_size,
            "archive CRC or size mismatch " + name,
        )
        return raw

    def close(self):
        self.z.close()
        for _, fp in self.ranges.values():
            fp.close()


def decode(b):
    d = json.loads(b)
    x, y = (np.asarray(d[k], dtype="<f8") for k in ("two_theta_values", "intensities"))
    require(
        x.ndim == 1
        and len(x) > 0
        and x.shape == y.shape
        and np.isfinite(x).all()
        and np.isfinite(y).all(),
        "invalid arrays",
    )
    return x, y, json.loads(d["label"]), json.loads(d["metadata"])


def pattern_id(x, y):
    size = struct.pack("<q", len(x))
    return sha(size + x.tobytes() + size + y.tobytes())


def pair(label):
    d = json.loads(label["xray_info"])
    return tuple(
        None if d[k] is None else float(d[k]) for k in ("primary_wavelength", "secondary_wavelength")
    )


def census(archive):
    seen, rows, groups, counts = {}, [], defaultdict(list), Counter()
    for s in (A, B) + CU_SETS:
        names = sorted((f for f in archive.index if subset(f) == s), key=indices)
        require(names, "missing " + s)
        for name in names:
            raw = archive.read(name)
            x, y, _label, meta = decode(raw)
            require(meta["xrdpattern_version"] == "0.9.7", name)
            key = pattern_id(x, y)
            rep = seen.setdefault(key, name)
            if rep != name:
                require(
                    archive.read(rep) == raw,
                    "equal arrays with differing bytes, review " + name,
                )
                require(subset(rep) == s, "cross-source match " + name)
            else:
                counts[s] += 1
            row = {
                "file": name,
                "representative": rep,
                "pattern_sha256": key,
                "file_sha256": sha(raw),
            }
            rows.append(row)
            if s in (A, B, D):
                g, f = indices(name)
                groups[s, g].append((f, row))
    return rows, groups, dict(counts)


def q_grid(x, lam):
    q = 4 * np.pi * np.sin(np.deg2rad(x / 2)) / lam
    return float(np.max(abs(q - np.round(q, 6))))


def dense_matches(x):
    # A single failing coordinate rules out a wavelength. Check every survivor in full.
    trials = np.arange(50000, 250001) / 100000
    sample = x[np.linspace(0, len(x) - 1, 8, dtype=int)]
    for value in 4 * np.pi * np.sin(np.deg2rad(sample / 2)):
        q = value / trials
        trials = trials[abs(q - np.round(q, 6)) < TOL]
    return [float(lam) for lam in trials if q_grid(x, lam) < TOL]


def axis_test(x):
    errors = [q_grid(x, lam) for lam in CANDIDATES]
    hits = [l for l, e in zip(CANDIDATES, errors) if e < TOL]
    angular = bool(np.max(abs(np.diff(x) - 0.02)) < TOL)
    if hits == [KA2] and not angular:
        return "Cu", errors
    if not hits and angular:
        return "angular", errors
    return "review", errors


def peak_test(x, y, closed=True):
    pk, pr = find_peaks(y, prominence=0)
    p = x[pk]
    scale = np.std(np.diff(y)) / math.sqrt(2)
    h = pr["prominences"] / max(scale, 1e-12)

    def best(lo, hi):
        mask = (p >= lo) & (p <= hi) if closed else (p > lo) & (p < hi)
        if not mask.any():
            return None, 0.0
        j = np.where(mask, h, -1).argmax()
        return float(p[j]), float(h[j])

    cu, hc = best(13.85, 15.1)
    native, hn = best(11.1, 12.2)
    result = "Cu" if hc > 5 and hc > 3 * hn else "10keV" if hn > 5 and hn > 3 * hc else "unresolved"
    return {
        "peak": result,
        "cu_angle": cu,
        "cu_score": hc,
        "native_angle": native,
        "native_score": hn,
    }


def reversed_cu(label):
    return pair(label) == (KA2, KA1)


def beam_angle_roundtrip(x, axis_wavelength):
    q = 4 * np.pi * np.sin(np.deg2rad(x / 2)) / axis_wavelength
    u = q * BEAM / (4 * np.pi)
    require(np.all((u >= 0) & (u <= 1)), "invalid arcsine domain")
    beam_angles = 2 * np.rad2deg(np.arcsin(u))
    restored = 4 * np.pi * np.sin(np.deg2rad(beam_angles / 2)) / BEAM
    error = float(np.max(abs(restored - q)))
    require(error < TOL and np.all(np.diff(beam_angles) > 0), "coordinate round trip")
    return error


def emission_analysis(archive, rows):
    counts, entries = Counter(), Counter()
    for row in rows:
        name = row["file"]
        s = subset(name)
        if s not in CU_SETS:
            continue
        x, _, label, _ = decode(archive.read(name))
        require(reversed_cu(label), name + " Cu order changed")
        if s == D:
            require(axis_test(x)[0] == "Cu", name + " D axis")
        entries[s] += 1
        counts[s] += int(name == row["representative"])
    return {
        "by_subset": dict(counts),
        "distinct": sum(counts.values()),
        "entries": sum(entries.values()),
        "entries_by_subset": dict(entries),
    }


def run_analysis(archive, groups):
    runs, examples, dense, endpoints = [], {}, {}, {}
    for (s, g), members in sorted(groups.items()):
        if s == D:
            continue
        require([i for i, _ in members] == list(range(len(members))), f"frame gap {s} {g}")
        nlast = 5 if s == A else 50
        grids, formats, labels, window, distinct = set(), set(), set(), [], set()
        distinct_y, endpoint_ids = [], []
        total = None
        for i, row in members:
            name = row["file"]
            x, y, l, m = decode(archive.read(name))
            grids.add(x.tobytes())
            if total is None:
                total = np.zeros_like(y)
            total += y
            labels.add(pair(l))
            formats.add(m["original_file_format"])
            if i >= len(members) - nlast and row["pattern_sha256"] not in distinct:
                window.append(y)
                endpoint_ids.append(row["pattern_sha256"])
            if name == row["representative"]:
                distinct_y.append(y)
            distinct.add(row["pattern_sha256"])
        require(
            len(grids) == len(formats) == 1 and labels == {(BEAM, None)} and np.all(np.diff(x) > 0),
            f"run drift {s} {g}",
        )
        require(len(window) == nlast, "repeated endpoint frame")
        endpoint = endpoints.setdefault(tuple(endpoint_ids), (s, g))
        x = np.frombuffer(grids.pop(), dtype="<f8")
        key = sha(x.tobytes())
        if key not in dense:
            dense[key] = dense_matches(x)
        fmt = formats.pop()
        grid, errors = axis_test(x)
        require(
            (grid, fmt) in [("Cu", "csv (.csv)"), ("angular", "column_dat (.dat)")],
            f"unexpected grid {s} {g}",
        )
        v = np.mean(window, axis=0)
        test = peak_test(x, v)
        blocks = Counter(
            peak_test(x, np.mean(distinct_y[end - 50 : end], axis=0))["peak"]
            for end in range(len(distinct_y), 49, -50)
        )
        require(
            (grid, test["peak"]) not in [("Cu", "10keV"), ("angular", "Cu")],
            f"conflicting assignment {s} {g}",
        )
        classification = "Cu" if grid == "Cu" else test["peak"]
        replay_error = None
        if grid == "Cu":
            q6 = np.round(4 * np.pi * np.sin(np.deg2rad(x / 2)) / KA2, 6)
            # Mimic the released parser's scalar math and compare to the archived angle bins.
            replay = np.array([2 * math.degrees(math.asin(q * KA2 / (4 * math.pi))) for q in q6])
            replay_error = float(np.max(abs(replay - x)))
            require(q6.max() < 60 and replay_error < TOL, "CSV parser replay")
        row = dict(
            subset=s,
            run=g,
            entries=len(members),
            new_distinct=sum(r["representative"] == r["file"] for _, r in members),
            declared=BEAM,
            axis_wavelength=KA2 if grid == "Cu" else (BEAM if classification == "10keV" else None),
            action="recover_q" if grid == "Cu" else ("retain" if classification == "10keV" else "review"),
            format=fmt,
            n_angles=len(x),
            first_angle=x[0],
            last_angle=x[-1],
            grid_sha256=key,
            endpoint_representative=f"{endpoint[0]}:{endpoint[1]}",
            distinct_endpoint=endpoint == (s, g),
            all_frame_peak=peak_test(x, total / len(members))["peak"],
            replay_error_deg=replay_error,
            roundtrip_error=beam_angle_roundtrip(x, KA2) if grid == "Cu" else None,
            q_error_beam=errors[0],
            q_error_ka1=errors[1],
            q_error_mean=errors[2],
            q_error_ka2=errors[3],
            grid=grid,
            window=len(window),
            blocks_Cu=blocks["Cu"],
            blocks_native=blocks["10keV"],
            blocks_unresolved=blocks["unresolved"],
            **test,
            strict_peak=peak_test(x, v, False)["peak"],
            last5_peak=peak_test(x, np.mean(window[-5:], axis=0))["peak"],
            classification=classification,
        )
        runs.append(row)
        if (s, g) in [(A, 0), (A, 39), (B, 28)]:
            examples[s + str(g)] = (x, v)
    return runs, examples, dense


def empa_test(x, y, frac=0.08, tol=0.25):
    s = y - np.percentile(y, 20)
    k, pr = find_peaks(s, prominence=frac * max(s))
    p = x[k]
    choices = []
    for j in np.flatnonzero((p > 13.5) & (p < 16.5)):
        target = 2 * np.degrees(np.arcsin(2 * np.sin(np.deg2rad(p[j] / 2))))
        for m in np.flatnonzero(abs(p - target) < tol):
            choices.append((min(pr["prominences"][[j, m]]), p[j], p[m], p[m] - target))
    _, lo, hi, delta = max(choices, default=(0, None, None, None))
    extra = []
    if choices:
        for h in (2, 3, 5, 6, 8, 9):
            target = 2 * np.degrees(np.arcsin(np.sqrt(h) * np.sin(np.deg2rad(lo / 2))))
            if np.any(abs(p - target) < tol):
                extra.append(h)
    return {
        "hit": bool(choices),
        "pairs": len(choices),
        "other_squared_orders": " ".join(map(str, extra)),
        "low": lo,
        "high": hi,
        "offset_deg": delta,
        "pbi2": bool(np.any(abs(p - 12.7) < 0.2)),
    }


def usc_test(x, y, threshold=PROM, tol=0.30):
    # Respect acquisition order. Never find peaks across a reversal or repeated coordinate.
    t = np.log1p(np.maximum(y, 0))
    peaks = []
    for seg in np.split(np.arange(len(x)), np.flatnonzero(np.diff(x) <= 0) + 1):
        k, _ = find_peaks(t[seg], prominence=threshold * np.ptp(t), width=2)
        peaks.extend(x[seg[k]])
    p = np.asarray(peaks)
    matches = abs(p[:, None] - AL) < tol
    hits = matches.any(axis=0)
    return dict(
        n_al=int(hits.sum()),
        **{"al_" + h: bool(v) for h, v in zip(AL_HKL, hits)},
        coincidences=" ".join(f"{v:.4f}" for v in p[matches.any(axis=1)]),
        near_50=bool(np.any(abs(p - 50.08) < 0.5)),
        near_89=bool(np.any(abs(p - 89.15) < 0.5)),
        near_94=bool(np.any(abs(p - 94.29) < 0.5)),
        near_43=bool(np.any(abs(p - 43) < 0.5)),
        near_33=bool(np.any(abs(p - 33) < 0.5)),
        near_61_7=bool(np.any(abs(p - 61.7) < 0.5)),
        near_45_8=bool(np.any(abs(p - 45.8) < 0.5)),
        breaks=int(np.sum(np.diff(x) <= 0)),
        peaks=" ".join(map(str, p)),
    )


def usc_linear(x, y):
    hits = np.zeros(len(AL), dtype=bool)
    for seg in np.split(np.arange(len(x)), np.flatnonzero(np.diff(x) <= 0) + 1):
        dy = np.diff(y[seg])
        noise = 1.4826 * np.median(abs(dy - np.median(dy))) / math.sqrt(2)
        k, _ = find_peaks(y[seg], prominence=8 * noise, width=2)
        hits |= (abs(x[seg[k], None] - AL) < 0.30).any(0)
    return hits


def phase_analysis(archive, rows):
    emp, usc, unlabelled = [], [], []
    al_groups = Counter()
    si400 = 2 * np.degrees(np.arcsin(2 * KA1 / 5.431144))
    sg = Counter()
    cases = defaultdict(list)
    sensitivity = Counter()
    for row in rows:
        f = row["file"]
        s = subset(f)
        if s not in ("EMPA", "USC") or row["representative"] != f:
            continue
        (i,) = indices(f)
        x, y, l, _ = decode(archive.read(f))
        ph = [json.loads(t) for t in l["phases"]]
        names = tuple(p["chemical_composition"] for p in ph)
        codes = tuple(p["spacegroup"] for p in ph)
        if any(codes):
            sg[s] += 1
        if s == "EMPA":
            block = next((str(a) + "-" + str(b) for a, b in BLOCKS if a <= i <= b), None)
            kind = (
                "positive"
                if names == ("CH3NHPbI3", "PbI2")
                else "negative"
                if names in HALIDES and block == "216-240"
                else "candidate"
                if names in HALIDES
                else None
            )
            if kind is None:
                if block:
                    require(not ph, "unaccounted label " + f)
                    unlabelled.append(i)
                continue
            require(block and np.all(np.diff(x) > 0), f)
            emp.append(
                dict(
                    index=i,
                    block=block,
                    role=kind,
                    label="+".join(names),
                    sg="+".join(codes),
                    **empa_test(x, y),
                )
            )
            cases[kind].append((x, y))
            for frac in (0.06, 0.08, 0.10):
                for tol in (0.15, 0.25, 0.35):
                    sensitivity[frac, tol, kind] += int(empa_test(x, y, frac, tol)["hit"])
        elif "Al" in names:
            require(len(ph) == 2 and names.count("Al") == 1, f)
            al = ph[names.index("Al")]
            host = ph[1 - names.index("Al")]
            fraction = float(al["phase_fraction"])
            require(0 < fraction < 1, f)
            al_groups[al["spacegroup"] or "missing"] += 1
            if al["spacegroup"] != "25":
                continue
            lattice = ast.literal_eval(host["lattice"]) if host["lattice"] else None
            require(
                (
                    lattice
                    and lattice[0] == lattice[1] == lattice[2]
                    and lattice[3:] == (90, 90, 90)
                    and not host["chemical_composition"]
                    and not host["spacegroup"]
                )
                or (
                    not lattice and host["chemical_composition"] == "Cu" and host["spacegroup"] == "225"
                ),
                "unexpected host " + f,
            )
            segments = np.split(x, np.flatnonzero(np.diff(x) <= 0) + 1)
            bounds = [(round(float(seg[0]), 1), round(float(seg[-1]), 1)) for seg in segments]
            require(bounds == [(30.0, 66.1), (65.0, 69.7), (69.7, 110.1)], f)
            require(segments[1][0] < si400 < segments[1][-1], f)
            result = usc_test(x, y)
            peaks = np.fromstring(result["peaks"], sep=" ")
            peak111 = peaks[abs(peaks - 43) < 0.5]
            require(len(peak111) == 1, "ambiguous alloy 111")
            require(
                x.min() < AL.min()
                and x.max() > AL.max()
                and x.max() < 2 * np.degrees(np.arcsin(KA1 * np.sqrt(19) / (2 * 4.0495))),
                f,
            )
            usc.append(
                dict(
                    index=i,
                    # A flag for the contributor. The deposited label stays as it is.
                    action="review",
                    deposited_al_spacegroup=al["spacegroup"],
                    al_fraction=fraction,
                    host_composition=host["chemical_composition"],
                    host_spacegroup=host["spacegroup"],
                    host_a_A=lattice[0] if lattice else None,
                    peak_111_deg=peak111[0],
                    near_si400=bool(np.any(abs(peaks - si400) < 0.30)),
                    **result,
                    linear_hits=" ".join(h for h, v in zip(AL_HKL, usc_linear(x, y)) if v),
                )
            )
            cases["usc"].append((x, y))
    empstats = {
        k: {
            "n": len(v),
            "hits": sum(a["hit"] for a in v),
            "additional_order": sum(bool(a["other_squared_orders"]) for a in v),
            "multiple_pairs": sum(a["pairs"] > 1 for a in v),
            "pbi2_window": sum(a["pbi2"] for a in v),
        }
        for k in ["candidate", "positive", "negative"] + ["{}-{}".format(*b) for b in BLOCKS]
        for v in [[a for a in emp if a["role"] == k or a["block"] == k]]
    }
    for k, v in empstats.items():
        selected = [r for r in emp if r["hit"] and (r["block"] == k or r["role"] == k)]
        if selected:
            v["median_angles_deg"] = [
                float(np.median([r[j] for r in selected])) for j in ("low", "high")
            ]
    empstats["unlabelled_in_blocks"] = unlabelled
    # NBS Monograph 25, section 17, p.43, reference positions and relative intensities.
    one, two = 14.37, 28.96
    pred = 2 * np.degrees(np.arcsin(2 * np.sin(np.deg2rad(one / 2))))
    empstats["PbBr2_reference"] = {
        "110": one,
        "220": two,
        "difference": float(two - pred),
        "110_relative": 3,
        "220_relative": 55,
        "max_relative": 100,
        "ratio_pass": bool(abs(two - pred) < 0.25),
        "nominal_prominence_pass": 3 >= 0.08 * 100,
    }
    # NBS Monograph 25, section 12, p.23, PbCl2 (201,220) unresolved doublet.
    one, two = 15.17, 30.64
    pred = 2 * np.degrees(np.arcsin(2 * np.sin(np.deg2rad(one / 2))))
    empstats["PbCl2_reference"] = {
        "110": one,
        "201_220": two,
        "difference": float(two - pred),
        "110_relative": 1,
        "201_220_relative": 20,
        "max_relative": 100,
        "ratio_pass": bool(abs(two - pred) < 0.25),
        "nominal_prominence_pass": 1 >= 0.08 * 100,
    }
    empstats["binary_distinct"] = sum(t["role"] != "positive" for t in emp)
    empstats["sensitivity"] = [
        dict(
            prominence=p,
            tolerance=t,
            **{k: sensitivity[p, t, k] for k in ("candidate", "positive", "negative")},
        )
        for p in (0.06, 0.08, 0.10)
        for t in (0.15, 0.25, 0.35)
    ]
    uscstats = {
        "al_sg25": len(usc),
        "fcc_angles": dict(zip(AL_HKL, AL)),
        "any_hits": [r["index"] for r in usc if r["n_al"]],
        "by_line": {h: sum(r["al_" + h] for r in usc) for h in AL_HKL},
        "counts": {
            k: sum(r[k] for r in usc)
            for k in (
                "near_33",
                "near_43",
                "near_45_8",
                "near_61_7",
                "near_50",
                "near_89",
                "near_94",
            )
        },
        "any_coincidences": {r["index"]: r["coincidences"] for r in usc if r["n_al"]},
        "two_breaks": sum(r["breaks"] == 2 for r in usc),
        "al_fraction_by_group": dict(al_groups),
        "si_400_ka1": si400,
        "si_400_log_hits": sum(r["near_si400"] for r in usc),
        "segment_bounds_deg": bounds,
        "sensitivity": [],
    }
    # Check other fcc lines using only the observed peak near 43 degrees to set the scale.
    # The cell assumes Cu K-alpha1 radiation and an fcc 111 index for that peak.
    for row in usc:
        peaks = np.fromstring(row["peaks"], sep=" ")
        cell = KA1 * math.sqrt(3) / (2 * np.sin(np.deg2rad(row["peak_111_deg"] / 2)))
        predicted = 2 * np.rad2deg(np.arcsin(KA1 * np.sqrt([4, 8, 11, 12]) / (2 * cell)))
        matches = (abs(peaks[:, None] - predicted) < 0.30).any(axis=0)
        row["fcc_a_from_43"] = cell
        row["fcc_other_hits"] = " ".join(h for h, b in zip(AL_HKL[1:5], matches) if b)
    fractions = [r["al_fraction"] for r in usc]
    cells = [r["fcc_a_from_43"] for r in usc]
    slope, intercept = np.polyfit(fractions, cells, 1)
    uscstats["alloy_check"] = {
        "n": len(cells),
        "fraction_range": [min(fractions), max(fractions)],
        "host_Cu_225": sum(r["host_composition"] == "Cu" for r in usc),
        "host_cubic_cell": sum(r["host_a_A"] is not None for r in usc),
        "host_a_label_counts": dict(Counter(f"{r['host_a_A']:.2f}" for r in usc if r["host_a_A"])),
        "pearson_r": np.corrcoef(fractions, cells)[0, 1],
        "slope_A": slope,
        "intercept_A": intercept,
        "a_range": [
            min(r["fcc_a_from_43"] for r in usc),
            max(r["fcc_a_from_43"] for r in usc),
        ],
        "other_line_counts": {
            h: sum(h in r["fcc_other_hits"].split() for r in usc) for h in AL_HKL[1:5]
        },
        "any_other": sum(bool(r["fcc_other_hits"]) for r in usc),
    }
    linear = np.array([usc_linear(x, y) for x, y in cases["usc"]])
    either = linear | np.asarray([[a["al_" + h] for h in AL_HKL] for a in usc])
    uscstats["either_two_or_more"] = int(np.sum(either.sum(1) >= 2))
    uscstats["linear_by_line"] = dict(zip(AL_HKL, map(int, linear.sum(0))))
    uscstats["linear_two_or_more"] = int(np.sum(linear.sum(1) >= 2))
    for p, t in [(0.08, 0.30), (0.10, 0.30), (PROM, 0.30), (0.15, 0.30), (PROM, 0.50)]:
        runs = [usc_test(x, y, p, t) for x, y in cases["usc"]]
        uscstats["sensitivity"].append(
            {
                "prominence": p,
                "tolerance": t,
                "one_or_more": sum(r["n_al"] >= 1 for r in runs),
                "two_or_more": sum(r["n_al"] >= 2 for r in runs),
                "al111": sum(r["al_111"] for r in runs),
            }
        )
    return dict(sg), empstats, uscstats, cases, emp, usc


def duplicate_analysis(rows, groups):
    # Look up the actual pairs using the parsed frame IDs, never directory order.
    by_name = {r["file"]: r["representative"] for r in rows}
    dd = [(f, rep) for f, rep in by_name.items() if f != rep]
    common = [i for i, r in groups[D, 1] if indices(r["representative"]) == (0, i)]
    emp = [(indices(rep)[0], indices(f)[0]) for f, rep in dd if subset(f) == "EMPA"]
    require(
        common == list(range(len(groups[D, 0]))) and len(common) == len(groups[D, 1]),
        "D alignment",
    )
    require(emp == [(i, i + 41) for i in range(123, 164)], "EMPA pairs")
    blocks = defaultdict(list)
    for f, rep in dd:
        if subset(f) == A:
            a, b = indices(rep)
            c, d = indices(f)
            blocks[f"{a}->{c}"].append((b, d))
    intervals = {
        k: {"first": min(v), "last": max(v), "same_index": all(i == j for i, j in v)}
        for k, v in blocks.items()
    }
    return {
        "extra": dict(Counter(subset(f) for f, rep in dd)),
        "D_aligned": len(common),
        "A_intervals": intervals,
        "extra_total": len(dd),
        "D_percent": 100 * len(common) / (len(groups[D, 0]) + len(groups[D, 1])),
        "EMPA_aligned": len(emp),
        "A_overlap": dict(
            Counter(f"{indices(rep)[0]}->{indices(f)[0]}" for f, rep in dd if subset(f) == A)
        ),
    }


def controls(archive, examples, cases):
    # All mutations are in memory. Exercise the same functions as for observations.
    x, y = examples[A + "39"]
    shifted = 2 * np.degrees(np.arcsin(np.sin(np.deg2rad(x / 2)) * KA2 / BEAM))
    before = peak_test(x, y)["peak"]
    after = peak_test(shifted, y)["peak"]
    require(
        (before, after) == ("10keV", "Cu") and axis_test(shifted)[0] == "review",
        "missed moved axis",
    )
    base, _ = examples[A + "0"]
    changed = base.copy()
    changed[len(base) // 2] += 0.00001
    require(
        axis_test(base)[0] == "Cu" and axis_test(changed)[0] == "review",
        "missed single-bin mutation",
    )
    _, _, l, _ = decode(archive.read("EMPA/pattern_0.json"))
    m = json.loads(l["xray_info"])
    m["primary_wavelength"], m["secondary_wavelength"] = (
        m["secondary_wavelength"],
        m["primary_wavelength"],
    )
    fixed = dict(l, xray_info=json.dumps(m))
    require(
        reversed_cu(l) and not reversed_cu(fixed) and pair(fixed) == (KA1, KA2),
        "missed corrected line order",
    )
    d0 = decode(archive.read("LBNL/LBNL-D/pattern_group_0_0.json"))
    xd, yd, *_ = decode(archive.read("LBNL/LBNL-D/pattern_group_1_0.json"))
    mutation = yd.copy()
    mutation[len(yd) // 2] += 1
    require(
        pattern_id(*d0[:2]) == pattern_id(xd, yd) != pattern_id(xd, mutation),
        "missed changed frame",
    )
    counts = Counter()
    log_misses = []
    missed_lines = Counter()
    for t, v in cases["usc"]:
        # Al positions from an independent rounded reference, not from the matching routine.
        y1 = v + v.max() * np.exp(-0.5 * ((t - 38.47) / 0.10) ** 2)
        y2 = y1 + 0.5 * v.max() * np.exp(-0.5 * ((t - 44.72) / 0.10) ** 2)
        basehit = usc_test(t, v)
        first = usc_test(t, y1)
        both = usc_test(t, y2)
        counts["111"] += int(not basehit["al_111"] and first["al_111"])
        if not (basehit["n_al"] < 2 and both["al_111"] and both["al_200"]):
            log_misses.append(pattern_id(t, v))
            missed_lines.update(h for h in ("111", "200") if not both["al_" + h])
        counts["111+200"] += int(usc_linear(t, v).sum() < 2 and usc_linear(t, y2)[:2].all())
    require(
        all(counts[k] == len(cases["usc"]) > 0 for k in ("111", "111+200")),
        "Al control failed",
    )
    # Retain failed secondary stress cases, including their hashes, for examination.
    detected = 0
    for t, v in cases["negative"]:
        yp = v + np.ptp(v) * sum(np.exp(-0.5 * ((t - f) / 0.08) ** 2) for f in (14.2, 28.62))
        detected += int(not empa_test(t, v)["hit"] and empa_test(t, yp)["hit"])
    require(detected == len(cases["negative"]) > 0, "EMPA control failed")
    # Orientation sensitivity illustration, not a simulated powder or a new measured record.
    t0 = np.arange(5, 50, 0.01)

    def sticks(first):
        return sum(
            h * np.exp(-0.5 * ((t0 - pos) / 0.06) ** 2)
            for pos, h in [(14.37, first), (28.96, 55), (30.55, 100)]
        )

    reference = [empa_test(t0, sticks(h))["hit"] for h in (3, 10)]
    require(reference == [False, True], "reference ambiguity example")
    # The correct Cu Kα1 cannot recreate angles generated using Cu Kα2.
    require(
        q_grid(base, KA1) > TOL and q_grid(base, KA2) < TOL,
        "wrong wavelength fits Cu grid",
    )
    return {
        "A39_before_after": [before, after],
        "changed_Cu_grid": axis_test(changed)[0],
        "corrected_EMPA_pair": pair(fixed),
        "D0_one_intensity_changed": "separated",
        "USC_planted": dict(counts),
        "EMPA_planted": detected,
        "PbBr2_three_stick_sensitivity": reference,
        "USC_log_both": len(cases["usc"]) - len(log_misses),
        "USC_log_missed_hashes": log_misses,
        "USC_log_missed_lines": dict(missed_lines),
    }


def run_totals(runs, archive):
    def tally(key, field):
        return {
            k: sum(1 if field == "runs" else r[field] for r in runs if r[key] == k)
            for k in ["Cu", "10keV", "unresolved"]
        }

    out = {
        k: {f: tally(k, f) for f in ("runs", "entries", "new_distinct")}
        for k in ("peak", "classification", "strict_peak", "last5_peak", "all_frame_peak")
    }
    out["peak"]["distinct_endpoints"] = tally("peak", "distinct_endpoint")
    out["by_subset"] = {}
    for s in (A, B):
        out["by_subset"][s] = {}
        for field in ("peak", "classification", "strict_peak", "last5_peak", "all_frame_peak"):
            out["by_subset"][s][field] = {
                k: {
                    "runs": [r["run"] for r in v],
                    "distinct_endpoints": sum(r["distinct_endpoint"] for r in v),
                    "entries": sum(r["entries"] for r in v),
                    "distinct": sum(r["new_distinct"] for r in v),
                }
                for k in ("Cu", "10keV", "unresolved")
                for v in [[r for r in runs if r["subset"] == s and r[field] == k]]
            }
    n = sum(archive.sizes.values())
    for key in ("peak", "classification"):
        out[key]["Cu_percent_of_archive"] = 100 * out[key]["entries"]["Cu"] / n
    cu = [r for r in runs if r["grid"] == "Cu"]
    out["total_runs"] = len(runs)
    out["inspected_entries"] = sum(r["entries"] for r in runs)
    out["inspected_distinct"] = sum(r["new_distinct"] for r in runs)
    out["by_grid"] = {
        k: {
            "runs": len(v),
            "entries": sum(r["entries"] for r in v),
            "distinct": sum(r["new_distinct"] for r in v),
        }
        for k in ["Cu", "angular"]
        for v in [[r for r in runs if r["grid"] == k]]
    }
    out["competing_blocks"] = [
        {
            "subset": r["subset"],
            "run": r["run"],
            "Cu": r["blocks_Cu"],
            "native": r["blocks_native"],
        }
        for r in runs
        if (r["grid"] == "Cu" and r["blocks_native"]) or (r["grid"] == "angular" and r["blocks_Cu"])
    ]
    out["unresolved_endpoints"] = [
        {
            k: r[k]
            for k in (
                "run",
                "entries",
                "new_distinct",
                "blocks_Cu",
                "blocks_native",
                "blocks_unresolved",
            )
        }
        for r in runs
        if r["peak"] == "unresolved"
    ]
    out["max_parser_replay_error_deg"] = max(r["replay_error_deg"] for r in cu)
    out["max_reprojection_error"] = max(r["roundtrip_error"] for r in cu)
    out["max_cu_grid_error"] = max(r["q_error_ka2"] for r in cu)
    out["min_competing_error"] = min(
        r[k] for r in cu for k in ["q_error_mean", "q_error_ka1", "q_error_beam"]
    )
    out["sensitivity_changes"] = {
        key: [{k: r[k] for k in ("subset", "run", "entries")} for r in runs if r[key] != r["peak"]]
        for key in ("strict_peak", "last5_peak")
    }
    out["trial_wavelengths"] = list(CANDIDATES)
    out["q_bias_percent"] = 100 * (KA2 / BEAM - 1)
    out["d_bias_percent"] = 100 * (BEAM / KA2 - 1)
    out["ka1_repair_d_bias_percent"] = 100 * (KA1 / KA2 - 1)
    out["distinct_csv_grids"] = len({r["grid_sha256"] for r in cu})
    out["distinct_angular_grids"] = len({r["grid_sha256"] for r in runs if r["grid"] == "angular"})
    out["distinct_grids"] = {
        s: len({r["grid_sha256"] for r in runs if r["subset"] == s}) for s in (A, B)
    }
    for s, k in [(B, "Cu"), (A, "Cu"), (A, "10keV")]:
        key = "cu_angle" if k == "Cu" else "native_angle"
        angles = [r[key] for r in runs if r["subset"] == s and r["peak"] == k]
        ends = np.array([min(angles), max(angles)])
        out[s + "_" + k] = {
            "angles": list(ends),
            "d_Cu": list(KA2 / (2 * np.sin(np.deg2rad(ends[::-1] / 2)))),
            "d_10keV": list(BEAM / (2 * np.sin(np.deg2rad(ends[::-1] / 2)))),
        }
    return out


def verify_prior():
    # Use the original authors' released manifest for their own scope and labels.
    with (SRC / "InformedXRD/opxrd_single_phase_records.csv").open() as fp:
        records = list(csv.DictReader(fp))
    groups = defaultdict(list)
    for r in records:
        groups[r["raw_pattern_hash"]].append(r)
    d = [v for v in groups.values() if len(v) > 1]
    conflict = [v for v in d if len({r["sg_number"] for r in v}) > 1]
    release = (SRC / "InformedXRD/opxrd_metadata_summary.md").read_text()
    counts = {part: int(n) for part, n in re.findall(r"- primary (.+?): `(\d+)`", release)}
    return {
        "single": len(records),
        "groups": len(d),
        "records": sum(map(len, d)),
        "metadata_counts": counts,
        "sources": dict(Counter(r["source"] for v in d for r in v)),
        "conflicts": len(conflict),
        "conflict_records": sum(map(len, conflict)),
        "kept": len(groups) - len(conflict),
    }


def verify_published(r, runs):
    # Fixed acceptance values for this release, separate from classification.
    require(
        (r["archive_entries"], r["inspected"], r["distinct"]) == (92552, 71362, 68899),
        "corpus census drift",
    )
    require(
        r["duplicates"]["extra"] == {A: 1747, D: 674, "EMPA": 41, "IKFT": 1},
        "copy census drift",
    )
    require(
        r["emission"]["distinct"] == 2324 and r["emission"]["entries"] == 3040,
        "Cu count drift",
    )
    require(
        [a["run"] for a in runs if a["subset"] == A and a["classification"] == "Cu"] == list(range(31)),
        "A grid change",
    )
    require(
        [a["run"] for a in runs if a["subset"] == B and a["classification"] == a["peak"] == "Cu"]
        == list(range(36)),
        "B disagreement",
    )
    require(
        [a["run"] for a in runs if a["classification"] == "unresolved"] == [31, 32, 42, 43, 44],
        "review set drift",
    )
    require(
        r["wavelength"]["classification"]["entries"] == {"Cu": 57870, "10keV": 8026, "unresolved": 2426},
        "run count drift",
    )
    require(
        r["wavelength"]["classification"]["new_distinct"]["Cu"] == 56123
        and r["wavelength"]["peak"]["entries"]["Cu"] == 55219,
        "grid/peak split drift",
    )
    require(
        [(r["empa"][k]["hits"], r["empa"][k]["n"]) for k in ("candidate", "negative", "positive")]
        == [(137, 163), (0, 25), (41, 41)],
        "peak-pair result drift",
    )
    require(
        r["usc"]["al_sg25"] == 95
        and r["usc"]["any_hits"] == [181]
        and r["usc"]["linear_two_or_more"] == 0
        and r["usc"]["either_two_or_more"] == 0,
        "Al check drift",
    )
    require(
        r["controls"]["USC_log_both"] == 87 and r["controls"]["USC_log_missed_lines"] == {"200": 8},
        "log-domain stress result changed",
    )
    require(
        r["distinct_with_sg"] == {"EMPA": 445, "USC": 125} and r["empa"]["binary_distinct"] == 188,
        "label scope drift",
    )
    require(
        r["wavelength"]["by_grid"]["angular"] == {"runs": 18, "entries": 10452, "distinct": 10452},
        "angular subset drift",
    )
    require(
        r["wavelength"]["distinct_csv_grids"] == 8 and r["wavelength"]["distinct_angular_grids"] == 3,
        "grid count drift",
    )
    require(
        r["wavelength"]["max_cu_grid_error"] < 1.8e-15
        and r["wavelength"]["min_competing_error"] > 4.9e-7,
        "grid separation drift",
    )
    fit = r["usc"]["alloy_check"]
    require(
        r["usc"]["al_fraction_by_group"] == {"25": 95, "missing": 74}
        and (fit["host_Cu_225"], fit["host_cubic_cell"]) == (4, 91)
        and round(fit["pearson_r"], 3) == 0.971
        and round(fit["intercept_A"], 4) == 3.6146
        and round(fit["slope_A"], 4) == 0.2114
        and r["usc"]["linear_by_line"]["200"] == 24
        and r["usc"]["si_400_log_hits"] == 0,
        "USC composition or coverage drift",
    )
    w = r["wavelength"]
    require(
        all(
            w["dense_matches_A"][a["grid_sha256"]] == ([KA2] if a["grid"] == "Cu" else []) for a in runs
        ),
        "dense grid check",
    )
    require(
        w["by_subset"][A]["peak"]["Cu"]["distinct_endpoints"] == 28
        and [
            (a["subset"], a["run"], a["endpoint_representative"])
            for a in runs
            if not a["distinct_endpoint"]
        ]
        == [(A, 18, "LBNL-A:16")],
        "endpoint copy drift",
    )
    require(
        all(a["all_frame_peak"] == "Cu" for a in runs if a["subset"] == A and a["run"] in (26, 30))
        and not any(a["all_frame_peak"] == "Cu" for a in runs if a["grid"] == "angular"),
        "all-frame sensitivity drift",
    )
    require(
        [(r["empa"][b]["hits"], r["empa"][b]["pbi2_window"]) for b in ("0-40", "216-240")]
        == [(41, 41), (0, 25)],
        "same-label comparisons",
    )
    require(r["usc"]["alloy_check"]["any_other"] == 67, "alloy scale check drift")
    require(
        r["empa"]["PbCl2_reference"]["ratio_pass"] and r["empa"]["PbBr2_reference"]["ratio_pass"],
        "salt check",
    )
    require(
        r["prior"]["metadata_counts"]["`1.54439`, secondary `1.54056`"] == r["emission"]["entries"],
        "prior Cu metadata count",
    )
    require(
        r["prior"]["metadata_counts"]["`1.23984`, secondary `None`"]
        == r["wavelength"]["inspected_entries"],
        "prior beam count",
    )
    require(r["empa"]["unlabelled_in_blocks"] == [339], "EMPA scope changed")
    require(
        r["prior"]["sources"] == {"CNRS": 27}
        and r["prior"]["conflicts"] == 6
        and r["prior"]["groups"] == 13
        and r["prior"]["single"] == 908
        and r["prior"]["kept"] == 888,
        "manifest change",
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, help="optional original Zenodo opxrd.zip")
    parser.add_argument("--archived-context", action="store_true",
                        help="Reuse only the two separately checked literature/software summaries")
    args = parser.parse_args()
    if args.archived_context:
        print("Source code and prior literature summaries are archived, not rerun.")
        context = json.loads((ROOT / "reproduce_summary.json").read_text())
        source = context["source"]
    else:
        source = source_check()
    archive = Archive(args.archive)
    try:
        print("Reading and verifying the raw measurements...", flush=True)
        rows, groups, distinct = census(archive)
        duplicates = duplicate_analysis(rows, groups)
        emission = emission_analysis(archive, rows)
        print("Checking every angle grid and each run endpoint...", flush=True)
        runs, examples, dense = run_analysis(archive, groups)
        wavelength = run_totals(runs, archive)
        wavelength["dense_matches_A"] = dense
        sg, emp, usc, cases, emp_rows, usc_rows = phase_analysis(archive, rows)
        tests = controls(archive, examples, cases)
        tests["USC_log_missed_records"] = [
            indices(row["file"])[0]
            for row in rows
            if row["pattern_sha256"] in tests["USC_log_missed_hashes"]
        ]
        require(
            len(tests["USC_log_missed_records"]) == len(tests["USC_log_missed_hashes"]),
            "stress-test record join",
        )
        result = {
            "archive_entries": sum(archive.sizes.values()),
            "inspected_subsets": len(distinct),
            "by_file_format_runs": dict(Counter(r["format"] for r in runs)),
            "verified_measurement_version": source["package"],
            "archive_subsets": archive.sizes,
            "inspected": len(rows),
            "distinct": sum(distinct.values()),
            "distinct_by_subset": distinct,
            "duplicates": duplicates,
            "source": source,
            "prior": context["prior"] if args.archived_context else verify_prior(),
            "emission": emission,
            "wavelength": wavelength,
            "distinct_with_sg": sg,
            "empa": emp,
            "usc": usc,
            "controls": tests,
            "parameters": {
                "q_rounding": 6,
                "dense_wavelength_A_start_stop_step_inclusive": [0.5, 2.5, 0.00001],
                "endpoint_frames": {A: 5, B: 50},
                "peak_score_min": 5,
                "peak_dominance_min": 3,
                "block_size": 50,
                "expected_beam_keV": 10,
                "reference_Al_spacegroup": 225,
                "al_label_group": "25",
                "EMPA_quantile": 0.2,
                "EMPA_first_angle": [13.5, 16.5],
                "q_tolerance": TOL,
                "grid_step_deg": 0.02,
                "Cu_window_deg": [13.85, 15.1],
                "beam_window_deg": [11.1, 12.2],
                "Al_cell_A": 4.0495,
                "EMPA_fraction": 0.08,
                "EMPA_tolerance_deg": 0.25,
                "USC_log_prominence": PROM,
                "USC_tolerance_deg": 0.3,
            },
            "software": {
                "python": platform.python_version(),
                "implementation": platform.python_implementation(),
                "matplotlib": version("matplotlib"),
                "numpy": np.__version__,
                "scipy": scipy.__version__,
            },
        }
        verify_published(result, runs)
        dump_csv("empa.csv", emp_rows)
        dump_csv("usc.csv", usc_rows)
        dump_csv("patterns.csv", rows)
        dump_csv("runs.csv", runs)
        text = json.dumps(result, ensure_ascii=False, indent=2, allow_nan=False) + "\n"
        (OUTPUT / "reproduce_summary.json").write_text(text)
        report = [
            "Zenodo 15298026 | offline check | exact repeats identified; all-frame means include them, 50-frame blocks do not",
            f"{len(rows)} verified JSON files, {sum(distinct.values())} distinct, {result['archive_entries']} archive entries",
            f"Extra copies by source {duplicates['extra']}",
            f"Reversed Cu metadata {emission}",
            f"Grid and peak evidence {wavelength['classification']}",
            f"Peak-only evidence {wavelength['peak']}",
            f"EMPA {emp['candidate']}, control {emp['negative']}, positive {emp['positive']}",
            (
                f"USC Cu–Al, if the peak near 43° is fcc 111, n={usc['al_sg25']}, r={usc['alloy_check']['pearson_r']:.3f}, "
                f"a = {usc['alloy_check']['intercept_A']:.4f} + {usc['alloy_check']['slope_A']:.4f} x_Al (Å). "
                f"Al line coincidences (log, linear) {usc['by_line']}, {usc['linear_by_line']}"
            ),
            f"Planted faults {tests['USC_planted']}, secondary log test detected both lines in {tests['USC_log_both']}/{usc['al_sg25']}",
            "",
            "Detailed results",
            text,
        ]
        (OUTPUT / "reproduce_output.txt").write_text("\n".join(report))
        print("\n".join(report[:9]))
    finally:
        archive.close()


if __name__ == "__main__":
    main()
