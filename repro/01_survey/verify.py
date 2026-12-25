"""Offline recount from detector decisions and paired prediction outcomes."""

import csv
import json
from collections import Counter, defaultdict
from math import comb
from pathlib import Path

import numpy as np
from scipy.stats import fisher_exact

HERE = Path(__file__).resolve().parent


def read(name):
    with (HERE / (name + ".csv")).open() as f:
        yield from csv.DictReader(f)


def rate(k, n):
    """Wilson interval in percent."""
    p = k / n
    z = 1.96
    center = p + z * z / (2 * n)
    half = z * (p * (1 - p) / n + z * z / (4 * n * n)) ** 0.5
    return dict(
        count=k,
        n=n,
        pct=round(100 * p, 2),
        ci95=[round(max(0, 100 * (center + s * half) / (1 + z * z / n)), 2) for s in (-1, 1)],
    )


def archive():
    grids = {
        r["grid"] for r in read("grids") if float(r["cu_error"]) < 1e-12 and float(r["label_error"]) > 1e-7
    }
    seen = set()
    affected = set()
    runs = defaultdict(Counter)
    lines = Counter()
    counts = Counter()
    names = set()
    subsets = defaultdict(set)
    intensities = defaultdict(set)
    cnrs = {}
    floors = Counter()
    short = Counter()
    labels = defaultdict(Counter)
    for r in read("archive"):
        n = r["record"]
        if n in names:
            raise ValueError(n)
        names.add(n)
        subset = n.split("/")[-2]
        counts[subset] += 1
        xy = r["xy"]
        subsets[subset].add(xy)
        intensities[subset].add(r["intensity"])
        short[subset] += int(r["short_flat"])
        if subset == "CNRS":
            cnrs[n.split("/")[-1]] = r["intensity"], xy
        if subset == "LBNL-A" and r["floor"] == "1" and r["grid"] not in grids:
            floors[n.rsplit("_", 1)[0]] += 1
        if xy in seen:
            counts[subset + " copies"] += 1
        seen.add(xy)
        if r["affine_residual"] and float(r["affine_residual"]) < 0.3:
            counts[subset + " rescaled"] += 1
        if r["clip"] == "1":
            counts[subset + " clipped"] += 1
        if r["smooth"] == "1":
            counts[subset + " smooth"] += 1
            if r["floor"] == "1":
                counts[subset + " smooth floored"] += 1
        a, b = float(r["w1"] or 0), float(r["w2"] or 0)
        if a == 1.23984 and not r["w2"]:
            run = runs[n.rsplit("_", 1)[0]]
            run["n"] += 1
            run["cu"] += int(r["cu_peak"])
            run["beam"] += int(r["beam_peak"])
            if r["grid"] in grids:
                run["affected"] += 1
                counts["affected"] += 1
                counts["labelled affected"] += int(r["labelled"])
                affected.add(xy)
        if subset in ("INT", "CNRS"):
            label = "other" if a else "missing"
            for element, x, y in [("Cu", 1.54056, 1.54439), ("Mo", 0.70930, 0.71359)]:
                if max(abs(a - x), abs(b - y)) < 0.0003 * x:
                    label = "ordered " + element
            if a > b > 0 and max(abs(a - 1.20839), abs(b - 1.20793)) < 0.0003 * 1.20793:
                label = "reversed Ga beta"
            labels[subset][label] += 1
        if a > b > 0:
            for name, x, y in [
                ("Cu", 1.54056, 1.54439),
                ("Co", 1.78896, 1.79285),
                ("Mo", 0.70930, 0.71359),
                ("Ga beta", 1.20793, 1.20839),
            ]:
                if max(abs(a - y), abs(b - x)) < 0.0003 * x:
                    lines[subset + " " + name] += 1
    calls = Counter()
    for t in runs.values():
        if t["affected"]:
            if t["affected"] != t["n"]:
                raise ValueError("mixed grid")
            cu, beam = t["cu"] / t["n"], t["beam"] / t["n"]
            calls[
                "Cu" if cu > max(0.1, 3 * beam) else "beam" if beam > max(0.1, 3 * cu) else "unclear"
            ] += 1
    n = len(names)
    copies = n - len(seen)
    rescaled = sum(v for k, v in counts.items() if k.endswith(" rescaled"))
    return dict(
        by_subset={
            k: dict(
                n=counts[k],
                distinct=len(v),
                copies=counts[k] - len(v),
                intensity_copies=counts[k] - len(intensities[k]),
                short_flat=short[k],
            )
            for k, v in subsets.items()
        },
        cross_subset=sum(map(len, subsets.values())) - len(seen),
        label_classes=labels,
        dat_floors=[len(floors), sum(floors.values())],
        axis=rate(counts["affected"], n),
        distinct=len(affected),
        labelled=counts["labelled affected"],
        peaks=calls,
        reversed_lines=lines,
        reversed_total=rate(sum(lines.values()), n),
        exact=copies,
        rescaled=rescaled,
        copies=rate(copies + rescaled, n),
        INT=[counts["INT"], counts["INT copies"], counts["INT rescaled"], counts["INT clipped"]],
        HKUST_B=[counts["HKUST-B smooth floored"], counts["HKUST-B"]],
        CNRS=[counts["CNRS smooth"], counts["CNRS"]],
    ), cnrs


def survey(archive_counts, cnrs):
    rows = list(read("crystal"))
    out = {"copies": rate(len(rows) - len({r["group"] for r in rows}), len(rows))}
    out["opxrd_rows_with_cu_ka2_reference"] = sum(
        r["source"] == "OPXRD" and r["reference_A"] == "1.54439" for r in rows
    )
    outcomes = defaultdict(set)
    evidence = Counter()
    cod_files = {}
    for r in read("columns"):
        votes = {r[k] for k in ("integers", "poisson") if r[k]}
        v = votes.pop() if len(votes) == 1 else "undecided"
        if v == "swapped" and (r["smooth_observed"], r["smooth_calculated"]) != ("1", "0"):
            v = "undecided"
        if r["peak_table"] == "1":
            v = "peak_table"
        c = r["cod"]
        outcomes[c].add(v)
        evidence["loops " + v] += 1
        if r["layout"] == "1":
            evidence["layout " + v] += 1
        if v == "swapped":
            for k in ("integers", "poisson"):
                evidence[k] += bool(r[k])
        f = cod_files.setdefault(
            c,
            dict(
                cod=c,
                in_crystaldb=r["in_crystaldb"] == "1",
                peak_table=False,
                classifications=set(),
                layout=False,
                software=r["software"],
                paper=r["paper"],
                swapped_group=r["swapped_group"],
                weight_match=set(),
                weight_both=False,
            ),
        )
        f["peak_table"] = f["peak_table"] or (r["peak_table"] == "1")
        f["classifications"].add(v)
        f["layout"] = f["layout"] or (r["layout"] == "1")
        # Weights never vote. A column matches when w*I or w*sqrt(I) is constant within 2% (median).
        # Both columns can match. The closer one is counted.
        misfit = {k: float(r["weight_misfit_" + k]) for k in ("observed", "calculated") if r["weight_misfit_" + k]}
        if misfit and min(misfit.values()) < 0.02:
            f["weight_match"].add(min(misfit, key=misfit.get))
            f["weight_both"] = f["weight_both"] or max(misfit.values()) < 0.02

    def file_classification(vs):
        return (
            "peak_table"
            if "peak_table" in vs and "swapped" not in vs and "right" not in vs
            else "swapped"
            if "swapped" in vs
            else "right"
            if "right" in vs
            else "undecided"
        )

    all_paired = list(cod_files.values())
    for f in all_paired:
        f["classification"] = file_classification(f["classifications"])
    # Every summary below excludes the three discrete reflection tables.
    continuous = [f for f in all_paired if not f["peak_table"]]
    sw_files = [f for f in continuous if f["classification"] == "swapped"]
    l5_files = [f for f in continuous if f["layout"]]
    tp_files = [f for f in continuous if f["software"] == "TOPAS"]
    ot_files = [f for f in continuous if f["software"] == "other"]
    ms_files = [f for f in continuous if f["software"] == "missing"]

    def paper_stats(sub):
        by_p = defaultdict(list)
        for f in sub:
            by_p[f["paper"]].append(f["classification"] == "swapped")
        return sum(map(any, by_p.values())), len(by_p)

    def paper_bootstrap(sub):
        """Percent of files called swapped, resampling whole paper groups (4,000 draws, seed 1)."""
        by_p = defaultdict(list)
        for f in sub:
            by_p[f["paper"]].append(f["classification"] == "swapped")
        a = np.array([(sum(v), len(v)) for v in by_p.values()], float)
        total = a[np.random.default_rng(1).integers(0, len(a), (4000, len(a)))].sum(1)
        return [round(float(v), 2) for v in np.quantile(100 * total[:, 0] / total[:, 1], [0.025, 0.975])]

    tp_p_sw, tp_p_n = paper_stats(tp_files)
    ot_p_sw, ot_p_n = paper_stats(ot_files)
    all_p_sw, all_p_n = paper_stats(continuous)
    grp_counts = sorted(Counter(f["swapped_group"] for f in sw_files if f["swapped_group"]).values(), reverse=True)
    def weights(sub):
        return Counter("".join(sorted(f["weight_match"])) or "none" for f in sub)

    out["column evidence"] = evidence
    out["cod_corpus"] = dict(
        paired_files=len(all_paired),
        peak_tables=sorted(f["cod"] for f in all_paired if f["peak_table"]),
        continuous_1317=rate(len(sw_files), len(continuous)),
        continuous_1317_paper_bootstrap95=paper_bootstrap(continuous),
        classifications=Counter(f["classification"] for f in continuous),
        outside_classifications=Counter(f["classification"] for f in continuous if not f["in_crystaldb"]),
        weight_match={k: weights([f for f in continuous if f["classification"] == k])
                      for k in ("right", "swapped", "undecided")},
        weight_match_both_columns=Counter(f["classification"] for f in continuous if f["weight_both"]),
        in_crystaldb=rate(
            sum(f["classification"] == "swapped" for f in continuous if f["in_crystaldb"]),
            sum(f["in_crystaldb"] for f in continuous),
        ),
        outside_crystaldb=rate(
            sum(f["classification"] == "swapped" for f in continuous if not f["in_crystaldb"]),
            sum(not f["in_crystaldb"] for f in continuous),
        ),
        papers=rate(all_p_sw, all_p_n),
        swapped_author_groups=len(grp_counts),
        swapped_files_by_group=grp_counts,
        layout5=dict(
            files=len(l5_files),
            classifications=Counter(f["classification"] for f in l5_files),
            undecided_weight_match=weights([f for f in l5_files if f["classification"] == "undecided"]),
        ),
        software_files=dict(
            TOPAS=rate(sum(f["classification"] == "swapped" for f in tp_files), len(tp_files)),
            other=rate(sum(f["classification"] == "swapped" for f in ot_files), len(ot_files)),
            missing=rate(sum(f["classification"] == "swapped" for f in ms_files), len(ms_files)),
            other_undecided=sum(f["classification"] == "undecided" for f in ot_files),
            fisher_p=float(
                f"{fisher_exact([[sum(f['classification'] == 'swapped' for f in tp_files), sum(f['classification'] != 'swapped' for f in tp_files)], [sum(f['classification'] == 'swapped' for f in ot_files), sum(f['classification'] != 'swapped' for f in ot_files)]])[1]:.4e}"
            ),
        ),
        software_papers=dict(
            TOPAS=rate(tp_p_sw, tp_p_n),
            other=rate(ot_p_sw, ot_p_n),
            fisher_p=float(
                f"{fisher_exact([[tp_p_sw, tp_p_n - tp_p_sw], [ot_p_sw, ot_p_n - ot_p_sw]])[1]:.4e}"
            ),
        ),
    )
    for src in ("COD", "RRUFF", "POWBASE", "DARA"):
        q = [r for r in rows if r["source"] == src]
        n = len(q)
        if src in ("POWBASE", "DARA"):
            out[src] = rate(
                sum(r["noise"] == "no noise" or "1" in [r["clip"], r["floor"], r["q_axis"]] for r in q), n
            )
            continue
        judged = [r for r in q if r["scale"] in ("consistent", "wrong")]
        flags = [r for r in judged if r["scale"] == "wrong"]
        smooth = [r for r in q if r["noise"] == "no noise"]
        nn = sum(r["noise"] != "not judgeable" for r in q)
        # The two RRUFF axis flags have a reference cell that differs from the cell in the sample header.
        # They do not establish a wavelength error. Its two smooth profiles are unresolved.
        result = dict(
            axis_flags=len(flags),
            axis_mismatch=rate(sum(r["axis_review"] == "structure fits another wavelength" for r in flags), len(judged)),
            clipped=rate(sum(int(r["clip"]) for r in q), n),
            noise_flags=len(smooth),
            noise_judged=nn,
        )
        out[src] = result
        if src == "RRUFF":
            result["copies"] = rate(n - len({r["group"] for r in q}), n)
            continue
        result["wrong_ids"] = sorted(r["cod"] for r in flags)
        result["realbind_agreement"] = sum(r["scale"] == "consistent" and r["realbind"] == "1" for r in q)
        result["realbind_contradiction"] = sum(r["realbind"] == "1" for r in flags)
        classifications = Counter()
        swapped = {}
        for r in smooth:
            v = outcomes[r["cod"]]
            classification = (
                "peak_table"
                if "peak_table" in v and "swapped" not in v and "right" not in v
                else "swapped"
                if "swapped" in v
                else "right"
                if "right" in v
                else "undecided"
                if v
                else "missing"
            )
            classifications[classification] += 1
            if classification == "swapped":
                # Join on the intensity array, so that every matching record is found.
                swapped[r["cod"]] = r["group"], {i for i, (group, _) in cnrs.items() if group == r["group"]}
                if swapped[r["cod"]][1] != set(r["cnrs"].split()):
                    raise ValueError(f"incomplete CNRS links for COD {r['cod']}")
        if {c: v for c, (_, v) in swapped.items()} != {r["cod"]: set(r["cnrs"].split()) for r in read("swapped")}:
            raise ValueError("swapped.csv differs from the column calls")
        linked = set().union(*(v for _, v in swapped.values()))
        result["swapped_distinct_profiles"] = len({group for group, _ in swapped.values()})
        result["CNRS_distinct_profiles"] = len({cnrs[i][1] for i in linked})
        result["CNRS_pairs"] = sum(len(v) for _, v in swapped.values())
        result["outcomes"] = classifications
        result["swapped_columns"] = rate(classifications["swapped"], nn)
        result["CNRS"] = rate(len(linked), archive_counts["CNRS"][1])
        sets = defaultdict(list)
        for r in read("benchmarks"):
            sets[r["set"]].append(r["cnrs"] in linked)
        result["overlap"] = {k: rate(sum(v), len(v)) for k, v in sets.items()}
    return out


def affine_pairs():
    """Pairs of distinct profiles whose intensities agree after a scale and an offset."""
    seen, pairs = {}, list(read("affine_pairs"))
    names = {r[k] for r in pairs for k in ("record", "partner")}
    for r in read("archive"):
        if r["record"] in names:
            seen[r["record"]] = r["xy"]
    if any(seen[r["record"]] == seen[r["partner"]] for r in pairs):
        raise ValueError("affine pair is an exact copy")
    ratios = [float(r["intensity_range_ratio"]) for r in pairs]
    return dict(n=len(pairs), ratio_minus_one=[round(min(ratios) - 1, 9), round(max(ratios) - 1, 9)],
                max_residual=max(float(r["residual_in_noise_units"]) for r in pairs))


def noise(y):
    """Point-to-point scatter relative to the intensity range, from fourth differences in the lower half."""
    d = np.convolve(y, [1, -4, 6, -4, 1], "valid")
    low = y[2:-2] <= np.quantile(y[2:-2], 0.5)
    return float(np.median(abs(d[low])) / (0.6745 * 70**0.5) / np.ptp(y))


def counting_ratio(y):
    """Fourth-difference variance of the scatter divided by the intensity, near 1 for counting noise on a slowly varying signal."""
    d, m = np.convolve(y, [1, -4, 6, -4, 1], "valid") / 70**0.5, y[2:-2]
    k = (m <= np.median(m)) & (m > 0)
    return float(np.median(d[k] ** 2) / 0.455 / np.median(m[k]))


def example():
    """Repeat both votes, the scatter and the weight misfit of COD 1575052 from its bundled profile."""
    row = next(r for r in read("columns") if r["cod"] == "1575052")
    points = list(read("cod_1575052_columns"))
    o, c, w = (np.array([float(r[k]) for r in points]) for k in ("stored_observed", "stored_calculated", "weight"))
    whole = [float(np.mean(v[v != 0] == np.round(v[v != 0]))) for v in (o, c)]
    ratio = [counting_ratio(v) for v in (o, c)]
    votes = {
        "integers": "swapped" if whole[1] > 0.99 and whole[0] < 0.5 else "",
        "poisson": "swapped" if 0.1 < ratio[1] < 5 and ratio[0] < 0.02 * ratio[1] else "",
    }
    if votes != {k: row[k] for k in votes}:
        raise ValueError(f"COD 1575052 votes: {votes}")
    for name, v in (("observed", o), ("calculated", c)):
        k = (w > 0) & (o > 0) & (c > 0)
        fits = [w[k] * v[k] ** p for p in (1, 0.5)]
        misfit = min(float(np.median(abs(f / np.median(f) - 1))) for f in fits)
        for got, column in ((noise(v), "roughness_"), (misfit, "weight_misfit_")):
            if abs(got - float(row[column + name])) > 0.001 * got + 6e-6 * (column != "roughness_"):
                raise ValueError(f"COD 1575052 {column}{name}: computed {got}, table {row[column + name]}")
    # A column counts as smooth only if its relative scatter is below 5e-5.
    if any(r["smooth_" + k] == "1" and float(r["roughness_" + k]) >= 5e-5 for r in read("columns") for k in ("observed", "calculated")):
        raise ValueError("smooth column with large scatter")


def small():
    checks = defaultdict(list)
    lines = []
    for r in read("small"):
        if r["order"] != "no numeric wavelength":
            lines.append(r["order"].startswith("reversed"))
        checks[r["collection"]].append(
            r["grid"] == "q"
            or r["noise"] == "no noise"
            or any(int(r[k]) for k in ("clip", "floor", "copy"))
        )
    return dict(
        collections={k: rate(sum(v), len(v)) for k, v in checks.items()},
        pairs=rate(sum(lines), len(lines)),
        patterns=sum(map(len, checks.values())),
    )


def paired(a, b):
    lost, won = int(((a == 1) & (b == 0)).sum()), int(((a == 0) & (b == 1)).sum())
    n = lost + won
    p = min(1.0, 2 * sum(comb(n, i) for i in range(min(lost, won) + 1)) / 2**n)
    return dict(
        n=len(a),
        ref=round(float(a.mean() * 100), 2),
        alt=round(float(b.mean() * 100), 2),
        diff=round(float((b - a).mean() * 100), 2),
        lost=lost,
        won=won,
        p=p,
    )


def clustered(a, b, inv, rng):
    N = np.bincount(inv)
    s = paired(a, b)
    w = rng.integers(0, len(N), (4000, len(N)))
    delta = np.bincount(inv, b - a)
    bs = 100 * (delta[w].sum(1) / N[w].sum(1))
    s.update(clusters=len(N), ci=[round(float(v), 2) for v in np.quantile(bs, [0.025, 0.975])])
    return s


def planted():
    rows = list(read("planted"))
    rng = np.random.default_rng(0)
    out = {}
    for key in list(rows[0])[3:]:
        q = [r for r in rows if r[key]]
        clusters, inv = np.unique([int(r["cluster"]) for r in q], return_inverse=True)
        out[key] = {}
        for bit, label in ((1, "crystal_system"), (2, "space_group")):

            def correct(k):
                return np.array([bool(int(r[k]) & bit) for r in q], float)

            a, b = correct("correct"), correct(key)
            out[key][label] = clustered(a, b, inv, rng)
        if key == "opxrd_10keV_label":
            out[key]["majority_system"] = rate(max(Counter(r["system_group"] for r in q).values()), len(q))
    return out


def natural():
    rows = list(read("natural"))
    first = {}
    for i, r in enumerate(rows):
        first.setdefault(r["xy"], i)
    out = {"extra": len(rows) - len(first), "reversed": sum(int(r["reversed_pair"]) for r in rows)}
    rng = np.random.default_rng(0)
    out["conflicts"] = sum(int(r["conflict"]) for r in rows)
    for k in ("cs", "sg"):
        a, b = (np.array([int(r[k + s]) for r in rows]) for s in ("_fix", "_ship"))
        out[k] = clustered(a, b, [int(r["cluster"]) for r in rows], rng)
        distinct = a[list(first.values())].mean()
        out[k]["dedup"] = round(float(100 * distinct), 2)
        out[k]["dedup_change"] = round(float(100 * (distinct - a.mean())), 4)
    return out


def calibration():
    rows = list(read("scale"))
    ok = [r for r in rows if r["stored"] == "consistent"]
    wrong = sum(r["stored"] == "wrong" for r in rows)
    misses = sum(r[k] != "wrong" for r in ok for k in ("lbnl", "inverse"))
    return dict(
        n=len(rows),
        unclear=len(rows) - wrong - len(ok),
        false_positive=rate(wrong, len(ok) + wrong),
        miss=rate(misses, 2 * len(ok)),
    )


def informed():
    rows = list(read("informed"))
    models = {}
    for name in rows[0]:
        if name.endswith("_correct"):
            model = name.removesuffix("_correct")
            a, b = (np.array([int(r[model + k]) for r in rows]) for k in ("_correct", "_lbnl_10keV"))
            models[model] = paired(a, b)
    return models


def heldout():
    """Error rates by deposited label, leaving out files that the column test itself calls swapped."""
    tests = defaultdict(lambda: defaultdict(list))
    for r in read("calibration"):
        if r["swapped_file"] == "0":
            tests[r["test"]]["miss" if int(r["truth"]) else "false_positive"].append(int(r["error"]))
    return {test: {k: rate(sum(v), len(v)) for k, v in groups.items()} for test, groups in tests.items()}


def compute():
    counts, cnrs = archive()
    crystal = survey(counts, cnrs)
    standalone = small()
    return dict(
        opxrd=counts,
        affine=affine_pairs(),
        crystal=crystal,
        small=standalone,
        structureless_entries=standalone["patterns"] + crystal["POWBASE"]["n"] + crystal["DARA"]["n"],
        scale=calibration(),
        heldout=heldout(),
        planted=planted(),
        natural=natural(),
        informed=informed(),
    )


def compare(actual, expected, path=""):
    if isinstance(expected, dict) and isinstance(actual, dict) and actual.keys() == expected.keys():
        for k in expected:
            compare(actual[k], expected[k], path + "/" + k)
    elif actual != expected:
        raise ValueError(f"{path}: computed {actual}, expected {expected}")


if __name__ == "__main__":
    import sys

    result = compute()
    example()
    if sys.argv[1:] == ["--write"]:
        (HERE / "results.json").write_text(json.dumps(result, indent=1, allow_nan=False) + "\n")
    elif sys.argv[1:]:
        sys.exit("Usage: python3 -B repro/01_survey/verify.py [--write]")
    else:
        compare(result, json.loads((HERE / "results.json").read_text()))
    a = result["opxrd"]
    c = result["crystal"]["COD"]["swapped_columns"]
    cc = result["crystal"]["cod_corpus"]
    p = result["planted"]["opxrd_10keV_label"]["crystal_system"]
    print(
        f"PASS 01 survey: {a['axis']['count']}/{a['axis']['n']} affected, {a['exact']} exact copies, {a['rescaled']} affine pairs, "
        f"{c['count']}/{c['n']} CrystalDB COD columns ({cc['continuous_1317']['count']}/{cc['continuous_1317']['n']} all COD, "
        f"TOPAS papers {cc['software_papers']['TOPAS']['count']}/{cc['software_papers']['TOPAS']['n']} vs "
        f"0/{cc['software_papers']['other']['n']}, p={cc['software_papers']['fisher_p']:.2e}), "
        f"95% CI {c['ci95']}%, planted change {p['diff']} points {p['ci']}"
    )
    print("Detector calls, structure fits, column votes and model predictions are stored inputs (SOURCES.md).")
