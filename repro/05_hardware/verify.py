"""Recompute the sampled tilt maxima, Table 3 and the polymer scan of article 05. Optional refits from the publishers' files."""

import argparse
import csv
import json
import math
import os
import sys
from pathlib import Path

sys.dont_write_bytecode = True
for key in ("OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "1"
HERE = Path(__file__).resolve().parent


def compare(a, b, key="", tol=2e-11):
    if isinstance(b, dict) and isinstance(a, dict) and a.keys() == b.keys():
        for k in b:
            compare(a[k], b[k], key + "/" + k, tol)
    elif isinstance(b, list) and isinstance(a, list) and len(a) == len(b):
        for i, (v, w) in enumerate(zip(a, b)):
            compare(v, w, key + "/" + str(i), tol)
    elif (
        isinstance(b, (int, float))
        and isinstance(a, (int, float))
        and math.isclose(a, b, abs_tol=tol, rel_tol=0)
    ):
        return
    elif a != b:
        raise ValueError(f"{key}: computed {a}, expected {b}")


def joint_fits(fits):
    """Compare joint_fits.csv with the fits also kept in joint.json and fits.json, and its two even-part columns."""
    with (HERE / "joint_fits.csv").open() as f:
        rows = list(csv.DictReader(f))
    columns = dict(overall="all", zero="p0", minus90="pm90", even="even", even_removed="even_removed")
    even = fits["zhang"]["measured"]["even"]
    for r in rows:
        if abs(1 - (float(r["even"]) / even) ** 2 - float(r["even_removed"])) > 3e-5:
            raise ValueError(f"even part columns disagree: {r}")
    step = " + gain 0.02 + angles, RMS below 2 deg + step 4 nm and gap 10 nm"
    known = {}
    for group, models in json.loads((HERE / "joint.json").read_text()).items():
        for name, q in models.items():
            tensor = "published, scaled within " + ("0.40 (metallic) and 0.10" if name.startswith("wide_") else "0.10")
            plate = "plate 10/3 deg" if group == "above" else "plate 3.6/1 deg"
            switched = "polarizer" if name.endswith("pol") else "wave plate"
            known[tensor, plate + step, "fixed" if group == "above" else group, switched] = q
    free = fits["archived_only"]["joint_order_and_agnw"]["joint_s20c_in_spec"]["free_remount_cv_full_data_seeded"]
    known["published, scaled within 0.10", "plate 3.6/1 deg" + step, "free per assembly", "polarizer"] = free
    for key, q in known.items():
        (r,) = [r for r in rows if r["first_nm"] == "70" and key == (r["tensor"], r["effects"], r["entrance_flake"], r["switched"])]
        for column, k in columns.items():
            if abs(float(r[column]) - q[k]) > 5e-6:  # the copies were rounded separately
                raise ValueError(f"joint_fits.csv {key} {column}")
    if len(rows) != 140:
        raise ValueError("joint_fits.csv")
    print(f"PASS joint_fits.csv: 140 rows, {len(known)} also in joint.json or fits.json, even-part columns consistent")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--refit", action="store_true", help="run the Zhang fits after --extract")
    parser.add_argument("--mof", type=Path, help="Chu Source Data zip")
    parser.add_argument("--write", action="store_true", help="rewrite results.json")
    args = parser.parse_args()
    import check_optics
    import predict
    import second_tensor_and_pedot
    import tilt_bound

    fits = json.loads((HERE / "fits.json").read_text())
    result = json.loads((HERE / "results.json").read_text())
    for key in (
        "airy_max",
        "normal_vs_scattering_max",
        "energy_max",
        "reciprocity",
        "normal_even_part",
        "c2z_k_vs_minus_k",
        "centred_cone_even_part",
    ):
        if not check_optics.out[key] < 2e-15:
            raise ValueError(key)
    if not check_optics.out["fault_wrong_twist_sense"] > 1:
        raise ValueError("twist fault missed")
    z = fits["zhang"]
    generated = predict.predict(z["inputs"])
    st_pedot = second_tensor_and_pedot.summary()
    computed = dict(
        tilt=tilt_bound.out,
        prediction=generated,
        summary=predict.summaries(fits),
        second_tensor_and_pedot=st_pedot,
    )
    if args.write:
        (HERE / "results.json").write_text(json.dumps(computed, indent=1, allow_nan=False) + "\n")
    else:
        compare(computed, result)
    st600 = st_pedot["second_tensor"]["orders"]["70_230"]["anchors"]["600"]
    st650 = st_pedot["second_tensor"]["orders"]["70_230"]["anchors"]["650"]
    print(
        f"PASS 05 sampled tilt, cone, scattering cross-check, 8 quarter-turn predictions, |rho| with the second permittivity "
        f"({st600['abs_rho']:.4f}/{st650['abs_rho']:.4f}, {st600['floor_over_rho']:.2f}x/{st650['floor_over_rho']:.2f}x gap), "
        f"and CC BY PEDOT twist scan (even/odd {st_pedot['pedot_ccby']['extinction']['even_over_odd']:.4f})"
    )
    if args.refit:
        if not (HERE.parents[1] / "external/zhang/mo_s20_spectra.csv").is_file():
            sys.exit("Run the restack --extract step first")
        import refit

        actual = refit.rebuild()
        compare(actual, z, "Zhang", 2e-6)
        compare(predict.predict(actual["inputs"]), generated, "refitted predictions", 2e-6)
        print("PASS Zhang fits, angular controls, held-out predictions and scatter draws")
    else:
        print(
            "STORED ONLY fits.json /zhang: measured S20 summaries, marker fits, Supplementary Table S7, its controls and the fitted inputs of Table 3. Use --refit after --extract."
        )
    if args.mof:
        import twist

        compare(twist.scan(args.mof), fits["chu"], "Chu", 1e-9)
        print(
            "PASS Chu et al.: even/odd ratio, rotation spread, shared origin and ranges over six wavelengths, with swapped labels"
        )
    else:
        print(
            "STORED ONLY fits.json /chu: even/odd ratio, spread, floor, shared fit and ranges over six wavelengths. Use --mof ZIP."
        )
    joint_fits(fits)
    print("STORED ONLY, no program in the release: joint fits, flake-order fits, photograph angles and nanowire numbers.")


if __name__ == "__main__":
    main()
