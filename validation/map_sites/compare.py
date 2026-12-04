"""Compare every final grid field and the five-frame trajectories of six original columns."""
import argparse
import csv
import json
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "validation"))
from compare_column import FIELDS, UNITS, tolerances, write_rows
from compare_native import read_native


def field_rows(original, native, location):
    if original.shape != native.shape:
        raise ValueError("Original and native fields have different shapes")
    for name, fields in (("Fortran", original), ("Julia", native)):
        if not np.isfinite(fields).all():
            raise ValueError(f"Nonfinite {name} field in map comparison")
    rows = []
    for k, (field, unit) in enumerate(zip(FIELDS, UNITS, strict=True)):
        atol, rtol = tolerances(unit)
        a = original[..., k]
        diff = np.abs(native[..., k] - a)
        limit = atol + rtol*np.abs(a)
        exceed = diff > limit
        worst = np.unravel_index(diff.argmax(), diff.shape)
        nz = a != 0
        rel = float(np.max(diff[nz]/np.abs(a[nz]))) if nz.any() else 0.
        rows.append(dict(field=field, unit=unit, atol=atol, rtol=rtol, max_abs=diff.max(),
                         max_rel_nonzero=rel, rms=np.sqrt(np.mean(diff**2)),
                         failed_points=int(exceed.sum()), passed=not exceed.any(),
                         **location(worst)))
    return rows


def table(path):
    sites = {}
    with path.open(encoding="utf-8") as stream:
        for i, row in enumerate(csv.DictReader(stream, delimiter="\t"), start=2):
            lat, lon, sza, production = (float(row[k]) for k in
                ("lat_deg_n", "lon_deg_e", "sza_deg", "hot_o_100_250_m2_s"))
            if not np.isfinite((lat, lon, sza, production)).all():
                raise ValueError(f"Nonfinite coordinate, SZA or hot O production in {path} line {i}")
            if (lat, lon) in sites:
                raise ValueError(f"Duplicate map site in {path} line {i}")
            sites[lat, lon] = row
    return sites


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--archive", type=Path, default=ROOT / "runs/map_original/original.npz")
    p.add_argument("--native", type=Path, default=ROOT / "runs/windows/map_fields.bin")
    p.add_argument("--out", type=Path, default=ROOT / "validation/native_results")
    args = p.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    with np.load(args.archive, allow_pickle=False) as archive:
        original = archive["final"]
        lon, lat = archive["lon_deg"], archive["lat_deg"]
        sample, indices = archive["sample_states"], archive["sample_indices"]
        utc, times = archive["sample_utc"], archive["sample_elapsed_s"]
    native = np.fromfile(args.native, dtype="<f8").reshape(len(lat),len(lon),52,120).transpose(0,1,3,2)
    if not np.array_equal(original[...,:3], native[...,:3]):
        if np.max(np.abs(original[...,:3]-native[...,:3])) > 1e-12:
            raise ValueError("Map coordinates/altitudes do not agree")
    def map_location(index):
        j,i,h = index
        return dict(lon_deg_e=lon[i], lat_deg_n=lat[j], max_abs_alt_km=original[j,i,h,2]/1000.)
    map_rows = field_rows(original, native, map_location)
    write_rows(args.out / "map_fields.tsv", map_rows)
    trajectory_rows = []
    for site, (j,i) in enumerate(indices):
        b, elapsed, stamp, _ = read_native(args.archive.parent / f"sample_{j}_{i}.tsv")
        np.testing.assert_array_equal(utc[site], stamp)
        np.testing.assert_array_equal(times[site], elapsed)
        np.testing.assert_allclose(b[0], sample[site,0], rtol=3e-13, atol=0)
        def trajectory_location(index):
            t,h = index
            return dict(lon_deg_e=lon[i], lat_deg_n=lat[j],
                        max_abs_elapsed_s=times[site,t], max_abs_alt_km=sample[site,t,h,2]/1000.)
        trajectory_rows.extend(field_rows(sample[site], b, trajectory_location))
    write_rows(args.out / "map_sample_fields.tsv", trajectory_rows)
    originals = table(args.out / "map_fortran.tsv")
    natives = table(args.out / "map.tsv")
    if originals.keys() != natives.keys() or len(originals) != original.shape[0]*original.shape[1]:
        raise ValueError("Original/native map sites differ")
    hot_o = []
    for site, a in originals.items():
        b = natives[site]
        if (a["utc"], a["steps"]) != (b["utc"], b["steps"]):
            raise ValueError(f"Final UTC or step count at {site} differs")
        ref = float(a["hot_o_100_250_m2_s"])
        val = float(b["hot_o_100_250_m2_s"])
        hot_o.append(dict(lon_deg_e=site[1], lat_deg_n=site[0],
                          fortran_m2_s=ref, julia_m2_s=val, relative_difference=(val-ref)/ref,
                          sza_delta_deg=float(b["sza_deg"])-float(a["sza_deg"])))
    write_rows(args.out / "map_hot_oxygen.tsv", hot_o)
    worst_hot_o = max(hot_o, key=lambda v: abs(v["relative_difference"]))
    summary = dict(columns=len(originals), levels=120, fields=52, final_points=native.size,
                   final_field_failures=[r["field"] for r in map_rows if not r["passed"]],
                   final_failed_points=sum(r["failed_points"] for r in map_rows),
                   sample_columns=len(sample), sample_frames=5,
                   sample_field_site_failures=[(r["field"], r["lon_deg_e"], r["lat_deg_n"])
                                               for r in trajectory_rows if not r["passed"]],
                   sample_failed_points=sum(r["failed_points"] for r in trajectory_rows),
                   hot_oxygen_worst_site=worst_hot_o,
                   hot_oxygen_max_abs_rel=abs(worst_hot_o["relative_difference"]))
    (args.out / "map_comparison.json").write_text(json.dumps(summary, indent=2)+"\n")
    print(json.dumps(summary, indent=2))
    if summary["final_failed_points"] or summary["sample_failed_points"] or summary["hot_oxygen_max_abs_rel"]>1e-4:
        raise ValueError("One or more comparisons exceed the benchmark tolerances")


if __name__ == "__main__":
    main()
