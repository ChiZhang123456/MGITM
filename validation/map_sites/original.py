"""Run 128 pristine single-column Fortran models on the global grid and collect their output."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import re
import subprocess
import sys
import tempfile
import time

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "reference"))
from pack import load_frame, read_timestamp
from run import create_run
sys.path.insert(0, str(ROOT / "validation"))
from compare_column import production, write_rows


# Zero-based (latitude, longitude) indices, covering low and high latitudes, day and night.
SAMPLE = [(4, 2), (4, 10), (7, 2), (0, 10), (3, 6), (1, 14)]


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("model", type=Path, help="Pristine 1x1x120 Linux Fortran build")
    p.add_argument("--scratch", type=Path, default=Path("/tmp"))
    p.add_argument("--out", type=Path, default=ROOT / "runs/map_original")
    p.add_argument("--workers", type=int, default=6)
    args = p.parse_args()
    started = time.monotonic()
    model = args.model.resolve()
    scratch = Path(tempfile.mkdtemp(prefix="original_map_", dir=args.scratch))
    args.out.mkdir(exist_ok=True, parents=True)
    with np.load(ROOT / "reference/global/state.npz") as global_run:
        start = global_run["state"][0, 0]
        lon = np.rad2deg(start[0, :, 0]).round(10)
        lat = np.rad2deg(start[:, 0, 1]).round(10)
    shape = (len(lat), len(lon), 120, 52)
    final = np.empty(shape)
    samples = np.empty((len(SAMPLE), 5, 120, 52))
    utc = np.empty((len(SAMPLE), 5), dtype="U27")
    elapsed = np.empty((len(SAMPLE), 5))
    steps = np.empty((len(lat), len(lon)), dtype=int)
    binary = model / "src/GITM.exe"
    template = (ROOT / "data/cases/column.in").read_text()
    def run_site(j_i):
        j, i = j_i
        site = scratch / f"lat{j:02d}_lon{i:02d}"
        create_run(model, site, "1d")
        config = site / "UAM.in"
        if config.read_text() != template:
            raise ValueError("Fortran executable's distribution does not match the benchmark UAM")
        grid = f"#GRID\n1\n1\n{lat[j]}\n{lat[j]}\n{lon[i]}\n{lon[i]}\n\n"
        config.write_text(re.sub(r"(?ms)^#GRID\n.*?\n\s*\n", grid, template, count=1))
        with (site / "stdout.log").open("w") as log:
            subprocess.run([binary], cwd=site, stdout=log, stderr=subprocess.STDOUT, check=True)
        headers = sorted((site / "UA/data").glob("*DALL*.header"))
        if len(headers) != 5:
            raise ValueError(f"Missing samples in {site}")
        times = [read_timestamp(path) for path in headers]
        seconds = [(t - times[0]).total_seconds() for t in times]
        if [int(x) for x in seconds] != [0, 30, 60, 90, 120] or seconds[-1] != 120:
            raise ValueError(f"Unexpected times at {site}: {seconds}")
        end = load_frame(headers[-1], True)[:, 0, 0]
        if not np.allclose(np.rad2deg(end[:, :2]), [lon[i], lat[j]], atol=1e-9, rtol=0):
            raise ValueError(f"Fortran output location differs from request at {site}")
        final[j, i] = end
        log = (site / "UA/data/log00000002.dat").read_text()
        steps[j, i] = len(re.findall(r"^\s*\d+\s+2017\s+11\s+21\b", log, flags=re.M))
        if steps[j, i] < 1:
            raise ValueError(f"Missing evolution steps for {site}")
        if (j, i) in SAMPLE:
            k = SAMPLE.index((j, i))
            samples[k] = np.stack([load_frame(h, True)[:, 0, 0] for h in headers])
            utc[k] = [t.isoformat() + "Z" for t in times]
            elapsed[k] = seconds
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        for index, _ in enumerate(pool.map(run_site, np.ndindex(shape[:2])), 1):
            if index % 16 == 0:
                print(f"{index}/128 original columns", flush=True)
    with np.load(ROOT / "reference/column/state.npz") as archive:
        fields = archive["variables"]
    np.savez_compressed(args.out / "original.npz", final=final, lon_deg=lon, lat_deg=lat,
                        variables=fields, sample_indices=SAMPLE, sample_states=samples,
                        sample_elapsed_s=elapsed, sample_utc=utc, steps=steps)
    z = final[0, 0, :, 2]
    edges = np.r_[1.5*z[0] - 0.5*z[1], .5*(z[1:] + z[:-1]), 1.5*z[-1] - .5*z[-2]]
    widths = np.maximum(0, np.minimum(edges[1:], 250000.) - np.maximum(edges[:-1], 100000.))
    np.testing.assert_allclose(widths.sum(), 150000., rtol=0, atol=1e-8)
    q = production(final) @ widths
    records = [dict(utc=utc[0, -1], lon_deg_e=lon[i], lat_deg_n=lat[j],
                    sza_deg=np.rad2deg(final[j, i, 0, -1]), hot_o_100_250_m2_s=q[j, i],
                    steps=steps[j, i]) for j, i in np.ndindex(shape[:2])]
    write_rows(ROOT / "validation/native_results/map_fortran.tsv", records)
    record = dict(model_commit=subprocess.check_output(
        ["git", "-C", model, "rev-parse", "HEAD"], text=True).strip(),
        git_tracked_changes=subprocess.check_output(
            ["git", "-C", model, "status", "--short", "--untracked-files=no"], text=True).strip(),
        binary_sha256=hashlib.sha256(binary.read_bytes()).hexdigest(), columns=len(lon)*len(lat),
        workers=args.workers, wall_seconds=round(time.monotonic()-started, 3),
        utc_final=utc[0, -1].item(), scratch=str(scratch))
    (args.out / "original_run.json").write_text(json.dumps(record, indent=2) + "\n")
    print(json.dumps(record))


if __name__ == "__main__":
    main()
