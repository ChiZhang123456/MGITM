"""Compare the complete native Julia 3DALL state against the matching original four-rank run."""
import argparse
import hashlib
from datetime import datetime
from pathlib import Path

import numpy as np

from compare_column import FIELDS, UNITS, ROOT, tolerances, write_rows

GLOBAL_FIELDS = FIELDS[:41] + ["sza_deg", "local_time_h", "NO_emission"]
GLOBAL_UNITS = UNITS[:41] + ["deg", "h", "photons/cm^3"]


def read_global(path):
    with path.open("rb") as f:
        def line():
            return f.readline().decode("ascii").strip()
        if line() != "MarsGITM global 1":
            raise ValueError("Unknown global binary header")
        nx, ny, nz, nf, nt = map(int, line().split())
        digest = line()
        names, units = line().split(), line().split()
        if names != GLOBAL_FIELDS or units != GLOBAL_UNITS or len(names) != nf:
            raise ValueError("Unexpected 3DALL field order or units")
        utc = [datetime.fromisoformat(t.removesuffix("Z")) for t in line().split()]
        steps = np.fromstring(line(), sep="\t")
        values = np.fromfile(f, "<f8").reshape(nt, nf, nz, ny, nx).transpose(0, 2, 3, 4, 1)
    if len(utc) != nt or not np.isfinite(steps).all() or not (steps > 0).all():
        raise ValueError("Invalid timestamps or steps")
    return values, utc, steps, digest


def global_tolerances(unit):
    additional = {"deg": (1e-10, 0), "h": (1e-11, 0), "photons/cm^3": (1e-12, 1e-4)}
    return additional[unit] if unit in additional else tolerances(unit)


def compare(base, state, utc, steps, digest, reference, out):
    a = base["state"]
    if a.shape != state.shape or a.shape[1:] != (120, 8, 16, 44):
        raise ValueError(f"Incompatible grid: {a.shape}, {state.shape}")
    if not (np.isfinite(state).all() and np.isfinite(a).all()):
        raise ValueError("Nonfinite state in native or original output")
    if digest != hashlib.sha256((reference/"UAM.in").read_bytes()).hexdigest():
        raise ValueError("Native and Fortran runs used different UAM input bytes")
    stamps = np.asarray([d.isoformat()+"Z" for d in utc])
    np.testing.assert_array_equal(stamps, base["utc"])
    # The archived original logs every step with its dt rounded to 0.0001 s.
    logrows = [s.split() for s in (reference/"log00000002.dat").read_text().splitlines()
               if s.split() and s.split()[0].isdigit()]
    reference_steps = np.array([float(row[8]) for row in logrows if int(row[0]) > 1])
    if steps.shape != reference_steps.shape:
        raise ValueError(f"Different step counts: {len(steps)} vs {len(reference_steps)}")
    exact_steps = np.genfromtxt(ROOT/"validation/global_grid/timesteps.tsv", delimiter="\t",
                                names=True)["dt_s"]
    np.testing.assert_allclose(exact_steps, reference_steps, rtol=0, atol=5.1e-5)
    out.mkdir(parents=True, exist_ok=True)
    write_rows(out/"timesteps.tsv", [
        dict(step=i, julia_dt_s=j, fortran_dt_s=f, fortran_dt_s_printed=p, difference_s=j-f)
        for i, (j,f,p) in enumerate(zip(steps, exact_steps, reference_steps, strict=True), 1)])
    np.testing.assert_allclose(state[0], a[0], rtol=3e-13, atol=0)
    metrics = []
    for field, (name, unit) in enumerate(zip(GLOBAL_FIELDS, GLOBAL_UNITS, strict=True)):
        x = a[..., field]
        delta = np.abs(state[..., field] - x)
        atol, rtol = global_tolerances(unit)
        bad = delta > (atol + rtol * np.abs(x))
        t,k,j,i = np.unravel_index(delta.argmax(), delta.shape)
        nz = x != 0
        rel = delta[nz] / np.abs(x[nz])
        metrics.append(dict(field=name, unit=unit, max_abs=delta[t,k,j,i], rms=np.sqrt(np.mean(delta**2)),
                            max_pointwise_rel_nonzero=rel.max() if rel.size else 0., utc=stamps[t],
                            alt_km=a[t,k,j,i,2]/1000, lat_deg_n=np.rad2deg(a[t,k,j,i,1]),
                            lon_deg_e=np.rad2deg(a[t,k,j,i,0]), atol=atol, rtol=rtol,
                            failed_points=int(bad.sum()), passed=bool(not bad.any())))
    write_rows(out/"fields.tsv", metrics)
    np.savez_compressed(out/"state_julia.npz", state=state, utc=stamps, elapsed_s=base["elapsed_s"],
                        field_ids=GLOBAL_FIELDS, units=GLOBAL_UNITS, uam_sha256=digest, steps_s=steps)
    failed = [r["field"] for r in metrics if not r["passed"]]
    print(f"{len(steps)} shared steps, {len(utc)} UTC frames, {state.size:,} values; "
          f"{len(metrics)-len(failed)}/{len(metrics)} fields within tolerance. "
          f"Max |dt - Fortran dt| = {max(abs(steps-exact_steps)):.3g} s")
    if failed:
        raise ValueError(f"Outside reference regression envelope: {failed}; see {out/'fields.tsv'}")
    np.testing.assert_allclose(steps, exact_steps, rtol=0, atol=1e-8)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--native", type=Path, default=ROOT/"runs/global/julia.bin")
    p.add_argument("--reference", type=Path, default=ROOT/"reference/global")
    p.add_argument("--out", type=Path, default=ROOT/"validation/global_results")
    args = p.parse_args()
    with np.load(args.reference/"state.npz", allow_pickle=False) as base:
        compare(base, *read_global(args.native), args.reference, args.out)
