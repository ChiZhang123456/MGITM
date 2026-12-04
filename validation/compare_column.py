"""Compare the five same-input single-column snapshots, retaining every defined field."""
import argparse
import csv
import hashlib
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "reference"))
from pack import load_frame, read_timestamp

NEUTRAL = ["CO2", "CO", "O", "N2", "O2", "Ar", "He", "N(4S)", "H", "N(2D)", "NO", "C"]
IONS = ["O+", "O2+", "CO2+", "N2+", "NO+", "CO+", "C+", "e-"]
EUV = ["CO2_to_CO2+", "CO2_to_CO+_O", "CO2_to_CO+_O+", "CO2_to_C+_O2",
       "CO2_to_C+_O+_O", "CO2_to_O+_CO", "CO_to_C_O+", "O2_to_O2+", "O_to_O+", "N2_to_N2+"]
FIELDS = ["lon", "lat", "alt", "rho", *NEUTRAL, "Tn", "u_east", "u_north", "u_up",
          *["w_" + n for n in NEUTRAL[:8]], *IONS, "Te", "Ti", "vi_east", "vi_north", "vi_up",
          *EUV, "sza"]
UNITS = ["rad", "rad", "m", "kg/m^3"] + ["m^-3"]*12 + ["K"] + ["m/s"]*11 + ["m^-3"]*8 + ["K"]*2 + ["m/s"]*3 + ["s^-1"]*10 + ["rad"]


def write_rows(path, rows):
    with path.open("w", newline="", encoding="utf8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def production(state):
    ne, o2p, te = (state[..., FIELDS.index(name)] for name in ("e-", "O2+", "Te"))
    if np.any(ne < 0) or np.any(o2p < 0) or np.any(te <= 0):
        raise ValueError("Invalid plasma state for hot O production")
    rate = np.where(te <= 1200, 1.95e-13 * (300/te)**0.70, 7.39e-14 * (1200/te)**0.56)
    return 2 * ne * o2p * rate


def q_summary(a, b, times):
    q_ref, q_jl = production(a), production(b)
    out = []
    for k, t in enumerate(times):
        z = a[k, :, 2]
        faces = (z[1:] + z[:-1]) / 2
        edges = np.r_[2*z[0]-faces[0], faces, 2*z[-1]-faces[-1]]
        widths = np.maximum(0, np.minimum(edges[1:], 250000) - np.maximum(edges[:-1], 100000))
        np.testing.assert_allclose(widths.sum(), 150000, rtol=0, atol=1e-8)
        valid = widths > 0
        x, y = q_ref[k, valid], q_jl[k, valid]
        col_ref, col_jl = q_ref[k] @ widths, q_jl[k] @ widths
        out.append(dict(elapsed_s=t, fortran_peak_m3_s=x.max(), julia_peak_m3_s=y.max(),
                        fortran_peak_km=z[valid][x.argmax()]/1000, julia_peak_km=z[valid][y.argmax()]/1000,
                        fortran_column_m2_s=col_ref, julia_column_m2_s=col_jl,
                        column_relative_difference=(col_jl-col_ref)/col_ref,
                        max_pointwise_relative_difference=np.max(np.abs((y-x)/x))))
    return out


def tolerances(unit):
    # A short-run regression envelope, with unit-specific limits near zero.
    return {"K": (0.01, 0), "m/s": (0.01, 0), "kg/m^3": (0, 1e-4),
            "m^-3": (0, 1e-4), "s^-1": (1e-15, 1e-4),
            "rad": (1e-12, 0), "m": (1e-9, 0)}[unit]


def compare(run, out, ref):
    digest = lambda p: hashlib.sha256(p.read_bytes()).hexdigest()
    if digest(ref/"UAM.in") != digest(run/"UAM.in"):
        raise ValueError("Reference and coupled run UAM.in files differ")
    base = np.load(ref/"state.npz", allow_pickle=False)
    a = base["state"][:, :, 0, 0, :]
    headers = sorted((run/"UA/data").glob("1DALL_*.header"))
    if len(headers) != a.shape[0]:
        raise ValueError("Incomplete output time series")
    b = np.stack([load_frame(h, True)[:, 0, 0, :] for h in headers])
    stamps = [read_timestamp(h) for h in headers]
    times = np.array([(t - stamps[0]).total_seconds() for t in stamps])
    if stamps[0].isoformat() + "Z" != base["utc"][0]:
        raise ValueError("Start timestamp differs from reference")
    utc = np.array([s.isoformat()+"Z" for s in stamps])
    compare_arrays(base, b, times, utc, out, digest(run/"UAM.in"))


def compare_arrays(base, b, times, utc, out, input_sha256):
    a = base["state"][:, :, 0, 0, :]
    np.testing.assert_array_equal(utc, base["utc"])
    np.testing.assert_array_equal(times, base["elapsed_s"])
    assert a.shape == b.shape == (5, 120, len(FIELDS))
    if not np.isfinite(b).all():
        raise ValueError("Nonfinite value in column trajectory")
    # Independent initialization interpolates and exponentiates the same raw tables.
    # Require roundoff agreement and retain exact zeros.
    np.testing.assert_allclose(b[0], a[0], rtol=3e-13, atol=0)
    np.testing.assert_array_equal(a[..., :3], b[..., :3])
    result = []
    source_layers = (a[0,:,2] >= 100000) & (a[0,:,2] <= 250000)
    for i, (name, unit) in enumerate(zip(FIELDS, UNITS, strict=True)):
        x, y = a[..., i], b[..., i]
        delta = np.abs(y - x)
        atol, rtol = tolerances(unit)
        at = np.unravel_index(delta.argmax(), delta.shape)
        nonzero = x != 0
        rel = np.max(delta[nonzero] / np.abs(x[nonzero])) if nonzero.any() else 0.
        sx, sd = x[:, source_layers], delta[:, source_layers]
        snz = sx != 0
        source_rel = np.max(sd[snz] / np.abs(sx[snz])) if snz.any() else 0.
        result.append(dict(field=name, unit=unit, max_abs=delta.max(), rms=np.sqrt(np.mean(delta**2)),
                           max_pointwise_rel_nonzero=rel, max_abs_time_s=times[at[0]],
                           max_abs_alt_km=a[at[0],at[1],2]/1000,
                           max_abs_100_250_km=sd.max(), max_pointwise_rel_nonzero_100_250_km=source_rel,
                           atol=atol, rtol=rtol, passed=bool(np.all(delta <= atol + rtol * np.abs(x)))))
    q = q_summary(a, b, times)
    out.mkdir(parents=True, exist_ok=True)
    write_rows(out/"fields.tsv", result)
    write_rows(out/"hot_oxygen.tsv", q)
    np.savez_compressed(out/"column_julia.npz", state=b[:, :, None, None, :], variables=base["variables"],
                        field_ids=FIELDS, units=UNITS, elapsed_s=times, utc=utc,
                        uam_sha256=input_sha256)
    failed = [r["field"] for r in result if not r["passed"]]
    if failed or any(abs(r["column_relative_difference"]) > 1e-4 or
                     r["fortran_peak_km"] != r["julia_peak_km"] for r in q):
        raise ValueError(f"Regression outside the short-run envelope: {failed}, see {out}")
    print(f"{len(result)} fields, {len(times)} frames, {a.shape[1]} levels, matching UTC, "
          f"initial conditions agree to roundoff. Output: {out}")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("run", type=Path)
    p.add_argument("out", type=Path)
    p.add_argument("--reference", type=Path, default=ROOT / "reference/column")
    args = p.parse_args()
    compare(args.run, args.out, args.reference)
