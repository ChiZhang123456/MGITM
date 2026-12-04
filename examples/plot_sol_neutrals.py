"""Compare matching 3DALL endpoints and map neutral O and CO2 on the geographic grid."""
import argparse
from datetime import datetime
import hashlib
from pathlib import Path
import sys

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm, Normalize
from matplotlib.ticker import FixedLocator, LogFormatterSciNotation, MaxNLocator, NullLocator
import numpy as np

from plot_global_composition import edges, spatial_weights

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "validation"))
from compare_column import write_rows
from compare_global import GLOBAL_FIELDS, GLOBAL_UNITS, global_tolerances, read_global


def utc_label(stamp):
    return stamp.isoformat() + "Z"


def case_endpoints(uam):
    lines = uam.read_text().splitlines()
    endpoints = []
    for key in ("#TIMESTART", "#TIMEEND"):
        start = next(i + 1 for i, line in enumerate(lines) if line.strip() == key)
        endpoints.append(datetime(*(int(row.split()[0]) for row in lines[start:start + 6])))
    return endpoints


def check_grid(state, shape):
    if state.shape != (*shape, len(GLOBAL_FIELDS)):
        raise ValueError(f"Unexpected altitude/latitude/longitude/field shape {state.shape}")
    if not np.isfinite(state).all():
        raise ValueError("A physical grid cell contains a nonfinite value")
    nz, ny, nx = shape
    lon = np.linspace(0, 2 * np.pi, nx, endpoint=False) + np.pi / nx
    lat = np.linspace(-np.pi / 2, np.pi / 2, ny, endpoint=False) + np.pi / (2 * ny)
    alt = (np.arange(nz) + 0.5) * (300000 / nz)
    for field, axis, tol in ((0, lon[None, None, :], 1e-12),
                             (1, lat[None, :, None], 1e-12),
                             (2, alt[:, None, None], 1e-7)):
        np.testing.assert_allclose(state[..., field], np.broadcast_to(axis, shape), atol=tol, rtol=0)


def load_endpoints(ref_path, uam, native_paths, shape):
    stamps = case_endpoints(uam)
    digest = hashlib.sha256(uam.read_bytes()).hexdigest()
    with np.load(ref_path, allow_pickle=False) as ref:
        ref_times = [datetime.fromisoformat(t.removesuffix("Z")) for t in ref["utc"].astype(str)]
        if [ref_times[0], ref_times[-1]] != stamps:
            raise ValueError("Fortran endpoints must match the input deck to the millisecond")
        # The order in the Fortran header must match the pinned original 3DALL field list.
        if "variables" in ref:
            with np.load(ROOT / "reference/global/state.npz", allow_pickle=False) as original:
                np.testing.assert_array_equal(ref["variables"], original["variables"])
        elif "field_ids" in ref:
            np.testing.assert_array_equal(ref["field_ids"], GLOBAL_FIELDS)
        else:
            raise ValueError("The reference archive needs its verified 3DALL field identifiers")
        ref_states = ref["state"][[0, -1]]
    native_states = {}
    for path in native_paths:
        array, times, _, native_digest = read_global(path)
        if native_digest != digest:
            raise ValueError(f"Julia and Fortran used different UAM input bytes: {path}")
        for stamp in stamps:
            if stamp in times:
                if stamp in native_states:
                    raise ValueError(f"Duplicated Julia endpoint {stamp}")
                native_states[stamp] = np.array(array[times.index(stamp)], copy=True)
        del array
    if set(native_states) != set(stamps):
        raise ValueError("Both requested UTC endpoints must be present in the Julia output")
    pairs = [(ref_states[i], native_states[stamp]) for i, stamp in enumerate(stamps)]
    for a, b in pairs:
        check_grid(a, shape)
        check_grid(b, shape)
    return stamps, pairs


def field_comparison(a, b, stamp):
    out = []
    for n, (name, unit) in enumerate(zip(GLOBAL_FIELDS, GLOBAL_UNITS, strict=True)):
        x, y = a[..., n], b[..., n]
        delta = y - x
        err = np.abs(delta)
        k, j, i = np.unravel_index(err.argmax(), x.shape)
        nz = x != 0
        rms = float(np.sqrt(np.mean(delta**2)))
        ref_rms = float(np.sqrt(np.mean(x**2)))
        # Preserve exact zeros and report differences there separately.
        rel = err[nz] / np.abs(x[nz])
        atol, rtol = global_tolerances(unit)
        out.append(dict(utc=utc_label(stamp), field=name, unit=unit, points=x.size,
                        mean_signed_error=delta.mean(), max_abs=err[k, j, i], rms=rms,
                        rms_relative_to_fortran_rms=rms / ref_rms if ref_rms else "",
                        max_relative_nonzero=rel.max() if rel.size else "",
                        zero_reference_points=int((~nz).sum()),
                        max_abs_at_zero_ref=err[~nz].max() if not nz.all() else "",
                        alt_km=a[k, j, i, 2] / 1000,
                        lat_deg_n=np.rad2deg(a[k, j, i, 1]), lon_deg_e=np.rad2deg(a[k, j, i, 0]),
                        short_run_atol=atol, short_run_rtol=rtol,
                        points_outside_short_run_envelope=np.count_nonzero(err > atol + rtol * np.abs(x))))
    return out


def plot_species(a, b, species, heights, stamp, out):
    labels = {"CO2": r"CO$_2$", "O": "O"}
    title_species = labels[species]
    field = GLOBAL_FIELDS.index(species)
    z = a[:, 0, 0, 2] / 1000
    lon, lat, area = spatial_weights(a)
    ex, ey = edges(lon), edges(lat)
    lon_periodic = np.r_[lon[-1] - 360, lon, lon[0] + 360]
    sza = a[0, :, :, GLOBAL_FIELDS.index("sza_deg")]
    # The solar direction satisfies cos(SZA) = r_hat · sun_hat at every cell center.
    lam, phi = np.deg2rad(np.meshgrid(lon, lat))
    directions = np.column_stack(((np.cos(phi) * np.cos(lam)).ravel(),
                                  (np.cos(phi) * np.sin(lam)).ravel(), np.sin(phi).ravel()))
    cosine = np.cos(np.deg2rad(sza)).ravel()
    sun = np.linalg.lstsq(directions, cosine, rcond=None)[0]
    np.testing.assert_allclose(directions @ sun, cosine, rtol=0, atol=1e-9)
    subsolar_lon = np.rad2deg(np.arctan2(sun[1], sun[0])) % 360
    subsolar_lat = np.rad2deg(np.arctan2(sun[2], np.hypot(*sun[:2])))
    nrows = len(heights)
    fig, axes = plt.subplots(nrows, 3, figsize=(12.8, 0.85 + 3.5 * nrows),
                             squeeze=False, layout="constrained")
    fig.suptitle(f"Neutral {title_species} number density     {stamp:%Y-%m-%d %H:%M:%S} UTC",
                 fontsize=16, fontweight="bold")
    points, summaries = [], []
    for row, target in enumerate(heights):
        k = int(np.argmin(np.abs(z - target)))
        x, y = a[k, :, :, field] * 1e-6, b[k, :, :, field] * 1e-6
        if min(x.min(), y.min()) <= 0:
            raise ValueError(f"Nonpositive {species} density at {z[k]} km")
        signed_percent = 100 * (y - x) / x
        day = sza < 90
        j_err, i_err = np.unravel_index(np.abs(signed_percent).argmax(), x.shape)
        summary = dict(utc=utc_label(stamp), species=species, alt_km=z[k],
                       max_absolute_percent=np.abs(signed_percent[j_err, i_err]),
                       max_error_lon_deg_e=lon[i_err], max_error_lat_deg_n=lat[j_err],
                       area_weighted_rms_percent=np.sqrt(np.average(signed_percent**2, weights=area)))
        for method, density in (("fortran", x), ("julia", y)):
            j_max, i_max = np.unravel_index(density.argmax(), density.shape)
            summary[f"{method}_min_cm3"] = density.min()
            summary[f"{method}_max_cm3"] = density[j_max, i_max]
            summary[f"{method}_max_lon_deg_e"] = lon[i_max]
            summary[f"{method}_max_lat_deg_n"] = lat[j_max]
            summary[f"{method}_dayside_mean_cm3"] = np.average(density[day], weights=area[day])
            summary[f"{method}_nightside_mean_cm3"] = np.average(density[~day], weights=area[~day])
        summaries.append(summary)
        lo, hi = min(x.min(), y.min()), max(x.max(), y.max())
        exponent = int(np.floor(np.log10(hi)))
        scale = 10.0**exponent
        scaled = (x / scale, y / scale)
        density_label = f"{title_species} number density (10$^{{{exponent}}}$ cm$^{{-3}}$)"
        use_log = species == "CO2" and hi / lo >= 2
        if use_log:
            scaled = (x, y)
            density_label = f"{title_species} number density (cm$^{{-3}}$), logarithmic scale"
            norm = LogNorm(lo, hi)
        else:
            norm = Normalize(lo / scale, hi / scale if hi > lo else lo / scale + 1e-10)
        limit = np.max(np.abs(signed_percent))
        errnorm = Normalize(-limit, limit) if limit else Normalize(-1, 1)
        images = []
        for col, (ax, values, color, color_norm) in enumerate(zip(
                axes[row], (*scaled, signed_percent),
                ("viridis", "viridis", "RdBu_r"), (norm, norm, errnorm), strict=True)):
            images.append(ax.pcolormesh(ex, ey, values, cmap=color, norm=color_norm, shading="flat"))
            if col < 2 and sza.min() < 90 < sza.max():
                ax.contour(lon_periodic, lat, np.c_[sza[:, -1], sza, sza[:, 0]], levels=[90],
                           colors="white", linewidths=1.05, linestyles="dashed")
                ax.plot(subsolar_lon, subsolar_lat, marker="*", markersize=10,
                        markerfacecolor="white", markeredgecolor="#202020", markeredgewidth=.8)
            method = ("Fortran", "Julia", "Julia relative to Fortran")[col]
            ax.set_title(f"{z[k]:.2f} km   {method}", fontsize=11, loc="left")
            ax.set(xlim=(0, 360), ylim=(-90, 90), aspect="equal", xticks=[0, 90, 180, 270, 360],
                   yticks=[-90, -45, 0, 45, 90], xlabel="East longitude (°)")
            if col == 0:
                ax.set_ylabel("Latitude (°N)")
            else:
                ax.tick_params(labelleft=False)
        for im, bar_axes, label in (
                (images[0], list(axes[row, :2]), density_label),
                (images[2], axes[row, 2], "(Julia − Fortran) / Fortran (%)")):
            cb = fig.colorbar(im, ax=bar_axes, orientation="horizontal", fraction=.10,
                              aspect=42 if im is images[0] else 23, pad=.06)
            if im is images[0] and use_log:
                decades = 10.**np.arange(int(np.floor(np.log10(lo))), int(np.ceil(np.log10(hi))) + 1)
                candidates = np.sort((decades[:, None] * [1, 2, 5]).ravel())
                ticks = candidates[(candidates >= lo) & (candidates <= hi)]
                if ticks.size > 6:
                    ticks = decades[(decades >= lo) & (decades <= hi)]
                if ticks.size < 2:
                    ticks = np.geomspace(lo, hi, 3)
                cb.locator = FixedLocator(ticks)
                cb.formatter = LogFormatterSciNotation(minor_thresholds=(np.inf, np.inf))
                cb.minorlocator = NullLocator()
                cb.update_ticks()
            elif im is images[2] and limit == 0:
                cb.set_ticks([0])
            else:
                cb.locator = MaxNLocator(5)
                cb.update_ticks()
            cb.set_label(label, fontsize=10)
            cb.ax.tick_params(labelsize=9)
        for j, i in np.ndindex(x.shape):
            points.append(dict(utc=utc_label(stamp), species=species, alt_km=z[k], lon_deg_e=lon[i],
                               lat_deg_n=lat[j], sza_deg=sza[j, i], fortran_cm3=x[j, i],
                               julia_cm3=y[j, i], julia_minus_fortran_percent=signed_percent[j, i]))
    fig.text(.5, .008, "Dashed line marks the solar terminator (SZA = 90°). Star marks the subsolar point.",
             ha="center", fontsize=9)
    fig.get_layout_engine().set(rect=(0, 0.035, 1, .965))
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=180, facecolor="white")
    plt.close(fig)
    return points, summaries


def main():
    case = ROOT / "runs/sol30"
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--reference", type=Path, default=case / "fortran/state.npz")
    p.add_argument("--reference-uam", type=Path, default=case / "fortran/UAM.in")
    p.add_argument("--native", type=Path, nargs="+", default=[case / "julia/global.bin"])
    p.add_argument("--results", type=Path, default=case / "comparison")
    p.add_argument("--figures", type=Path, default=ROOT / "examples/figures")
    p.add_argument("--grid", nargs=3, type=int, metavar=("NLON", "NLAT", "NALT"), default=(30, 15, 120))
    p.add_argument("--altitudes", nargs="+", type=float, default=[150, 200],
                   help="Requested heights in km, nearest cell center; lower cell wins a tie")
    args = p.parse_args()
    mpl.rcParams.update({"font.family": "Arial", "mathtext.fontset": "dejavusans", "font.size": 10})
    stamps, pairs = load_endpoints(args.reference, args.reference_uam, args.native, tuple(args.grid[::-1]))
    args.results.mkdir(parents=True, exist_ok=True)
    rows = [r for (a, b), t in zip(pairs, stamps, strict=True) for r in field_comparison(a, b, t)]
    write_rows(args.results / "fields.tsv", rows)
    a, b = pairs[-1]
    z = a[:, 0, 0, 2] / 1000
    if any((h < min(z) or h > max(z)) for h in args.altitudes):
        p.error("Selected map heights must lie within the physical grid")
    if len(set(np.argmin(np.abs(z - h)) for h in args.altitudes)) != len(args.altitudes):
        p.error("Selected heights must map to distinct levels")
    points, summaries = [], []
    for species in ("O", "CO2"):
        values, stats = plot_species(a, b, species, args.altitudes, stamps[-1],
                                     args.figures / f"sol30_neutral_{species.lower()}.png")
        points.extend(values)
        summaries.extend(stats)
    write_rows(args.results / "neutral_maps.tsv", points)
    write_rows(args.results / "neutral_summary.tsv", summaries)
    print(f"Compared {len(rows)} field/time pairs. Mapped {len(points)} species/grid/level points, "
          f"ending {utc_label(stamps[-1])}.")


if __name__ == "__main__":
    main()
