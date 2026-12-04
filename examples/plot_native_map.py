"""Plot native independent columns and signed errors against original Fortran 1-D columns."""
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
from matplotlib.ticker import MaxNLocator
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "validation/native_results"


def grid(rows, field):
    lon = np.unique(rows["lon_deg_e"])
    lat = np.unique(rows["lat_deg_n"])
    order = np.lexsort((rows["lon_deg_e"], rows["lat_deg_n"]))
    x, y = np.meshgrid(lon, lat)
    np.testing.assert_array_equal(rows["lon_deg_e"][order], x.ravel())
    np.testing.assert_array_equal(rows["lat_deg_n"][order], y.ravel())
    assert (lat.size, lon.size) == (8, 16)
    return lon, lat, rows[field][order].reshape(y.shape)


def main():
    read = lambda name: np.genfromtxt(RESULTS / name, delimiter="\t", names=True, dtype=None, encoding="utf8")
    native, original = read("map.tsv"), read("map_fortran.tsv")
    lon, lat, q = grid(native, "hot_o_100_250_m2_s")
    fx, fy, ref = grid(original, "hot_o_100_250_m2_s")
    np.testing.assert_array_equal(lon, fx)
    np.testing.assert_array_equal(lat, fy)
    assert np.all(ref > 0) and np.isfinite(q).all()
    # Date strings may differ in precision, so compare the represented UTC times.
    stamps = {np.datetime64(str(t).removesuffix("Z"), "ms") for t in [*native["utc"], *original["utc"]]}
    if len(stamps) != 1:
        raise ValueError("Maps describe different UTC times")
    stamp = str(next(iter(stamps))).replace("T", " ")[:19]
    _, _, sza = grid(native, "sza_deg")
    edges_x = np.arange(0, 361, 22.5)
    edges_y = np.arange(-90, 91, 22.5)
    rel = (q - ref) / ref
    factor, unit = (1e9, "ppb") if abs(rel).max() < 1e-7 else (1e6, "ppm")
    extent = max(abs(rel).max() * factor, 1e-9)
    mpl.rcParams.update({"font.family": "Arial", "font.size": 11})
    fig, axes = plt.subplots(1, 2, figsize=(13.0, 5.35))
    fig.subplots_adjust(left=0.062, right=0.987, top=0.83, bottom=0.29, wspace=0.14)
    for ax in axes:
        ax.set(xlim=(0, 360), ylim=(-90, 90), xlabel="East longitude (°)",
               xticks=np.arange(0, 361, 60), yticks=np.arange(-90, 91, 30))
        ax.set_aspect("equal")
        ax.tick_params(length=3)
    axes[0].set_ylabel("Latitude (°)")
    im = axes[0].pcolormesh(edges_x, edges_y, q / 1e14, cmap="viridis", shading="flat", rasterized=True)
    def colorbar(image, axis):
        box = axis.get_position()
        return fig.colorbar(image, cax=fig.add_axes([box.x0, 0.14, box.width, 0.032]),
                            orientation="horizontal")

    cb = colorbar(im, axes[0])
    cb.set_label(r"Hot O column production ($10^{14}$ atoms m$^{-2}$ s$^{-1}$)")
    im = axes[1].pcolormesh(edges_x, edges_y, rel * factor, cmap="RdBu_r",
                            norm=Normalize(-extent, extent), shading="flat", rasterized=True)
    cb = colorbar(im, axes[1])
    cb.locator = MaxNLocator(5, symmetric=True)
    cb.update_ticks()
    cb.set_label(f"(Julia − Fortran) / Fortran ({unit})")
    # Repeat the outer centers across the seam for the 90-degree contour only.
    axes[0].contour(np.r_[lon[-1]-360, lon, lon[0]+360], lat,
                    np.c_[sza[:, -1], sza, sza[:, 0]], levels=[90], colors="white", linewidths=1.25)
    axes[0].plot([], [], color="white", lw=1.25, label="Terminator")
    axes[0].plot(65, 0, marker="o", ms=6, mfc="none", mec="white", ls="none", label="65°E case")
    axes[0].legend(loc="lower left", ncols=2, fontsize=9, facecolor="#20283a",
                   framealpha=0.85, edgecolor="none", labelcolor="white")
    axes[0].set_title("Julia  |  100 to 250 km", loc="left", fontsize=13)
    axes[1].set_title("Difference from the original 1-D columns", loc="left", fontsize=13)
    fig.suptitle(f"Hot oxygen production on Mars    ·    {stamp} UTC", fontsize=16, y=0.965)
    dest = ROOT / "examples/figures/native_hot_o_map.png"
    dest.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(dest, dpi=180, facecolor="white")
    plt.close(fig)
    print(f"{dest}: {q.size} cells; max relative difference {np.max(np.abs(rel)):.5g}")


if __name__ == "__main__":
    main()
