"""Plot the final dayside column and the pointwise Julia differences."""
from pathlib import Path
import argparse
import sys

import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "validation"))
from compare_column import FIELDS, production


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--native", action="store_true", help="plot the Windows pure Julia comparison")
    native = parser.parse_args().native
    mpl.rcParams.update({"font.family": "Arial", "font.size": 10, "axes.spines.top": False})
    a = np.load(ROOT/"reference/column/state.npz")["state"][-1, :, 0, 0, :]
    source = "native_results" if native else "results"
    b = np.load(ROOT/"validation"/source/"column_julia.npz")["state"][-1, :, 0, 0, :]
    z = a[:, 2] / 1000
    mask = (z >= 100) & (z <= 250)
    fig, ax = plt.subplots(2, 4, figsize=(11.5, 6.2), sharey=True, layout="constrained")
    variables = [(a[:,16],b[:,16],r"$T_n$ (K)"), (a[:,29]*1e-6,b[:,29]*1e-6,r"O$_2^+$ (cm$^{-3}$)"),
                 (a[:,35]*1e-6,b[:,35]*1e-6,r"Electron density (cm$^{-3}$)"),
                 (production(a)*1e-6,production(b)*1e-6,r"Hot O production (cm$^{-3}$ s$^{-1}$)")]
    for j, (x, y, label) in enumerate(variables):
        ax[0,j].plot(x[mask], z[mask], color="#19344e", lw=2, label="Fortran")
        ax[0,j].plot(y[mask][::4], z[mask][::4], "o", ms=4, mfc="none", mec="#ce6122",
                     label="Julia (Windows)" if native else "Julia + Fortran")
        ax[0,j].set_xlabel(label)
        if j:
            ax[0,j].set_xscale("log")
        residual = (y-x)*1e6 if j == 0 else (y-x)/np.where(x==0, np.nan, x)*1e9
        ax[1,j].axvline(0, color="#9ba5ad", lw=0.7)
        ax[1,j].plot(residual[mask], z[mask], color="#a64919", lw=1.35)
        ax[1,j].set_xlabel(r"$\Delta T_n$ (µK)" if j == 0 else "Relative difference (ppb)")
        ax[1,j].xaxis.set_major_locator(MaxNLocator(4))
        for k in range(2):
            ax[k,j].grid(axis="y", linestyle=":", linewidth=0.5)
    ax[0,0].legend(frameon=False)
    for k in range(2):
        ax[k,0].set_ylabel("Altitude (km)")
        ax[k,0].set_ylim(100, 250)
    fig.suptitle("Dayside Mars column at 120 s", fontsize=14)
    dest = ROOT/"examples/figures"/("native_column_comparison.png" if native else "column_comparison.png")
    dest.parent.mkdir(exist_ok=True)
    fig.savefig(dest, dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    main()
