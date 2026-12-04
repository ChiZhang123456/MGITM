# M-GITM CO₂ 15 μm spectroscopy inputs

The fourteen original files in this directory are byte-for-byte copies of the M-GITM Mars model inputs at Git commit `278544ca392c4498e0c195765399ea4fde77b1a5`. The supplied `SHA256SUMS` records each file's SHA-256 digest. The upstream model credits Miguel Ángel López-Valverde and IAA/CSIC for the radiative scheme. [Upstream input files](https://github.com/dpawlows/MGITM/tree/278544ca392c4498e0c195765399ea4fde77b1a5/srcData)

| Files | Physical quantity |
| --- | --- |
| `enelow26,28,36,27.dat` | Lower-state energy in cm⁻¹ for the 626, 628, 636 and 627 isotopologues, respectively |
| `deltanu26,28,36,27.dat` | Spectral integration intervals in cm⁻¹ |
| `hid26-1.dat` through `hid26-4.dat` | Line-group counts, strengths, Lorentz widths and Doppler widths for the 626 fundamental and three hot-band components as functions of temperature |
| `parametp_Tstar_IAA1204.dat` | Escape factors for the isotope fundamentals as functions of log pressure |
| `parametp_VC_IAA1204.dat` | Lower-boundary transmission coefficients for three minor-isotopologue fundamentals |

The Julia loader reads 41 band entries per isotopologue and 79 rows per pressure-dependent table. It reverses the temperature-block order of each histogram as in the upstream initializer. The runtime computes the radiation grids, densities, absorption, populations and cooling for the supplied atmospheric state. [Upstream implementation](https://github.com/dpawlows/MGITM/blob/278544ca392c4498e0c195765399ea4fde77b1a5/src/Mars.f90)
