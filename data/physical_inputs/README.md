# Native radiation inputs

The independent column reads the raw FISM spectrum, cross sections and lower-atmosphere optical data from this directory. The runtime Julia code constructs the wavelength-dependent photon energies, branches, pressure-interpolated absorption coefficients, Planck integrals and surface fluxes. The same fixed inputs can be shared by multiple sites.

The source is M-GITM commit `278544ca392c4498e0c195765399ea4fde77b1a5`. A source checkout and Python 3 suffice to reproduce the files. The importer reads Git objects at the pinned commit and checks the contents of any existing destination files. [M-GITM source tree](https://github.com/dpawlows/MGITM/tree/278544ca392c4498e0c195765399ea4fde77b1a5)

```sh
python data/physical_inputs/import_inputs.py /path/to/MGITM data/physical_inputs
```

| File | Quantity and origin | SHA-256 |
| --- | --- | --- |
| `fismdaily.dat` | Original `srcData/fismdaily.dat`. Each row gives UTC and 59 integrated spectral irradiances in W m⁻². The available timestamps span 2014-10-18 20:00 to 2023-06-25 20:00 UTC. The reference configuration uses flux at Mars. | `9246f36921490c457f6cc43063f8789b455e65677eb99881470c17f877d43509` |
| `ModEUV_literals.txt` | Wavelength bounds in ångströms, cross sections in cm², and dimensionless branch ratios transcribed from `src/ModEUV.f90`. | `eae1c5f1970f9325bb257c140cf7c8e1d7321d7602a65d52e5a690c77bcfd5f2` |
| `ModMars_literals.txt` | Temperature-correction, scattering, optical, solar, pressure and quadrature DATA constants transcribed from `src/ModMars.f90`. | `1d6e602c53dc5af1150febd571d9d23d46a4c9a893e0a8d82c197ee6bf0ed847` |
| `CO2H2O_V_12_95_ASCII_H2O1` | First water node and all seven zero-absorption weights from `srcData/CO2H2O_V_12_95_ASCII`. | `513b25360bcac92ae4fac5c8822af0277fed6c2c22707d5cb526b3729d307424` |
| `CO2H2O_IR_12_95_ASCII_H2O1` | First water node and all five zero-absorption weights from `srcData/CO2H2O_IR_12_95_ASCII`. | `f25818ede9fea390cd703e6f89608bf2efa60845c1e28e26baca4533900ecaf5` |

The active Mars radiation scheme fixes the H₂O mixing ratio to 10⁻⁷, the first of ten tabulated water nodes. Both packaged coefficient tables retain the original decimal coefficients at all seven temperatures, eleven coarse pressures, and seventeen quadrature nodes per band. File order from slowest to fastest is temperature, coarse pressure, spectral band, and quadrature node. The zero-absorption weights follow the coefficient block. The transport calculation reconstructs the 51-point pressure grid and the 50 to 900 K Planck lookup internally. [Coefficient initialization](https://github.com/dpawlows/MGITM/blob/278544ca392c4498e0c195765399ea4fde77b1a5/src/ModMars.f90)

The separate `nlte/` directory contains the molecular inputs for upper-atmosphere CO₂ cooling. The spatial albedo and thermal-inertia maps used to initialize the ground state are supplied under `data/initialization/`. Run `julia --project=. validation/native_radiation/compare.jl` from the package root to compare the independently initialized spectra and tables, heating, fluxes and chemistry against the archived Fortran calls.
