# CO₂ non-LTE radiative cooling

The benchmark executes one CO₂ non-LTE calculation per step, 28 in total. Within each evaluation it solves first for four fundamental bands and then for four fundamental bands coupled to the 626 hot band. The lower and middle atmosphere isotope grid has 12 levels. The 626 cooling-to-space extension has up to 10 levels. All comparisons use the pinned [M-GITM radiation routines](https://github.com/dpawlows/MGITM/blob/278544ca392c4498e0c195765399ea4fde77b1a5/src/Mars.f90).

The native Julia implementation covers

* CO₂, CO, N₂ and O collisional excitation and deactivation, inter-isotope transfer, effective Einstein coefficients, all source vectors and coupling matrices, and conversion of isotope radiance into five individual band heating rates and first-pass vibrational temperatures.
* Four- and five-band isotope radiance elimination, scaled-pivot LU back substitution, lower and upper radiance boundary conditions, and reconstruction of the fundamental-band radiative source.
* Vibrationally corrected absorber densities, temperature interpolation of spectral histograms and equivalent-width integration using the Lorentz, Doppler and combined Voigt terms. The path quadratures calculate upper escape, individual hot-band escape and ground contributions, layer-to-layer transmission, the fundamental Curtis matrix, and its ground illumination. Julia interpolates the minor-isotope escape and boundary-irradiation tables.
* The 626 fundamental-band cooling-to-space statistical equilibrium, including temperature-dependent CO₂, CO, N₂ and O collisional excitation and deactivation and the spontaneous emission term.
* Five-band rate aggregation, the overlap with the upper extension, pressure-coordinate remapping, the five-point smoothing and conversion to model cooling in K/s.

The complete `native_nlte_cooling` entry point also constructs both radiation grids and their fine integration meshes, interpolates atmospheric constituents and specific heat, sets the vibrational temperatures, schedules both isotope passes, normalizes the three hot-band contributions and constructs the pressure coordinates for the return to the physical grid. The Julia loader initializes the fourteen original spectroscopy files. It accepts the bundled inputs or an original M-GITM `srcData` directory. See the [input provenance](../../data/physical_inputs/nlte/README.md).

## Numerical checks

```sh
julia --startup-file=no validation/nlte/compare_native.jl
julia --startup-file=no validation/nlte/compare.jl
julia --startup-file=no validation/nlte/compare_populations.jl
julia --startup-file=no validation/nlte/compare_rates.jl
julia --startup-file=no validation/nlte/compare_optics.jl
```

`compare_native.jl` supplies the native closure with the original height, pressure, temperature, composition, total density and specific heat on every call. It reads the raw spectroscopy independently. The maximum difference across 28 complete calls and 3,360 comparisons was 1.23e-14 K/s on Windows Julia. The peak absolute reference rate was 0.0267453 K/s. This check includes the floating-point lower-boundary interpolation branch described below. The per-call errors are in `native_metrics.tsv`. The four additional scripts check individual components using their original intermediate inputs.

The readers consume independent captures from complete Fortran runs. The full run supplied 56 statistical-equilibrium coefficient sets, 56 post-solve heating calculations, and 252 optical calculations. Optical-field errors divided by each field's maximum absolute reference value reached 3.94e-12 for the upper escape factor and 9.26e-15 for the fundamental Curtis matrix. In 56 population solves, the largest band radiance difference was 3.56e-15 and the reconstructed fundamental radiative source matched exactly. Upper-atmosphere band cooling agreed within 1.14e-12 K per Earth day. The 120-level total CO₂ cooling agreed within 1.05e-17 K/s on the same inputs, compared with a peak absolute rate of 0.0267453 K/s. Nonzero cooling or heating occurred between 41.25 and 251.25 km across the short case. Positive values in the final model profile denote cooling.

An earlier mixed-language comparison replaced five NLTE operator calls, including every spectral quadrature, coefficient assembly and heating conversion. All 52 initialized column output fields remained finite across the five sample times. At 120 s, the maximum absolute neutral-temperature difference was 0.00236 K, and the largest absolute field difference divided by its corresponding reference peak was 2.43e-5. `live_metrics.tsv` gives values at each sample time for this component test.

The original interpolation applies the last radiation-grid segment if no interval contains a model coordinate, including a point just below its first knot. A one-unit difference in the last place of the log-pressure coordinate switches this branch. In the earlier mixed-language comparison, the two evolving trajectories first chose different segments at source call 14 at level 19 (46.25 km). `lower_boundary.tsv` records that comparison. The complete native function calculates log pressure with a centered mantissa and exponent term and preserves the reference branch on identical input at all 28 steps.

To regenerate the captures in a new Linux run directory, use

```sh
python3 validation/nlte/capture_native.py "$PWD-build1d/MGITM" "$PWD-native-nlte-build"
python3 reference/run.py "$PWD-build1d/MGITM" "$PWD-native-nlte-run" 1d --binary "$PWD-native-nlte-build/mgitm-capture"
julia --startup-file=no validation/nlte/compare_native.jl "$PWD-native-nlte-run/nlte_column.bin"
python3 validation/mars_forcing/capture.py "$PWD-build1d/MGITM" "$PWD-nlte-build" --nlte --populations --rates --optics
python3 reference/run.py "$PWD-build1d/MGITM" "$PWD-nlte-run" 1d --binary "$PWD-nlte-build/mgitm-capture"
julia --startup-file=no validation/nlte/compare.jl "$PWD-nlte-run/nlte.bin"
julia --startup-file=no validation/nlte/compare_populations.jl "$PWD-nlte-run/nlte_populations.bin"
julia --startup-file=no validation/nlte/compare_rates.jl "$PWD-nlte-run/nlte_rates.bin"
julia --startup-file=no validation/nlte/compare_optics.jl "$PWD-nlte-run/nlte_optics.bin"
```
