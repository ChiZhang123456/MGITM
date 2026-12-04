# Mars parameterized source terms

`src/mars_forcing.jl` implements the Mars eddy diffusivity, the 30-harmonic gravity-wave scheme, and the atomic oxygen fine-structure cooling term from [the pinned Mars module](https://github.com/dpawlows/MGITM/blob/278544ca392c4498e0c195765399ea4fde77b1a5/src/Mars.f90). The gravity-wave operator includes wind projection, critical levels, molecular and nonlinear damping, irreversible and differential heating, and the original ascending vertical smoothing. All quantities derive from the current column state when the adapters are active.

The reference archive records original Fortran inputs and outputs for every call in the 120 s equatorial column case. Every call includes all 120 physical heights. Eddy diffusion also includes the two ghost levels on each end. The active eddy branch is `minmax`, with bounds 500 and 1500 m²/s. The Julia method also exposes the prescribed constant and Yoshida expressions. `minmax` requires the physical column to cross 0.000126 Pa so its reference density can be defined.

From the project root, run

```sh
julia --startup-file=no validation/mars_forcing/compare.jl
```

The reported error divides the largest absolute difference by the largest absolute Fortran value of the same field. The 29 eddy profiles agree exactly, the eight wave quantities agree within 1.18e-14 of their respective peaks across 28 calls, and oxygen cooling agrees within 5.90e-16 across 28 calls. `metrics.tsv` lists the field-specific results.

A separate two-minute integration replaced only these three operators and consumed 29 eddy, 28 gravity-wave and 28 cooling requests. Across the five output times and 52 initialized native fields, the largest maximum absolute error relative to a field's peak at its sampling time was 5.57e-16. Neutral temperature agreed exactly at all sampled heights. CO₂ non-LTE and lower-atmosphere radiative transfer use the upstream Fortran routines in this test.

To regenerate the frozen-input archive using the prebuilt, pristine Linux column geometry, run

```sh
python3 validation/mars_forcing/capture.py "$PWD-build1d/MGITM" "$PWD-force-build"
python3 reference/run.py "$PWD-build1d/MGITM" "$PWD-force-run" 1d --binary "$PWD-force-build/mgitm-capture"
tar -C "$PWD-force-run" -czf "$PWD-force-fixture.tar.gz" mars_forcing.bin
julia --startup-file=no validation/mars_forcing/compare.jl "$PWD-force-run/mars_forcing.bin"
```
