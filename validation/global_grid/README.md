# Spherical grid and shared timestep

The pinned full-sphere Mars case has two longitude blocks and two latitude blocks. Each block owns 8 × 4 columns. The 128 cell centers run from 11.25° E to 348.75° E and from 78.75° S to 78.75° N. The native initializer samples the original single-precision surface albedo and thermal inertia maps at each center. Latitude, longitude, surface albedo and thermal inertia agree with all four original MPI ranks.

An instrumented four-rank run captured all 29 exchanges including startup. At 123.75 km the reference records mass density, both horizontal neutral wind components, vertical neutral wind and vertical CO₂ wind in all two-layer halos. The Julia stencil indices reproduce the original values including MPI block corners, periodic longitude and polar reflection. Eastward and northward components reverse at a polar crossing. The first vertical CFL bound is 4.58419260808635 s. The minimum of the vertical and horizontal bounds produces 28 updates spanning 120 s in the original run.

```sh
julia --startup-file=no --project=. validation/global_grid/compare.jl
```

To regenerate the validation capture on Linux, supply an existing build of the 8 × 4 × 120 block model and two new locations.

```sh
python3 validation/global_grid/capture.py /path/to/MGITM /new/build-grid-audit
python3 reference/run.py /path/to/MGITM /new/run-grid-audit 3d --binary /new/build-grid-audit/mgitm-grid
julia --startup-file=no --project=. validation/global_grid/compare.jl /new/run-grid-audit
```
