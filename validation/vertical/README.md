# Vertical dynamics check

Run `julia --startup-file=no validation/vertical/compare.jl` from the project root.
The two binary snapshots contain the Fortran inputs and the Fortran result for the
first 4.584192608 s vertical RK4 step in the 120-level reference column.
The test reports physical-cell maximum absolute error and maximum scaled error
for each field and component. It also checks both ghost layers. The scaled error
divides the absolute residual by `max(1, abs(reference))` in each field's units.

The inputs contain the eight dynamical neutral species in upstream order
(CO2, CO, O, N2, O2, Ar, He, N), four ion transport slots (O+, O2+, CO2+, N2+),
east/north/up winds, neutral temperature and the metrics held fixed over the
four stages. Upstream copies the four transported ion densities into the global
state only when ion advection is enabled. Log densities use the natural logarithm
of the numerical SI density.

`instrument.py` inserts diagnostic writes before and after the first call in
`src/advance_vertical.f90` in a fresh one-column checkout at
`278544ca392c4498e0c195765399ea4fde77b1a5`. It captures the step before
`add_sources`. `write_snapshot.f90` documents the field order and stores the
upstream precision in the file header. The validated platform is little-endian.

For the full reference trajectory, pass `--every-step` to the instrumenter
before compiling a fresh trace executable. Run
`julia validation/vertical/compare_steps.jl /path/to/trace-run`. The saved
`metrics_28steps.tsv` gives the maximum absolute difference per field (including
ghost cells) for all 28 operator calls, each started independently from its
Fortran input. The largest errors are 1.41e-11 K in temperature and 1.98e-10 m/s
in wind. The separate coupled trajectory test carries the Julia solution forward.

The upstream model also propagates small floating-point perturbations through
subsequent source updates. Run `python3 validation/vertical/sensitivity.py MODEL NEW_DIR`
on Linux to repeat three pure-Fortran controls using exactly the same column input.
All three make just one assignment after the first vertical operator. One copies
the existing temperature unchanged, one increases each physical neutral temperature
by one representable FP64 value, and one does the same for the species winds.
The no-op control agrees exactly with the original in all 52 assigned physical
fields. The temperature perturbation alone gives up to 0.002304 K difference at
30 s and 0.001140 K at 120 s. The output is saved in `sensitivity.tsv`.

The Julia solver implements the four RK4 stages, both Mars boundary conditions,
the MC limiter, Rusanov flux reconstruction and diffusion, spherical divergence,
neutral pressure forces, gravity, rotation, damping, helium thermal diffusion,
implicit multispecies friction, eddy diffusion, and velocity limits. The model's
private `UserData1D` vertical diagnostic scratch slots (42 to 44) are not returned
to Fortran by the live hook. These slots do not feed the column evolution.

The radial conduction and viscosity kernel has its own compiled-Fortran check.
From a fresh build directory on Linux, use the paths to the local project
(`PROJECT`) and pinned upstream Fortran checkout (`UPSTREAM`).

```sh
gfortran -O2 -fdefault-real-8 "$PROJECT/validation/conduction/check_fixture.f90" \
  "$UPSTREAM/src/calc_conduction.f90" -o check_conduction
./check_conduction
julia "$PROJECT/validation/conduction/compare.jl" conduction_fixture.bin
```
