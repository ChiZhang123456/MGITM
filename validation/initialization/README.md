# Cold-start comparison

`MGITM.cold_start_column()` runs entirely in Julia from the four original
input files in `data/initialization` and the reference column's `UAM.in`.
The return value includes the initial phase of `init_msis` plus the reported
physical-cell profile after `calc_pressure` and `calc_rates`. The altitude grid is
derived from the input limits at cell centers with two ghost levels at either end.

The neutral file provides six neutral densities. The unlisted species start
at 10³ m⁻³ and helium is reset to two parts per million of the original neutral
total after the mass and temperature scale have been calculated. The neutral
temperature interpolation retains the upstream lower-knot anchor. The Viking
ionospheric profile uses its ninth column in cm⁻³, converted to m⁻³ before
taking the base-ten logarithm. The model applies its lower exponential taper,
upper log-linear continuation, and 1 m⁻³ electron-density floor. It sets O₂⁺ to
0.9 and CO₂⁺ to 0.1 times that density, with the other positive ion seeds as in
the Fortran initialization. The initial Tₑ and Tᵢ use the empirical routine.

Run `julia validation/initialization/compare.jl PATH_TO_FIRST_1DALL_BLOCK`.
`time_zero.tsv` reports the differences in the 120 physical cells against
the initial unmodified Fortran output. The largest density error is below
7.4e-15 relative; absolute density errors are expressed in m⁻³.

To check intermediate states, run
`python3 validation/initialization/check_live.py MODEL NEW_DIR --julia JULIA`
on Linux. The test captures all 25 horizontal columns (including halos) and
124 vertical levels at the return from `init_msis` in both builds. Both step
forward through the entire two-minute case. `ghost_metrics.tsv` contains
the errors before the subsequent model updates.
