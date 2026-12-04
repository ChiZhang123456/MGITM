# Composition and transport coefficients

The rates adapter evaluates the Mars routines on all 25 horizontal
columns of the single-cell grid, including both halo layers. Only the
central horizontal column publishes conductivity and viscosity. The
Fortran ordering of columns and levels matters because the upstream
CO2 coefficient `crn` carries its previous value at or above 500 K,
and the CO coefficient `prco` carries its previous value exactly at
300 and 400 K. A physical cell needing an undefined initial carry
raises an error.

On Linux, run `python3 validation/rates/audit.py MODEL NEW_DIR --julia JULIA`
with the compiled 1D model and a fresh destination. This links the
unmodified upstream rate routines into a check executable alongside the
Julia adapter. Each call compares all assigned coefficient arrays on the
same inputs. The neutral density input is captured before the Fortran
floor takes effect. NaN and signed infinity masks must match the reference
including in the halos. The heat capacity, eddy diffusivity, densities,
temperature, magnetic fields, species masses and constants come from the
live model.

In the two-minute reference case the checks cover 91 calls to the rate
routine and 34 to the collision routine. The largest relative discrepancy
is 5.25e-16 (molecular viscosity). See `metrics.tsv` for the 12 field
groups. Absolute errors use each group's native SI units.
