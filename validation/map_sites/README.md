# Independent Fortran column map verification

Each of the 128 sites uses the longitude and latitude of a cell center in the archived 16 × 8 global grid. Both models start from physical input tables and evolve each column independently to 2017-11-21 00:02:00 UTC. Every original Fortran input uses `data/cases/column.in` with the four coordinates under `#GRID` set to the site.

From the project root, using a pristine 1 × 1 × 120 build prepared with `reference/build.py`, run the following command in Linux. It requires NumPy. The scratch parent must exist, and a new scratch directory is generated on every invocation.

```sh
python3 validation/map_sites/original.py /path/to/pristine/MGITM --scratch /tmp --workers 6
```

Run the independent Julia solutions on Windows, then compare using Python with NumPy.

```powershell
julia --project=. --threads=4 examples/run_native_map.jl data/cases/column.in validation/native_results/map.tsv runs/windows/map_fields.bin
julia --project=. --threads=4 validation/map_sites/samples.jl
python validation/map_sites/compare.py
```

`runs/map_original/original.npz` stores final Fortran values with axes latitude, longitude, altitude and field. The six sample trajectories have axes site, output time, altitude and field. The archive includes their zero-based latitude/longitude grid indices, UTCs and elapsed seconds. The selected sites sample the dayside, nightside, both polar regions, and the terminator. `original_run.json` records the binary checksum, source commit, worker count and runtime.

The field comparisons use the same absolute and relative tolerances as the main column benchmark. Each field report preserves its error magnitude, unit and worst absolute-error location. The hot O column integral uses the overlap of each altitude cell with 100 to 250 km and reports O atoms m⁻² s⁻¹.
