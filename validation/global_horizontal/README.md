# Three-dimensional horizontal dynamics

The passive diagnostic captures inputs and outputs of the first and last horizontal advances on all four ranks of the pinned 16 × 8 × 120 Mars case. It records the 21 transported fields, the beginning-of-step characteristic speeds, the geometry and the two layers of block halos. The two complete 44-field 3DALL outputs from the instrumented run agreed bit for bit with the pristine global run.

In Linux, start from the unmodified four-rank Fortran build and supply a fresh scratch directory.

```sh
python3 validation/global_horizontal/capture.py /path/to/global/MGITM /tmp/mgitm-horizontal-capture
julia --project=. --threads=4 validation/global_horizontal/compare.jl /tmp/mgitm-horizontal-capture/run
```

`compare.jl` checks all center and face distances, replays the block updates from the captured inputs, and compares each scalar and vector halo with its counterpart on the adjacent rank. It also rebuilds the full global column state and calls the public driver’s horizontal update. In the latter check the largest error scaled by max(1, abs(reference)) is 7.05 × 10⁻¹⁶ on the first step and 2.22 × 10⁻¹⁶ on the last. The bulk wind components use m s⁻¹ and the internal temperature uses m² s⁻².
