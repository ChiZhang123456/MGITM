"""Verify the pure Julia Windows trajectory against the archived original Fortran column."""
import argparse
import hashlib
from datetime import datetime
from pathlib import Path

import numpy as np

from compare_column import ROOT, FIELDS, compare_arrays


def read_native(path):
    with path.open(encoding="utf-8") as f:
        digest = f.readline().strip().removeprefix("# uam_sha256 ")
        steps = f.readline().strip().split()
        if steps[:2] != ["#", "steps"] or int(steps[2]) <= 0:
            raise ValueError("Missing native step count")
        names = f.readline().rstrip().split("\t")
        if names != ["utc", "elapsed_s", *FIELDS]:
            raise ValueError("Unexpected native field order")
        data = np.loadtxt(f, dtype=str, delimiter="\t", ndmin=2)
    stamps, indices = np.unique(data[:, 0], return_index=True)
    if not np.array_equal(indices, np.arange(len(stamps)) * 120):
        raise ValueError("Expected exactly 120 contiguous levels per UTC frame")
    dates = [datetime.fromisoformat(x.removesuffix("Z")) for x in stamps]
    utc = np.asarray([d.isoformat() + "Z" for d in dates])
    elapsed = np.asarray([(d - dates[0]).total_seconds() for d in dates])
    return data[:, 2:].astype(float).reshape(-1, 120, len(FIELDS)), elapsed, utc, digest


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--column", type=Path, default=ROOT/"runs/windows/column.tsv")
    p.add_argument("--uam", type=Path, default=ROOT/"data/cases/column.in")
    p.add_argument("--reference", type=Path, default=ROOT/"reference/column")
    p.add_argument("--out", type=Path, default=ROOT/"validation/native_results")
    args = p.parse_args()
    digest = lambda path: hashlib.sha256(path.read_bytes()).hexdigest()
    if digest(args.uam) != digest(args.reference/"UAM.in"):
        raise ValueError("The supplied native case and Fortran UAM inputs differ")
    b, times, utc, actual_digest = read_native(args.column)
    if actual_digest != digest(args.uam):
        raise ValueError("The recorded native input checksum differs from the supplied case")
    with np.load(args.reference/"state.npz", allow_pickle=False) as base:
        compare_arrays(base, b, times, utc, args.out, digest(args.uam))


if __name__ == "__main__":
    main()
