"""Validate native Fortran records and save physical cells with all assigned fields."""
import argparse
from datetime import datetime
from pathlib import Path
import re
import shutil

import numpy as np


def read_block(path, column):
    width = 60 if column else 44
    dtype = np.dtype([("begin", "<i4"), ("values", "<f8", width), ("end", "<i4")])
    raw = np.fromfile(path, dtype)
    if not np.all((raw["begin"] == width * 8) & (raw["end"] == width * 8)):
        raise ValueError(f"Invalid Fortran record markers: {path}")
    if column:
        return raw["values"].reshape(124, 1, 1, 60)[2:-2, :, :, :52]
    return raw["values"].reshape(124, 8, 12, 44)[2:-2, 2:-2, 2:-2, :]


def load_frame(header, column):
    blocks = [read_block(path, column) for path in sorted(header.parent.glob(header.stem + ".b*"))]
    if column:
        result, = blocks
    else:
        sw, se, nw, ne = blocks
        result = np.concatenate([np.concatenate([sw, se], axis=2), np.concatenate([nw, ne], axis=2)], axis=1)
    if not np.isfinite(result).all():
        raise ValueError(f"Nonfinite interior state in {header}")
    if np.any(np.diff(result[0, 0, :, 0]) <= 0) or np.any(np.diff(result[0, :, 0, 1]) <= 0):
        raise ValueError(f"Block order is inconsistent with east longitude and latitude in {header}")
    if np.any(np.diff(result[:, 0, 0, 2]) <= 0):
        raise ValueError(f"Invalid altitude order in {header}")
    return result


def read_timestamp(path):
    words = path.read_text().split(" TIME\n", 1)[1].split(" VERSION", 1)[0]
    parts = re.findall(r"^\s*(\d+)\s+(Year|Month|Day|Hour|Minute|Second|Millisecond)\b", words, re.M)
    if [name for _, name in parts] != ["Year", "Month", "Day", "Hour", "Minute", "Second", "Millisecond"]:
        raise ValueError(f"Invalid native TIME block: {path}")
    *ymdhms, ms = [int(number) for number, _ in parts]
    timestamp = datetime(*ymdhms, ms * 1000)
    nominal = datetime.strptime(path.stem.split("_t")[1], "%y%m%d_%H%M%S")
    if timestamp.replace(microsecond=0) != nominal:
        raise ValueError(f"Header and truncated filename disagree: {path}")
    return timestamp


def pack(run, dest, mode):
    column = mode == "1d"
    dest.mkdir()
    data = run / "UA/data"
    headers = sorted(data.glob("*DALL*.header"))
    times = [read_timestamp(path) for path in headers]
    arrays = [load_frame(path, column) for path in headers]
    elapsed = [(t - times[0]).total_seconds() for t in times]
    if any(b <= a for a, b in zip(times, times[1:])) or [int(x) for x in elapsed] != (
            [0, 30, 60, 90, 120] if column else [0, 120]):
        raise ValueError(f"Unexpected simulation timestamps: {times}")
    variables = headers[0].read_text().split("VARIABLE LIST", 1)[1].split(" END", 1)[0]
    labels = [v.strip() for v in re.findall(r"^\s*\d+\s+([^\n]+)$", variables, re.M)]
    if column:
        labels += ["Solar Zenith Angle (rad)"]
    state = np.stack(arrays)
    if len(labels) != state.shape[-1]:
        raise ValueError("Native variable list does not match the selected fields")
    np.savez_compressed(dest / "state.npz", state=state, variables=np.asarray(labels),
                        elapsed_s=elapsed, utc=np.asarray([t.isoformat() + "Z" for t in times]))
    for source in (run / "UAM.in", run / "stdout.log", data / "log00000002.dat"):
        shutil.copyfile(source, dest / source.name)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path)
    parser.add_argument("destination", type=Path)
    parser.add_argument("mode", choices=("1d", "3d"))
    args = parser.parse_args()
    pack(args.run, args.destination, args.mode)
