"""Create a fresh M-GITM run directory and run a pinned binary."""
import argparse
import os
from pathlib import Path
import re
import subprocess


def create_run(model, dest, mode):
    dest.mkdir()
    ua = dest / "UA"
    ua.mkdir()
    for name in ("data", "restartOUT"):
        (ua / name).mkdir()
        (dest / name).symlink_to(ua / name, target_is_directory=True)
    (ua / "restartIN").symlink_to(ua / "restartOUT", target_is_directory=True)
    for sub in (ua, dest):
        (sub / "DataIn").symlink_to(model / "srcData", target_is_directory=True)
    (dest / "restartIN").symlink_to(ua / "restartIN", target_is_directory=True)
    (dest / "EIE").symlink_to(model / "util/EMPIRICAL/srcIE/data", target_is_directory=True)
    text = (model / "srcData/UAM.mars.in.3d").read_text()
    if mode == "1d":
        text = re.sub(r"(?ms)^#GRID\n.*?\n\s*\n", "#GRID\n1\n1\n0.0\n0.0\n65.0\n65.0\n\n", text)
        text = text.replace("3600\t\tdt for output", "30\t\tdt for output")
    (dest / "UAM.in").write_text(text)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("model", type=Path)
    parser.add_argument("destination", type=Path)
    parser.add_argument("mode", choices=("1d", "3d"))
    parser.add_argument("--binary", type=Path)
    ns = parser.parse_args()
    model, dest = ns.model.resolve(), ns.destination.resolve()
    create_run(model, dest, ns.mode)
    exe = (ns.binary or model / "src/GITM.exe").resolve()
    env = dict(os.environ, OMPI_ALLOW_RUN_AS_ROOT="1", OMPI_ALLOW_RUN_AS_ROOT_CONFIRM="1")
    # Upstream calls MPI_Finalize only in 3D. Run its single-column executable
    # directly as a singleton to avoid Open MPI treating normal exit as an abort.
    command = ["mpirun", "-np", "4", str(exe)] if ns.mode == "3d" else [str(exe)]
    with (dest / "stdout.log").open("w") as stream:
        subprocess.run(command,
                       cwd=dest, env=env, stdout=stream, stderr=subprocess.STDOUT, check=True)
