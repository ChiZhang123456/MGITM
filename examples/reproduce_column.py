"""Rebuild and verify the same-input column experiment in a fresh Linux workspace."""
import argparse
import hashlib
import importlib.util
import json
from pathlib import Path
import shutil
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]


def module(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    obj = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(obj)
    return obj


def reproduce(work, model, julia):
    if not sys.platform.startswith("linux"):
        raise SystemExit("Run this entry point from Ubuntu/WSL2 or another Linux system.")
    work.mkdir(parents=True)
    if model is None:
        base = work/"fortran-build"
        subprocess.run([sys.executable, ROOT/"reference/build.py", base, "1d"], check=True)
        model = base/"MGITM"
    ref_run = work/"fortran"
    subprocess.run([sys.executable, ROOT/"reference/run.py", model, ref_run, "1d"], check=True)
    # Confirm the locally rebuilt reference, then compare Julia to that same run.
    ref_data = work/"reference-column"
    subprocess.run([sys.executable, ROOT/"reference/pack.py", ref_run, ref_data, "1d"], check=True)
    exe_dir = work/"julia-backend"
    subprocess.run([sys.executable, ROOT/"validation/live/build.py", model, exe_dir], check=True)
    coupled = work/"julia"
    module("reference_run", ROOT/"reference/run.py").create_run(model, coupled, "1d")
    if (ref_run/"UAM.in").read_bytes() != (coupled/"UAM.in").read_bytes():
        raise ValueError("The two run controls differ")
    command = [julia, "--startup-file=no", "--project=" + str(ROOT), ROOT/"examples/run_column.jl",
               exe_dir/"JuliaColumn.exe", coupled]
    result = subprocess.run(command, check=True, text=True, stdout=subprocess.PIPE)
    print(result.stdout, end="")
    out = work/"comparison"
    subprocess.run([sys.executable, ROOT/"validation/compare_column.py", coupled, out, "--reference", ref_data],
                   check=True)
    (out/"operators.txt").write_text(result.stdout.strip() + "\n")
    shutil.copyfile(coupled/"model.stdout", out/"stdout.log")
    shutil.copyfile(coupled/"UA/data/log00000002.dat", out/"time_steps.log")
    files = ["UAM.in", "UA/DataIn/fismdaily.dat", "UA/DataIn/NewMarsAtm_2p5km.txt",
             "UA/DataIn/MarsInitialIonosphere.txt", "UA/DataIn/ALBEDO_ASCII", "UA/DataIn/THERMAL_ASCII"]
    hashes = {}
    for name in files:
        reference_hash = hashlib.sha256((ref_run/name).read_bytes()).hexdigest()
        if hashlib.sha256((coupled/name).read_bytes()).hexdigest() != reference_hash:
            raise ValueError(f"Different input content for {name}")
        hashes[name] = reference_hash
    def version(command):
        return subprocess.check_output(command, text=True).splitlines()[0]
    provenance = dict(input_sha256=hashes, julia=version([julia, "--version"]),
                      fortran=version(["gfortran", "--version"]), mpi=version(["mpifort","--showme:version"]),
                      commits={k: version(["git","-C",str(v),"rev-parse","HEAD"])
                               for k, v in (("MGITM",model),("share",model/"share"),("util",model/"util"))})
    (out/"provenance.json").write_text(json.dumps(provenance, indent=2) + "\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("workspace", type=Path, help="new output directory on a Linux filesystem")
    p.add_argument("--model", type=Path, help="reuse an already compiled pinned Fortran 1D source tree")
    p.add_argument("--julia", default="julia", help="path to a Linux Julia executable")
    args = p.parse_args()
    reproduce(args.workspace.resolve(), args.model.resolve() if args.model else None, args.julia)
