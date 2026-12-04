"""Copy only the native Julia package, run it on Windows, then compare its result externally."""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import platform
import shutil
import subprocess
import tempfile
import time

import numpy as np
from compare_global import compare, read_global

ROOT = Path(__file__).resolve().parents[1]


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main(julia, threads, report):
    if os.name != "nt":
        raise RuntimeError("This validation exercises the native Windows Julia binary")
    staging = Path(tempfile.mkdtemp(prefix="marsgitm-standalone-"))
    package = staging/"package"
    package.mkdir()
    shutil.copy2(ROOT/"Project.toml", package)
    for name in ("src", "data"):
        shutil.copytree(ROOT/name, package/name)
    env = dict(os.environ, PATH=str(julia.parent), JULIA_LOAD_PATH="@;@stdlib",
               JULIA_DEPOT_PATH=str(staging/"depot"), JULIA_PKG_OFFLINE="true")
    out = staging/"global.bin"
    code = ("using MGITM; "
            'all(isnothing(Sys.which(exe)) for exe in ("python","wsl","gfortran","mpirun","GITM")) || '
            'error("unexpected solver executable on PATH"); '
            'println("Julia ", VERSION, ", ", Threads.nthreads(), " threads"); '
            'solution=run_global(); write_global(only(ARGS),solution)')
    started = time.perf_counter()
    done = subprocess.run([julia,"--startup-file=no","--history-file=no","--project=.",
                           "-t",str(threads),"-e",code,str(out)], cwd=package,env=env,
                          encoding="utf-8",capture_output=True)
    wall_s = time.perf_counter()-started
    if done.returncode:
        raise RuntimeError(f"Standalone Julia failed with code {done.returncode}\n{done.stdout}\n{done.stderr}")
    reference = ROOT/"reference/global"
    state, utc, steps, input_digest = read_global(out)
    with np.load(reference/"state.npz", allow_pickle=False) as base:
        compare(base,state,utc,steps,input_digest,reference,staging/"comparison")
    with (staging/"comparison"/"fields.tsv").open() as f:
        fields = list(csv.DictReader(f,delimiter="\t"))
    with (staging/"comparison"/"timesteps.tsv").open() as f:
        dt_error = max(abs(float(v["difference_s"])) for v in csv.DictReader(f,delimiter="\t"))
    result = dict(platform=platform.platform(), julia=done.stdout.strip(), threads=threads,
                  package_contents=["Project.toml","src/","data/"], package_dependencies="Julia standard library",
                  julia_path="runtime bin only", fresh_depot=True, package_offline=True,
                  wall_s_including_startup=round(wall_s,3), steps=len(steps), frames=len(utc),
                  max_absolute_step_difference_s=dt_error,
                  compared_values=state.size, passed_fields=sum(v["passed"]=="True" for v in fields),
                  failed_points=sum(int(v["failed_points"]) for v in fields), uam_sha256=input_digest,
                  original_state_sha256=digest(reference/"state.npz"), standalone_output_sha256=digest(out))
    if (ROOT/"runs/global/julia.bin").exists():
        result["identical_to_workspace_native_binary"] = result["standalone_output_sha256"]==digest(ROOT/"runs/global/julia.bin")
    report.write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8")
    print(json.dumps(result,indent=2))
    print("Isolated run:",staging)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("julia",type=Path,help="Full path to the Windows Julia runtime julia.exe")
    parser.add_argument("--threads",type=int,default=8)
    parser.add_argument("--report",type=Path,default=ROOT/"validation/global_results/standalone_windows.json")
    args = parser.parse_args()
    main(args.julia.resolve(),args.threads,args.report)
