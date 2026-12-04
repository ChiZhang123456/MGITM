"""Build a separate, instrumented one-column executable using existing baseline objects."""
import argparse
from pathlib import Path
import shutil
import subprocess
import sys

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("model", type=Path)
parser.add_argument("outdir", type=Path)
parser.add_argument("--every-vertical-step", action="store_true",
                    help="capture every vertical update in the diagnostic run")
args = parser.parse_args()
model, out = args.model.resolve(), args.outdir.resolve()
out.mkdir()
project = Path(__file__).resolve().parents[1]
src = model / "src"
vertical = out / "advance_vertical.f90"
chemistry = out / "calc_chemistry.f90"
shutil.copyfile(src / "advance_vertical.f90", vertical)
subprocess.run([sys.executable, str(project / "validation/vertical/instrument.py"), str(vertical)] +
               (["--every-step"] if args.every_vertical_step else []), check=True)
subprocess.run([sys.executable, str(project / "validation/chemistry/instrument.py"),
                str(src / "calc_chemistry.Mars.f90"), str(chemistry)], check=True)
for f in (vertical, chemistry):
    subprocess.run(["gfortran", "-I" + str(model / "share/include"), "-I" + str(src), "-J" + str(out),
                    "-c", "-w", "-cpp", "-fallow-argument-mismatch", "-DTESTACC", "-frecord-marker=4",
                    "-fdefault-real-8", "-fdefault-double-8", "-O3", str(f)], cwd=out, check=True)
target = out / "GITM-trace.exe"
subprocess.run(["make", "GITM_general", "EXE=" + str(target),
                "OBJECTS_EXE=" + " ".join(str(p) if p.stem not in ("advance_vertical", "calc_chemistry")
                                          else str(out / p.name)
                                          for p in sorted(src.glob("*.o")) if p.stem != "PostProcess")],
               cwd=src, check=True)
