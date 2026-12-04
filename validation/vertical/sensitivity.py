"""Run a one-ULP perturbation in the pure Fortran column; keep every output."""

import argparse
from pathlib import Path
import struct
import subprocess
import sys

PROJECT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(PROJECT / "validation/live"))
from build import make_recipe, PIN


def build_variant(model, out, statement):
    src = model / "src"
    out.mkdir()
    file = out / "advance_vertical.f90"
    code = (src / file.name).read_text()
    decl = "  integer :: iIon, iSpecies, iAlt, iDim"
    call = "  call advance_vertical_1d\n"
    if code.count(decl) != 1 or code.count(call) != 1:
        raise ValueError("Unexpected Fortran operator")
    code = code.replace(decl, decl + "\n  logical, save :: first_sensitivity_step=.true.")
    file.write_text(code.replace(call, call + "  if(first_sensitivity_step) then\n    " +
                                 statement + "\n    first_sensitivity_step=.false.\n  endif\n"))
    obj = out / "advance_vertical.o"
    recipe = make_recipe(src, "add_sources.o", "-W", "add_sources.f90")
    cmd = [str(file) if arg == "add_sources.f90" else arg for arg in recipe if not arg.startswith("-J")]
    cmd.extend(["-I"+str(model/"share/include"), "-I"+str(src), "-J"+str(out),
                "-ffree-line-length-none", "-o", str(obj)])
    subprocess.run(cmd, cwd=src, check=True)
    exe = out / "GITM.exe"
    link = make_recipe(src, "GITM_general")
    link[link.index("-o")+1] = str(exe)
    link[link.index(obj.name)] = str(obj)
    subprocess.run(link, cwd=src, check=True)
    return exe


def profiles(path):
    layout = struct.Struct("<i60di")
    rows = list(layout.iter_unpack(path.read_bytes()))
    if len(rows) != 124 or any(row[0] != 480 or row[-1] != 480 for row in rows):
        raise ValueError(f"Expected a 120-level MGITM 1DALL snapshot: {path}")
    return [row[1:53] for row in rows[2:-2]]


def run_experiment(model, dest):
    if subprocess.check_output(["git","rev-parse","HEAD"],cwd=model,text=True).strip() != PIN:
        raise ValueError(f"Expected pinned version {PIN}")
    dest.mkdir()
    modes = {
        "baseline": None,
        "control": "Temp(1:nAlts)=Temp(1:nAlts)",
        "temperature": "Temp(1:nAlts)=nearest(Temp(1:nAlts),1.0)",
        "species_wind": "VertVel(1:nAlts,:)=nearest(VertVel(1:nAlts,:),1.0)",
    }
    for name, statement in modes.items():
        exe = model/"src/GITM.exe" if statement is None else build_variant(model,dest/(name+"_build"),statement)
        subprocess.run([sys.executable, str(PROJECT/"reference/run.py"), str(model), str(dest/name),
                        "1d", "--binary", str(exe)], check=True)
    print("case\telapsed_s\tmax_abs_Tn_K\tmax_relative_CO2")
    for seconds, stamp in ((0,"000000"),(30,"000030"),(60,"000100"),(90,"000130"),(120,"000200")):
        frame = Path("UA/data") / f"1DALL_t171121_{stamp}.b0001"
        baseline = profiles(dest/"baseline"/frame)
        for name in ("control","temperature","species_wind"):
            perturbed = profiles(dest/name/frame)
            if name == "control" and baseline != perturbed:
                raise ValueError("No-op Fortran control diverged")
            dt = max(abs(a[16]-b[16]) for a,b in zip(baseline,perturbed))
            dn = max(abs(a[4]-b[4])/a[4] for a,b in zip(baseline,perturbed))
            print(f"{name}\t{seconds}\t{dt:.12g}\t{dn:.12g}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("model", type=Path, help="pinned, built 1D Fortran checkout")
    parser.add_argument("destination", type=Path, help="new build/run directory")
    args = parser.parse_args()
    run_experiment(args.model.resolve(),args.destination.resolve())
