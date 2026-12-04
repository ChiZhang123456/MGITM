"""Build a copy of the Fortran solver with binary EUV inputs and outputs recorded."""
import argparse
import importlib.util
from pathlib import Path
import subprocess
from live_patch import trace_euv


def build_trace(model, out):
    here = Path(__file__).resolve().parent
    spec = importlib.util.spec_from_file_location("live_builder", here.parent / "live/build.py")
    builder = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(builder)
    src = model / "src"
    out.mkdir()
    source = out / "calc_euv.f90"
    source.write_text(trace_euv((src / "calc_euv.f90").read_text()))
    command = builder.make_recipe(src, "calc_euv.o", "-W", "calc_euv.f90")
    command = [str(source) if token == "calc_euv.f90" else token for token in command if not token.startswith("-J")]
    command.extend(["-I" + str(src), "-I" + str(model / "share/include"), "-J" + str(out),
                    "-ffree-line-length-none", "-o", str(out / "calc_euv.o")])
    subprocess.run(command, cwd=src, check=True)
    link = builder.make_recipe(src, "GITM_general")
    link[link.index("-o") + 1] = str(out / "GITM-EUV-trace.exe")
    link[link.index("calc_euv.o")] = str(out / "calc_euv.o")
    subprocess.run(link, cwd=src, check=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("model", type=Path)
    p.add_argument("out", type=Path)
    args = p.parse_args()
    build_trace(args.model.resolve(), args.out.resolve())
