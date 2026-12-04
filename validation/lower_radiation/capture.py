"""Build a copy of the Fortran solver with binary lower-atmosphere radiation inputs and outputs recorded."""
import argparse
import importlib.util
from pathlib import Path
import subprocess
from live_patch import trace_lower


def build_trace(model, out, optimization=None):
    here = Path(__file__).resolve().parent
    spec = importlib.util.spec_from_file_location("live_builder", here.parent / "live/build.py")
    builder = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(builder)
    src = model / "src"
    out.mkdir()
    source = out / "planet.f90"
    source.write_text(trace_lower((src / "planet.f90").read_text()))
    command = builder.make_recipe(src, "planet.o", "-W", "planet.f90")
    command = [str(source) if token == "planet.f90" else token for token in command if not token.startswith("-J")]
    if optimization is not None:
        command = [token for token in command if not token.startswith("-O")]
        command.append("-O" + str(optimization))
    command.extend(["-I" + str(src), "-I" + str(model / "share/include"), "-J" + str(out),
                    "-ffree-line-length-none", "-o", str(out / "planet.o")])
    subprocess.run(command, cwd=src, check=True)
    link = builder.make_recipe(src, "GITM_general")
    link[link.index("-o") + 1] = str(out / "GITM-lower-trace.exe")
    link[link.index("planet.o")] = str(out / "planet.o")
    subprocess.run(link, cwd=src, check=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("model", type=Path)
    p.add_argument("out", type=Path)
    p.add_argument("--optimization", choices=("0", "3"), help="override optimization for the planet operator only")
    args = p.parse_args()
    build_trace(args.model.resolve(), args.out.resolve(), args.optimization)
