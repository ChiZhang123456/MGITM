"""Link the Julia column adapter against a built, uninstrumented pinned 1D MGITM."""
import argparse
import importlib.util
from pathlib import Path
import re
import shlex
import subprocess

HERE = Path(__file__).resolve().parent
PIN = "278544ca392c4498e0c195765399ea4fde77b1a5"


def patch(module_name, function, text):
    script = HERE.parent / module_name / "live_patch.py"
    spec = importlib.util.spec_from_file_location(module_name + "_adapter", script)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return getattr(module, function)(text)


def make_recipe(src, target, *flags):
    output = subprocess.check_output(
        ["make", "-sn", *flags, target], cwd=src, text=True
    ).replace("\\\n", " ")
    return shlex.split(output.strip())


def build(model, dest, operators):
    src = model / "src"
    revision = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=model, text=True).strip()
    if revision != PIN:
        raise ValueError(f"Build requires pinned MGITM {PIN}, found {revision}")
    grid = (src / "ModSize.f90").read_text()
    if not all(re.search(rf"\b{dim}\s*=\s*1\b", grid, re.I) for dim in ("nLons", "nLats")):
        raise ValueError("Build the 1D Fortran geometry first")
    dest.mkdir(parents=True)
    sources = {"JuliaColumnWire": (HERE / "JuliaColumnWire.f90").read_text(),
               "main": (HERE / "main.f90").read_text(),
               "calc_timestep": (HERE / "calc_timestep.f90").read_text(),
               "add_sources": (HERE / "add_sources.f90").read_text()}
    for name, routine in (("vertical", "advance_vertical"), ("chemistry", "calc_chemistry"),
                          ("conduction", "calc_conduction"), ("euv", "calc_euv"),
                          ("mars_forcing", "planet"), ("irradiance", "calc_euv"), ("mixture", "calc_pressure"),
                          ("rates", "calc_rates"), ("lower_radiation", "planet"), ("nlte", "planet"),
                          ("geometry", "calc_physics"), ("initialization", "init_msis")):
        if name in operators:
            original = sources.get(routine) or (src / (routine + ".f90")).read_text()
            sources[routine] = patch(name, "patch_" + name, original)
            if name == "nlte":
                sources[routine] = patch(name, "patch_nlte_populations", sources[routine])
                sources[routine] = patch(name, "patch_nlte_coefficients", sources[routine])
                sources[routine] = patch(name, "patch_nlte_optics", sources[routine])
            if name == "geometry":
                planet = sources.get("planet") or (src / "planet.f90").read_text()
                sources["planet"] = patch(name, "patch_season", planet)
    # Reuse the configured compiler, REAL kind, optimization and linker flags.
    template = make_recipe(src, "add_sources.o", "-W", "add_sources.f90")
    for name, source in sources.items():
        f = dest / (name + ".f90")
        f.write_text(source)
        command = [str(f) if token == "add_sources.f90" else token for token in template]
        command = [flag for flag in command if not flag.startswith("-J")]
        command.extend(["-I" + str(model / "share/include"), "-I" + str(src),
                        "-J" + str(dest), "-ffree-line-length-none", "-o", str(dest / (name + ".o"))])
        subprocess.run(command, cwd=src, check=True)
    exe = dest / "JuliaColumn.exe"
    link = make_recipe(src, "GITM_general")
    link[link.index("-o") + 1] = str(exe)
    for i, arg in enumerate(link):
        if arg.endswith(".o") and Path(arg).stem in sources:
            link[i] = str(dest / arg)
    link.insert(link.index(str(dest / "main.o")), str(dest / "JuliaColumnWire.o"))
    subprocess.run(link, cwd=src, check=True)
    return exe


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("model", type=Path)
    p.add_argument("destination", type=Path)
    operators = ["vertical", "chemistry", "conduction", "euv", "mars_forcing", "irradiance", "mixture",
                 "rates", "lower_radiation", "nlte", "geometry", "initialization"]
    p.add_argument("--operators", nargs="*", choices=operators, default=operators,
                   help="additional Julia operators beyond the source update")
    args = p.parse_args()
    print(build(args.model.resolve(), args.destination.resolve(), args.operators))
