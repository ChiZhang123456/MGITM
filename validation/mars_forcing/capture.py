"""Build a fresh executable for recording or replacing the three Mars closures."""
import argparse
import importlib.util
from pathlib import Path
import subprocess
import sys

from live_patch import patch_mars_forcing

base = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(base / "validation/live"))
from build import make_recipe

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("model", type=Path)
parser.add_argument("destination", type=Path)
parser.add_argument("--live", action="store_true", help="replace each closure by a Julia peer request")
parser.add_argument("--nlte", action="store_true", help="capture/replace the NLTE radiative closure")
parser.add_argument("--populations", action="store_true", help="capture/replace the isotope population solve")
parser.add_argument("--rates", action="store_true", help="capture/replace isotope rate/heat calculations")
parser.add_argument("--optics", action="store_true", help="capture/replace NLTE transmission integrals")
ns = parser.parse_args()
model, out = ns.model.resolve(), ns.destination.resolve()
out.mkdir()
src = model / "src"
copy = out / "mars_forcing_capture.f90"
patch = patch_mars_forcing
if ns.nlte or ns.populations or ns.rates or ns.optics:
    spec = importlib.util.spec_from_file_location("nlte_patch", base / "validation/nlte/live_patch.py")
    nlte = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(nlte)
    def patch(text, capture):
        if ns.nlte:
            text = nlte.patch_nlte(text, capture=capture)
        if ns.populations:
            text = nlte.patch_nlte_populations(text, capture=capture)
        if ns.rates:
            text = nlte.patch_nlte_coefficients(text, capture=capture)
        if ns.optics:
            text = nlte.patch_nlte_optics(text, capture=capture)
        return text
copy.write_text(patch((src / "Mars.f90").read_text(), capture=not ns.live))
command = make_recipe(src, "add_sources.o", "-W", "add_sources.f90")
def compile_object(source, name):
    args = [str(source) if f == "add_sources.f90" else f for f in command if not f.startswith("-J")]
    args += ["-I" + str(model / "share/include"), "-I" + str(src), "-J" + str(out),
             "-ffree-line-length-none", "-o", str(out / name)]
    subprocess.run(args, cwd=src, check=True)
if ns.live:
    compile_object(base / "validation/live/JuliaColumnWire.f90", "JuliaColumnWire.o")
compile_object(copy, "planet.o")
link = make_recipe(src, "GITM_general")
link[link.index("-o") + 1] = str(out / "mgitm-capture")
link[link.index("planet.o")] = str(out / "planet.o")
if ns.live:
    link.insert(link.index("main.o"), str(out / "JuliaColumnWire.o"))
subprocess.run(link, cwd=src, check=True)
