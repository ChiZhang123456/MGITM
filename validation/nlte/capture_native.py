"""Build an independent Fortran reference for complete, same-input NLTE column calls."""
import argparse
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "validation/live"))
from build import make_recipe

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("model", type=Path)
parser.add_argument("build", type=Path)
args = parser.parse_args()
model, build = args.model.resolve(), args.build.resolve()
src = model / "src"
build.mkdir()
text = (src / "Mars.f90").read_text()
start = text.index("subroutine nlte_tcool(iBlock)")
end = text.index("end subroutine nlte_tcool", start)
body = text[start:end].replace("  implicit none", """  use iso_fortran_env, only: int32, real64
  implicit none
  integer :: unit_native""", 1)
body += """
  open(newunit=unit_native,file='nlte_column.bin',access='stream',form='unformatted',position='append')
  write(unit_native) int(nAlts,int32),int(nSpeciesTotal,int32)
  write(unit_native) real(Altitude_GB(1,1,1:nAlts,iBlock),real64)
  write(unit_native) real(Pressure(1,1,1:nAlts,iBlock),real64)
  write(unit_native) real(TN2(1,1,:),real64)
  write(unit_native) real(NDensityS(1,1,1:nAlts,1:nSpeciesTotal,iBlock),real64)
  write(unit_native) real(Rho(1,1,1:nAlts,iBlock),real64)
  write(unit_native) real(cp(1,1,1:nAlts,iBlock),real64)
  write(unit_native) real(NDensity(1,1,1:nAlts,iBlock),real64)
  write(unit_native) real(RadCoolingRate(1,1,1:nAlts,iBlock),real64)
  close(unit_native)
"""
copy = build / "native_nlte_reference.f90"
copy.write_text(text[:start] + body + text[end:])
cmd = make_recipe(src, "add_sources.o", "-W", "add_sources.f90")
cmd = [str(copy) if w == "add_sources.f90" else w for w in cmd if not w.startswith("-J")]
cmd += ["-I"+str(model/"share/include"), "-I"+str(src), "-J"+str(build),
        "-ffree-line-length-none", "-o", str(build/"planet.o")]
subprocess.run(cmd, cwd=src, check=True)
link = make_recipe(src, "GITM_general")
link[link.index("-o")+1] = str(build/"mgitm-capture")
link[link.index("planet.o")] = str(build/"planet.o")
subprocess.run(link, cwd=src, check=True)
