"""Record one physical column on each MPI rank before and after the first 3D source update."""
import argparse
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "validation/live"))
from build import make_recipe


def capture(model, dest):
    dest.mkdir()
    src = model / "src"
    f = (src / "add_sources.f90").read_text()
    f = f.replace("  use ModGITM", "  use ModEUV, only: EuvIonRateS, EuvDissRateS\n  use ModGITM", 1)
    f = f.replace("  logical :: IsFirstTime", "  integer, parameter :: x=3,y=2\n  character(len=80) :: filename\n  logical :: IsFirstTime", 1)
    before = """
     if (iStep == 1) then
        write(filename,'(a,i1,a)') 'source_',iProc,'.bin'
        open(875,file=filename,action='write',form='unformatted',access='stream',convert='little_endian',status='new')
        write(875) dble(dt),dble(tSimulation),dble(Longitude(x,iBlock)),dble(Latitude(y,iBlock))
        write(875) dble(Temperature(x,y,:,iBlock)),dble(Rho(x,y,:,iBlock)),dble(NDensity(x,y,:,iBlock)), &
          dble(Pressure(x,y,:,iBlock)),dble(Gamma(x,y,:,iBlock)),dble(cp(x,y,:,iBlock)), &
          dble(NDensityS(x,y,:,:,iBlock)),dble(IDensityS(x,y,:,:,iBlock)),dble(eTemperature(x,y,:,iBlock)), &
          dble(iTemperature(x,y,:,iBlock)),dble(Velocity(x,y,:,:,iBlock)),dble(VerticalVelocity(x,y,:,:,iBlock))
     endif
"""
    after = """
     if (iStep == 1) then
        write(875) dble(EuvIonRateS(x,y,:,:,iBlock)),dble(EuvDissRateS(x,y,:,:,iBlock)), &
          dble(EuvHeating(x,y,:,iBlock)),dble(LowAtmosRadRate(x,y,:,iBlock)), &
          dble(Emissions(x,y,1:nAlts,iENOUV_,iBlock)),dble(Conduction(x,y,:)),dble(Viscosity(x,y,:,:)), &
          dble(Temperature(x,y,1:nAlts,iBlock)),dble(NDensityS(x,y,1:nAlts,:,iBlock)),dble(IDensityS(x,y,1:nAlts,:,iBlock)), &
          dble(Velocity(x,y,1:nAlts,:,iBlock)),dble(VerticalVelocity(x,y,1:nAlts,:,iBlock)), &
          dble(eTemperature(x,y,1:nAlts,iBlock)),dble(iTemperature(x,y,1:nAlts,iBlock))
        close(875)
     endif
"""
    start_marker, end_marker = "     call calc_GITM_sources(iBlock)", "\n  enddo\n\nend subroutine add_sources"
    assert f.count(start_marker) == f.count(end_marker) == 1
    f = f.replace(start_marker, before + start_marker).replace(end_marker, after + end_marker)
    source, obj, exe = dest / "add_sources.f90", dest / "add_sources.o", dest / "GITM_sources.exe"
    source.write_text(f)
    compile_cmd = [str(source) if token == "add_sources.f90" else token for token in
                   make_recipe(src, obj.name, "-W", source.name) if not token.startswith("-J")]
    subprocess.run([*compile_cmd, "-I"+str(model/"share/include"), "-I"+str(src), "-J"+str(dest),
                    "-ffree-line-length-none", "-o", str(obj)], cwd=src, check=True)
    link = make_recipe(src, "GITM_general")
    link[link.index("-o")+1] = str(exe)
    link[link.index(obj.name)] = str(obj)
    subprocess.run(link, cwd=src, check=True)
    subprocess.run([sys.executable, str(ROOT/"reference/run.py"), str(model), str(dest/"run"),
                    "3d", "--binary", str(exe)], check=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("model",type=Path)
    parser.add_argument("new_destination",type=Path)
    args = parser.parse_args()
    capture(args.model.resolve(),args.new_destination.resolve())
