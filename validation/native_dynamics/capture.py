"""Capture split-source inputs and the complete resulting step from the unchanged Fortran solver."""
import argparse
from pathlib import Path
import subprocess
import sys

PROJECT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(PROJECT/"validation/live"))
from build import make_recipe


def main(model,dest):
    dest.mkdir()
    src=model/"src"
    source=(src/"add_sources.f90").read_text()
    anchor="     call calc_GITM_sources(iBlock)"
    if source.count(anchor)!=1:
        raise ValueError("Unexpected Fortran source state")
    start="""
     open(unit=871,file='source_first.bin',form='unformatted',access='stream',convert='little_endian',status='new')
     write(871) dble(Dt),dble(LowAtmosRadRate(1,1,1:nAlts,1)),dble(RadCoolingRate(1,1,1:nAlts,1)), &
       dble(EuvHeating(1,1,1:nAlts,1)),dble(ChemicalHeatingRate(1,1,:)), &
       dble(NDensityS(1,1,1:nAlts,:,1)),dble(IDensityS(1,1,1:nAlts,:,1)), &
       dble(Conduction(1,1,:)),dble(Viscosity(1,1,:,:)),dble(OCooling(1,1,:)), &
       dble(GWDrag(1,1,1:nAlts,1:2,1)),dble(GW_net_heating(1,1,1:nAlts,1)), &
       dble(Temperature(1,1,-1:0,1))
"""
    finish="""
    write(871) dble(Temperature(1,1,:,1)),dble(TempUnit(1,1,:)),dble(Rho(1,1,:,1)), &
       dble(NDensity(1,1,:,1)),dble(VerticalVelocity(1,1,:,:,1)),dble(Velocity(1,1,:,:,1)), &
       dble(iTemperature(1,1,:,1)),dble(eTemperature(1,1,:,1))
    close(871)
"""
    source=source.replace(anchor,anchor+"\n     if (iStep==1) then\n"+start+"\n     endif")
    mark="end subroutine add_sources"
    source=source.replace(mark,"  if (iStep==1) then\n"+finish+"  endif\n"+mark)
    file=dest/"add_sources.f90"
    file.write_text(source)
    obj=dest/"add_sources.o"
    cmd=[str(file) if a=="add_sources.f90" else a for a in
         make_recipe(src,"add_sources.o","-W","add_sources.f90") if not a.startswith("-J")]
    subprocess.run([*cmd,"-I"+str(model/"share/include"),"-I"+str(src),"-J"+str(dest),
                    "-ffree-line-length-none","-o",str(obj)],cwd=src,check=True)
    exe=dest/"GITM.exe"
    args=make_recipe(src,"GITM_general")
    args[args.index("-o")+1]=str(exe)
    args[args.index("add_sources.o")]=str(obj)
    subprocess.run(args,cwd=src,check=True)
    subprocess.run([sys.executable,str(PROJECT/"reference/run.py"),str(model),str(dest/"run"),
                    "1d","--binary",str(exe)],check=True)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("model",type=Path)
    p.add_argument("destination",type=Path)
    a=p.parse_args()
    main(a.model.resolve(),a.destination.resolve())
