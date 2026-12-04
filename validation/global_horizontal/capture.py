"""Capture the first and final pre/post horizontal substeps of a pristine four-rank run."""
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
    srcname="advance_horizontal.f90"
    data=(src/srcname).read_text()
    data=data.replace("  use ModConstants, only : pi","  use ModTime, only: iStep\n  use ModConstants, only : pi",1)
    data=data.replace("  integer :: iAlt,","  character(len=100) :: tracepath\n  integer :: iAlt,",1)
    anchor="     call horizontal_solver"
    if data.count(anchor)!=1:
        raise ValueError("Unexpected upstream source")
    data=data.replace(anchor,"""
     if (iStep == 1 .or. iStep == 28) then
        if (iAlt == 1) then
           write(tracepath,'(a,i2.2,a,i1,a)') 'horizontal_',iStep,'_',iProc,'.bin'
           open(871,file=tracepath,action='write',form='unformatted',access='stream',convert='little_endian',status='new')
           write(871) dble(dt),dble(Longitude(:,iBlock)),dble(Latitude(:,iBlock))
        endif
        write(871) dble(Rho_C),dble(Temp_C),dble(Vel_CD),dble(Num_CV),dble(VertVel_CV),dble(gamma_C), &
           dble(cMax_GDB(:,:,iAlt,iEast_,iBlock)),dble(cMax_GDB(:,:,iAlt,iNorth_,iBlock)), &
           dble(RadialDistance_GB(1,1,iAlt,iBlock)),dble(DLonDist_FB(:,:,iAlt,iBlock)), &
           dble(DLatDist_FB(:,:,iAlt,iBlock)),dble(DLonDist_GB(:,:,iAlt,iBlock)),dble(DLatDist_GB(:,:,iAlt,iBlock))
     endif
     call horizontal_solver
     if (iStep == 1 .or. iStep == 28) then
        write(871) dble(NewRho_C),dble(NewTemp_C),dble(NewVel_CD),dble(NewNum_CV),dble(NewVertVel_CV)
        if (iAlt == nAlts) close(871)
     endif""")
    source=dest/srcname
    source.write_text(data)
    obj=dest/"advance_horizontal.o"
    cmd=[str(source) if arg==srcname else arg for arg in
         make_recipe(src,obj.name,"-W",srcname) if not arg.startswith("-J")]
    subprocess.run([*cmd,"-I"+str(model/"share/include"),"-I"+str(src),"-J"+str(dest),
                    "-ffree-line-length-none","-o",str(obj)],cwd=src,check=True)
    exe=dest/"GITM.exe"
    link=make_recipe(src,"GITM_general")
    link[link.index("-o")+1]=str(exe)
    link[link.index(obj.name)]=str(obj)
    subprocess.run(link,cwd=src,check=True)
    subprocess.run([sys.executable,str(PROJECT/"reference/run.py"),str(model),str(dest/"run"),
                    "3d","--binary",str(exe)],check=True)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("model",type=Path)
    p.add_argument("destination",type=Path)
    a=p.parse_args()
    main(a.model.resolve(),a.destination.resolve())
