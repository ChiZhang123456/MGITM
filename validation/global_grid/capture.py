"""Build an isolated four-rank executable to audit coordinates, exchanged halos and CFL."""
import argparse
from pathlib import Path
import subprocess
import sys

root = Path(__file__).resolve().parents[2]
sys.path.insert(0,str(root/"validation/live"))
from build import make_recipe

parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument("model",type=Path)
parser.add_argument("dest",type=Path)
args=parser.parse_args()
src=args.model.resolve()/"src"
dest=args.dest.resolve()
dest.mkdir()
compile_cmd=make_recipe(src,"add_sources.o","-W","add_sources.f90")
link=make_recipe(src,"GITM_general")
for name in ("calc_timestep","exchange_messages_sphere"):
    source=(src/(name+".f90")).read_text()
    source=source.replace("  implicit none","""  use iso_fortran_env, only: real64
  implicit none
  character(len=40) :: audit_filename
  integer :: audit_unit
""",1)
    if name=="calc_timestep":
        at=source.index("  Dt = min(Dt, DtHorizontal)")
        diagnostic="""
  write(audit_filename,'(a,i0,a)') 'grid_cfl_',iProc,'.bin'
  open(newunit=audit_unit,file=audit_filename,form='unformatted',access='stream',position='append')
  write(audit_unit) real([dt,DtHorizontal,DtEnd],real64)
  close(audit_unit)
"""
    else:
        at=source.index('  call end_timing("Message Pass")')
        diagnostic="""
  write(audit_filename,'(a,i0,a)') 'grid_halo_',iProc,'.bin'
  open(newunit=audit_unit,file=audit_filename,form='unformatted',access='stream',position='append')
  write(audit_unit) real(Longitude(:,1),real64),real(Latitude(:,1),real64)
  write(audit_unit) real(SurfaceAlbedo(1:nLons,1:nLats,1),real64),real(tinertia(1:nLons,1:nLats,1),real64)
  write(audit_unit) real(Rho(:,:,50,1),real64),real(Velocity(:,:,50,:,1),real64),real(VerticalVelocity(:,:,50,1,1),real64)
  close(audit_unit)
"""
    copy=dest/(name+".f90")
    copy.write_text(source[:at]+diagnostic+source[at:])
    obj=dest/(name+".o")
    cmd=[str(copy) if w=="add_sources.f90" else w for w in compile_cmd if not w.startswith("-J")]
    cmd+=["-I"+str(src.parent/"share/include"),"-I"+str(src),"-J"+str(dest),"-ffree-line-length-none","-o",str(obj)]
    subprocess.run(cmd,cwd=src,check=True)
    link[link.index(name+".o")]=str(obj)
link[link.index("-o")+1]=str(dest/"mgitm-grid")
subprocess.run(link,cwd=src,check=True)
