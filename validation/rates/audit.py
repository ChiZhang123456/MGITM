"""Build a coefficient-by-coefficient audit using the original Mars routines as oracle."""

import argparse
from pathlib import Path
import subprocess
import sys

PROJECT = Path(__file__).resolve().parents[2]
sys.path.insert(0,str(PROJECT/"reference"))
sys.path.insert(0,str(PROJECT/"validation/live"))
from build import make_recipe
from run import create_run
from live_patch import patch_rates


def audit_source(original):
    adapter = patch_rates(original)
    ref = original.replace("subroutine calc_rates(", "subroutine calc_rates_oracle(")
    ref = ref.replace("end subroutine calc_rates\n", "end subroutine calc_rates_oracle\n")
    ref = ref.replace("subroutine calc_collisions(", "subroutine calc_collisions_oracle(")
    ref = ref.replace("end subroutine calc_collisions\n", "end subroutine calc_collisions_oracle\n")
    ref = ref[:ref.index("subroutine calc_viscosity(")]
    # Save the density before the oracle applies its floor. Its post-floor value
    # stays available as the expected answer; Julia sees the original input.
    mark="  call report('calc_rates',2)"
    adapter=adapter.replace(mark, """  real :: prior_ns(-1:nLons+2,-1:nLats+2,-1:nAlts+2,12)
  prior_ns=NDensityS(:,:,:,:,iBlock)
  call calc_rates_oracle(iBlock)
"""+mark)
    adapter=adapter.replace("dble(NDensityS(i,j,:,:,iBlock))", "dble(prior_ns(i,j,:,:))",1)
    adapter=adapter.replace("  IonCollisions=0", "  call calc_collisions_oracle(iBlock)\n  IonCollisions(:,:,:,2:,:)=0")
    verify_rates = """
      call audit(1,reply(3:2+12*h),reshape(dble(NDensityS(i,j,:,:,iBlock)),[12*h]))
      offset=2+12*h
      call audit(2,reply(offset+1:offset+h),dble(MeanMajorMass(i,j,:)))
      call audit(3,reply(offset+h+1:offset+2*h),dble(MeanIonMass(i,j,:)))
      call audit(4,reply(offset+2*h+1:offset+3*h),dble(TempUnit(i,j,:)))
      if (physical==1) then
        offset=offset+3*h
        call audit(5,reply(offset+1:offset+ng),dble(Visc_3D(i,j,0:nAlts+1,iBlock)))
        call audit(6,reply(offset+ng+1:offset+2*ng),dble(ViscCoef(i,j,0:nAlts+1)))
        call audit(7,reply(offset+2*ng+1:offset+3*ng),dble(KappaTemp(i,j,0:nAlts+1,iBlock)))
      endif
"""
    verify_collision = """
      call audit(8,reply(1:h),dble(Collisions(i,j,:,iVIN_)))
      call audit(9,reply(h+1:2*h),dble(Collisions(i,j,:,iVEN_)))
      call audit(10,reply(2*h+1:3*h),dble(e_gyro(i,j,:)))
      call audit(11,reply(3*h+1:4*h),dble(i_gyro(i,j,:)))
      call audit(12,reply(4*h+1:12*h),reshape(dble(IonCollisions(i,j,:,iOP_,:)),[8*h]))
"""
    adapter=adapter.replace("      crn=reply(1)", verify_rates+"      crn=reply(1)")
    adapter=adapter.replace("      Collisions(i,j,:,iVIN_)=reply(1:h)",verify_collision+"      Collisions(i,j,:,iVIN_)=reply(1:h)")
    adapter=adapter.replace("  use ModGITM","  use AuditRates\n  use ModGITM",2)
    mod="""
module AuditRates
  use iso_fortran_env, only: real64
  use ieee_arithmetic
contains
  subroutine audit(label,x,y)
    integer :: label,i
    real(real64) :: x(:),y(:),abserr,relerr,err
    abserr=0
    relerr=0
    do i=1,size(x)
      if (ieee_is_finite(y(i)).and.ieee_is_finite(x(i))) then
        err=abs(x(i)-y(i)); abserr=max(abserr,err); relerr=max(relerr,err/max(tiny(err),abs(y(i))))
      else if (.not. (ieee_is_nan(x(i)).and.ieee_is_nan(y(i))) .and. x(i)/=y(i)) then
        error stop 'Nonfinite transport coefficients disagree'
      endif
    enddo
    write(*,'(a,i3,2es24.14)') 'RATE_AUDIT ',label,abserr,relerr
  end subroutine
end module
"""
    return mod+adapter+ref


def main(model, destination, julia):
    destination.mkdir()
    src=model/"src"
    original=(src/"calc_rates.f90").read_text()
    objects={"JuliaColumnWire":(PROJECT/"validation/live/JuliaColumnWire.f90").read_text(),
             "calc_rates":audit_source(original)}
    for stem,source in objects.items():
        file=destination/(stem+".f90")
        file.write_text(source)
        cmd=[str(file) if x=="add_sources.f90" else x
             for x in make_recipe(src,"add_sources.o","-W","add_sources.f90") if not x.startswith("-J")]
        cmd.extend(["-I"+str(model/"share/include"),"-I"+str(src),"-J"+str(destination),
                    "-ffree-line-length-none","-o",str(destination/(stem+".o"))])
        subprocess.run(cmd,cwd=src,check=True)
    link=make_recipe(src,"GITM_general")
    exe=destination/"GITM.exe"
    link[link.index("-o")+1]=str(exe)
    link[link.index("calc_rates.o")]=str(destination/"calc_rates.o")
    link.insert(link.index("main.o"),str(destination/"JuliaColumnWire.o"))
    subprocess.run(link,cwd=src,check=True)
    run=destination/"run"
    create_run(model,run,"1d")
    worker=Path(__file__).with_name("audit.jl")
    subprocess.run([julia,"--startup-file=no",str(worker),str(exe),str(run)],check=True)
    labels=["neutral_floor","mean_neutral_mass","mean_ion_mass","temperature_unit","molecular_viscosity",
            "viscosity","conductivity","ion_neutral_collision","electron_neutral_collision",
            "electron_gyro","ion_gyro","oxygen_ion_collisions"]
    stats={}
    for line in (run/"stdout.log").read_text().splitlines():
        if line.startswith("RATE_AUDIT"):
            _,label,absolute,relative=line.split()
            row=stats.setdefault(int(label),[0,0.,0.])
            row[0]+=1
            row[1],row[2]=max(row[1],float(absolute)),max(row[2],float(relative))
    if len(stats)!=len(labels) or any(relative>1e-12 for _,_,relative in stats.values()):
        raise ValueError(f"Transport-rate audit failed: {stats}")
    print("field\tcolumn_calls\tmax_abs\tmax_relative")
    for i,label in enumerate(labels,1):
        count,absolute,relative=stats[i]
        print(f"{label}\t{count}\t{absolute:.9g}\t{relative:.9g}")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("model",type=Path)
    parser.add_argument("destination",type=Path)
    parser.add_argument("--julia",default="julia")
    args=parser.parse_args()
    main(args.model.resolve(),args.destination.resolve(),args.julia)
