"""Compare the original and Julia cold start immediately before returning from init_msis."""
import argparse
from array import array
from pathlib import Path
import subprocess
import sys

PROJECT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(PROJECT/"reference"))
sys.path.insert(0,str(PROJECT/"validation/live"))
from build import make_recipe
from run import create_run
from live_patch import patch_initialization

FIELDS=(("neutral",12),("ions",8),("ntotal",1),("rho",1),("meanmass",1),("meanion",1),
        ("unit",1),("thermal",1),("te",1),("ti",1))


def build(model,dest,native):
    src=model/"src"
    dest.mkdir()
    init=(src/"init_msis.f90").read_text()
    if native:
        init=patch_initialization(init)
    hook="""
  open(unit=889,file='cold_state.bin',status='new',form='unformatted',access='stream',convert='little_endian')
  write(889) dble(NDensityS(:,:,:,:,1)),dble(IDensityS(:,:,:,:,1)),dble(NDensity(:,:,:,1)), &
             dble(Rho(:,:,:,1)),dble(MeanMajorMass),dble(MeanIonMass),dble(TempUnit),dble(Temperature(:,:,:,1)), &
             dble(eTemperature(:,:,:,1)),dble(iTemperature(:,:,:,1))
  close(889)
"""
    init=init.replace("end subroutine init_msis\n",hook+"end subroutine init_msis\n",1)
    files={"init_msis":init}
    if native:
        files={"JuliaColumnWire":(PROJECT/"validation/live/JuliaColumnWire.f90").read_text(),**files}
    cmd=make_recipe(src,"add_sources.o","-W","add_sources.f90")
    for name,code in files.items():
        file=dest/(name+".f90")
        file.write_text(code)
        args=[str(file) if a=="add_sources.f90" else a for a in cmd if not a.startswith("-J")]
        subprocess.run([*args,"-I"+str(model/"share/include"),"-I"+str(src),"-J"+str(dest),
                        "-ffree-line-length-none","-o",str(dest/(name+".o"))],cwd=src,check=True)
    exe=dest/"GITM.exe"
    args=make_recipe(src,"GITM_general")
    args[args.index("-o")+1]=str(exe)
    args[args.index("init_msis.o")]=str(dest/"init_msis.o")
    if native:
        args.insert(args.index("main.o"),str(dest/"JuliaColumnWire.o"))
    subprocess.run(args,cwd=src,check=True)
    return exe


def main(model,dest,julia):
    dest.mkdir()
    reference=build(model,dest/"fortran",False)
    native=build(model,dest/"julia",True)
    subprocess.run([sys.executable,str(PROJECT/"reference/run.py"),str(model),str(dest/"original_run"),
                    "1d","--binary",str(reference)],check=True)
    split=dest/"julia_run"
    create_run(model,split,"1d")
    subprocess.run([julia,"--startup-file=no",str(Path(__file__).with_name("check_live.jl")),
                    str(native),str(split)],check=True)
    print("field\tall_grid_cells\tmax_abs\tmax_relative")
    with (dest/"original_run/cold_state.bin").open("rb") as a,(split/"cold_state.bin").open("rb") as b:
        for field,count in FIELDS:
            n=25*124*count
            x,y=array("d"),array("d")
            x.fromfile(a,n); y.fromfile(b,n)
            absolute=max(abs(v-w) for v,w in zip(x,y))
            relative=max(abs(v-w)/max(sys.float_info.min,abs(v)) for v,w in zip(x,y))
            if relative>1e-12:
                raise ValueError(f"Cold start differs for {field}: {relative}")
            print(f"{field}\t{n}\t{absolute:.9g}\t{relative:.9g}")
        if a.read(1) or b.read(1):
            raise ValueError("Unexpected cold state size")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("model",type=Path)
    parser.add_argument("destination",type=Path)
    parser.add_argument("--julia",default="julia")
    a=parser.parse_args()
    main(a.model.resolve(),a.destination.resolve(),a.julia)
