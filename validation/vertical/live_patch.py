"""Route the pinned Fortran vertical operator through the Julia worker."""

from pathlib import Path


def patch_vertical(source: str) -> str:
    hook = "  call advance_vertical_1d\n"
    if source.count(hook) != 1:
        raise ValueError("unexpected vertical operator entry point")
    helpers = Path(__file__).with_name("write_snapshot.f90").read_text()
    if "subroutine write_vertical_request(" not in source.lower():
        source += "\n" + helpers
    helper = """
subroutine call_julia_vertical()
  use JuliaColumnWire, only: begin_request, request_unit, reply_unit
  use ModVertical
  use iso_fortran_env, only: real64
  implicit none
  real(real64) :: rho(-1:nAlts+2), ns(-1:nAlts+2,nSpecies), vel(-1:nAlts+2,3), &
       temperature(-1:nAlts+2), ions(-1:nAlts+2,nIonsAdvect), vi(-1:nAlts+2,3), &
       ws(-1:nAlts+2,nSpecies)
  call begin_request(2)
  call write_vertical_request(request_unit)
  flush(request_unit)
  read(reply_unit) rho, ns, vel, temperature, ions, vi, ws
  LogRho=rho
  LogNS=ns
  Vel_GD=vel
  Temp=temperature
  LogINS=ions
  IVel=vi
  VertVel=ws
end subroutine call_julia_vertical
"""
    return source.replace(hook, "  call call_julia_vertical()\n") + helper
