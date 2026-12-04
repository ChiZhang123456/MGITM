subroutine calc_timestep_vertical
  use ModGITM
  use ModInputs
  use ModTime
  use JuliaColumnWire
  use iso_fortran_env, only: int32, real64
  implicit none
  real(real64) :: reply(nAlts+3)
  call begin_request(11)
  write(request_unit) int([nAlts,nSpecies,merge(1,0,UseIonAdvection)],int32), real(Cfl,real64), &
       real(EndTime-CurrentTime,real64), real(Temperature(1,1,0:nAlts+1,1),real64), &
       real(Gamma(1,1,0:nAlts+1,1),real64), real(VerticalVelocity(1,1,0:nAlts+1,:,1),real64), &
       real(IVelocity(1,1,1:nAlts,iUp_,1),real64), real(dAlt_GB(1,1,1:nAlts,1),real64)
  flush(request_unit)
  read(reply_unit) reply
  cMax_GDB(1,1,0:nAlts+1,iUp_,1) = reply(1:nAlts+2)
  Dt = min(Dt,real(reply(nAlts+3)))
end subroutine calc_timestep_vertical

subroutine calc_timestep_horizontal
  error stop "horizontal CFL routine requested by a one-column backend"
end subroutine calc_timestep_horizontal
