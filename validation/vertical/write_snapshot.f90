! Diagnostic only. Snapshot one ModVertical column immediately before or
! after advance_vertical_1d, including both ghost cells at each boundary.
subroutine write_vertical_snapshot(filename)
  implicit none
  character(len=*), intent(in) :: filename
  integer :: unit
  open(newunit=unit, file=filename, status='replace', access='stream', &
       form='unformatted', action='write', convert='little_endian')
  call write_vertical_request(unit)
  close(unit)
end subroutine write_vertical_snapshot

subroutine write_vertical_request(unit)
  use iso_fortran_env, only: int32, real64
  use ModVertical
  use ModGITM, only: Dt
  use GITM_planet, only: Mass, VertTau
  use ModInputs, only: UseDamping, UseCoriolis, UseNeutralFriction, &
       UseStressHeating, UseBoquehoAndBlelly, BetaLimiter, MaximumVerticalVelocity
  implicit none
  integer, intent(in) :: unit
  write(unit) int([1,nAlts,nSpecies,nIonsAdvect,storage_size(Dt)],int32)
  write(unit) int(merge(1,0,[UseDamping, UseCoriolis, UseNeutralFriction, &
       UseStressHeating, UseBoquehoAndBlelly]),int32)
  write(unit) real([Dt, BetaLimiter, MaximumVerticalVelocity, Centrifugal, Coriolis],real64)
  write(unit) real(Mass(1:nSpecies),real64), real(Altitude_G,real64), real(Gravity_G,real64), &
       real(dAlt_C,real64), real(InvRadialDistance_C,real64), real(cMax,real64), &
       real(EddyCoef_1d(1:nAlts),real64), real(ViscCoef_1d,real64), &
       real(MeanMajorMass_1d(1:nAlts),real64), real(Gamma_1d(1:nAlts),real64), real(VertTau,real64)
  write(unit) real(LogRho,real64), real(LogNS,real64), real(Vel_GD,real64), real(Temp,real64), &
       real(LogINS,real64), real(IVel,real64), real(VertVel,real64)
end subroutine write_vertical_request
