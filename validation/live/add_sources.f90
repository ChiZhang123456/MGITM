! Port of the state updates in src/add_sources.f90 for one Mars column.
! calc_GITM_sources evaluates the radiative and other driving terms on the
! live state. It invokes the selected chemistry implementation before returning.
subroutine add_sources
  use ModGITM
  use ModTime
  use ModSources
  use ModInputs
  use JuliaColumnWire
  use iso_fortran_env, only: int32
  implicit none
  integer :: iBlock, nz
  if (.not. IsMars .or. .not. Is1D .or. UseMHDField .or. nBlocks /= 1) &
       error stop 'Julia column requires one Mars column and UseMHDField=F'
  iBlock = 1
  nz = nAlts
  call calc_GITM_sources(iBlock)
  call begin_request(1)
  write(request_unit) int(nz,int32), int(nSpecies,int32), int(storage_size(Dt)/8,int32)
  write(request_unit) dble(Dt), dble(Temperature(1,1,0,1)), dble(Altitude_GB(1,1,1:nz,1)), &
       dble(Temperature(1,1,1:nz,1)), dble(TempUnit(1,1,1:nz)), dble(Mass(1:nSpecies)), &
       dble(Velocity(1,1,1:nz,:,1)), dble(VerticalVelocity(1,1,1:nz,:,1)), dble(NDensityS(1,1,1:nz,1:nSpecies,1))
  write(request_unit) dble(LowAtmosRadRate(1,1,1:nz,1)), dble(RadCooling(1,1,1:nz,1)), &
       dble(EuvHeating(1,1,1:nz,1)), dble(AuroralHeating(1,1,1:nz)), dble(JouleHeating(1,1,1:nz)), &
       dble(GW_net_heating(1,1,1:nz,1)), dble(Conduction(1,1,1:nz)), dble(ChemicalHeatingRate(1,1,1:nz))
  write(request_unit) dble(IonDrag(1,1,1:nz,:)), dble(GWDrag(1,1,1:nz,:,1)), dble(Viscosity(1,1,1:nz,:)), &
       dble(VerticalIonDrag(1,1,1:nz,:)), dble(NeutralFriction(1,1,1:nz,:))
  flush(request_unit)
  ! Replies use the model's configured real kind.
  read(reply_unit) Temperature(1,1,1:nz,1), Velocity(1,1,1:nz,:,1), VerticalVelocity(1,1,1:nz,:,1), &
       Rho(1,1,1:nz,1), NDensity(1,1,1:nz,1), eTemperature(1,1,1:nz,1), iTemperature(1,1,1:nz,1)
end subroutine add_sources
