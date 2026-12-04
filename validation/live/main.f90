! Linux service for the MarsGITM.jl single-column integrator.
! The reference main.f90 and its executable are unchanged in the build tree.
program JuliaMarsColumn
  use ModInputs
  use ModTime
  use ModGITM
  use JuliaColumnWire
  use iso_fortran_env, only: int32, real64
  implicit none
  real(real64) :: command(3), orbital_time
  integer :: action
  integer, external :: jday
  if (storage_size(1.0) /= 64) error stop "the column wire format requires the double-precision reference build"
  call init_mpi
  call start_timing("GITM")
  call init_planet
  call set_defaults
  call read_inputs(cInputFile)
  call set_inputs
  call initialize_gitm(CurrentTime)
  if (.not. IsMars .or. .not. Is1D .or. nBlocks /= 1 .or. UseStatisticalModelsOnly) &
       error stop "the coupled backend requires a single dynamical Mars column"
  call write_output
  do
     call begin_request(10)
     write(request_unit) real([tSimulation,StartTime,CurrentTime,EndTime,real(Dt,real64)],real64)
     flush(request_unit)
     read(reply_unit) command
     action = int(command(1))
     select case(action)
     case(0)
        exit
     case(1)
        call calc_pressure
        Dt = 1.e32
        call calc_timestep_vertical
        if (UseGSWMTides) call update_tides
        if (UseWACCMTides) call update_waccm_tides
        call calc_rates(1)
        call calc_viscosity(1)
        call advance_vertical(1,1,1)
     case(2)
        call add_sources
     case(3)
        tSimulation = command(2)
        CurrentTime = command(3)
        call time_real_to_int(CurrentTime,iTimeArray)
        orbital_time = CurrentTime - VernalTime
        do while (orbital_time > SecondsPerYear)
           VernalTime = VernalTime + int(DaysPerYear)*Rotation_Period
           orbital_time = CurrentTime - VernalTime
        enddo
        iDay = orbital_time / Rotation_Period
        uTime = (orbital_time / Rotation_Period - iDay) * Rotation_Period
        iJulianDay = jday(iTimeArray(1),iTimeArray(2),iTimeArray(3))
        if (.not. IsFramework) call check_stop
        iStep = iStep + 1
        call write_output
     case default
        error stop "invalid Julia column command"
     end select
  enddo
  call finalize_gitm
end program JuliaMarsColumn
