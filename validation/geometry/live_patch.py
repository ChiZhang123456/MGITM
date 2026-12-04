"""Native season and solar position for the column. Preserve upstream update cadence."""
def patch_season(source):
    i = source.index("subroutine calc_Ls\n")
    end = source.index("end subroutine calc_Ls", i)
    start = source.index("  implicit none", i)
    core = """  use JuliaColumnWire
  use iso_fortran_env, only: int32, real64
  implicit none
  real(real64) :: result(3)
  call begin_request(18)
  write(request_unit) int(iTimeArray,int32),real(Ls_a,real64),real(Ls_tau,real64),real(Ls_phi,real64)
  flush(request_unit)
  read(reply_unit) result
  L_s = result(1)
  JD_UTC = result(2)
  EOT = result(3)

"""
    return source[:start] + core + source[end:]


def patch_geometry(source):
    source = source.replace("  use ModGITM", "  use JuliaColumnWire\n  use iso_fortran_env, only: int32,real64\n  use ModGITM", 1)
    source = source.replace("  integer :: itime(7)", "  real(real64) :: geometry_reply(8)\n  integer :: itime(7)", 1)
    i = source.index("  TimeHour =")
    j = source.index("  do iAlt=-1,nAlts+2",i)
    return source[:i] + """  call begin_request(19)
  write(request_unit) int(iTimeArray,int32),real([L_s,JD_UTC,EOT,Tilt],real64), &
       real([SunOrbit_A,SunOrbit_B,SunOrbit_C,SunOrbit_D,SunOrbit_E],real64), real(Longitude(:,iBlock),real64)
  flush(request_unit)
  read(reply_unit) geometry_reply
  SunOrbitEccentricity = geometry_reply(1)
  MarsOrbitalDistance = SunOrbitEccentricity
  SubSolarLatitude = geometry_reply(2)
  SubSolarLongitude = geometry_reply(3)
  LocalTime = geometry_reply(4:8)
  SinDec = sin(SubSolarLatitude)
  CosDec = cos(SubSolarLatitude)
""" + source[j:]
