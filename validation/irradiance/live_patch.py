"""Read daily irradiance in Julia for the no-flare FISM configuration."""
def patch_irradiance(source):
    a = source.index("subroutine calc_scaled_euv\n")
    b = source.index("end subroutine calc_scaled_euv", a)
    body = source[a:b].replace("  use ModEUV\n", """  use ModEUV
  use JuliaColumnWire, only: begin_request, request_unit, reply_unit
  use iso_fortran_env, only: int32, real64
""", 1)
    body = body.replace("     SeeTime(:) = 0", """     if (nFlares == 0) then
        call begin_request(6)
        write(request_unit) int(len_trim(cEUVFile),int32), int(merge(1,0,UseFluxAtPlanet),int32), &
             int(iTimeArray,int32), real(SunOrbitEccentricity,real64), trim(cEUVFile), real(wvavg,real64)
        flush(request_unit)
        read(reply_unit) Flux_of_EUV
     else
     SeeTime(:) = 0""", 1)
    body = body.replace('     call end_timing("new_euv")', '     endif\n     call end_timing("new_euv")', 1)
    if body.count("call begin_request(6)") != 1:
        raise ValueError("unexpected calc_scaled_euv source")
    return source[:a] + body + source[b:]
