"""Route calc_conduction to the native Julia radial tridiagonal solver."""


def patch_conduction(source: str) -> str:
    start = "        tempold = Quantity(iLon, iLat, 0:nAlts+1)"
    end = "             Quantity(iLon,iLat,1:nAlts)"
    if source.count(start) != 1 or source.count(end) != 1:
        raise ValueError("unexpected calc_conduction body")
    i, j = source.index(start), source.index(end) + len(end)
    request = """
        call begin_request(4)
        write(request_unit) int([nAlts, storage_size(dt)],int32), real(dt,real64)
        write(request_unit) real(Altitude_GB(iLon,iLat,-1:nAlts+2,iBlock),real64), &
             real(RadialDistance_GB(iLon,iLat,0:nAlts+1,iBlock),real64), &
             real(Quantity(iLon,iLat,0:nAlts+1),real64), real(Diff(iLon,iLat,:),real64), &
             real(MulFac(iLon,iLat,:),real64)
        flush(request_unit)
        read(reply_unit) delta_julia
        dTdt_cond(iLon,iLat,:) = delta_julia
"""
    source = source[:i] + request + source[j:]
    source = source.replace("  use ModSizeGitm", "  use JuliaColumnWire, only: begin_request, request_unit, reply_unit\n"
                            "  use iso_fortran_env, only: int32, real64\n  use ModSizeGitm", 1)
    return source.replace("  integer :: iLon, iLat, iAlt", "  real(real64) :: delta_julia(nAlts)\n"
                          "  integer :: iLon, iLat, iAlt", 1)
