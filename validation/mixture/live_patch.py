"""Redirect the eight-species mixture closure while preserving all ghost assignments."""
def patch_mixture(source):
    start = source.index("  do iBlock = 1, nBlocks")
    end = source.index("end subroutine calc_pressure", start)
    prefix = source[:start].replace("  use ModGITM", """  use JuliaColumnWire
  use iso_fortran_env, only: int32, real64
  use ModGITM""", 1)
    prefix = prefix.replace("  integer :: iSpecies", "  real(real64) :: result(nAlts+2,2)\n  integer :: iSpecies", 1)
    return prefix + """
  call begin_request(15)
  write(request_unit) int([nAlts+2,nSpecies],int32), real(Boltzmanns_Constant,real64), &
       real(Vibration(1:nSpecies),real64),real(Mass(1:nSpecies),real64),real(NDensityS(1,1,0:nAlts+1,1:nSpecies,1),real64)
  flush(request_unit)
  read(reply_unit) result
  Gamma(:,:,0:nAlts+1,1) = 0.
  Gamma(1,1,0:nAlts+1,1) = result(:,2)
  cp(1,1,0:nAlts+1,1) = result(:,1)
""" + source[end:]
