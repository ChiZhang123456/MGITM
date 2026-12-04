! Isolated driver for the *unmodified* upstream calc_conduction.f90.
! Use an irregular mesh and a nonconstant positive transport coefficient.
module ModSizeGitm
  implicit none
  integer, parameter :: nLons=1, nLats=1, nAlts=40
end module
module ModConstants
end module
module ModGITM
  use ModSizeGitm
  implicit none
  real :: dt, dAlt_GB, Latitude, Longitude
  real :: Altitude_GB(1,1,-1:nAlts+2,1), RadialDistance_GB(1,1,-1:nAlts+2,1)
end module
subroutine start_timing(label)
  character(len=*) :: label
end subroutine
subroutine end_timing(label)
  character(len=*) :: label
end subroutine
subroutine report(label, level)
  character(len=*) :: label
  integer :: level
end subroutine
program check_conduction
  use ModGITM
  use iso_fortran_env, only: int32,real64
  implicit none
  real :: q(1,1,-1:nAlts+2), d(1,1,0:nAlts+1), c(1,1,0:nAlts+1), result(1,1,nAlts)
  integer :: i, unit
  dt=4.5
  do i=-1,nAlts+2
     Altitude_GB(1,1,i,1) = 100000.+(i+2.)**1.15*500.
     RadialDistance_GB(1,1,i,1) = 3388250.+Altitude_GB(1,1,i,1)
     q(1,1,i) = 200.+3.*sin(i/4.)+0.4*i
  enddo
  do i=0,nAlts+1
     d(1,1,i) = 1.e-2 * exp(-i/10.)
     c(1,1,i) = 1.e-8 * exp(-i/20.)
  enddo
  call calc_conduction(1,q,d,c,result)
  open(newunit=unit,file='conduction_fixture.bin',status='new',access='stream',form='unformatted',convert='little_endian')
  write(unit) int([nAlts,storage_size(dt)],int32), real(dt,real64)
  write(unit) real(Altitude_GB,real64),real(RadialDistance_GB(1,1,0:nAlts+1,1),real64), &
       real(q(1,1,0:nAlts+1),real64),real(d,real64),real(c,real64),real(result,real64)
  close(unit)
end program
