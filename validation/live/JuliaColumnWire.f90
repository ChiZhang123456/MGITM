! Local peer protocol for the matched single-process Mars case.
module JuliaColumnWire
  use iso_fortran_env, only: int32
  implicit none
  integer, save :: request_unit, reply_unit
  logical, save :: connected = .false.
contains
  subroutine begin_request(opcode)
    integer, intent(in) :: opcode
    if (.not. connected) then
       open(newunit=request_unit,file='/dev/fd/4',access='stream',form='unformatted',status='old',action='write')
       open(newunit=reply_unit,file='/dev/fd/3',access='stream',form='unformatted',status='old',action='read')
       connected = .true.
    endif
    write(request_unit) int(opcode,int32)
  end subroutine begin_request
end module JuliaColumnWire
