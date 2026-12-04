! Julia returns the complete arrays for each horizontal column, including
! the original halo assignments. The mixture carries follow the upstream loop.
subroutine calc_rates(iBlock)
  use ModGITM
  use ModInputs, only: UseBarriers
  use ModSources, only: KappaEddyDiffusion
  use JuliaColumnWire, only: begin_request, request_unit, reply_unit
  use iso_fortran_env, only: int32,real64
  use ieee_arithmetic, only: ieee_value,ieee_quiet_nan
  implicit none
  integer,intent(in) :: iBlock
  integer,parameter :: h=nAlts+4, ng=nAlts+2
  integer :: i,j,iError,physical,offset,count
  real(real64) :: crn,prco,reply(2+15*h+3*ng)
  call report('calc_rates',2)
  call start_timing('calc_rates')
  if (UseBarriers) call MPI_BARRIER(iCommGITM,iError)
  crn=ieee_value(0.0_real64,ieee_quiet_nan)
  prco=crn
  do i=-1,nLons+2
    do j=-1,nLats+2
      physical=merge(1,0,i>=1.and.i<=nLons.and.j>=1.and.j<=nLats)
      call begin_request(14)
      write(request_unit) int([1,nAlts,storage_size(Dt),physical],int32)
      write(request_unit) dble(AMU),dble(RGAS),dble(Boltzmanns_Constant),crn,prco, &
          dble(Mass(1:nSpecies)),dble(MassI(1:nIons-1)),dble(Temperature(i,j,:,iBlock)), &
          dble(NDensity(i,j,:,iBlock)),dble(NDensityS(i,j,:,:,iBlock)),dble(IDensityS(i,j,:,:,iBlock))
      if (physical==1) write(request_unit) dble(KappaEddyDiffusion(i,j,0:nAlts+1,iBlock)), &
          dble(cp(i,j,0:nAlts+1,iBlock)),dble(Rho(i,j,0:nAlts+1,iBlock))
      flush(request_unit)
      count=2+15*h+physical*3*ng
      call read_rate_packet(reply,count)
      crn=reply(1)
      prco=reply(2)
      offset=2
      NDensityS(i,j,:,:,iBlock)=reshape(reply(offset+1:offset+12*h),[h,12])
      offset=offset+12*h
      MeanMajorMass(i,j,:)=reply(offset+1:offset+h)
      MeanIonMass(i,j,:)=reply(offset+h+1:offset+2*h)
      TempUnit(i,j,:)=reply(offset+2*h+1:offset+3*h)
      if (physical==1) then
        offset=offset+3*h
        Visc_3D(i,j,0:nAlts+1,iBlock)=reply(offset+1:offset+ng)
        ViscCoef(i,j,0:nAlts+1)=reply(offset+ng+1:offset+2*ng)
        KappaTemp(i,j,0:nAlts+1,iBlock)=reply(offset+2*ng+1:offset+3*ng)
      endif
    enddo
  enddo
  call end_timing('calc_rates')
  if (UseBarriers) call MPI_BARRIER(iCommGITM,iError)
end subroutine calc_rates

subroutine calc_collisions(iBlock)
  use ModGITM
  use ModInputs, only: UseBarriers
  use JuliaColumnWire, only: begin_request,request_unit,reply_unit
  use iso_fortran_env, only: int32,real64
  implicit none
  integer,intent(in) :: iBlock
  integer,parameter :: h=nAlts+4
  integer :: i,j,iError
  real(real64) :: reply(12*h)
  if (UseBarriers) call MPI_BARRIER(iCommGITM,iError)
  IonCollisions=0
  do i=-1,nLons+2
    do j=-1,nLats+2
      call begin_request(14)
      write(request_unit) int([2,nAlts,storage_size(Dt),0],int32)
      write(request_unit) dble(Element_Charge),dble(Mass_Electron),dble(AMU),dble(NDensity(i,j,:,iBlock)), &
            dble(MeanMajorMass(i,j,:)),dble(MeanIonMass(i,j,:)),dble(eTemperature(i,j,:,iBlock)), &
            dble(IDensityS(i,j,:,ie_,iBlock)),dble(B0(i,j,:,iMag_,iBlock)),dble(NDensityS(i,j,:,1:8,iBlock))
      flush(request_unit)
      call read_rate_packet(reply,12*h)
      Collisions(i,j,:,iVIN_)=reply(1:h)
      Collisions(i,j,:,iVEN_)=reply(h+1:2*h)
      e_gyro(i,j,:)=reply(2*h+1:3*h)
      i_gyro(i,j,:)=reply(3*h+1:4*h)
      IonCollisions(i,j,:,iOP_,:)=reshape(reply(4*h+1:12*h),[h,8])
    enddo
  enddo
  if (UseBarriers) call MPI_BARRIER(iCommGITM,iError)
end subroutine calc_collisions

subroutine read_rate_packet(values,n)
  use iso_fortran_env, only: real64
  use JuliaColumnWire, only: reply_unit
  implicit none
  integer,intent(in) :: n
  real(real64),intent(out) :: values(n)
  integer :: k
  do k=1,n,256
    read(reply_unit) values(k:min(k+255,n))
  enddo
end subroutine read_rate_packet
