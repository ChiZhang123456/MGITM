"""Use Julia's raw-file Mars cold start with the pinned init_msis shell."""
from hashlib import sha1


def patch_initialization(source: str) -> str:
    source=source.replace("\r\n","\n")
    b=source.encode()
    if sha1(b"blob "+str(len(b)).encode()+b"\0"+b).hexdigest()!="f4353eaac57851fcfadd2a697fb6e75bb735d9c5":
        raise ValueError("unexpected Mars initialization source")
    first=source.index("subroutine init_msis\n")
    i=source.index("  initialEDensity = 0.0",first)
    end=source.index("end subroutine init_msis",i)
    head=source[first:i].replace("  use ModEUV","  use JuliaColumnWire, only: begin_request,request_unit,reply_unit\n"
                                "  use iso_fortran_env, only: int32,real64\n  use ModEUV",1)
    head=head.replace("  call calc_Ls", """  integer,parameter :: h=nAlts+4
  real(real64) :: reply(26*h+2*nAlts)
  integer :: k
  call calc_Ls""",1)
    # The surface maps, orbit geometry, optional dust climatology, and restart
    # return retain their original execution order. All vertical profiles are
    # computed from the original data files in the supplied run directory.
    body="""
  do iBlock=1,nBlocks
    do iLat=-1,nLats+2
      do iLon=-1,nLons+2
        if (any(Altitude_GB(iLon,iLat,:,iBlock)/=Altitude_GB(1,1,:,iBlock))) &
          error stop 'Cold-start adapter requires horizontally uniform altitude surfaces'
        call begin_request(17)
        write(request_unit) int([nAlts,storage_size(Dt)],int32),dble(Altitude_GB(iLon,iLat,:,iBlock)), &
             dble(IDensityS(iLon,iLat,:,iNOP_,iBlock))
        flush(request_unit)
        do k=1,size(reply),256
          read(reply_unit) reply(k:min(k+255,size(reply)))
        enddo
        NDensityS(iLon,iLat,:,:,iBlock)=reshape(reply(1:12*h),[h,12])
        IDensityS(iLon,iLat,:,:,iBlock)=reshape(reply(12*h+1:20*h),[h,8])
        NDensity(iLon,iLat,:,iBlock)=reply(20*h+1:21*h)
        MeanMajorMass(iLon,iLat,:)=reply(21*h+1:22*h)
        MeanIonMass(iLon,iLat,:)=reply(22*h+1:23*h)
        TempUnit(iLon,iLat,:)=reply(23*h+1:24*h)
        Temperature(iLon,iLat,:,iBlock)=reply(24*h+1:25*h)
        Rho(iLon,iLat,:,iBlock)=reply(25*h+1:26*h)
        if(iLon>=1.and.iLon<=nLons.and.iLat>=1.and.iLat<=nLats) then
          eTemperature(iLon,iLat,1:nAlts,iBlock)=reply(26*h+1:26*h+nAlts)
          iTemperature(iLon,iLat,1:nAlts,iBlock)=reply(26*h+nAlts+1:26*h+2*nAlts)
        endif
      enddo
    enddo
  enddo
"""
    return source[:first]+head+body+source[end:]
