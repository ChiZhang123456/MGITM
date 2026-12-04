"""Replace the Chapman and EUV spectral operators, preserving upstream data and scheduling."""
import hashlib


def input_record(unit):
    return f"""  write({unit}) int(nAlts,4),int(nSpecies,4),int(Num_WaveLengths_High,4), &
       int(nPhotoIonPathways,4),int(nPhotoPathways,4),int(merge(1,0,UseWValue),4),int(merge(1,0,UseSolarHeating),4), &
       dble(SZA(1,1,iBlock)),dble(Boltzmanns_Constant),dble(WValue), &
       dble(RadialDistance_GB(1,1,1:nAlts,iBlock)),dble(dAlt_GB(1,1,1:nAlts,iBlock)), &
       dble(Temperature(1,1,1:nAlts,iBlock)*TempUnit(1,1,1:nAlts)),dble(Gravity_GB(1,1,1:nAlts,iBlock)), &
       dble(Mass(1:nSpecies)),dble(NDensityS(1,1,1:nAlts,1:nSpecies,iBlock)), &
       dble(Altitude_GB(1,1,1:nAlts,iBlock)),dble(Rho(1,1,1:nAlts,iBlock)),dble(cp(1,1,1:nAlts,iBlock)), &
       dble(TempUnit(1,1,1:nAlts)),dble(HeatingEfficiency_CB(1,1,:,iBlock)),dble(eHeatingEfficiency_CB(1,1,:,iBlock)), &
       dble(Flux_of_EUV),dble(PhotonEnergy),dble(photoabs(:,1:nSpecies)),dble(photoion),dble(photodis)
"""


def checked(source):
    source = source.replace("\r\n", "\n")
    b = source.encode()
    if hashlib.sha1(b"blob " + str(len(b)).encode() + b"\0" + b).hexdigest() != "17bec085ef091395ebcfb501c8ea69b0f64b5c48":
        raise ValueError("expected pinned calc_euv.f90")
    return source


def patch_euv(source):
    source = checked(source).replace("  use ModGITM", """  use JuliaColumnWire, only: begin_request, request_unit, reply_unit
  use ModGITM""", 1).replace("  real :: EHeat(nLons, nLats)", """  real(kind=8) :: julia_row(87)
  real :: EHeat(nLons, nLats)""", 1)
    start = source.index("  call chapman_integrals(iBlock)")
    end = source.index('  call end_timing("euv_ionization_heat")', start)
    return source[:start] + """  if (nLons /= 1 .or. nLats /= 1 .or. nBlocks /= 1) stop 'Julia EUV requires one column'
  call fill_photo(photoion, photoabs, photodis)
  call begin_request(5)
""" + input_record("request_unit") + """  flush(request_unit)
  EuvIonRate = 0.0
  EuvIonRateS(:,:,:,:,iBlock) = 0.0
  ColumnIntegralRho = 0.0
  do iAlt = 1, nAlts
     read(reply_unit) julia_row
     Chapman(1,1,iAlt,:,iBlock) = julia_row(1:8)
     ColumnIntegralRho(1,1,iAlt) = julia_row(9)
     EuvIonRateS(1,1,iAlt,:,iBlock) = julia_row(10:19)
     EuvDissRateS(1,1,iAlt,:,iBlock) = julia_row(20:25)
     SIR(1,1,iAlt,:,iBlock) = julia_row(26:84)
     EuvHeating(1,1,iAlt,iBlock) = julia_row(85)
     eEuvHeating(1,1,iAlt,iBlock) = julia_row(86)
     if (UseSolarHeating) EuvTotal(1,1,iAlt,iBlock) = julia_row(87)
  enddo
""" + source[end:]


def trace_euv(source):
    source = checked(source).replace("  real :: EHeat(nLons, nLats)", """  integer :: trace_unit
  integer, save :: trace_calls = 0
  character(len=32) :: trace_name
  real :: EHeat(nLons, nLats)""", 1)
    start = '  call fill_photo(photoion, photoabs, photodis)\n'
    source = source.replace(start, start + """  trace_calls = trace_calls + 1
  write(trace_name,'("euv-",i3.3,".bin")') trace_calls
  open(newunit=trace_unit,file=trace_name,status='new',access='stream',form='unformatted',action='write')
""" + input_record("trace_unit"), 1)
    marker = '  call end_timing("euv_ionization_heat")'
    return source.replace(marker, """  do iAlt = 1, nAlts
     write(trace_unit) dble(Chapman(1,1,iAlt,:,iBlock)),dble(ColumnIntegralRho(1,1,iAlt)), &
          dble(EuvIonRateS(1,1,iAlt,:,iBlock)), dble(EuvDissRateS(1,1,iAlt,:,iBlock)), &
          dble(SIR(1,1,iAlt,:,iBlock)),dble(EuvHeating(1,1,iAlt,iBlock)), &
          dble(eEuvHeating(1,1,iAlt,iBlock)),dble(EuvTotal(1,1,iAlt,iBlock))
  enddo
  close(trace_unit)
""" + marker, 1)
