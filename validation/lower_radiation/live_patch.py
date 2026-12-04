"""Single-column adapter for M-GITM's uniform-dust correlated-k radiation case."""

def body(source):
    start = source.lower().index("subroutine  calc_lowatmosrad(")
    end = source.lower().index("end subroutine calc_lowatmosrad", start)
    return source[:start], source[start:end], source[end:]


def input_record(unit):
    return f"""  write({unit}) int(nAlts,4),int(L_LAYERS,4),dble(tautot_temp),dble(conrnu_temp),dble(rptau), &
       dble(altmin),dble(Altitude_GB(iLon,iLat,0,iBlock)),dble(pressure(iLon,iLat,0,iBlock)), &
       dble(SurfaceTemp(iLon,iLat,iBlock)), dble(SubsurfaceTemp(iLon,iLat,iBlock)),dble(CoreTemp), &
       dble(avecosSZA(iLon,iLat,iBlock)),dble(SurfaceAlbedo(iLon,iLat,iBlock)),dble(tinertia(iLon,iLat,iBlock)), &
       dble(Pa),dble(Pd),dble(SBconstant),dble(HeatCapacityCO2),dble(PLONG),dble(Cmk),dble(tlimit), &
       dble(ubari),dble(l_taumax), dble(Temperature(iLon,iLat,1:nAlts,iBlock)*TempUnit(iLon,iLat,1:nAlts)), &
       dble(pressure(iLon,iLat,1:nAlts,iBlock)*0.01),dble(Altitude_GB(iLon,iLat,1:nAlts,iBlock)), &
       dble(Gravity_GB(iLon,iLat,1:nAlts,iBlock)),dble(XLTEPRESSURE),dble(XLTEFACTOR),dble(tgasref), &
       dble(pfgasref),dble(Qextv),dble(Qscatv),dble(gv),dble(tauray),dble(sol),dble(fzerov), &
       dble(Qexti),dble(Qscati),dble(gi),dble(dwni),dble(fzeroi),dble(gweight),dble(Planckir), &
       dble(CO2V(:,:,1,:,:)),dble(CO2I(:,:,1,:,:))
"""


def trace_lower(source):
    pre, f, post = body(source)
    marker = "  T(1:nAlts) ="
    if marker not in f:
        raise ValueError("lower radiation input anchor missing")
    f = f.replace(marker, """  integer :: trace_unit
  integer, save :: count_radtrace=0
  character(len=50) :: trace_name
  count_radtrace=count_radtrace+1
  write(trace_name,'("lower-",i3.3,".bin")') count_radtrace
  open(newunit=trace_unit,file=trace_name,status='new',access='stream',form='unformatted')
""" + input_record("trace_unit") + marker, 1)
    f += """  write(trace_unit) dble(pressure(iLon,iLat,0,iBlock)),dble(dSurfaceTemp(iLon,iLat,iBlock)), &
       dble(dSubsurfaceTemp(iLon,iLat,iBlock)),dble(fir(iLon,iLat,iBlock)),dble(fvis(iLon,iLat,iBlock)), &
       dble(Tbot(iLon,iLat,iBlock)),dble(TopL(iLon,iLat,iBlock)),dble(Psurf(iLon,iLat,iBlock)),dble(P125(iLon,iLat,iBlock)), &
       dble(lowatmosradrate(iLon,iLat,1:L_LAYERS,iBlock)),dble(qnirlte(iLon,iLat,1:L_LAYERS,iBlock)), &
       dble(qnirtot(iLon,iLat,1:L_LAYERS,iBlock)),dble(cirlte(iLon,iLat,1:L_LAYERS,iBlock)), &
       dble(plev(1:L_LEVELS)),dble(tlev(1:L_LEVELS)),dble(tauref(1:L_LEVELS)), &
       dble(fmnetv(1:L_NLAYRAD)), dble(fmneti(1:L_NLAYRAD)),dble(fluxupv(1:L_NLAYRAD)),dble(fluxdnv(1:L_NLAYRAD)), &
       dble(fluxupi(1:L_NLAYRAD)),dble(fluxdni(1:L_NLAYRAD))
  close(trace_unit)
"""
    return pre + f + post


def patch_lower_radiation(source):
    pre, f, post = body(source)
    f = f.replace("  use ModInputs", """  use JuliaColumnWire, only: begin_request,request_unit,reply_unit
  use ModInputs""",1)
    start = f.index("  T(1:nAlts) =")
    f = f[:start] + """  real(kind=8) :: surface_reply(9), layer_reply(4)
  if (UseDustDistribution .or. DustFileType == "MCSVertical") stop 'Julia lower radiation currently requires uniform dust'
  call begin_request(12)
""" + input_record("request_unit") + """  flush(request_unit)
  read(reply_unit) surface_reply
  pressure(iLon,iLat,0,iBlock) = surface_reply(1)
  dSurfaceTemp(iLon,iLat,iBlock) = surface_reply(2)
  dSubsurfaceTemp(iLon,iLat,iBlock) = surface_reply(3)
  fir(iLon,iLat,iBlock) = surface_reply(4)
  fvis(iLon,iLat,iBlock) = surface_reply(5)
  Tbot(iLon,iLat,iBlock) = surface_reply(6)
  TopL(iLon,iLat,iBlock) = surface_reply(7)
  Psurf(iLon,iLat,iBlock) = surface_reply(8)
  P125(iLon,iLat,iBlock) = surface_reply(9)
  do L=1,L_LAYERS
    read(reply_unit) layer_reply
    lowatmosradrate(iLon,iLat,L,iBlock) = layer_reply(1)
    qnirlte(iLon,iLat,L,iBlock) = layer_reply(2)
    qnirtot(iLon,iLat,L,iBlock) = layer_reply(3)
    cirlte(iLon,iLat,L,iBlock) = layer_reply(4)
  enddo
"""
    return pre + f + post
