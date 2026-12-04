"""Replace the active Mars chemistry step with the live Julia density operator."""

from hashlib import sha1


def patch_chemistry(source: str) -> str:
    source = source.replace("\r\n", "\n")
    original = source.encode()
    blob = b"blob " + str(len(original)).encode() + b"\0" + original
    if sha1(blob).hexdigest() != "2b4429d6b5b31e8502b817ea4b4a508ad8242e50":
        raise ValueError("expected the pinned, uninstrumented Mars chemistry source")
    source = source.replace("  use ModSizeGITM", """  use JuliaColumnWire, only: begin_request, request_unit, reply_unit
  use ModSizeGITM""", 1)
    source = source.replace("  real :: reactionrate(nReactions)", """  real(kind=8) :: impact_for_julia, julia_reply(118)
  real :: reactionrate(nReactions)""", 1)
    start = source.index("          rr=EuvDissRateS")
    end = source.index("          ChemicalHeatingRate(iLon, iLat, iAlt)", start)
    # Returned reaction diagnostics are already in the upstream's slot order.
    return source[:start] + """          impact_for_julia = 0.0d0
          if (UseEmpiricalIonization) impact_for_julia = dble(sum(impactIonizationFrequency(iLon,iLat,iAlt,1:3,iBlock)))
          call begin_request(3)
          write(request_unit) int(merge(1,0,UseNeutralChemistry),4), dble(DtSub), &
               dble(tn), dble(ti), dble(eTemperature(iLon,iLat,iAlt,iBlock)), impact_for_julia, &
               dble(Neutrals), dble(Ions), dble(EuvDissRateS(iLon,iLat,iAlt,1:6,iBlock)), &
               dble(EuvIonRateS(iLon,iLat,iAlt,1:10,iBlock))
          flush(request_unit)
          read(reply_unit) julia_reply
          Neutrals = julia_reply(1:12)
          Ions = julia_reply(13:20)
          NeutralSources = julia_reply(21:32)
          NeutralLosses = julia_reply(33:44)
          IonSources = julia_reply(45:52)
          IonLosses = julia_reply(53:60)
          ReactionRateS(iLon,iLat,iAlt,:,iBlock) = julia_reply(61:116)
          Emission(iENOUV_) = julia_reply(117)
          ChemicalHeatingSub = julia_reply(118)
          NeutralSourcesTotal(iAlt,:) = NeutralSourcesTotal(iAlt,:) + NeutralSources*DtSub
          NeutralLossesTotal(iAlt,:) = NeutralLossesTotal(iAlt,:) + NeutralLosses*DtSub

""" + source[end:]
