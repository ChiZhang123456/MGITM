"""Select Julia implementations or record the original Mars.f90 column calculations."""
from pathlib import Path
import re


def within(source, name, patch):
    pattern = rf"(?ims)^subroutine {name}\s*\([^\n]*\).*?^end subroutine {name}\b"
    matches = list(re.finditer(pattern, source))
    if len(matches) != 1:
        raise ValueError(f"unexpected number of {name} procedures")
    m = matches[0]
    return source[:m.start()] + patch(m.group()) + source[m.end():]


def patch_mars_forcing(source, capture=False):
    def io(code, inputs, outputs, result=None):
        write = "audit_unit" if capture else "request_unit"
        intro = ("open(newunit=audit_unit,file='mars_forcing.bin',status='unknown',position='append',"
                 "access='stream',form='unformatted')\n      write(audit_unit) " + str(code) + "_int32"
                 if capture else f"call begin_request({code})")
        lines = [intro, f"write({write}) int([nAlts,storage_size(1.0)],int32)"]
        lines += [f"write({write}) {v}" for v in inputs]
        if capture:
            lines += [f"write(audit_unit) real({v},real64)" for v in outputs]
            lines += ["close(audit_unit)"]
        else:
            lines += ["flush(request_unit)"]
            lines += [f"read(reply_unit) {v}" for v in outputs]
            lines += list(result or [])
        return "\n      ".join(lines)

    def use_decls(body, add):
        uses = "  use iso_fortran_env, only: int32, real64\n"
        if not capture:
            uses += "  use JuliaColumnWire, only: begin_request, request_unit, reply_unit\n"
        body = re.sub(r"(?im)^ *(implicit none)", uses + r"  \1", body, count=1)
        return re.sub(r"(?im)^( *implicit none)", r"\1\n  integer :: audit_unit\n" + add, body, count=1)

    def eddy(body):
        body = use_decls(body, "  integer(int32) :: closure_method\n")
        loop = """
  closure_method = 0
  if (EddyDiffusionMethod == 'minmax') closure_method = 1
  if (EddyDiffusionMethod == 'yoshida') closure_method = 2
  do iLon=1,nLons
    do iLat=1,nLats
      """ + io(7, ["closure_method", "real(KEddyMin,real64), real(KEddyMax,real64)",
                    "real(Pressure(iLon,iLat,:,iBlock),real64)", "real(NDensity(iLon,iLat,:,iBlock),real64)"],
               ["KappaEddyDiffusion(iLon,iLat,:,iBlock)"]) + """
    enddo
  enddo
"""
        i = body.index("  KappaEddyDiffusion(:,:,:,iBlock) = 0.0")
        j = body.index("  userdata3d(")
        return body[:j if capture else i] + loop + body[j:]

    def grav(body):
        body = use_decls(body, "")
        idx = "iLon,iLat,1:nAlts"
        values = [f"Temperature({idx},iBlock)*TempUnit({idx})", f"Velocity({idx},iEast_,iBlock)",
                  f"Velocity({idx},iNorth_,iBlock)", f"Pressure({idx},iBlock)", f"Altitude_GB({idx},iBlock)",
                  f"cp({idx},iBlock)", f"Gravity_GB({idx},iBlock)", f"NDensity({idx},iBlock)"]
        values += [f"NDensityS({idx},{species},iBlock)" for species in ("iO_", "iCO_", "iN2_", "iCO2_")]
        values.append(f"VISC_3D({idx},iBlock)")
        outputs = [f"GWDrag({idx},iEast_,iBlock)", f"GWDrag({idx},iNorth_,iBlock)"]
        outputs += [f"{name}({idx},iBlock)" for name in
                    ("GWIHeat", "GWDHeat", "GW_net_heating", "GW_beta_tot", "GW_beta_non", "GW_beta_ext")]
        loop = "\n  do iLon=1,nLons\n    do iLat=1,nLats\n      " + io(
            8, [f"real({v},real64)" for v in values], outputs,
            [f"GWDrag({idx},iUp_,iBlock)=0.0"]) + "\n    enddo\n  enddo\n"
        i = body.index("  tau(:,:)")
        j = body.lower().index("end subroutine calc_gw")
        return body[:j if capture else i] + loop + body[j:]

    def oxygen(body):
        body = use_decls(body, "")
        idx = "iLon,iLat,1:nAlts"
        values = [f"Temperature({idx},iBlock)*TempUnit({idx})", f"TempUnit({idx})",
                  f"NDensityS({idx},iO_,iBlock)", f"Rho({idx},iBlock)", f"cp({idx},iBlock)"]
        loop = "\n  do iLon=1,nLons\n    do iLat=1,nLats\n      " + io(
            9, [f"real({v},real64)" for v in values], [f"OCooling({idx})"]) + "\n    enddo\n  enddo\n"
        i = body.index("  if (UseOCooling) then") + len("  if (UseOCooling) then")
        j = body.index("  else", i)
        return body[:j if capture else i] + loop + body[j:]

    source = within(source, "calc_eddy_diffusion_coefficient", eddy)
    source = within(source, "calc_gw", grav)
    return within(source, "calc_planet_sources", oxygen)


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("result", type=Path)
    parser.add_argument("--capture", action="store_true")
    args = parser.parse_args()
    with args.result.open("x") as out:
        out.write(patch_mars_forcing(args.source.read_text(), args.capture))
