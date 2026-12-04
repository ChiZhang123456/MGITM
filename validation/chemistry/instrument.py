"""Add a read-only single-column diagnostic to a separate copy of pinned Mars chemistry."""

import argparse
import hashlib
from pathlib import Path


def insert_once(source, anchor, before):
    if source.count(anchor) != 1:
        raise ValueError(f"Expected exactly one upstream anchor: {anchor}")
    return source.replace(anchor, before + "\n" + anchor)


def instrument(source):
    source = insert_once(source, "  real :: reactionrate(nReactions)", """  integer, save :: trace_calls = 0
  integer :: trace_unit
  logical :: trace_cell
  real :: trace_impact""")
    source = insert_once(source, "  DtAve = 0.0", """  trace_calls = trace_calls + 1
  if (trace_calls <= 3) then
     if (nLons /= 1 .or. nLats /= 1 .or. nBlocks /= 1) stop 'chemistry trace requires one column'
     if (trace_calls == 1) then
        open(newunit=trace_unit, file='chemistry_trace.tsv', status='new', action='write')
     else
        open(newunit=trace_unit, file='chemistry_trace.tsv', status='old', position='append', action='write')
     endif
  endif""")
    source = insert_once(source, "          ! Take Implicit time step", """          trace_cell = trace_calls <= 3
          if (trace_cell) then
             trace_impact = 0.0
             if (UseEmpiricalIonization) trace_impact = sum(impactIonizationFrequency(iLon,iLat,iAlt,1:3,iBlock))
             write(trace_unit,'(*(es25.16e3,1x))',advance='no') &
                  real(trace_calls), real(iStep), real(iAlt), Altitude_GB(iLon,iLat,iAlt,iBlock), DtSub, tn, ti, &
                  eTemperature(iLon,iLat,iAlt,iBlock), trace_impact, Neutrals, Ions, &
                  EuvDissRateS(iLon,iLat,iAlt,1:6,iBlock), EuvIonRateS(iLon,iLat,iAlt,1:10,iBlock), &
                  NeutralSources, NeutralLosses, IonSources, IonLosses, reactionrate, Emission(iENOUV_)
          endif""")
    source = insert_once(source, "          DtTotal = DtTotal + DtSub", """          if (trace_cell) then
             write(trace_unit,'(*(es25.16e3,1x))') Neutrals, Ions, ChemicalHeatingSub
          endif""")
    return insert_once(source, "ChemicalHeatingRate(:, :, :) =", "if (trace_calls <= 3) close(trace_unit)")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("upstream_file", type=Path)
    parser.add_argument("output_file", type=Path)
    args = parser.parse_args()
    raw = args.upstream_file.read_bytes()
    blob = b"blob " + str(len(raw)).encode() + b"\0" + raw
    if hashlib.sha1(blob).hexdigest() != "2b4429d6b5b31e8502b817ea4b4a508ad8242e50":
        raise ValueError("unexpected chemistry source, expected dpawlows/MGITM 278544c")
    with args.output_file.open("x", encoding="utf-8", newline="\n") as out:
        out.write(instrument(raw.decode().replace("\r\n", "\n")))
