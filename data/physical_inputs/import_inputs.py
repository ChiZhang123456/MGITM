"""Extract original fixed DATA literals and the raw, low-water node used by M-GITM."""
import argparse
import hashlib
from pathlib import Path
import re
import subprocess

PIN = "278544ca392c4498e0c195765399ea4fde77b1a5"
EUV = (
    "WAVEL WAVES PhotoAbs_CO2 PhotoAbs_CO PhotoAbs_O PhotoAbs_N2 PhotoAbs_O2 "
    "PhotoIon_OPlus4S PhotoIon_O2 PhotoIon_CO2 PhotoIon_N2 BranchingRatio_CO2_to_CO2Plus "
    "BranchingRatio_N2_to_N2Plus BranchingRatio_CO2_to_OPlus PhotoIon_CO2_COP_O "
    "PhotoIon_CO2_COP_OP PhotoIon_CO2_CP_O2 PhotoIon_CO2_CP_OP_O PhotoIon_CO_C_OP "
    "PhotoDis_CO2_O2_C PhotoDis_CO2_2O_C PhotoDis_CO_C_O"
).split()
LTE = ("XLTEPRESSURE XLTEFACTOR GWEIGHT BWNV SOLAR x w qev1 qsv1 gv1 qei1 qsi1 gi1 pin").split()


def literals(source, names):
    text = "\n".join(line.split("!")[0] for line in source.splitlines()).replace("&", "")
    out = {}
    for name in names:
        groups = re.findall(r"^\s*data\s+" + name + r"\s*/([^/]*)/", text, re.I | re.M)
        if len(groups) != 1:
            raise ValueError(f"Expected one DATA statement for {name}, found {len(groups)}")
        values = []
        for entry in groups[0].split(","):
            s = "".join(entry.split()).lower().replace("d", "e")
            count, s = s.split("*") if "*" in s else ("1", s)
            float(s)
            values.extend([s] * int(count))
        out[name] = values
    return out


def emit(path, content):
    if path.exists():
        if path.read_bytes() != content:
            raise ValueError(f"Existing file differs: {path}")
    else:
        with path.open("xb") as f:
            f.write(content)


def extract(model, target):
    def raw(path):
        return subprocess.check_output(["git","show",f"{PIN}:{path}"],cwd=model)
    target.mkdir(parents=True,exist_ok=True)
    for stem,names in (("ModEUV",EUV),("ModMars",LTE)):
        records = literals(raw(f"src/{stem}.f90").decode(),names)
        out = "\n".join(name + " " + " ".join(values) for name,values in records.items()) + "\n"
        emit(target / f"{stem}_literals.txt",out.encode())
    for name, bands in (("CO2H2O_V_12_95_ASCII",7),("CO2H2O_IR_12_95_ASCII",5)):
        lines = raw("srcData/"+name).splitlines()
        n = 7*11*10*bands*17
        if len(lines) < n+bands or any(s.strip() for s in lines[n+bands:]):
            raise ValueError(f"Unexpected file shape: {name}")
        # Preserve each original line (including the source's decimal precision).
        # In Fortran the file loops are temperature, pressure, water, band, Gauss.
        rows = [r for i,r in enumerate(lines[:n]) if (i//(17*bands))%10 == 0] + lines[n:n+bands]
        emit(target/(name+"_H2O1"),b"\n".join(rows)+b"\n")
    emit(target/"fismdaily.dat",raw("srcData/fismdaily.dat"))
    for p in sorted(target.iterdir()):
        if p.is_file() and p.suffix not in (".md",".py"):
            print(hashlib.sha256(p.read_bytes()).hexdigest(),p.name)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("model",type=Path)
    p.add_argument("destination",type=Path)
    args=p.parse_args()
    extract(args.model,args.destination)
