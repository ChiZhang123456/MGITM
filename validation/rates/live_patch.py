"""Replace Mars rate routines using the single-column Julia transport backend."""
from pathlib import Path
from hashlib import sha1


def patch_rates(source: str) -> str:
    source = source.replace("\r\n","\n")
    data = source.encode()
    if sha1(b"blob " + str(len(data)).encode() + b"\0" + data).hexdigest() != "8f2f79fb583c43c8759fa237cd685032e1a54e75":
        raise ValueError("unexpected Mars rates file")
    empty_viscosity = source[source.index("subroutine calc_viscosity(iBlock)"):]
    return Path(__file__).with_name("rates_adapter.f90").read_text() + "\n" + empty_viscosity
