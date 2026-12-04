"""Add two first-column diagnostic writes to a disposable, pinned Fortran checkout."""

from argparse import ArgumentParser
from pathlib import Path


def instrument(path, every_step=False):
    source = path.read_text()
    declaration = "  integer :: iIon, iSpecies, iAlt, iDim"
    marker = "  call advance_vertical_1d\n"
    if "call write_vertical_snapshot(" in source:
        raise SystemExit("vertical snapshots are already enabled")
    if source.count(declaration) != 1 or source.count(marker) != 1:
        raise SystemExit("unexpected upstream source")
    if every_step:
        source = source.replace(declaration, declaration + "\n  integer, save :: step_count=0\n"
                                "  character(len=6) step_id")
        source = source.replace(marker, "  step_count = step_count + 1\n"
                                "  write(step_id,'(i6.6)') step_count\n"
                                "  call write_vertical_snapshot('before_' // step_id // '.bin')\n"
                                + marker + "  call write_vertical_snapshot('after_' // step_id // '.bin')\n")
    else:
        source = source.replace(declaration, declaration + "\n  logical, save :: first_snapshot = .true.")
        source = source.replace(
            marker,
            "  if (first_snapshot) call write_vertical_snapshot('vertical_before.bin')\n"
            + marker
            + "  if (first_snapshot) call write_vertical_snapshot('vertical_after.bin')\n"
            + "  first_snapshot = .false.\n",
        )
    helper = Path(__file__).with_name("write_snapshot.f90").read_text()
    path.write_text(source + "\n" + helper)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("advance_vertical", type=Path)
    parser.add_argument("--every-step", action="store_true")
    args = parser.parse_args()
    instrument(args.advance_vertical, args.every_step)
