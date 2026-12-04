"""Build the pinned stand-alone Mars executable in a fresh Linux-native directory."""
import argparse
import os
from pathlib import Path
import shutil
import subprocess

PINS = {
    "MGITM": ("https://github.com/dpawlows/MGITM.git", "278544ca392c4498e0c195765399ea4fde77b1a5"),
    "share": ("https://github.com/SWMFsoftware/share.git", "b52aecd904e8dfde9a71c8a134bd23a6dbff4157"),
    "util": ("https://github.com/SWMFsoftware/util.git", "5cd97c1cb49922639b337518fd26a7e73a297dd6"),
}


def checkout(directory, name):
    url, commit = PINS[name]
    if not directory.exists():
        directory.mkdir()
        subprocess.run(["git", "init", "-q"], cwd=directory, check=True)
        subprocess.run(["git", "fetch", "--quiet", "--depth=1", url, commit], cwd=directory, check=True)
        subprocess.run(["git", "checkout", "-q", "--detach", "FETCH_HEAD"], cwd=directory, check=True)
    actual = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=directory, text=True).strip()
    if actual != commit:
        raise RuntimeError(f"Expected {commit} at {directory}, found {actual}")


def configure(root, mode):
    model = root / "MGITM"
    checkout(model, "MGITM")
    for lib in ("share", "util"):
        checkout(model / lib, lib)
    if (model / "Makefile.def").exists():
        raise FileExistsError(f"Already configured: {model}")
    src = model / "src"
    links = {"ModPlanet.f90": "ModMars.f90", "planet.f90": "Mars.f90", "user.f90": "userMars.f90"}
    for path in src.glob("*.Mars.f90"):
        links[path.name.replace(".Mars.f90", ".f90")] = path.name
    for dest, target in links.items():
        (src / dest).symlink_to(target)
    shutil.copyfile(src / "ModSize.f90.orig", src / "ModSize.f90")
    # The input tree and Mars links exist before Config.pl, so it skips its
    # planet-switch and data-replacement operations. Disallow actual removals.
    guard = root / "safe-bin"
    guard.mkdir()
    rm = guard / "rm"
    rm.write_text("""#!/bin/sh
for item in "$@"; do
    case "$item" in
        -f|--) ;;
        -*) echo "Refusing rm option $item" >&2; exit 1 ;;
        *) if test -e "$item" || test -L "$item"; then
               echo "Refusing removal of $item" >&2; exit 1
           fi ;;
    esac
done
""")
    rm.chmod(0o755)
    env = dict(os.environ, PATH=str(guard) + ":" + os.environ["PATH"], PERL5LIB=".", GITINFO="NO")
    grid = "8,4,120,4" if mode == "3d" else "1,1,120,4"
    subprocess.run(["perl", "Config.pl", "-install", "-mars", "-compiler=gfortran", "-g=" + grid],
                   cwd=model, env=env, check=True)
    conf = model / "Makefile.conf"
    # Old mpif.h callers pass heterogeneous buffers to the MPI externals.
    text = conf.read_text().replace(" -cpp ", " -cpp -fallow-argument-mismatch ")
    conf.write_text(text)
    return model, env


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("mode", choices=("1d", "3d"))
    args = parser.parse_args()
    base = args.directory.resolve()
    base.mkdir(parents=True, exist_ok=True)
    model, environment = configure(base, args.mode)
    subprocess.run(["make", "-j4", "GITM"], cwd=model, env=environment, check=True)
