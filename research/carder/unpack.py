#!/usr/bin/env python3
"""Materialize a Carder submission using only the tracked Zenodo files."""
import argparse
import io
from pathlib import Path
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parent
OLD = {33: 370576, 34: 391008, 35: 415364, 38: 652088, 40: 1139175}
NEW = {33: 370588, 35: 415368}
MEMBERS = ("README.md", "verify.py", "witness.npz", "predecessor-license.txt")

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dimension", type=int, choices=sorted(OLD))
    parser.add_argument("out", type=Path, help="new directory for upstream files")
    parser.add_argument("--points", type=int, help="select an archived point count")
    args = parser.parse_args()
    d = args.dimension
    points = args.points if args.points is not None else NEW.get(d, OLD[d])
    stem = f"kissing-{d}-{points}"
    if points == NEW.get(d):
        base = ROOT / "zenodo-24707886"
        data = (base / (stem + "-submission.zip")).read_bytes()
        cert = (base / (stem + "-certificate.txt")).read_bytes()
    elif points == OLD[d]:
        path = ROOT / "zenodo-24619144" / "kissing-records-2026-11-28.zip"
        with ZipFile(path) as outer:
            data = outer.read(stem + "-submission.zip")
            cert = outer.read(stem + "-certificate.txt")
    else:
        parser.error(f"no archived construction {stem!r}")
    with ZipFile(io.BytesIO(data)) as archive:
        if sorted(archive.namelist()) != sorted(MEMBERS):
            raise ValueError(f"{stem}: unexpected archive contents")
        files = {name: archive.read(name) for name in MEMBERS}
    args.out.mkdir(parents=True, exist_ok=False)
    for name, contents in files.items():
        (args.out / name).write_bytes(contents)
    (args.out / (stem + "-certificate.txt")).write_bytes(cert)

if __name__ == "__main__":
    main()
