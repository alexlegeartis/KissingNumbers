#!/usr/bin/env python3
"""Replay the exact 60D predecessor and append certificate."""
from pathlib import Path
import subprocess

here = Path(__file__).resolve().parent
root = here.parents[2]
predecessor = root / "verifications/improved/dim60-d4-affine-cube-fold/verify.mjs"
for rel in (
    "verifications/improved/dim62-67-rm2-cubic-cosets/witness.txt",
    "verifications/improved/dim60-61-rm80-puncture/extra60.json.gz.b64",
    "verifications/improved/dim60-61-rm80-guard-transfer/transfer60.txt.gz.b64",
):
    (root / rel).read_bytes()
for path in (predecessor, here / "verify.mjs", here / "witness.json"):
    path.read_bytes()
subprocess.run(["node", str(predecessor), str(root)], check=True)
subprocess.run(["node", str(here / "verify.mjs"), str(root)], check=True)
