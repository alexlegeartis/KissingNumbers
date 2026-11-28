#!/usr/bin/env python3
"""Replay the 60D predecessor and exact joint Hamming phase witness."""
import json
from pathlib import Path
import subprocess
import sys

here = Path(__file__).resolve().parent
root = here.parents[2]
old = here.parent / "dim60-affine-translate-banks" / "verify.py"
subprocess.run([sys.executable, str(old)], check=True)
result = subprocess.run(["node", str(here / "verify.mjs"), str(root)],
                        check=True, text=True, capture_output=True)
verified = json.loads(result.stdout)
claim = json.loads((here / "claims.json").read_text())
if verified["status"] != "PASS" or verified["total"] != claim["lower_bounds"]["60"]:
    raise SystemExit("60D claim mismatch")
print(result.stdout.strip())
