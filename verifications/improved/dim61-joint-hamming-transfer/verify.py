#!/usr/bin/env python3
"""Replay the exact 61D Hamming-bank transfer from its pinned predecessor."""
import json
from pathlib import Path
import subprocess

here = Path(__file__).resolve().parent
root = here.parents[2]
result = subprocess.run(["node", str(here / "verify.cjs"), str(root)],
                        check=True, text=True, capture_output=True)
verified = json.loads(result.stdout)
claim = json.loads((here / "claims.json").read_text())
if verified["status"] != "PASS" or verified["total"] != claim["lower_bounds"]["61"]:
    raise SystemExit("61D claim mismatch")
print(result.stdout.strip())
