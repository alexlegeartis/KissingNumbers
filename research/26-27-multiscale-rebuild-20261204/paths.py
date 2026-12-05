"""Import the existing authenticated native-fibre input builder."""

from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'research' / '26-27-coupled-rebuild-20261204'))
