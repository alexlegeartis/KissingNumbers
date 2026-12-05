"""Verified 35D bound for the repository result registry."""
import json
from pathlib import Path
import subprocess
import sys


def results():
    proof = Path(__file__).with_name('verify.py')
    p = subprocess.run([sys.executable, '-B', str(proof)],
                       check=True, capture_output=True, text=True)
    record = json.loads(p.stdout)
    if record['status'] != 'PASS' or record['dimension'] != 35:
        raise ValueError('35D exact replay failed')
    return [{'dimension': record['dimension'], 'total': record['verified_count']}]


if __name__ == '__main__':
    for record in results():
        print(f"dimension {record['dimension']}: {record['total']}")
