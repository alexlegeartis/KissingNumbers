"""Verified bound for the repository result registry."""
import importlib.util
from pathlib import Path


def results():
    path = Path(__file__).with_name('verify.py')
    spec = importlib.util.spec_from_file_location('ambient_guard_rebuild26_verify', path)
    proof = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(proof)
    return [proof.check()]


if __name__ == '__main__':
    for record in results():
        print(f"dimension {record['dimension']}: {record['total']}")
