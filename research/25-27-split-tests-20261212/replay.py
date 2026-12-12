"""Recompute the proof receipt for the 25D–27D split experiments."""
import argparse
import json
from pathlib import Path

import circles
import flexibility
import split


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("inputs", type=Path, help="Directory holding the 26D source archive")
    parser.add_argument("--check", action="store_true", help="Compare against verification.json")
    args = parser.parse_args()
    receipt = {"exchange25": flexibility.check(), "radial25": circles.check(),
               "mixed": split.check(args.inputs)}
    payload = json.dumps(receipt, indent=2)
    if args.check:
        reference = Path(__file__).with_name("verification.json")
        if json.loads(payload) != json.loads(reference.read_text()):
            raise RuntimeError("Proof results differ from the checked-in receipt")
    print(payload)


if __name__ == "__main__":
    main()
