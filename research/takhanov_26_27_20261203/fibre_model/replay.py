"""Count all assignments of the fixed 32 classes in the archived compatibility table."""
from pathlib import Path
import numpy as np


def main():
    with np.load(Path(__file__).with_name("csp_model.npz")) as model:
        classes = model["c"]
        rows = model["row"]
        conflicts = model["ca"]
        groups = [np.flatnonzero(rows[:, 0] == index) for index in classes]
        assert len(groups) == 32 and all(len(group) == 56 for group in groups)
        assert np.array_equal(conflicts, conflicts.T)
        assert np.array_equal(np.sort(np.concatenate(groups)), np.arange(len(rows)))
        # Bit j of a mask permits choice j of the indicated other class.
        bits = np.left_shift(np.uint64(1), np.arange(56, dtype=np.uint64))
        compatible = (~conflicts[:, np.asarray(groups)]).astype(np.uint64) @ bits

    def count(domains):
        if not domains:
            return 1
        group = min(domains, key=lambda g: domains[g].bit_count())
        choices = domains[group]
        remaining = {g: mask for g, mask in domains.items() if g != group}
        total = 0
        while choices:
            bit = choices & -choices
            choices ^= bit
            row = groups[group][bit.bit_length() - 1]
            narrowed = {g: mask & int(compatible[row, g]) for g, mask in remaining.items()}
            if all(narrowed.values()):
                total += count(narrowed)
        return total

    answer = count({g: (1 << len(group)) - 1 for g, group in enumerate(groups)})
    assert answer == 128
    print(f"{answer} complete assignments for the archived 32-class table")


if __name__ == "__main__":
    main()
