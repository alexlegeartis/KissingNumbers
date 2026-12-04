"""Generate any of the four states of each switch and check their compatibility."""
import argparse
from pathlib import Path
import numpy as np
from verify_switches import keys


def prepare(dim, folder):
    with np.load(folder / f"base{dim}.npz") as base:
        integer, num, den = (base[k] for k in ("integer", "numerators", "denominators"))
    with np.load(folder / "switches.npz") as switches:
        u, s = switches["unpaired"], switches["paired"]
        cuts = np.cumsum(switches["sizes"])[:-1]
    if dim == 26:
        u, s = np.delete(u, 25, axis=1), np.delete(s, 25, axis=1)
    fixed = integer[~np.isin(keys(integer), keys(s))]
    states = []
    for raw, paired in zip(np.split(u, cuts), np.split(s, cuts)):
        rest = raw[~np.isin(keys(raw), keys(paired))]
        other = np.concatenate([rest, -rest])
        assert len(other) == len(raw) and len(np.unique(keys(other))) == len(raw)
        states.append([paired, other, raw, -raw])
    return fixed, num, den, states


def verify(fixed, num, den, states):
    # The base verifier checks the fixed points. Here every variable point is
    # tested against the fixed set, its own state, and all other switch regions.
    used = []
    for choices in states:
        union = np.unique(np.concatenate(choices), axis=0).astype(np.int32)
        assert np.all((union*union).sum(1) == 128)
        for group in choices:
            uu = group.astype(np.int32)
            gram = uu @ uu.T
            np.fill_diagonal(gram, 0)
            assert gram.max() <= 64
        for other in used:
            assert (union @ other.T).max() <= 64
        for i in range(0, len(fixed), 2048):
            assert (union @ fixed[i:i+2048].T).max() <= 64
        assert np.all(union.astype(object) @ num.T.astype(object) <= 64*den.astype(object))
        used.append(union)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--dimension", type=int, choices=[26,27], required=True)
    p.add_argument("--code", type=int, default=0)
    p.add_argument("--output", type=Path)
    p.add_argument("--verify", action="store_true")
    args = p.parse_args()
    fixed, num, den, states = prepare(args.dimension, Path(__file__).parent)
    if not 0 <= args.code < 4**len(states):
        p.error("Code out of range")
    if args.verify:
        verify(fixed, num, den, states)
        print(f"{args.dimension}D: all {4**len(states)} labeled configurations PASS")
    if args.output:
        chosen = [group[(args.code // 4**j) % 4] for j,group in enumerate(states)]
        np.savez_compressed(args.output, integer=np.concatenate([fixed]+chosen),
                            numerators=num, denominators=den)
