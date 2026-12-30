"""Offline proof replay. See upper_bounds/README.md for the argument."""

import argparse
import hashlib
import json
import lzma
import os
import subprocess
import tempfile
from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, wait
from fractions import Fraction as Q
from functools import lru_cache
from pathlib import Path

from . import bands, neighbors, two_point
from .bounds import capacity, combine, pair_poly, pairbound, root, root_power
from .common import capacities
from .coupled import compact_blocks, coupled
from .kernel import build, cube, direct, dy, extra, increment
from .wedges import price

HERE = Path(__file__).resolve().parent
RUN = HERE
ARCHIVE = HERE / "calistra.json.xz"

EXT = HERE
NINE = EXT
ADAPTIVE = NINE  # The December 27 proofs share a directory.
ADDITIONAL_PRIORS = {
    "9": 361, "10": 550, "11": 865, "12": 1347, "13": 2062, "14": 3172,
    "15": 4851, "17": 10951, "18": 16368,
}
BANDS_SHA256 = "63f2dcd191e055e7e8b7ae75a30867d70f2d5a389cb216451d1c62f91c7bf164"
PROJECTED_SHA256 = "02071898f524e6870b06e15200cbf8a013a8ad123cda8a3fc632afaf3b390210"
LAYERED_SHA256 = "85343938a522dbe14d8b58ea3aa6e8af068fd88ab582ac4293118c786d248dcc"


def band_archive(path, digest):
    raw = lzma.decompress(path.read_bytes())
    if hashlib.sha256(raw).hexdigest() != digest:
        raise ValueError("band archive hash mismatch")
    rows = json.loads(raw)
    if set(rows) != {str(n) for n in range(49, 97)}:
        raise ValueError("incomplete band archive")
    return rows


def read_bands(earlier=False, *, before_layers=False):
    rows = band_archive(EXT / "bands_49_96.json.xz", BANDS_SHA256)
    if earlier:
        return rows
    new = band_archive(ADAPTIVE / "projected_49_96.json.xz", PROJECTED_SHA256)
    fields = {"upper", "f", "caps", "mass"}
    for key, row in new.items():
        old = rows[key]
        if (
            set(row) not in (fields, fields | {"band"})
            or type(row["upper"]) is not int
            or not 1 <= row["upper"] < old["upper"]
        ):
            raise ValueError("invalid projected certificate")
        # Carry over only the independent two-point LP proof.
        row.update({name: old[name] for name in ("lp", "dual", "nodes", "weights")})
    if before_layers:
        return new
    latest = band_archive(HERE / "layered_49_96.json.xz", LAYERED_SHA256)
    for key, row in latest.items():
        if (
            set(row) != fields | {"band", "layers"}
            or type(row["upper"]) is not int
            or not 1 <= row["upper"] <= new[key]["upper"]
            or row["layers"] != 16
        ):
            raise ValueError("invalid layered certificate")
        row.update({name: rows[key][name] for name in ("lp", "dual", "nodes", "weights")})
    return latest


def check_band(n, row):
    lp = two_point.verify(n, row)
    ranked = row.get("ranked", False)
    bound = bands.evaluate(n, row, shared=ranked, narrow=ranked, joint=ranked)
    if type(row["upper"]) is not int or not 1 <= bound // 1 == row["upper"] < lp:
        raise ValueError("inconsistent integer bound or comparison")
    return row["upper"], lp


def current(table):
    """Apply the two December 30 indices without changing the historical witnesses."""
    updated = table.copy()
    targets = json.loads((HERE / "reused_25_48.json").read_text())
    if not set(targets) <= {str(i) for i in range(25, 49)}:
        raise ValueError("invalid reuse dimension")
    for key, target in targets.items():
        old = table[key]
        if (set(target) != {"N"} or type(target["N"]) is not int
                or not 3 <= target["N"] < old["N"]
                or old["blocks"] != f"refined_{key}.json.xz"):
            raise ValueError("invalid reused cardinality")
        updated[key] = dict(old, original_N=old["N"], N=target["N"])
    ranks = json.loads((HERE / "ranked_49_96.json").read_text())
    if set(ranks) != {str(i) for i in range(49, 97)}:
        raise ValueError("incomplete ranked index")
    for key, target in ranks.items():
        old = table[key]
        if (set(target) != {"upper", "layers"} or type(target["upper"]) is not int
                or not 1 <= target["upper"] <= old["upper"]
                or type(target["layers"]) is not int
                or target["layers"] not in {1 << i for i in range(12)}):
            raise ValueError("invalid ranked index")
        updated[key] = dict(old, **target, ranked=True)
    return updated


def read_edges(certs):
    rows = json.loads((EXT / "extension.json").read_text())
    if set(rows) != {str(n) for n in range(17, 49) if n != 24}:
        raise ValueError("incomplete coupled certificates")
    prior = {key: c["N"] - 1 for key, c in certs.items()}
    prior.update(ADDITIONAL_PRIORS)
    for key, row in rows.items():
        if (
            row["blocks"] != f"edges_{key}.json.xz"
            or type(row["N"]) is not int
            or not 3 <= row["N"] <= prior[key]
        ):
            raise ValueError("no strict improvement over previous release")
    return rows


def read_bisectors(certs):
    rows = json.loads((EXT / "bisectors.json").read_text())
    if set(rows) != {str(n) for n in range(9, 17)}:
        raise ValueError("incomplete bisector certificates")
    prior = ADDITIONAL_PRIORS | {"16": certs["16"]["N"] - 1}
    for key, row in rows.items():
        if (
            row["blocks"] != ("neighbors_9.json.xz" if key == "9" else f"bisectors_{key}.json.xz")
            or type(row["N"]) is not int
            or not 3 <= row["N"] <= prior[key]
        ):
            raise ValueError("invalid bisector certificate index")
    return rows


def read_adaptive(previous):
    """Check that the new certificates strictly improve the last release."""
    rows = json.loads((ADAPTIVE / "adaptive.json").read_text())
    if set(rows) != {str(n) for n in range(10, 24)}:
        raise ValueError("incomplete adaptive certificates")
    for key, row in rows.items():
        if (
            row["blocks"] != f"neighbors_{key}.json.xz"
            or type(row["N"]) is not int
            or not 3 <= row["N"] < previous[key]["N"]
        ):
            raise ValueError("invalid adaptive certificate index")
    return rows


def read_refined(previous):
    """Check that the new certificates strictly improve the coupled release."""
    rows = json.loads((ADAPTIVE / "refined.json").read_text())
    if set(rows) != {str(n) for n in range(25, 49)}:
        raise ValueError("incomplete refined certificates")
    for key, row in rows.items():
        if (
            row["blocks"] != f"refined_{key}.json.xz"
            or type(row["N"]) is not int
            or not 3 <= row["N"] < previous[key]["N"]
        ):
            raise ValueError("invalid refined certificate index")
    return rows


def bisector_grid(data, bits, volume, axis):
    """Match the exact price lattice by rounding both upper bounds upwards."""
    grid = data["grid"]
    prices = data["prices"]
    if (
        type(grid) is not int
        or not 0 <= grid <= bits
        or type(prices) is not list
        or len(prices) not in (47, 68, 227)
        or any(type(x) is not int or not 0 <= x <= 1 << 40 for x in prices)
    ):
        raise ValueError("invalid bisector parameters")

    def rescale(values):
        return [-((-v) >> (bits - grid)) for v in values]

    prefix = (data["N"] - 2,)
    if len(prices) >= 68:
        # coupled() checks this dimension against the requested row.
        n = data.get("n")
        if type(n) is not int or not 4 <= n <= 48:
            raise ValueError("invalid finite-cap dimension")
        prefix += (n,)
    if len(prices) == 227:
        if not 9 <= n <= 48 or not 3 <= data["N"] <= (362 if n == 9 else (1 << 30) + 2):
            raise ValueError("invalid common-neighbor parameters")
        prices = [*prices, *capacities(n, data["N"] - 2)]
    return rescale(volume), rescale(axis), (*prefix, *prices)


def compile_checker(exe):
    subprocess.run(
        [
            os.getenv("CXX", "c++"),
            "-std=c++17",
            "-O3",
            "-pthread",
            "-fno-strict-overflow",
            str(HERE / "triple.cpp"),
            "-o",
            str(exe),
        ],
        check=True,
    )


def triple(
    exe, d, ordinates, rules=(), bits=0, *, edge=None, bisectors=None, threads=1,
    local_cutoff=None, neighborhood=None,
):
    if len(ordinates) != (d + 1) ** 3:
        raise ValueError("wrong number of ordinates")
    data = str(d) + "\n" + " ".join(map(str, ordinates)) + "\n"
    command = [str(exe)]
    if edge is not None:
        if len(edge) != 2 * d + 1:
            raise ValueError("wrong edge degree")
        command.append("--bisectors" if bisectors is not None else "--coupled")
        data += " ".join(map(str, edge)) + "\n"
    if bisectors is not None:
        if edge is None or rules or len(bisectors) not in (48, 70, 388):
            raise ValueError("incompatible bisector arguments")
        if len(bisectors) == 70:
            command[-1] = "--finite-caps"
        elif len(bisectors) == 388:
            command[-1] = "--common"
        data += " ".join(map(str, bisectors)) + "\n"
    if neighborhood is not None:
        if bisectors is None or len(bisectors) != 388:
            raise ValueError("neighborhood needs common-neighbor prices")
        command[-1] = "--neighbors"
        data += " ".join(map(str, neighborhood)) + "\n"
    data += str(len(rules)) + "\n"
    if local_cutoff is not None:
        if rules or edge is not None:
            raise ValueError("unexpected extra terms in the projected check")
        command.append("--projected")
        data += str(local_cutoff) + "\n"
    for a, b, c, t in rules:
        # Round allowances down on the same lattice as the upper ordinates.
        value = (t * 2**bits) // 1
        data += " ".join(map(str, (a, b, c, *divmod(value, 1 << 64)))) + "\n"
    result = subprocess.run(
        command, input=data, text=True, capture_output=True, check=False,
        env=dict(os.environ, KISSING_THREADS=str(threads)),
    )
    if result.returncode or not result.stdout.startswith("PASS "):
        raise ValueError("triple check failed " + result.stderr + result.stdout)
    return result.stdout.strip()


def check(n, seed, reference, cert, exe):
    d = seed["d_bv"]
    if (
        n != seed["dim"]
        or not 3 <= n <= 48
        or not 2 <= d <= 28
        or len(seed["G"]) != d + 1
    ):
        raise ValueError("bad seed dimension or degree")
    S, D, K = build(n, seed["G"])
    if cert is None:
        # Our independent derivation uses no b00 or b01 and no reported
        # objective. Only b11 enters the old triple threshold.
        N = reference["upper"] + 1
        a = list(map(dy, seed["a"]))
        h1, h3 = reference["tilt"]
        H = [Q(h1, 2**60), Q(0), Q(h3, 2**60)]
        beta = dy(seed["b"]["b11"]) + Q(reference["floor"], 2**60)
        free = reference["free"]
        caps = []
    else:
        N = cert["N"]
        if type(N) is not int or not 3 <= N <= reference["upper"]:
            raise ValueError("no strict integer improvement")
        a = [Q(x, 2**48) for x in cert["a"]]
        H = list(map(Q, cert["H"]))
        beta = Q(cert["beta"])
        free = cert["free"]
        caps = [(Q(h), Q(price)) for h, price in cert["caps"]]
        features = [(k, Q(x), Q(y), Q(w)) for k, x, y, w in cert["extras"]]
        if any(type(k) is not int or not 1 <= k <= d for k, _, _, _ in features):
            raise ValueError("bad projected degree")
        S, D = increment(S, D, d, extra(n, features))

    if len(a) != 2 * d or len(H) > d:
        raise ValueError("bad harmonic degree")
    cost = sum(price * capacity(n, h) for h, price in caps)
    U = pairbound(pair_poly(n, S, D, a), caps)
    gap = combine(K, S, D, N, U, a, H, beta, free, cost)
    if gap <= 0:
        raise ValueError("cardinality comparison failed at N=" + str(N))
    T, R = cube(S, D, d)
    status = triple(exe, d, root(T, R, n, d, H, beta))
    return N - 1, gap, status


def check_direct(n, reference, cert, exe, threads=1):
    """Independent dyadic certificate. The comparison matrices are unnecessary here."""
    N = cert["N"]
    limit = reference["upper"] + (n == 9 and cert["blocks"] == "bisectors_9.json.xz")
    if type(N) is not int or not 3 <= N <= limit or not 4 <= n <= 48:
        raise ValueError("bad dimension or cardinality")
    adaptive = cert["blocks"] == f"neighbors_{n}.json.xz"
    priced = adaptive or cert["blocks"] == f"bisectors_{n}.json.xz"
    refined = cert["blocks"] == f"refined_{n}.json.xz"
    joint = priced or refined or cert["blocks"] in (f"coupled_{n}.json.xz", f"edges_{n}.json.xz")
    directory = ADAPTIVE if adaptive or refined or n == 9 else EXT
    path = directory / cert["blocks"] if joint else RUN / f"blocks_{n}.json.xz"
    raw = lzma.decompress(path.read_bytes())
    if cert["blocks"] != path.name or hashlib.sha256(raw).hexdigest() != cert["sha256"]:
        raise ValueError("block certificate hash mismatch")
    data = json.loads(raw)
    d = len(data["Y"]) - 1
    if "original_N" in cert:
        if not refined or data["N"] != cert["original_N"] or not 3 <= N < data["N"]:
            raise ValueError("invalid reuse of a coupled certificate")
        data["N"] = N
    if joint:
        compact = cert.get("compact", False)
        if compact:
            data = compact_blocks(data)
        volume, axis, bits, margin = coupled(
            n, N, data, compact=compact, reuse="original_N" in cert
        )
        terms = neighborhood = None
        local = []
        if adaptive:
            def check_local(degree, values, cutoff):
                local.append(triple(exe, degree, values, local_cutoff=cutoff, threads=threads))

            prices = data["prices"]
            if type(prices) is not list or any(
                type(x) is not int or not 0 <= x <= 1 << 40 for x in prices
            ):
                raise ValueError("invalid neighborhood prices")
            neighborhood = neighbors.corrections(data, check_local)
            data = dict(data, prices=prices[:227])
        if priced:
            volume, axis, terms = bisector_grid(data, bits, volume, axis)
        status = triple(
            exe, d, volume, edge=axis, bisectors=terms, threads=threads, neighborhood=neighborhood
        )
        if local:
            status += " projected=[" + ", ".join(local) + "]"
        return N - 1, margin, status
    if (data["n"], data["N"], data["bits"]) != (n, N, 90) or not 2 <= d <= 32:
        raise ValueError("block certificate parameters")
    b, H, beta = data["b"], data["H"], data["beta"]
    if (
        len(b) != 2 * d
        or len(H) > d + 1
        or any(type(t) is not int for t in b + H + [beta])
        or min(b) < 0
    ):
        raise ValueError("invalid direct coefficients")
    den = 1 << 90
    S, D = direct(n, data["Y"], den)
    b = [Q(t, den) for t in b]
    H = [Q(t, den) for t in H]
    beta = Q(beta, den)
    # A = sum_i b_i P_i - (N-2)H, so each signed correction cancels
    # exactly once for each choice of a third distinct point.
    p = pair_poly(n, S, D, b)
    for i, h in enumerate(H):
        p[i] -= (N - 2) * h
    caps = [(Q(h), Q(price)) for h, price in data.get("caps", [])]
    cost = sum(price * capacity(n, h) for h, price in caps)
    charge, rules = price(n, N, data.get("wedges"))
    cost += charge
    U = pairbound(p, caps)
    m = N - 1
    gap = m * (m - 1) * beta - Q(sum(S), D) - m * U - sum(b) - cost
    if gap <= 0:
        raise ValueError("cardinality comparison failed at N=" + str(N))
    T, R = cube(S, D, d)
    ordinates, bits = root_power(T, R, d, H, beta, with_scale=True)
    status = triple(exe, d, ordinates, rules, bits)
    return N - 1, gap, status


@lru_cache(maxsize=1)
def comparison_archive():
    return json.loads(lzma.decompress(ARCHIVE.read_bytes()))


def sharp24():
    """The sign is manifest from the factors on [-1, 1/2]."""
    from .cap_polynomials import coefficients, times

    p = [Q(1)]
    for root in (-1, Q(1, 2)):
        p = times(p, [-root, 1])
    for root in (Q(-1, 2), Q(-1, 4), 0, Q(1, 4)):
        p = times(p, times([-root, 1], [-root, 1]))
    f = coefficients(p, 24)
    if min(f) < 0 or f[0] <= 0 or sum(f) != 196560 * f[0]:
        raise ValueError("invalid 24D LP polynomial")
    return 196560


def verify_row(task):
    n, data, refs, exe, threads = task
    if n == 24:
        return f"PASS tau(24) <= {sharp24()} two-point LP"
    if n >= 49:
        upper, lp = check_band(n, data)
        return f"PASS tau({n}) <= {upper} two-point LP floor={lp}"
    key = str(n)
    ref = refs[key] if key in refs else {"upper": ADDITIONAL_PRIORS[key]}
    if data is not None and "blocks" in data:
        upper, gap, status = check_direct(n, ref, data, exe, threads)
    else:
        archive = comparison_archive()
        if set(archive) != set(refs):
            raise ValueError("inconsistent comparison archive")
        raw = archive[key]
        if hashlib.sha256(raw.encode()).hexdigest() != ref["sha256"]:
            raise ValueError("seed hash mismatch")
        upper, gap, status = check(n, json.loads(raw), ref, data, exe)
    # The displayed decimal only describes the exact positive margin.
    return f"{status} tau({n}) <= {upper} margin={float(gap):.8g}"


def parallel_rows(tasks, jobs):
    """Schedule expensive trees first and keep total checker threads within jobs."""
    # When a long run has more rows than workers the cheap rows finish
    # early. Give the larger adaptive trees multiple threads from the start.
    base = jobs // min(len(tasks), jobs)

    def cost(task):
        n = task[0]
        if 9 <= n <= 23:
            return max(base, jobs // (4 if n == 18 else 12))
        if 25 <= n <= 48 and (task[1] or {}).get("blocks") == f"refined_{n}.json.xz":
            return max(base, jobs // 16)
        return base

    queue = sorted(enumerate(tasks), key=lambda item: (cost(item[1]), -item[0]))
    pending = {}
    free = jobs
    results = {}
    next_index = 0
    with ProcessPoolExecutor(max_workers=min(jobs, len(tasks))) as pool:
        while queue or pending:
            while queue and cost(queue[-1][1]) <= free:
                index, task = queue.pop()
                threads = cost(task)
                pending[pool.submit(verify_row, (*task, threads))] = index, threads
                free -= threads
            done, _ = wait(pending, return_when=FIRST_COMPLETED)
            for future in done:
                index, threads = pending.pop(future)
                results[index] = future.result()
                free += threads
            while next_index in results:
                yield results.pop(next_index)
                next_index += 1


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "dimension", type=int, nargs="*", help="Default is all available rows"
    )
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument(
        "--initial",
        action="store_true",
        help="Replay our first certificate for each requested dimension",
    )
    mode.add_argument(
        "--before-transfer",
        action="store_true",
        help="Replay the 9D neighborhood proof and the earlier 10–96D rows",
    )
    mode.add_argument(
        "--before-refinement",
        action="store_true",
        help="Replay the 25–48D bounds before the numerical refinement",
    )
    mode.add_argument(
        "--before-projection",
        action="store_true",
        help="Replay the 49–96D bounds before the second projection and height sum",
    )
    mode.add_argument(
        "--before-layers",
        action="store_true",
        help="Replay the 49–96D bounds before splitting common neighbors by height",
    )
    mode.add_argument(
        "--before-ranks", action="store_true",
        help="Replay the December 29 table before the cardinality and rank checks",
    )
    mode.add_argument(
        "--compact", action="store_true",
        help="Use the shorter 48-fractional-bit global coefficients in 9–48D",
    )
    mode.add_argument(
        "--previous",
        action="store_true",
        help="Replay the release before the coupled 48D improvement",
    )
    mode.add_argument(
        "--reference",
        action="store_true",
        help="Replay Kremer's comparison bounds instead",
    )
    mode.add_argument(
        "--legacy",
        action="store_true",
        help="Replay the 30 bounds before the extension to 96D",
    )
    parser.add_argument(
        "--jobs", type=int, default=1, metavar="J",
        help="Total CPU budget for independent rows and C++ subdivision (default 1)",
    )
    args = parser.parse_args()
    if not 1 <= args.jobs <= 127:
        parser.error("--jobs must be between 1 and 127")
    refs = json.loads((HERE / "reference.json").read_text())
    certs = json.loads((HERE / "certificates.json").read_text())
    if args.initial:
        certs = {key: row.get("initial", row) for key, row in certs.items()}
    if args.previous:
        certs = {key: row.get("previous", row) for key, row in certs.items()}
    if set(refs) != set(certs) or set(certs) != {
        "16",
        "19",
        "20",
        "21",
        "22",
        "23",
        *(str(n) for n in range(25, 49)),
    }:
        raise ValueError("inconsistent dimension lists")
    table = refs if args.reference else certs
    latest = False
    if not (args.initial or args.previous or args.reference or args.legacy):
        earlier = args.before_transfer or args.before_refinement or args.before_projection
        table = certs | read_edges(certs) | read_bisectors(certs)
        table.update(read_bands(earlier, before_layers=args.before_layers))
        if not args.before_transfer:
            table.update(read_adaptive(table))
            if not args.before_refinement:
                table.update(read_refined(table))
        if not (earlier or args.before_layers or args.before_ranks):
            table = current(table)
            latest = True
            if args.compact:
                for key in table:
                    if int(key) <= 48:
                        table[key] = dict(table[key], compact=True)
    if args.initial and 9 in args.dimension:
        table["9"] = {
            "N": 362,
            "blocks": "bisectors_9.json.xz",
            "sha256": "a29ecd8eb3628b4bbec1934d36ebca9aa58b9e8e8d7679d7e33532e92eaa67e4",
        }
    dims = args.dimension or sorted(map(int, table))
    if 24 in dims and "9" in table:
        table["24"] = None
    for n in dims:
        if str(n) not in table:
            parser.error(f"no certificate for dimension {n} in this run")
    with tempfile.TemporaryDirectory() as tmp:
        exe = Path(tmp) / "check"
        if any(n <= 48 and n != 24 for n in dims):
            compile_checker(exe)
        tasks = [
            (n, None if args.reference else table[str(n)], refs, exe)
            for n in dims
        ]
        if args.jobs == 1 or len(dims) == 1:
            for task in tasks:
                print(verify_row((*task, args.jobs)), flush=True)
        else:
            for line in parallel_rows(tasks, args.jobs):
                print(line, flush=True)
    print(f"PASS {len(dims)} unrestricted bounds")
    if latest and set(range(9, 97)) - {24} <= set(dims):
        from .pfender import verify
        verify(table)


if __name__ == "__main__":
    main()
