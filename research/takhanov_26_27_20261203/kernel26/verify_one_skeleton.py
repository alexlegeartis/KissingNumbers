"""One-skeleton-row exchanges, with pinned data and clipping from verify_kernel26."""
import itertools
from collections import Counter
from pathlib import Path
import sys
from verify_kernel26 import WALLS, base_polytope, clip, source


def verify(spec, projections):
    # Check the wall provenance and the ordinary four-chart cover first.
    base_polytope(spec, projections)
    quints = spec["five_coordinate_supports"]
    quads = spec["four_coordinate_supports"]
    for typ, data in [("tetrad", q) for q in quads] + [("axis", j) for j in range(10)]:
        corners = []
        for mask in itertools.product((0, 1), repeat=10):
            # Magnitudes normally lie in [0,1/2], except for the released
            # coordinate of a unit vector, which can go up to one.
            corner = tuple(x*(2 if typ=="axis" and i==data else 1) for i,x in enumerate(mask))
            corners.append((corner+(2,), sum(1 << (2*i+v) for i,v in enumerate(mask))))
        walls = list(WALLS)
        if typ == "tetrad":
            w = tuple(2*int(i in data) for i in range(10))
            walls.remove(w)
            # Release the entire support, allowing any of its sixteen signs.
        for j, a in enumerate(walls, 20):
            corners = clip(corners, a, 2, j)
        exception = 0
        for p, _ in corners:
            q = p[-1]
            sqnorm = sum(x*x for x in p[:-1])
            if typ == "axis":
                assert sqnorm-p[data]**2 <= 4*(q-p[data])**2
            if sqnorm < q*q:
                continue
            if typ == "axis" and p[data] == q and sqnorm == q*q:
                exception += 1
                continue
            if typ == "tetrad" and all(2*p[i] == q*int(i in data) for i in range(10)):
                exception += 1
                continue
            # All other high-norm vertices remain below a full quint half sum.
            assert all(2*v <= q for v in p[:-1])
            assert any(all(i in support or p[i] == 0 for i in range(10)) for support in quints)
        assert exception == 1

    template = spec["template_numerators_and_denominators"]
    occupied = {tuple(1 if v>0 else -1 for v in r[:-1]) for r in template}
    empty = [s for s in itertools.product((-1,1), repeat=5) if s not in occupied]
    price_distribution = Counter()
    for axis, direction in itertools.product(range(10), (-1,1)):
        prices = []
        for q in quints:
            families = []
            for sign in empty:
                # Units of one tenth. Lower bound the donor dot product by
                # greedily spending the 20 units on the lowest coefficients.
                limits = [6 if i==axis and s==direction else 5 for i,s in zip(q,sign)]
                forced = []
                for i, row in enumerate(template):
                    b = [h*v for h,v in zip(sign,row)]
                    left = 20
                    numerator = 0
                    for j in sorted(range(5), key=b.__getitem__):
                        delta = min(left, limits[j])
                        left -= delta
                        numerator += delta*b[j]
                    assert left == 0
                    if numerator > 5*row[-1]:
                        forced.append(i)
                assert forced
                families.append(set(forced))
            assert all(not a&b for a,b in itertools.combinations(families,2))
            prices.extend(map(len, families))
        # Deleting a skeleton point needs two freshly opened empty caps to
        # gain one, unless the original skeleton point itself is restored.
        assert sum(sorted(prices)[:2]) >= 3
        price_distribution[sum(sorted(prices)[:2])] += 1
    print("A released tetrad support or axis adds only its own signed points outside the old cap cover.")
    print("Cheapest two vacant caps after one signed-axis release:", dict(price_distribution))
    print("No gain from deleting one tetrad and <=3 template rows or one axis and <=2 template rows.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    verify(*source(Path(sys.argv[1])))
