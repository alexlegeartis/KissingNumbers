"""The README figure, drawn directly from the scored history. No plotting dependencies."""

from collections import Counter
from credits import TEAM, contributor, source_label
from html import escape
from math import cos, log10, pi, sin

INK = "#142338"
MUTED = "#50657d"
RED = "#b32b1d"
TEAL = "#006c69"
LINE = "#94a9be"
GRID = "#cdd9e4"
PAPER = "#ffffff"
DIMS = range(11, 49)


def primitives(svg):
    def label(x, y, text, size=19, color=INK, anchor="start", bold=False):
        weight = ' font-weight="bold"' if bold else ''
        svg.append(f'<text x="{x:.1f}" y="{y:.1f}" text-anchor="{anchor}" font-size="{size}"'
                   f' fill="{color}"{weight}>{escape(str(text))}</text>')

    def line(x1, y1, x2, y2, color=INK, width=1, dash=False):
        style = ' stroke-dasharray="3 3"' if dash else ''
        svg.append(f'<path d="M{x1:.1f} {y1:.1f}L{x2:.1f} {y2:.1f}" stroke="{color}"'
                   f' stroke-width="{width}"{style}/>')

    def rect(x, y, w, h, color):
        svg.append(f'<rect x="{x}" y="{y}" width="{w:.1f}" height="{h}" fill="{color}"/>')

    return label, line, rect


def draw(start, history, date, project):
    records = {d: [s for s in history[d] if s.added] for d in DIMS}
    bounds = {d: rows[-1].best if rows else start[d] for d, rows in records.items()}
    gains = {d: n - start[d] for d, n in bounds.items()}
    total = sum(gains.values())
    colors = {d: (RED if contributor(rows[-1].report.credit) == contributor(project) else TEAL) if rows else MUTED
              for d, rows in records.items()}
    svg = [
        '<svg xmlns="http://www.w3.org/2000/svg" width="1500" height="930" viewBox="0 0 1500 930" '
        'role="img" aria-labelledby="title description">',
        '<title id="title">Kissing number lower bounds in dimensions 11–48</title>',
        f'<desc id="description">Logarithmic scale. From 30 August 2026 through {date}, '
        f'{total:,} spheres were added across {sum(n > 0 for n in gains.values())} dimensions. '
        'Only increases over the previous best count. See records/README.md for the data.</desc>',
        '<rect width="1500" height="930" fill="white"/>',
        """<g font-family="'Times New Roman','Liberation Serif',serif">""",
    ]

    label, line, rect = primitives(svg)

    def mark(x, y, color):
        if color == MUTED:
            svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="6" fill="{color}" stroke="white"/>')
            return
        radii = [12, 5.3] * 5 if color == RED else [9] * 4
        points = []
        for i, r in enumerate(radii):
            angle = i * 2 * pi / len(radii)
            points.append(f"{x+r*sin(angle):.1f},{y-r*cos(angle):.1f}")
        svg.append(f'<polygon points="{" ".join(points)}" fill="{color}" stroke="white"/>')

    label(46, 53, "Kissing number lower bounds in dimensions 11–48", 36, bold=True)
    label(1453, 52, f"30 August 2026 – {date}", 21, MUTED, "end")
    line(46, 74, 1454, 74, width=1.6)

    def x(d):
        return 139 + (d - 11) * 34.6

    def y(n):
        return 782 - 132 * log10(n / 1000)

    # Axes and major/minor ticks on a base-ten log scale.
    for exponent in range(2, 8):
        for k in range(1, 10):
            n = k * 10**exponent
            v = y(n)
            if 105 < v < 848:
                if k == 1:
                    line(115, v, 1454, v, GRID, dash=True)
                    label(105, v + 6, f"{n:,}", 17, MUTED, "end")
                line(115, v, 121 if k == 1 else 118, v, MUTED)
    line(115, 103, 115, 848, width=1.4)
    line(115, 848, 1454, 848, width=1.4)
    for d in DIMS:
        line(x(d), 848, x(d), 854)
        label(x(d), 875, d, 19, colors[d] if gains[d] else INK, "middle", bool(gains[d]))
    label(785, 910, "Dimension", 22, anchor="middle")

    # Use the empty space above the small dimensions for the gains and key.
    rect(145, 98, 853, 261, PAPER)
    label(174, 135, "Largest gains by dimension", 25, bold=True)
    relative = {d: gains[d] / start[d] for d in DIMS}
    largest = sorted(DIMS, key=relative.get, reverse=True)[:5]
    for i, d in enumerate(largest):
        v = 169 + 34 * i
        w = 224 * relative[d] / relative[largest[0]]
        label(220, v + 6, f"{d}D", 20, anchor="end", bold=True)
        rect(234, v - 7, w, 14, colors[d])
        label(244 + w, v + 6, f"+{relative[d]:.2%}", 19, colors[d], bold=True)
    line(233, 153, 233, 321)
    label(174, 348, "Percentage increase over each opening bound", 17, MUTED)
    line(593, 111, 593, 323, GRID, 1.5)
    label(627, 147, f"+{total:,}", 42, RED, bold=True)
    label(627, 178, "spheres above the opening bounds", 22)
    label(627, 221, "Last increase in each dimension", 20, bold=True)
    for i, (color, text) in enumerate([(RED, TEAM), (TEAL, "Other contributors or teams"),
                                       (MUTED, "No increase")]):
        v = 249 + i * 30
        mark(638, v, color)
        label(659, v + 6, text, 19, color, bold=color != MUTED)

    points = " ".join(f"{x(d):.1f},{y(bounds[d]):.1f}" for d in DIMS)
    svg.append(f'<polyline points="{points}" fill="none" stroke="{LINE}" stroke-width="2.2"/>')
    # Stagger the dense middle of the curve. Outside it, offset labels
    # perpendicularly to the rising line, alternating sides.
    for d in DIMS:
        u, v, color = x(d), y(bounds[d]), colors[d]
        mark(u, v, color)
        if 24 <= d <= 38:
            text_y = (371 if d % 2 == 0 else 402) - (49 if d >= 32 else 0)
            line(u, text_y + 7, u, v - 15, LINE)
            text_x = u
        elif d < 24:
            if d == 11:
                text_x, text_y = u, v + 24
            else:
                sign = 1 if d % 2 == 0 else -1
                text_x, text_y = u + sign * 24, v + sign * 24 + 6
        else:
            sign = 1 if d % 2 else -1
            if d == 48:
                text_x, text_y = u - 6, v - 22
            else:
                offset = {39: 14, 40: 0, 41: 14, 42: 42}.get(d, 34)
                distance = {40: 85, 42: 105}.get(d, 58)
                text_x, text_y = u + sign * offset, v + sign * distance + 6
                line(u + sign * offset * .2, v + sign * 12,
                     text_x, text_y - (21 if sign > 0 else -7), LINE)
        label(text_x, text_y, f"{bounds[d]:,}", 17, color if gains[d] else INK, "middle", d >= 24)

    # Contribution totals count every strict increase, even if later surpassed.
    amounts = Counter()
    for rows in records.values():
        for s in rows:
            amounts[contributor(s.report.credit)] += s.added
    names = [name for name, _ in amounts.most_common()]
    groups = [(name, [name]) for name in names[:7]]
    if len(names) > 7:
        groups.append((f"Other credits ({len(names)-7})", names[7:]))
    groups.append(("All contributors", names))
    rect(673, 506, 767, 322, PAPER)
    label(693, 541, "Spheres added by contributor in 11–48D", 26, bold=True)
    for u, text in [(705, "Contributor or team"), (998, "Dimensions"), (1126, "Increases"),
                    (1300, "Spheres"), (1407, "Share")]:
        label(u, 572, text, 18, MUTED, "start" if u == 705 else "end")
    line(693, 581, 1420, 581)
    for i, (name, members) in enumerate(groups):
        v = 582 + i * 26
        last = i == len(groups) - 1
        if last:
            line(693, v, 1420, v)
        elif i % 2 == 0:
            rect(693, v, 727, 26, "#f1f5f8")
        dims = [d for d, rows in records.items() for s in rows if contributor(s.report.credit) in members]
        n = sum(amounts[member] for member in members)
        label(705, v + 19, source_label(name), 19, bold=last)
        label(998, v + 19, len(set(dims)), 19, anchor="end", bold=last)
        label(1126, v + 19, f"{len(dims):,}", 19, anchor="end", bold=last)
        label(1300, v + 19, f"+{n:,}", 19, INK if last else RED, "end", True)
        label(1407, v + 19, f"{n/total:.1%}", 19, anchor="end", bold=last)
    line(693, v + 27, 1420, v + 27)
    svg.append("</g>\n</svg>\n")
    return "\n".join(svg)


def draw_upper(lower, upper, start, ranking, contributions, date):
    """Show both sides on a common scale. Rankings span all 96 dimensions."""
    svg = [
        '<svg xmlns="http://www.w3.org/2000/svg" width="1500" height="930" viewBox="0 0 1500 930" '
        'role="img" aria-labelledby="title description">',
        '<title id="title">Kissing number upper and lower bounds in dimensions 1–96</title>',
        f'<desc id="description">Logarithmic scale. Through {date}, integer upper bounds '
        f'decreased in {len(ranking)} dimensions relative to the race opening. '
        'The two curves agree in 1, 2, 3, 4, 8 and 24 dimensions. See records/UPPER.md.</desc>',
        '<rect width="1500" height="930" fill="white"/>',
        """<g font-family="'Times New Roman','Liberation Serif',serif">""",
    ]
    label, line, rect = primitives(svg)
    label(46, 53, "Kissing number bounds in dimensions 1–96", 36, bold=True)
    label(1453, 52, f"30 August 2026 – {date}", 21, MUTED, "end")
    line(46, 74, 1454, 74, width=1.6)

    def x(d):
        return 157 + (d-1)*13.45

    def y(n):
        return 837 - 44*log10(n)

    def dot(u, v, color, size=4):
        svg.append(f'<circle cx="{u:.1f}" cy="{v:.1f}" r="{size}" fill="{color}" stroke="white"/>')

    def points(values, dims):
        return " ".join(f"{x(d):.1f},{y(values[d]):.1f}" for d in dims)

    dims = range(1, 97)
    for k in range(17):
        v = y(10**k)
        if k % 2 == 0:
            line(137, v, 1453, v, GRID, dash=True)
            tick = f"{10**k:,}" if k <= 6 else "10" + str(k).translate(str.maketrans("0123456789", "⁰¹²³⁴⁵⁶⁷⁸⁹"))
            label(124, v+6, tick, 18, MUTED, "end")
        line(137, v, 143, v, MUTED)
    line(137, 108, 137, 837)
    line(137, 837, 1454, 837)
    for d in dims:
        line(x(d), 837, x(d), 846 if d % 4 == 0 else 841, MUTED)
        if d == 1 or d % 4 == 0:
            label(x(d), 869, d, 19, anchor="middle", bold=d % 8 == 0)
    label(795, 910, "Dimension", 22, anchor="middle")

    svg.append(f'<polygon points="{points(upper, dims)} {points(lower, reversed(dims))}" fill="#eef2f6"/>')
    for data, color in [(upper, RED), (lower, TEAL)]:
        svg.append(f'<polyline points="{points(data, dims)}" fill="none" stroke="{color}" stroke-width="2.3"/>')
        for d in dims:
            if lower[d] != upper[d]:
                dot(x(d), y(data[d]), color)
    for d in dims:
        if lower[d] == upper[d]:
            dot(x(d), y(upper[d]), INK, 5)
    for d in range(8, 97, 8):
        u, v = x(d), y(upper[d])
        color = INK if upper[d] == lower[d] else RED
        line(u-2, v-7, u-23, v-37, color)
        label(u-19, v-44, f"{upper[d]:,}", 19, color, "end", True)
    for d in (16, 32, 48, 64, 80, 96):
        u, v = x(d), y(lower[d])
        if d == 48:
            line(u+4, v+5, u+23, v+28, TEAL)
            label(u+29, v+34, f"{lower[d]:,}", 18, TEAL, bold=True)
        else:
            offset = 97 if d == 96 else 45
            line(u, v+6, u, v+offset-18, TEAL)
            label(u, v+offset, f"{lower[d]:,}", 18, TEAL, "end" if d == 96 else "middle", True)

    rect(160, 101, 716, 219, PAPER)
    label(178, 135, "Largest percentage reductions", 25, bold=True)
    for i, d in enumerate(ranking[:5]):
        v = 169 + 34*i
        largest = ranking[0]
        percent = (start[d]-upper[d])/start[d]
        width = 218 * percent * start[largest] / (start[largest]-upper[largest])
        label(223, v+6, f"{d}D", 20, anchor="end", bold=True)
        rect(237, v-7, width, 14, RED)
        label(248+width, v+6, f"{percent:.4%}", 19, RED, bold=True)
    line(236, 153, 236, 321)
    line(593, 111, 593, 323, GRID, 1.5)
    for i, (color, text) in enumerate([(RED, "Upper bound"), (TEAL, "Lower bound"), (INK, "Exact value")]):
        v = 134 + i*31
        if color != INK:
            line(623, v, 655, v, color, width=2)
        dot(639, v, color, 6)
        label(670, v+6, text, 21, color, bold=True)
    label(626, 263, "Opening upper bounds", 19, bold=True)
    label(626, 289, "1–48D (August table)", 18, MUTED)
    label(626, 314, "49–96D (two-point LP)", 18, MUTED)

    # Keep the ranges separate. A single high-dimensional reduction can
    # outweigh the entire small-dimensional race by orders of magnitude.
    rect(728, 545, 726, 284, PAPER)
    label(749, 571, "Spheres excluded by contributor", 26, bold=True)
    for u, text in [(758, "Contributor or team"), (1042, "Dimensions"), (1195, "1–48D"), (1420, "49–96D")]:
        label(u, 601, text, 18, MUTED, "start" if u == 758 else "end")
    line(749, 610, 1430, 610)
    named = contributions[:7]
    if len(contributions) > 7:
        named.append(("Other contributors", sum((a for _, a in contributions[7:]), Counter())))
    all_amounts = Counter({d: start[d]-upper[d] for d in ranking})
    for i, (name, amounts) in enumerate([*named, ("All contributors", all_amounts)]):
        h = 25 if len(named) <= 7 else 23
        v = 611 + i*h
        last = i == len(named)
        if last:
            line(749, v, 1430, v)
        elif i % 2 == 0:
            rect(749, v, 681, h, "#f1f5f8")
        label(758, v+20, contributor(name), 19, bold=last)
        label(1042, v+20, len(amounts), 19, anchor="end", bold=last)
        small = sum(n for d, n in amounts.items() if d <= 48)
        for u, n in [(1195, small), (1420, sum(amounts.values())-small)]:
            label(u, v+20, f"{n:,}" if n else "—", 19, INK if last else RED if n else MUTED, "end", True)
    line(749, v+h+1, 1430, v+h+1)
    svg.append("</g>\n</svg>\n")
    return "\n".join(svg)
