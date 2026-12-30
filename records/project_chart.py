"""One figure per integer kissing-number series."""

from html import escape
from math import log10

from chart import GRID, INK, LINE, MUTED as SLATE, TEAL, RED
from participation import panel
from timeline import DIMENSIONS


def draw(name, rows, latest, day):
    upper = name == "upper"
    color = RED if upper else TEAL
    change = "reduction" if upper else "increase"
    ranking = sorted((d for d, r in rows.items() if not r.matched), key=lambda d: -rows[d].percent)
    title = f"Kissing number {name} bounds in dimensions 1–96"
    svg = [
        '<svg xmlns="http://www.w3.org/2000/svg" width="1440" height="CANVAS" viewBox="0 0 1440 CANVAS" '
        'role="img" aria-labelledby="title description">',
        f'<title id="title">{title}</title>',
        f'<desc id="description">Latest integer bounds as of {day}. The largest project '
        f'{change} is in {ranking[0]}D. See the table for sources.</desc>',
        '<rect width="1440" height="CANVAS" fill="white"/>',
        """<g font-family="'Times New Roman','Liberation Serif',serif">""",
    ]

    def text(x, y, label, size=22, fill=INK, anchor="start", bold=False):
        weight = ' font-weight="bold"' if bold else ''
        svg.append(f'<text x="{x:.1f}" y="{y:.1f}" fill="{fill}" text-anchor="{anchor}" '
                   f'font-size="{size}"{weight}>{escape(str(label))}</text>')

    def line(x1, y1, x2, y2, stroke=LINE, width=1, dash=False):
        rule = ' stroke-dasharray="4 5"' if dash else ''
        svg.append(f'<path d="M{x1:.1f} {y1:.1f}L{x2:.1f} {y2:.1f}" stroke="{stroke}" '
                   f'stroke-width="{width}"{rule}/>')

    def rect(x, y, width, height, fill="white", title=None):
        if title:
            svg.append(f'<rect x="{x:.9f}" y="{y}" width="{width:.9g}" height="{height}" fill="{fill}">'
                       f'<title>{escape(title)}</title></rect>')
            return
        svg.append(f'<rect x="{x}" y="{y}" width="{width:.2f}" height="{height}" fill="{fill}"/>')

    def dot(x, y, style):
        ink = "#798da0" if style in {"other", "later"} else color
        fill = "white" if style in {"matched", "later"} else ink
        svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="5.1" fill="{fill}" '
                   f'stroke="{ink}" stroke-width="2.3"/>')

    def x(d):
        return 110 + 13.35*(d-1)

    scale = 535/(16 if upper else 12)

    def y(d):
        return 684 - log10(latest[d])*scale

    text(43, 52, title, 38, bold=True)
    text(1395, 50, day.strftime("%d %B %Y"), 24, SLATE, "end")
    line(43, 73, 1395, 73, INK, 1.6)
    text(43, 111, "Spheres (log scale)", 24, bold=True)
    styles = {d: "leading" if r.project_first else "matched" if r.matched else "later"
              for d, r in rows.items()}
    keys = [("leading", "This project")]
    if "matched" in styles.values():
        keys.append(("matched", "Matched by this project"))
    if "later" in styles.values():
        keys.append(("later", "Later record"))
    keys.append(("other", "Reference bounds"))
    positions = {2: (850, 1170), 3: (600, 835, 1170), 4: (340, 540, 860, 1170)}[len(keys)]
    for pos, (style, label) in zip(positions, keys, strict=True):
        dot(pos, 103, style)
        text(pos+17, 111, label, 22, SLATE if style in {"other", "later"} else color, bold=True)

    for k in range(0, 17 if upper else 13, 2):
        v = 684 - scale*k
        tick = "10"+str(k).translate(str.maketrans("0123456789", "⁰¹²³⁴⁵⁶⁷⁸⁹"))
        text(86, v+7, tick if k else "1", 21, SLATE, "end")
        line(98, v, 1394, v, GRID, dash=True)
    for d in range(8, 97, 8):
        line(x(d), 142, x(d), 685, GRID, dash=True)
    line(99, 130, 99, 685, INK)
    line(99, 685, 1394, 685, INK)
    for d in DIMENSIONS:
        major = d == 1 or d % 4 == 0
        line(x(d), 685, x(d), 694 if major else 689, SLATE)
        if major:
            text(x(d), 719, d, 20, INK, "middle")
        if d > 1:
            line(x(d-1), y(d-1), x(d), y(d), LINE, 2.4)
    for d in DIMENSIONS:
        dot(x(d), y(d), styles.get(d, "other"))

    for d, dx, dy in [(8, 23, 55), (24, 35, 54), (48, -32, -53), (72, -35, -53), (96, -40, 67)]:
        line(x(d), y(d)+(9 if dy > 0 else -9), x(d)+dx, y(d)+dy+(-22 if dy > 0 else 8))
        label = f"{d}D" if d != 24 else "24D (Leech)"
        text(x(d)+dx, y(d)+dy, label, 21, INK, "middle", True)
    text(742, 756, "Dimension", 24, INK, "middle", True)

    rect(120, 136, 505, 273)
    text(143, 166, f"Largest {change}s", 27, color, bold=True)
    text(143, 196, "This project vs. starting record", 21, SLATE)
    for i, d in enumerate(ranking[:5]):
        v = 230+38*i
        p = rows[d].percent
        text(200, v+7, f"{d}D", 22, INK, "end", True)
        rect(217, v-9, 235*float(p/rows[ranking[0]].percent), 18, color)
        label = f"{p:,.2f}".rstrip("0").rstrip(".")
        text(608, v+7, label+"%", 22, color, "end", True)
    line(216, 213, 216, 399, INK)

    d = 16 if upper else 25
    row = rows[d]
    rect(820, 442, 572, 226)
    text(845, 475, f"{row.percent:.6g}% {change} in {d}D", 27, color, bold=True)
    line(845, 489, 1374, 489, INK)
    for i, (who, e) in enumerate([(row.previous.label, row.previous), ("This project", row.result)]):
        text(845, 523+i*40, f"{who} ({e.when[:4]})", 22, SLATE if not i else INK)
        text(1373, 523+i*40, f"{e.value:,}", 22, color if i else SLATE, "end", True)
    line(845, 581, 1374, 581)
    verb = "excluded" if upper else "added"
    total = sum(row.amounts.values())
    amount = row.amounts["This project"]
    quantity = f"all {total:,}" if total == amount else f"{amount:,} of {total:,}"
    text(845, 619, f"This project {verb} {quantity} spheres", 23, color, bold=True)
    height = panel(rows, color, text, line, rect)
    return "\n".join(svg + ["</g>", "</svg>", ""]).replace("CANVAS", str(height))
