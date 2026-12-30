"""Stack strict improvements in each dimension on the same 0–100% scale."""

from collections import Counter
from colorsys import hsv_to_rgb

from chart import INK, MUTED as SLATE
from credits import source_label

PROJECT = "This project"


def ranges(dims):
    spans = []
    for d in dims:
        if spans and d == spans[-1][1] + 1:
            spans[-1][1] = d
        else:
            spans.append([d, d])
    return ", ".join(str(a) if a == b else f"{a}–{b}" for a, b in spans)


def colors(count, project):
    """Use one color per credit. Extend the palette for future contributors."""
    palette = ["#4079aa", "#d39936", "#42877b", "#8764a7",
               "#5d942e", "#c74c78", "#304995", "#61afc1",
               "#9d613d", "#b253b0", "#79782e", "#7d3450",
               "#8d9ad7", "#d78e72", "#505562", "#90be70"]
    if project == "#235d9c":
        palette[0] = "#288677"
    if project == "#006c69":
        palette[2] = "#bf5a39"
    chosen = [project, *palette]
    i = 0
    while len(chosen) < count:
        rgb = hsv_to_rgb((i * 0.618034) % 1, .61, .8)
        shade = "#" + "".join(f"{round(c*255):02x}" for c in rgb)
        if shade not in chosen:
            chosen.append(shade)
        i += 1
    return chosen[:count]


def legend(keys, rows, y, text, line, rect):
    """Show where each contributor made progress, even for subpixel shares."""
    if len(keys) <= 4:
        x = 43
        for who, ink in keys.items():
            label = source_label(who)
            rect(x, y-15, 17, 17, ink)
            text(x+26, y, label, 21, INK, bold=who == PROJECT)
            x += len(label)*10.5 + 59
        return y + 37

    names = list(keys)
    size, extra = divmod(len(names), 3)
    start = 0
    for col in range(3):
        x = 43 + col*464
        end = start + size + (col < extra)
        text(x, y, "Contributor or team", 19, SLATE)
        text(x+422, y, "Dimensions", 19, SLATE, "end")
        line(x, y+9, x+422, y+9)
        for i, who in enumerate(names[start:end]):
            v = y+36+i*29
            rect(x, v-15, 17, 17, keys[who])
            text(x+26, v, source_label(who), 21, INK, bold=who == PROJECT)
            dims = ranges(d for d, shares in rows if who in shares)
            text(x+422, v, dims, 19, SLATE, "end")
        start = end
    bottom = y+29*(size+bool(extra))+30
    line(43, bottom, 1395, bottom)
    return bottom+35


def panel(rows, color, text, line, rect):
    """Render a compact three-column key and return the final canvas height."""
    recent = [(d, r.shares) for d, r in rows.items()]
    mixed = [(d, shares) for d, shares in recent if len(shares) > 1]
    solo = [d for d, r in rows.items() if len(r.shares) == 1]
    line(43, 780, 1395, 780, INK, 1.5)
    text(43, 820, "Share of progress since the first project improvement", 28, bold=True)
    if mixed:
        text(1395, 819, "Project share shown beside each bar", 21, SLATE, "end")
    y = 858
    if mixed:
        # Order the legend by the number of dimensions with shared credit.
        appearances = Counter(who for _, shares in mixed for who in shares if who != PROJECT)
        names = [PROJECT, *(who for who, _ in appearances.most_common())]
        keys = dict(zip(names, colors(len(names), color), strict=True))
        y = legend(keys, recent, y, text, line, rect)
        height = (len(mixed)+2)//3
        for i, (d, shares) in enumerate(mixed):
            col, row = divmod(i, height)
            x, v = 43+col*464, y+row*30
            text(x+43, v, f"{d}D", 20, INK, "end", True)
            left = x+57
            for who, ink in keys.items():
                if who not in shares:
                    continue
                p = shares[who]
                width = float(p)*2.68
                title = f"{d}D — {source_label(who)}, +{rows[d].amounts[who]:,} ({p:.6g}%)"
                rect(left, v-14, width, 15, ink, title)
                left += width
            share = shares[PROJECT]
            label = "<0.01%" if share < .005 else ">99.99%" if share >= 99.995 else f"{share:.2f}%"
            text(x+417, v, label, 20, color, "end", True)
        y += height*30 + 7
    if solo:
        text(43, y, f"100% this project ({len(solo)} dimension{'s' if len(solo) != 1 else ''})",
             21, color, bold=True)
        text(386, y, ranges(solo), 21, INK)
        y += 33
    return y+7
