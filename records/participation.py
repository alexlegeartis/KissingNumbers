"""Stack strict improvements in each dimension on the same 0–100% scale."""

from collections import Counter

from chart import INK, MUTED as SLATE

PROJECT = "This project"


def ranges(dims):
    spans = []
    for d in dims:
        if spans and d == spans[-1][1] + 1:
            spans[-1][1] = d
        else:
            spans.append([d, d])
    return ", ".join(str(a) if a == b else f"{a}–{b}" for a, b in spans)


def panel(rows, color, text, line, rect):
    """Render a compact three-column key and return the final canvas height."""
    mixed = [(d, r.shares) for d, r in rows.items() if len(r.shares) > 1]
    solo = [d for d, r in rows.items() if len(r.shares) == 1]
    missing = [d for d, r in rows.items() if not r.shares]
    line(43, 780, 1395, 780, INK, 1.5)
    text(43, 820, "Share of progress since the first project improvement", 28, bold=True)
    if mixed:
        text(1395, 819, "Project share shown beside each bar", 21, SLATE, "end")
    y = 858
    if mixed:
        # Order the legend by the number of dimensions, never add raw densities.
        appearances = Counter(who for _, shares in mixed for who in shares if who != PROJECT)
        names = [who for who, _ in appearances.most_common()]
        palette = ["#4079aa", "#d39936", "#42877b", "#8764a7", "#98a6b7"]
        if color == "#235d9c":
            palette[0] = "#288677"
        if color == "#006c69":
            palette[2] = "#bf5a39"
        groups = [PROJECT, *names[:4], "Others"] if len(names) > 5 else [PROJECT, *names]
        keys = dict(zip(groups, [color, *palette]))
        x = 43
        for who in groups:
            label = {"General · This project": "General bound",
                     "S. Ma · LLMCoSolver": "Ma", "Y. Yu · LoopOPT": "Yu"}.get(who, who)
            if x+len(label)*11+58 > 1400:
                x, y = 43, y+31
            rect(x, y-15, 17, 17, keys[who])
            text(x+26, y, label, 21, INK, bold=who == PROJECT)
            x += len(label)*10.5 + 59
        y += 37
        height = (len(mixed)+2)//3
        for i, (d, shares) in enumerate(mixed):
            col, row = divmod(i, height)
            x, v = 43+col*464, y+row*30
            text(x+43, v, f"{d}D", 20, INK, "end", True)
            left = x+57
            for who, ink in keys.items():
                p = shares.get(who, 0)
                if who == "Others":
                    p = sum(a for k, a in shares.items() if k not in keys)
                width = float(p)*2.68
                if width:
                    rect(round(left, 2), v-14, width, 15, ink)
                    left += width
            share = shares[PROJECT]
            label = "<0.01%" if share < .005 else ">99.99%" if share >= 99.995 else f"{share:.2f}%"
            text(x+417, v, label, 20, color, "end", True)
        y += height*30 + 7
    if solo:
        text(43, y, f"100% this project  ·  {len(solo)} dimension{'s' if len(solo) != 1 else ''}",
             21, color, bold=True)
        text(386, y, ranges(solo), 21, INK)
        y += 33
    if missing:
        text(43, y, "Historical gaps  ·  no percentage", 21, SLATE, bold=True)
        text(386, y, ranges(missing), 21, SLATE)
        y += 33
    return y+7
