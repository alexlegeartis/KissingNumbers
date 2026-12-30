"""Read the project column and record markers in the main comparison tables."""

from pathlib import Path
import re


def project_rows(text=None, *, upper=False, include_matches=False):
    """Return each project value and whether it set the current record.

    Verification also needs constructions that matched the current value.
    """
    if text is None:
        text = (Path(__file__).resolve().parents[1] / "README.md").read_text(encoding="utf-8")
    page = "UPPER" if upper else "README"
    rows = {}
    for line in text.splitlines():
        if not line.startswith("| [") or f"](records/{page}.md#" not in line.split("|")[1].partition("<br>")[0]:
            continue
        cells = [c.strip() for c in line.strip("|").split("|")]
        dim = re.fullmatch(r"\[(\d+)\]\(records/" + page + r"\.md#\1d\)", cells[0].split("<br>")[0])
        if not dim or len(cells) != (7 if upper else 6):
            raise ValueError(f"Bad comparison row: {line}")
        d = int(dim[1])
        values = [cell.partition("<br>")[0] for cell in cells[2:4]]
        project, outside = [int(x.removesuffix(" *matched*").strip("*").replace(",", "")) if x != "—" else None
                            for x in values]
        if d in rows or not project:
            raise ValueError(f"Repeated or missing project value in {d}D")
        best = (min if upper else max)(project, outside) if outside else project
        first = f"**{best:,}**"
        if project == outside:
            valid = sorted(values) == sorted([first, f"{best:,} *matched*"])
        else:
            valid = values == [("—" if n is None else first if n == best else f"{n:,}")
                               for n in (project, outside)]
        if not valid:
            raise ValueError(f"Wrong record markers in {d}D: {values}")
        rows[d] = project, values[0] == first or (include_matches and project == best)
    if not rows:
        raise ValueError(f"No project rows for {page}")
    return rows
