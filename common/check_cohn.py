"""Check the registry against dated Cohn and LLMCoSolver comparisons offline."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import re

if __package__:
    from .readme_bounds import project_rows
    from .published import COHN_CURRENT, COHN_SNAPSHOT, COHN_UPPER
else:
    from readme_bounds import project_rows
    from published import COHN_CURRENT, COHN_SNAPSHOT, COHN_UPPER


ROOT = Path(__file__).resolve().parents[1]


def table(filename, columns):
    rows = {}
    for line in (ROOT / filename).read_text(encoding="utf-8").splitlines():
        cells = [x.strip() for x in line.strip("|").split("|")]
        if len(cells) == columns and cells[0].isdigit() and cells[1][:1].isdigit():
            dimension = int(cells[0])
            if dimension in rows:
                raise ValueError(f"{filename} repeats dimension {dimension}")
            rows[dimension] = cells
    return rows


def number(cell):
    return int("".join(cell.strip("*").split()))


def check_html(path):
    """Compare every bound and reference against the exact saved MIT response."""
    raw = path.read_bytes()
    if sha256(raw).hexdigest() != COHN_SNAPSHOT["retrieved_html_sha256"]:
        raise ValueError("This HTML file differs from the dated MIT response")
    # This parser is deliberately specific to the hash-pinned HTML.
    data = raw.decode("utf-8").split('id="data"', 1)[1].split("</tbody>", 1)[0]
    rows = []
    for row in re.findall(r"<tr>(.*?)</tr>", data, re.S):
        cells = re.findall(r"<td([^>]*)>(.*?)</td>", row, re.S)
        if not cells:
            continue
        merged = 'colspan="2"' in cells[1][0]
        if len(cells) != (4 if merged else 5):
            raise ValueError("Unexpected cell count in the saved table")
        rows.append(dict(dimension=int(cells[0][1]), lower_bound=int(cells[1][1]),
                         upper_bound=int(cells[1 if merged else 2][1]),
                         reference_numbers=[int(i) for i in re.findall(r'href="#([0-9]+)"', cells[-1][1])]))
    if rows != COHN_SNAPSHOT["bounds"]:
        raise ValueError("Saved MIT table and local snapshot disagree")
    print(f"Verified the HTML digest, both bounds and all references for {len(rows)} rows")


def check():
    rows = COHN_SNAPSHOT["bounds"]
    if [r["dimension"] for r in rows] != list(range(1, 49)):
        raise ValueError("Expected Cohn rows 1 through 48 in order")
    for row in rows:
        if not 0 < row["lower_bound"] <= row["upper_bound"]:
            raise ValueError(f"Invalid bounds for dimension {row['dimension']}")
    reference = COHN_SNAPSHOT["repository_reference"]["number"]
    credited = [r["dimension"] for r in rows if reference in r["reference_numbers"]]
    if credited != COHN_SNAPSHOT["repository_credited_dimensions"]:
        raise ValueError("Repository attribution disagrees with table references")
    sources = {d: s for s in COHN_SNAPSHOT["other_lower_bound_sources"] for d in s["dimensions"]}
    if (len(sources) != sum(len(s["dimensions"]) for s in COHN_SNAPSHOT["other_lower_bound_sources"])
            or set(credited).intersection(sources)):
        raise ValueError("Overlapping comparison sources")
    readme = table("RELEASE_COMPARISONS.md", 10)
    current = project_rows()
    if current.keys() != readme.keys():
        raise ValueError("README and release dimensions differ")
    registry = table("RESULTS.md", 6)
    if set(readme) != set(registry) or set(readme) & COHN_CURRENT.keys() != set(credited) | sources.keys():
        raise ValueError("Inconsistent README, RESULTS or comparison dimension sets")
    # Keep the separate P48p comparison out of Cohn's 1–48 table and credits.
    path = Path(__file__).with_name("llmcosolver_20261225.json")
    ma = json.loads(path.read_text(encoding="utf-8"))
    if [r["dimension"] for r in ma["bounds"]] != list(range(49, 60)):
        raise ValueError("Expected LLMCoSolver rows 49 through 59 in order")
    extra = {r["dimension"]: r["lower_bound"] for r in ma["bounds"]}
    if not extra.keys() <= readme.keys() or min(extra.values()) <= 0:
        raise ValueError("Invalid or unregistered LLMCoSolver comparison")
    targets = {**COHN_CURRENT, **extra}
    ahead, behind = {}, {}
    for d, row in readme.items():
        ours = number(row[3])
        if ours != number(registry[d][2]) or ours != current[d][0]:
            raise ValueError(f"{d}D repository values disagree")
        if d not in targets:
            continue
        target = targets[d]
        if d in COHN_CURRENT and max(ours, target) > COHN_UPPER[d]:
            raise ValueError(f"{d}D lower bound exceeds the recorded upper bound")
        if d in extra and ma["source"] not in row[9]:
            raise ValueError(f"{d}D source differs from the LLMCoSolver comparison")
        if d in sources:
            source = sources[d]
            if source["number"] != rows[d-1]["reference_numbers"][0] or source["url"] not in row[9]:
                raise ValueError(f"{d}D source differs from the dated comparison")
        if ours < target:
            behind[d] = target - ours
            if number(row[4]) != target or row[6] != f"+{100*(target-ours)/ours:.6f}%":
                raise ValueError(f"{d}D superseding bound or gain is stale")
        else:
            if row[4] != "**SOTA**" or row[6] != "—":
                raise ValueError(f"{d}D status is stale")
            if ours > target:
                ahead[d] = ours - target
    print(f"{len(rows)} Cohn rows, {len(credited)} repository credits, "
          f"{len(extra)} LLMCoSolver rows, {len(registry)} registry rows")
    print("Ahead of the dated comparisons by", ahead)
    print("Behind the dated comparisons by", behind)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--html", type=Path, help="also check a copy of the dated MIT HTML")
    args = parser.parse_args()
    if args.html:
        check_html(args.html)
    check()
