"""Generate navigation from the reviewed catalog and published record tables."""
import argparse
import csv
import re
from collections import defaultdict
from pathlib import Path
import subprocess
from urllib.parse import quote

ROOT = Path(__file__).resolve().parents[1]
ROLES = {
    "Current": "Supplies a result used in the current tables, or a construction matching a current bound.",
    "Superseded": "Earlier result or search behind a bound that has since improved.",
    "Negative result": "An obstruction, exclusion or ceiling for a specified family. The hypotheses in the linked study determine its scope.",
    "Exploratory": "Search, construction, or mixed study. Check the linked evidence for the scope of each claim.",
    "Reference": "Background data, comparisons, corrections or source audits.",
}


def tracked():
    names = subprocess.check_output(["git", "ls-files", "-z"], cwd=ROOT).decode()
    return set(names.split("\0")) - {""}


def read(name):
    with (ROOT / name).open(encoding="utf-8", newline="") as src:
        return list(csv.DictReader(src))


def dimensions(value):
    if value == "Various":
        return set()
    result = set()
    for part in value.split():
        first, _, last = part.partition("-")
        a, b = int(first), int(last or first)
        if not 1 <= a <= b <= 96:
            raise ValueError(f"Bad dimension range {part}")
        result.update(range(a, b + 1))
    if not result:
        raise ValueError("Supply the primary dimensions or Various")
    return result


def display(dims):
    runs = []
    for n in sorted(dims):
        if runs and runs[-1][1] == n - 1:
            runs[-1][1] = n
        else:
            runs.append([n, n])
    return ", ".join(str(a) if a == b else f"{a}–{b}" for a, b in runs) or "Various"


def catalog(files):
    folders = {f.split("/")[1] for f in files if f.startswith("research/") and f.count("/") >= 2}
    entries = read("research/catalog.csv")
    listed = {r["directory"] for r in entries}
    if folders != listed or len(entries) != len(listed):
        raise ValueError(f"Check duplicate or missing research rows. Unlisted {folders-listed}, removed {listed-folders}")
    by_dim = defaultdict(list)
    by_method = defaultdict(list)
    by_role = defaultdict(list)
    current = sources()
    for item in entries:
        name = item["directory"]
        entry = item["entry"]
        if entry != "." and f"research/{name}/{entry}" not in files:
            raise ValueError(f"Missing entry point in {name}")
        dims = dimensions(item["dimensions"])
        role = item["role"]
        if name in current:
            dims.update(current[name])
            if role != "Reference":
                role = "Current"
        if role not in ROLES or not item["subject"].strip() or not item["method"].strip():
            raise ValueError(f"Incomplete catalog row for {name}")
        item.update(scope=display(dims), status=role, dims=dims)
        by_method[item["method"]].append(item)

    intro = ["# Research catalog", "",
             "[Current bounds](../BOUNDS.md) · [Selected studies](README.md) · "
             "[By status](#by-status) · [By dimension](#by-dimension) · [Source data](catalog.csv)", "",
             f"All **{len(entries)} research directories** are included. Each study has one primary method. "
             "The dimension index covers the principal targets. Broad surveys and cross-dimensional "
             "searches also appear under *Various*. A study can contain both positive and negative results. "
             "Use the dated histories to check individual claims.", "",
             "## By method", ""]
    body = []
    for i, method in enumerate(sorted(by_method), 1):
        group = by_method[method]
        intro.append(f"- [{method}](#method-{i}) ({len(group)})")
        body += ["", f'<a id="method-{i}"></a>', "", f"## {method}", "",
                 "| ID | Dimensions | Study | Status |", "|:--|:--|:--|:--|"]
        group.sort(key=lambda x: (min(x["dims"], default=100), x["directory"]))
        for j, r in enumerate(group, 1):
            tag = f"{i}.{j:02}"
            anchor = f"study-{i}-{j}"
            ref = f"[{tag}](#{anchor})"
            by_role[r["status"]].append(ref)
            for d in r["dims"] or {0}:
                by_dim[d].append(ref)
            link = quote(r["directory"]) + "/"
            if r["entry"] != ".":
                link += quote(r["entry"])
            title = r["subject"].replace("|", "&#124;")
            body.append(f'| <a id="{anchor}"></a>{tag} | {r["scope"]} | [{title}]({link}) | {r["status"]} |')
        body += ["", "[Methods](#by-method) · [Dimensions](#by-dimension) · [Status](#by-status)"]
    intro += ["", "## By status", "", "Select an ID to see the study and its evidence. IDs apply to this edition.", ""]
    for role, definition in ROLES.items():
        refs = by_role[role]
        if refs:
            intro += [f"**{role} ({len(refs)})** — {definition}", "", " ".join(refs), ""]
    index = ["", "## By dimension", "", "The first number of each ID identifies the method above. "
             "Select a dimension to open its bound.", "", "| Dimension | Study IDs |", "|--:|:--|"]
    for d in sorted(by_dim):
        label = f"[{d}D](../BOUNDS.md#d{d})" if d else "Various"
        index.append(f'| {label} | {" ".join(by_dim[d])} |')
    return "\n".join(intro + body + index) + "\n"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="refresh generated pages")
    args = parser.parse_args()
    files = tracked()
    outputs = {"research/CATALOG.md": catalog(files)}
    outputs["BOUNDS.md"] = bounds()
    for name, result in outputs.items():
        path = ROOT / name
        if args.write:
            path.write_bytes(result.encode())
        if not path.exists() or path.read_bytes() != result.encode():
            raise SystemExit(f"Stale {name}. Run python tools/catalog.py --write")
        print(f"Checked {name}")


def sources():
    # Match research constructions against the published lower bounds.
    latest = {int(r["dimension"]): int(r["lower"]) for r in read("records/upper-summary.csv")}
    package = "26-28-frame-rebuild-20261229"
    report = (ROOT / "research" / package / "README.md").read_text(encoding="utf-8")
    sizes = {int(d): int(size.replace(",", "")) for d, size in
             re.findall(r"^\| \[code(\d+)\.npz\]\([^)]+\) \| ([0-9,]+) \|", report, re.M)}
    if set(sizes) != {26, 27, 28}:
        raise ValueError(f"Check the table of matching constructions in {package}")
    matching = {d for d in sizes if sizes[d] == latest[d]}
    return {package: matching} if matching else {}


def bounds():
    rows = read("records/upper-summary.csv")
    certified = {int(r["dimension"]): int(r["upper"]) for r in read("upper_bounds/bounds_9_96.csv")}
    lower = {int(r["dimension"]): int(r["best"]) for r in read("records/chronology.csv")}
    if [int(r["dimension"]) for r in rows] != list(range(1, 97)) or set(certified) != set(range(9, 97)) - {24}:
        raise ValueError("Incomplete dimension coverage")
    out = ["# Kissing numbers in dimensions 1–96", "",
           "[Project comparisons](README.md) · [Records CSV](records/upper-summary.csv) · "
           "[Upper certificates](upper_bounds/README.md) · [Verification](REPRODUCIBILITY.md)", "",
           "Both bounds apply to unrestricted configurations. Select a value for its sources and history. "
           "Bold pairs coincide. The gap counts the remaining integer steps between the bounds. "
           "The project verifies upper bounds in 9–96D except 24D. "
           "The other rows use the historical sources linked below.", "",
           "| Dimension | Lower | Upper | Gap |", "|--:|--:|--:|--:|"]
    for row in rows:
        d, low, high = (int(row[key]) for key in ("dimension", "lower", "upper"))
        if low != lower[d] or high != certified.get(d, high) or high - low != int(row["gap"]) or low > high:
            raise ValueError(f"Inconsistent bounds in {d}D")
        b = "**" if low == high else ""
        out.append(f'| <a id="d{d}"></a>{d} | [{b}{low:,}{b}](records/README.md#{d}d) | '
                   f'[{b}{high:,}{b}](records/UPPER.md#{d}d) | {high-low:,} |')
    return "\n".join(out) + "\n"


if __name__ == "__main__":
    main()
