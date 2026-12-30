# Reproducing a kissing number result

[Bounds in 1–96D](BOUNDS.md) · [Research catalog](research/CATALOG.md) · [Archive](archive/README.md)

Start with the dimension. The lower endpoint links to its construction history and the upper endpoint to its decreasing sequence of bounds. Select the source for the step you want to check. Use the [coverage notes](SOTA_VERIFY.md) to distinguish direct computation, inherited input and existence arguments.

## Check the records and a sample

```sh
python -B records/build.py --check
python -B -m unittest discover -s records
python -B audit.py --repository-only
python -B -S -m upper_bounds 16 23
```

## Check the certificates

Use the [construction prerequisites](RESEARCH_GUIDE.md#reproducing-everything) and the [upper-bound instructions](upper_bounds/README.md#replay). The upper replay needs GCC or Clang with C++17 and 128-bit integer support. The construction replay can require substantially more time and memory.

```sh
python -B -S -m upper_bounds --jobs 8
python -B run_all.py --sota
```

Refresh the record tables with `python -B records/build.py` before rebuilding the catalog. The bound summary checks the lower chronology against the upper history and all 87 entries of the unrestricted certificate table. The 26–28D alternative constructions count as current when they match the corresponding lower endpoints. Most current proof packages live in [verifications](verifications/README.md) and [upper_bounds](upper_bounds/README.md), outside the research catalog.

## Keeping the catalog current

Use a full Git checkout with Python 3.13, Git and assertions enabled. Run commands at the repository root. The optional documentation checker uses Markdown It to parse tables, links and headings.

```sh
python -m pip install markdown-it-py==4.0.0
python -B tools/check_docs.py
```

The check compares generated tables, research coverage, relative paths and local Markdown anchors. It reports unexpected work files and Cyrillic text in documentation and common source formats. It does not fetch external URLs or reprove mathematical claims. Run the package verifiers separately.

When adding a study, stage its files and add one row to [catalog.csv](research/catalog.csv). Give its primary dimensions as space-separated numbers or ranges, or use `Various` for broad campaigns. Choose the most useful method and a role from the [status guide](research/CATALOG.md#by-status). Use the entry document relative to the package, or `.` for a directory. Preserve the domain of every negative result. Confirm the historical source and any replacement before marking a result superseded.

```sh
python -B tools/catalog.py --write
python -B tools/check_docs.py
git diff --check
```

The catalog includes directories tracked by Git. It reads the working copies of their documents. Use a clean checkout for release checks. Keep pinned snapshots, script inputs and independent replay packages together even when some files have identical contents.
