# API reference — Math and Science

[index.md](index.md) lists the paper source, README, Lean tree and Python
file count for each result directory. It also lists shared verification tools.

Choose one mode for `scripts/build_api_docs.py`. Use `--write` to regenerate
the index or `--check` to compare it with the working tree without writing.
Both the index and the relative link check exclude the root `output/` directory.
The link checker tests path existence in working-tree Markdown outside `.git`
and that output directory. It ignores heading fragments.

## Source surfaces

- `scripts/_docxology_standard/__init__.py`
- `scripts/_docxology_standard/compliance.py`
- `scripts/_docxology_standard/manuscript.py`
- `scripts/_docxology_standard/versioning.py`
- `scripts/build_api_docs.py`
- `scripts/check_compliance.py`
- `scripts/check_relative_links.py`
- `scripts/check_versioning.py`
- `scripts/render_manuscript.py`

The repository overview in [`../../README.md`](../../README.md) and
[`../README.md`](../README.md) provides usage context.
