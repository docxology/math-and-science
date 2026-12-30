# Verification — Math and Science

Use Python 3.12 in a clean checkout with the development requirements.

```bash
python3 -m pip install -r requirements-dev.txt
python3 scripts/check_relative_links.py && python3 -m pytest tests/ -q
python3 scripts/check_versioning.py --root .
python3 scripts/build_api_docs.py --check
python3 scripts/render_manuscript.py --root . --validate-only
python3 scripts/check_compliance.py --root .
```

| Surface | Verified by |
| --- | --- |
| Repository tests | `python3 scripts/check_relative_links.py && python3 -m pytest tests/ -q` |
| CI workflows | `.github/workflows/python-smoke.yml` and `.github/workflows/compliance.yml` |
| Manuscript sources | `python3 scripts/render_manuscript.py --root . --validate-only` (and render/check when applicable) |
| API docs freshness | `python3 scripts/build_api_docs.py --check` |
| Version consistency | `python3 scripts/check_versioning.py --root .` |
| Standard conformance | `python3 scripts/check_compliance.py --root .` |

## What this proves

The checks establish that the code tests pass in the documented environment,
that `docs/manuscript/` sources are complete and have no unresolved
placeholders, that `docs/api/index.md` matches the generated artifact index,
that `[project].version` in `pyproject.toml` agrees with `CITATION.cff` and
the latest `CHANGELOG.md` release, and that required repository surfaces
exist. This content collection has no installable package. Its compliance
profile declares `versioning.package: false`. The Nikolaevskiy PDF check
requires Poppler's `pdftotext`. Review dependency skips with `-rs` before
claiming that all result checks ran.

These checks do not independently validate scientific claims or external
services. The evidence and limitations are documented in `docs/` and the
manuscript.
