# Testing

Tests live under `tests/` and run with:

```bash
python3 scripts/check_relative_links.py && python3 -m pytest tests/test_repository_standard.py -q
```

CI configuration: `.github/workflows/python-smoke.yml`. The suite is deterministic and offline; tests use real
files or temporary fixtures and avoid mocking conformance-critical behavior.
The repository-standard checks in `../verification.md` accompany the domain
test suite.
