# Testing

Tests live under `tests/` and run with the pinned reproduction environment plus dev tools:

```bash
python3 -m pip install -r requirements-dev.txt
python3 scripts/check_relative_links.py
python3 -m pytest tests/ -q --cov=. --cov-report=term --cov-report=json:coverage.json
```

`tests/test_result_verification.py` parametrizes every result directory: it checks
paper/Lean artifacts, executes each result's verification script with a timeout,
validates the Nikolaevskiy SHA256SUMS inventory, and includes a negative control
showing a broken verification script fails the runner. The coverage JSON report
is uploaded as a CI artifact. CI configuration: `.github/workflows/python-smoke.yml`. The suite is deterministic and offline; tests use real
files or temporary fixtures and avoid mocking conformance-critical behavior.
The repository-standard checks in `../verification.md` accompany the domain
test suite.
