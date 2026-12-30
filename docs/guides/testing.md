# Testing

Use Python 3.12 and install the development requirements. `./run.sh test`
and both test commands in the compliance profile run the link check and
the full `tests/` suite. To also collect coverage, run the following commands.

```bash
python3 -m pip install -r requirements-dev.txt
python3 scripts/check_relative_links.py
python3 -m pytest tests/ -q --cov=. --cov-report=term --cov-report=json:coverage.json
```

`tests/test_result_verification.py` checks each result's paper and Lean artifacts,
runs registered verification scripts with timeouts, and includes a negative
control showing a broken verification script fails the runner. For the
Nikolaevskiy paper it checks the SHA-256 inventory, the printed artifact
digests and the Table 3 bounds against the point certificate. Install Poppler
(`pdftotext` on PATH) to check the rendered rows by coordinate, the inline
maximum and ratios, and the digest for each named artifact.
Missing Poppler or analysis dependencies cause the affected tests to skip.
Review skips with `python3 -m pytest tests/ -q -rs`. The smoke workflow in
`.github/workflows/python-smoke.yml` uploads coverage JSON as a CI artifact.
The offline suite uses real files or temporary fixtures.

Before either Clifford command starts, the suite verifies SHA-256 digests
for the ATQ archive, eight V files, five K files, six Feynman circuits and
seven Python sources. Missing, changed or redirected inputs fail the check
without a download. The pipeline runs first. The audit uses the same private
copy after the suite checks it again. Both children disable NumPy pickle
loading and block the upstream download fallback.

The suite checks the audit report and 40 solver files before removing the
temporary directory. It also cleans up on failure. The published scripts
are unchanged. Running them directly bypasses these safeguards and the
audit writes to the result directory.

The repository-standard checks in `../verification.md` accompany the domain
test suite.
