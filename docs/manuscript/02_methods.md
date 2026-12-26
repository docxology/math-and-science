# Methods and repository layout

Each result directory is self-contained: `paper.tex` and `paper.pdf` (in a
`paper/` subdirectory for the Gaia result), per-result `README.md`, and where
applicable `lean/`, `receipts/`, `data/`, `src/` or scripts. The repository-level
`requirements.txt` pins the Python reproduction environment (Python 3.12+) for
numerical analysis scripts; standard-library checkers remain dependency-free.

Verification combines per-result instructions with repository-level automated
checks in `.github/workflows/python-smoke.yml`: dependency import smoke test,
`python -m compileall -q .`, stdlib supplementary checkers, recorded digest and
quoted-count verification, relative-link checking, QASM grounding tests, a Gaia
consistency self-test, and the VarTodd audit. The docxology mirror adds the
standard compliance scripts and a dedicated standard-compliance workflow without
changing result content.
