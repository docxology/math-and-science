# Changelog

All notable changes to `math-and-science` are documented here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/) and
[Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

### Fixed

- Correct the repository links, MIT license and version sources for this collection.
- Run the full test suite from the profile and `run.sh test`. Exclude rendered
  output from the result inventory and Markdown checks.
- Verify the Clifford inputs before the pipeline and audit. Run both on the
  same temporary copy with pickle disabled to preserve local files.
- Document the artifact index and require an explicit choice of `--write` or `--check`.
- Align Nikolaevskiy Table 3 and the paper's artifact digests with the shipped
  certificates. Check the quoted radii, lower bounds and off-critical ratios
  in the source and the rendered paper.

## [2026.12.26] - 2026-12-26

### Added

- Docxology public-repository standard surfaces: `docs/`, `docs/manuscript/`,
  `docs/api/`, `docs/guides/`, verification notes, citation metadata, tests/CI
  baseline, and version alignment.
