# AGENTS.md — math-and-science

Working rules for human and AI contributors.

- Follow [docs/repository-standard.md](docs/repository-standard.md) and keep
  `docs/`, `docs/manuscript/`, `docs/api/`, tests, CI, and version metadata in sync.
- Never hand-edit generated artifacts; regenerate from their producers.
- Use `pyproject.toml` as the version source for this collection. Keep
  `2026.12.26` consistent in `CITATION.cff`, `codemeta.json`, `docs/manuscript/config.yaml`
  and the latest release in `CHANGELOG.md`. There is no installable package.
- No force-push, no moving tags, no secrets in tracked files, no bypassing
  failing gates.
- Verify with the commands in [docs/verification.md](docs/verification.md).
