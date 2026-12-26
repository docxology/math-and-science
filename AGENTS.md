# AGENTS.md — compliance-math-and-science

Working rules for human and AI contributors.

- Follow [docs/repository-standard.md](docs/repository-standard.md) and keep
  `docs/`, `docs/manuscript/`, `docs/api/`, tests, CI, and version metadata in sync.
- Never hand-edit generated artifacts; regenerate from their producers.
- Keep version `2026.12.26` consistent across `pyproject.toml`, package
  `__version__`, `CITATION.cff`, and `CHANGELOG.md`.
- No force-push, no moving tags, no secrets in tracked files, no bypassing
  failing gates.
- Verify with the commands in [docs/verification.md](docs/verification.md).
