# Getting started

Research papers, formal proofs, code, and supporting artifacts from Nous Research across mathematics, computer science, and the sciences, mirrored in docxology public infrastructure.

## Setup and checks

```bash
python3 -m pip install -r requirements-dev.txt
python3 scripts/check_relative_links.py && python3 -m pytest tests/ -q
```

- Documentation map: [../README.md](../README.md)
- Verification commands: [../verification.md](../verification.md)
- Standard contract: [../repository-standard.md](../repository-standard.md)
- Manuscript: [../manuscript/README.md](../manuscript/README.md)
