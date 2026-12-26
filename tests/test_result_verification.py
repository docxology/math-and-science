"""Per-result artifact, verification-script, and regression checks."""

from __future__ import annotations

import hashlib
import importlib.util
import json
import subprocess
import sys
from pathlib import Path
from typing import TypedDict

import pytest

ROOT = Path(__file__).resolve().parents[1]

class ResultSpec(TypedDict, total=False):
    required: tuple[str, ...]
    commands: tuple[tuple[str, ...], ...]
    deps: tuple[str, ...]
    timeout: int


RESULT_SPECS: dict[str, ResultSpec] = {
    "classical_instanton_symbols": {
        "required": (
            "README.md", "paper.pdf", "paper.tex",
            "lean/Challenge.lean", "lean/src/Main.lean",
            "receipts/comparator-paranoid.log",
        ),
        "commands": (),
    },
    "deterministic_factoring_l12_almost_all": {
        "required": (
            "README.md", "paper.pdf", "paper.tex", "hero_factoring_l12.pdf",
            "lean/Challenge.lean", "lean/src/Main.lean",
        ),
        "commands": (),
    },
    "exceptional_instanton_symbols": {
        "required": (
            "README.md", "paper.pdf", "paper.tex", "supplementary_checks.py",
            "verification.json",
        ),
        "commands": (("supplementary_checks.py",),),
    },
    "f4_instanton_elliptic_complex": {
        "required": (
            "README.md", "paper.pdf", "paper.tex", "supplementary_checks.py",
            "hero_f4_spectrum.pdf", "lean/Challenge.lean", "lean/src/Main.lean",
        ),
        "commands": (("supplementary_checks.py",),),
    },
    "gaia_dr4_compact_object_binaries": {
        "required": (
            "README.md", "paper/paper.pdf", "paper/paper.tex",
            "29_unified_verified_pipeline.py", "30_make_all_figures_and_tables.py",
            "31_verify_paper_consistency.py", "data/selection_ledger.json",
        ),
        "commands": (("31_verify_paper_consistency.py", "--self-test"),),
        "deps": ("numpy", "scipy", "astropy", "emcee", "pyarrow", "PIL", "matplotlib"),
        "timeout": 900,
    },
    "msrd_full_blocks_dim4_m2": {
        "required": (
            "README.md", "paper.pdf", "paper.tex", "hero_msrd_budget.pdf",
            "lean/Challenge.lean", "lean/src/Main.lean",
        ),
        "commands": (),
    },
    "nikolaevskiy_steady_roll_instability": {
        "required": (
            "README.md", "paper.pdf", "paper.tex", "SHA256SUMS.txt",
            "src/check_quoted_counts.py", "src/part1_exact_q_proof.py",
            "src/part2_affine_verifier.py",
        ),
        "commands": (("src/check_quoted_counts.py",),),
    },
    "post_seth_attention_spread_barrier": {
        "required": (
            "README.md", "paper.pdf", "paper.tex",
            "lean/Challenge.lean", "lean/src/Main.lean",
            "receipts/comparator-paranoid.log",
        ),
        "commands": (),
    },
    "primal_dual_clifford_t": {
        "required": (
            "README.md", "paper.pdf", "paper.tex",
            "scripts/test_pipeline.py", "scripts/audit_all_v_and_prep_gf.py",
            "results/dual_verified_report.json", "results/full_sweep_60_scoreboard.json",
        ),
        "commands": (
            ("scripts/test_pipeline.py",),
            ("scripts/audit_all_v_and_prep_gf.py",),
        ),
        "deps": ("numpy", "matplotlib", "pyzx"),
        "timeout": 600,
    },
    "rendezvous_k_sets": {
        "required": (
            "README.md", "paper.pdf", "paper.tex", "hero_rdv_bounds.pdf",
            "lean/Challenge.lean", "lean/src/Main.lean",
        ),
        "commands": (),
    },
    "spectral_turan_icosahedron": {
        "required": (
            "README.md", "paper.pdf", "paper.tex", "hero_icosa_spectral.pdf",
            "make_hero.py", "lean/Challenge.lean", "lean/src/Main.lean",
        ),
        "commands": (),
    },
    "spectral_wegner_3_over_sqrt2": {
        "required": (
            "README.md", "paper.pdf", "paper.tex", "hero_wegner_quipu.pdf",
            "hero_wegner_quipu.tex", "lean/Challenge.lean", "lean/src/Main.lean",
        ),
        "commands": (),
    },
}


def _run(command: tuple[str, ...], cwd: Path, timeout: int = 300) -> subprocess.CompletedProcess[str]:
    proc = subprocess.run(
        [sys.executable, *command],
        cwd=cwd,
        capture_output=True,
        text=True,
        timeout=timeout,
        check=False,
    )
    if proc.returncode != 0:
        raise AssertionError(
            f"result verification command failed ({proc.returncode}): {' '.join(command)}\n"
            f"stdout:\n{proc.stdout[-2000:]}\nstderr:\n{proc.stderr[-2000:]}"
        )
    return proc


def test_registry_covers_every_result_directory() -> None:
    actual = {
        path.name
        for path in ROOT.iterdir()
        if path.is_dir()
        and not path.name.startswith(".")
        and path.name not in {"assets", "docs", "scripts", "tests"}
    }
    assert actual == set(RESULT_SPECS)


@pytest.mark.parametrize("result", sorted(RESULT_SPECS))
def test_result_artifacts_exist_and_are_nonempty(result: str) -> None:
    spec = RESULT_SPECS[result]
    directory = ROOT / result
    assert (directory / "README.md").is_file() and (directory / "README.md").stat().st_size > 0
    for relative in spec["required"]:
        path = directory / relative
        assert path.is_file(), f"{result}: missing {relative}"
        assert path.stat().st_size > 0, f"{result}: empty {relative}"
    for pdf in directory.rglob("paper.pdf"):
        assert pdf.read_bytes()[:4] == b"%PDF", f"{result}: not a PDF: {pdf}"
    challenges = sorted((directory / "lean").glob("*/Challenge.lean"))
    roots = sorted((directory / "lean").glob("*/src/Main.lean"))
    if directory.name == "exceptional_instanton_symbols":
        manifest = json.loads((directory / "verification.json").read_text(encoding="utf-8"))
        projects = {case["project"] for case in manifest["cases"].values()}
        assert projects == {path.parent.name for path in challenges}
        assert projects == {path.parents[1].name for path in roots}
    for lean_file in challenges + roots:
        text = lean_file.read_text(encoding="utf-8")
        assert "theorem" in text.lower() or "def " in text.lower()


@pytest.mark.parametrize("result", sorted(RESULT_SPECS))
def test_result_verification_entrypoints(result: str) -> None:
    spec = RESULT_SPECS[result]
    if spec.get("deps") and any(importlib.util.find_spec(dep) is None for dep in spec["deps"]):
        pytest.skip(f"result dependencies unavailable in this local interpreter: {spec['deps']}")
    directory = ROOT / result
    for command in spec["commands"]:
        _run(command, directory, spec.get("timeout", 300))


def test_nikolaevskiy_sha256sums_match_recorded_files() -> None:
    directory = ROOT / "nikolaevskiy_steady_roll_instability"
    for line in (directory / "SHA256SUMS.txt").read_text(encoding="utf-8").splitlines():
        if not line.strip():
            continue
        expected, relative = line.split(None, 1)
        relative = relative.lstrip("*")
        digest = hashlib.sha256((directory / relative).read_bytes()).hexdigest()
        assert digest == expected, f"digest mismatch: {relative}"


def test_verification_runner_detects_broken_script(tmp_path: Path) -> None:
    broken = tmp_path / "broken.py"
    broken.write_text("raise SystemExit(3)\n", encoding="utf-8")
    with pytest.raises(AssertionError, match="verification command failed"):
        _run(("broken.py",), tmp_path)
