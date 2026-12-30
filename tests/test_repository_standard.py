"""Repository-standard conformance tests for math-and-science."""

import json
import re
import shutil
import subprocess
import sys
import tomllib
from pathlib import Path

import yaml

ROOT = Path(__file__).resolve().parents[1]


def test_required_docs_exist() -> None:
    for rel in (
        "docs/README.md",
        "docs/documentation-index.md",
        "docs/repository-standard.md",
        "docs/verification.md",
        "docs/manuscript/README.md",
        "docs/manuscript/config.yaml",
        "docs/manuscript/references.bib",
        "docs/api/README.md",
        "docs/api/index.md",
        "CONTRIBUTING.md",
        "CHANGELOG.md",
        "CITATION.cff",
    ):
        assert (ROOT / rel).is_file(), rel
        assert (ROOT / rel).stat().st_size > 0, rel


def test_manuscript_declares_files_and_version() -> None:
    text = (ROOT / "docs/manuscript/config.yaml").read_text(encoding="utf-8")
    assert "files:" in text
    assert "2026.12.26" in text
    assert "{{" not in "".join(
        (ROOT / "docs/manuscript" / name).read_text(encoding="utf-8")
        for name in ("00_abstract.md", "99_references.md")
        if (ROOT / "docs/manuscript" / name).is_file()
    )


def test_version_alignment() -> None:
    assert "2026.12.26" in (ROOT / "CITATION.cff").read_text(encoding="utf-8")
    changelog = (ROOT / "CHANGELOG.md").read_text(encoding="utf-8")
    headings = [m.group(1) for m in re.finditer(r"^##\s+\[?([^\]\s]+)\]?", changelog, re.M) if m.group(1).lower() != "unreleased"]
    assert headings and headings[0] == "2026.12.26"


def test_collection_metadata_and_test_commands() -> None:
    profile = yaml.safe_load((ROOT / "compliance_profile.yaml").read_text(encoding="utf-8"))
    citation = yaml.safe_load((ROOT / "CITATION.cff").read_text(encoding="utf-8"))
    codemeta = json.loads((ROOT / "codemeta.json").read_text(encoding="utf-8"))
    project = tomllib.loads((ROOT / "pyproject.toml").read_text(encoding="utf-8"))["project"]
    url = "https://github.com/docxology/math-and-science"
    assert citation["repository-code"] == citation["url"] == codemeta["codeRepository"] == url
    assert codemeta["name"] == project["name"] == "math-and-science"
    assert citation["version"] == codemeta["version"] == project["version"]
    assert (ROOT / "LICENSE").read_text(encoding="utf-8").startswith("MIT License")
    assert citation["license"] == "MIT"
    assert codemeta["license"] == "https://spdx.org/licenses/MIT"
    assert profile["versioning"]["package"] is False
    assert set(profile["versioning"]["sources"]) == {"pyproject.toml", "CITATION.cff", "CHANGELOG.md"}
    assert profile["test_command"] == profile["tests"]["command"]
    assert profile["test_command"] == "python3 scripts/check_relative_links.py && python3 -m pytest tests/ -q"
    launcher = (ROOT / "run.sh").read_text(encoding="utf-8")
    commands = re.findall(r"^[ \t]*test\)[ \t]*(.*)$", launcher, re.MULTILINE)
    assert commands == [profile["test_command"].replace("python3", '"$PY"') + " ;;"]


def test_non_package_profile_does_not_hide_real_version_drift(tmp_path: Path) -> None:
    for name in ("pyproject.toml", "CITATION.cff", "CHANGELOG.md", "compliance_profile.yaml"):
        shutil.copyfile(ROOT / name, tmp_path / name)
    command = [sys.executable, str(ROOT / "scripts/check_versioning.py"), "--root", str(tmp_path)]
    result = subprocess.run(command, text=True, capture_output=True, check=True)
    assert "versioning.package" not in result.stdout
    package = tmp_path / "src/example"
    package.mkdir(parents=True)
    (package / "__init__.py").write_text('__version__ = "0.0.0"\n', encoding="utf-8")
    result = subprocess.run(command, text=True, capture_output=True)
    assert result.returncode == 1 and "[FAIL] versioning.package" in result.stdout


def test_invalid_utf8_profile_cannot_disable_package_warning(tmp_path: Path) -> None:
    for name in ("pyproject.toml", "CITATION.cff", "CHANGELOG.md"):
        shutil.copyfile(ROOT / name, tmp_path / name)
    (tmp_path / "compliance_profile.yaml").write_bytes(b"versioning:\n  package: false\n# \xff\n")
    version = subprocess.run(
        [sys.executable, str(ROOT / "scripts/check_versioning.py"), "--root", str(tmp_path)],
        text=True, capture_output=True, check=True,
    )
    assert "[WARN] versioning.package" in version.stdout
    # This minimal fixture lacks the required documentation, but the audit must still report its checks.
    audit = subprocess.run(
        [sys.executable, str(ROOT / "scripts/check_compliance.py"), "--root", str(tmp_path), "--json"],
        text=True, capture_output=True,
    )
    assert audit.returncode == 1
    checks = json.loads(audit.stdout)["checks"]
    assert [item["status"] for item in checks if item["id"] == "versioning.package"] == ["warn"]


def test_index_modes_and_rendered_output(tmp_path: Path) -> None:
    scripts = tmp_path / "scripts"
    scripts.mkdir()
    for script in ("build_api_docs.py", "check_relative_links.py"):
        shutil.copyfile(ROOT / "scripts" / script, scripts / script)
    build = [sys.executable, str(scripts / "build_api_docs.py")]
    links = [sys.executable, str(scripts / "check_relative_links.py")]
    index = tmp_path / "docs/api/index.md"
    index.parent.mkdir(parents=True)
    index.write_text("stale\n", encoding="utf-8")
    for args, status in (([], 2), (["--write", "--check"], 2), (["--check"], 1)):
        assert subprocess.run([*build, *args], capture_output=True).returncode == status
        assert index.read_text(encoding="utf-8") == "stale\n"

    subprocess.run([*build, "--write"], check=True)
    output = tmp_path / "output/manuscript"
    output.mkdir(parents=True)
    (output / "_combined_manuscript.md").write_text("[index](../api/index.md)", encoding="utf-8")
    source = tmp_path / "docs/output"
    source.mkdir()
    page = source / "guide.md"
    page.write_text("[index](../api/index.md#unchecked)", encoding="utf-8")
    subprocess.run([*build, "--check"], check=True)
    subprocess.run(links, check=True)
    page.write_text("[missing](nowhere.md)", encoding="utf-8")
    broken = subprocess.run(links, capture_output=True, text=True)
    assert broken.returncode == 1 and "docs/output/guide.md" in broken.stdout
    assert "_combined_manuscript.md" not in broken.stdout
