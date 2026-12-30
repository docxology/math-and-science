"""Per-result artifact, verification-script, and regression checks."""

from __future__ import annotations

import hashlib
import importlib.util
import json
import re
import shutil
import subprocess
import sys
from collections.abc import Iterator
from contextlib import contextmanager
from decimal import Decimal
from fractions import Fraction
from pathlib import Path
from tempfile import TemporaryDirectory
from typing import TypedDict

import pytest

ROOT = Path(__file__).resolve().parents[1]
NIKOLAEVSKIY = ROOT / "nikolaevskiy_steady_roll_instability"
CLIFFORD = "primal_dual_clifford_t"
CLIFFORD_PIPELINE = ("scripts/test_pipeline.py",)
CLIFFORD_AUDIT = ("scripts/audit_all_v_and_prep_gf.py",)
CLIFFORD_REPORT = "benchmarks/vartodd_audit/full_v_audit.json"
CLIFFORD_SOLVER = "solver/inputs/gf_champ"
# V pins match the upstream audit. Pin its five K inputs and the ATQ archive too.
CLIFFORD_INPUTS = {
    "benchmarks/vartodd_audit/V_gf2p3.npy": "d4923998093f54e25efdb2de5fb96d5c0744ff3bb89a8abce1554068cd9842a9",
    "benchmarks/vartodd_audit/V_gf2p4.npy": "005c53b5b67cee42674e398fb9fbf7fa32e026354cfa569da7e947310119659c",
    "benchmarks/vartodd_audit/V_gf2p5.npy": "ff67398cb21b258962e6a117a33965bd7692cb3bfea46dcfa8b0354a4fbca34e",
    "benchmarks/vartodd_audit/V_gf2p6.npy": "45b8f5a2ceaa11f855964d72ef5799ef7b175af9710a1d2d264853513af01281",
    "benchmarks/vartodd_audit/V_gf2p7.npy": "2dbde5effc397cd9e9d7f22aee594bb45f9383d46aa6b5bac8459c629e635123",
    "benchmarks/vartodd_audit/V_gf2p8.npy": "8442c5809b0f28cb4b1a7214f14abe40a74119b341ecc50ed55e0c8b9e9026c0",
    "benchmarks/vartodd_audit/V_gf2p9.npy": "1b60593e9e3edbe59e60335e93c88707f24b11cb5073f1f7c289cff653780968",
    "benchmarks/vartodd_audit/V_gf2p10.npy": "552adaeab76e48550a02162474e94ef139c624481403df599c3d3eaa3d6b042f",
    "benchmarks/vartodd_audit/K_gf2p6.npy": "9523777e227c9ceb4fcadb88173ed92eaa0d7650233cdb451bf1d8f26f90cb5c",
    "benchmarks/vartodd_audit/K_gf2p7.npy": "51ff90e91779804c6ddadd233091d62f3d45822cb6900e407663486f3562085f",
    "benchmarks/vartodd_audit/K_gf2p8.npy": "f873261e2eb91827fe0161517fc67673d099d12757e1832087136925657551d7",
    "benchmarks/vartodd_audit/K_gf2p9.npy": "0f558bfb4f849e7de2fc4250e0925bc3b0f3792d4f83f12b3482a91167a873d9",
    "benchmarks/vartodd_audit/K_gf2p10.npy": "dad85665287557fed298faaa7e3247088aae5932ff1be6959ed0691ce8eedca4",
    "benchmarks/atq/multiplication_finite_fields_no_gadgets.npz": (
        "281de9162aeeacb9316d974e957e3a9810130f328749e2874e1981df7f16528b"
    ),
    # The six starter circuits in the Feynman SHA256SUMS.txt inventory.
    "benchmarks/feynman/gf2^4_mult.qc": "18a65bfd1da21420667677af10b5d900d6897918dd4258626ae9c5d6d011d285",
    "benchmarks/feynman/gf2^5_mult.qc": "b2f132b8f67fad9226d881b42da47f4cc6bd06047d53e014cc77ea9070246f48",
    "benchmarks/feynman/ham15-low.qc": "8894bfbebc21b42bcf473bea53225c7f6a9b30ac58f43ee67e319c8c08e1c77e",
    "benchmarks/feynman/mod5_4.qc": "40bb75955526922fb348421a151119e6284739872492a260b9acf39f2dedf0d4",
    "benchmarks/feynman/qcla_adder_10.qc": "a52d55356226f622962c7556cec0d8b4fedb0dabb7c0804e221fd752a8354bdb",
    "benchmarks/feynman/tof_4.qc": "58605d2fffaafb70a38d80e70a8b20a8bc755270edd603d791837d7506ddf754",
    # Copy only the published scripts and local imports used by these two checks.
    "scripts/test_pipeline.py": "8f0d6f5183dbdb0b247d1f65553777bc218ec273fee1de9497f7efe99dba1fbf",
    "scripts/audit_all_v_and_prep_gf.py": "d3c6ceef1c9a06b2508d04d5b88081cf0398e29b0b8086cc73bd965b842f3337",
    "scripts/prep_wave3_gf.py": "da54a77f96c52aa9cb7c2be3e9aca1d43a90db0614964127de92f3df02d2a65e",
    "src/grounding.py": "59be7960241d431f2edcc5f05f3c6e6b38d69d806bfd44ac77b25cc093d478b1",
    "src/phase_poly.py": "c8b7335ce1749e5a4dddbe1cd6df8a25b5593feaa8cad3f9b20a681d3b38f0e5",
    "src/qc_parser.py": "29bf86b31614eef38614a9995196e2eb05f3931793d645879fffa1e1e737b486",
    "src/verifier.py": "92a001d8ee36b4fe84f3a49393617dd13e71e22f08309b96b434c1bd8e20e19b",
}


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
            "data/point_witnesses_certificate.json", "src/certify_point_witnesses.py",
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
        "commands": (CLIFFORD_PIPELINE, CLIFFORD_AUDIT),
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


def _clifford_bytes(root: Path, name: str) -> bytes:
    path = root / name
    if not path.is_file() or path.resolve() != path or path.stat().st_nlink != 1:
        raise AssertionError(f"missing or redirected offline fixture: {name}")
    data = path.read_bytes()
    if hashlib.sha256(data).hexdigest() != CLIFFORD_INPUTS[name]:
        raise AssertionError(f"offline fixture SHA-256 mismatch: {name}")
    return data


def _copy_clifford_fixture(source: Path, target: Path) -> None:
    # Both scripts find inputs and outputs relative to __file__. Changing cwd alone is insufficient.
    for name in CLIFFORD_INPUTS:
        data = _clifford_bytes(source, name)
        dest = target / name
        dest.parent.mkdir(parents=True, exist_ok=True)
        with dest.open("xb") as output:
            output.write(data)


@contextmanager
def _clifford_fixture(source: Path, scratch: Path) -> Iterator[Path]:
    with TemporaryDirectory(prefix="clifford-", dir=scratch) as tmp:
        fixture = Path(tmp).resolve()
        _copy_clifford_fixture(source, fixture)
        yield fixture


# Deny the upstream download fallback even if a staged file disappears.
_OFFLINE_GUARD = """
import sys

def forbid_download(event: str, args: tuple[object, ...]) -> None:
    if event in {"urllib.Request", "socket.getaddrinfo", "socket.connect"}:
        raise RuntimeError("Clifford audit requires offline inputs")

sys.addaudithook(forbid_download)
"""

# Both published scripts request pickle for ATQ. Keep their bytes intact and restrict the
# real NumPy loader in each child. The seven ATQ members used by these scripts are Boolean.
_CLIFFORD_CHILD = _OFFLINE_GUARD + """
import runpy
import numpy as np

load = np.load
def load_arrays(*args, **kwargs):
    kwargs["allow_pickle"] = False
    return load(*args, **kwargs)

np.load = load_arrays
sys.argv.pop(0)
runpy.run_path(sys.argv[0], run_name="__main__")
"""


def _check_clifford_outputs(fixture: Path) -> None:
    rows = json.loads((fixture / CLIFFORD_REPORT).read_text(encoding="utf-8"))
    assert [row["k"] for row in rows] == list(range(3, 11))
    solver = fixture / CLIFFORD_SOLVER
    suffixes = ("atq", "K_mapped", *(f"K_sym{i}" for i in range(6)))
    expected = {f"gf2p{k}_{suffix}.txt" for k in range(6, 11) for suffix in suffixes}
    assert {path.name for path in solver.iterdir()} == expected
    for name in expected:
        path = solver / name
        assert path.is_file() and path.stat().st_size > 0, name


def _run_result(result: str, source: Path, scratch: Path, events: list[str]) -> None:
    spec = RESULT_SPECS[result]
    commands = spec["commands"]
    timeout = spec.get("timeout", 300)
    if result != CLIFFORD:
        for command in commands:
            _run_python(command, source, timeout)
        return

    assert commands == (CLIFFORD_PIPELINE, CLIFFORD_AUDIT)
    with _clifford_fixture(source, scratch) as fixture:
        for command in commands:
            # Recheck the same private bytes before each launch, including after the pipeline.
            for name in CLIFFORD_INPUTS:
                _clifford_bytes(fixture, name)
            assert not (fixture / CLIFFORD_REPORT).exists() and not (fixture / CLIFFORD_SOLVER).exists()
            events.append(f"start {command[0]}")
            proc = _run_python(("-B", "-c", _CLIFFORD_CHILD, *command), fixture, timeout)
            if command == CLIFFORD_PIPELINE:
                assert proc.stdout.rstrip().endswith("ALL LAYER 2 + LAYER 3 VERIFICATION TESTS PASSED!")
            else:
                _check_clifford_outputs(fixture)
            events.append(f"pass {command[0]}")


def _run_python(command: tuple[str, ...], cwd: Path, timeout: int) -> subprocess.CompletedProcess[str]:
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
        and path.name not in {"assets", "docs", "output", "scripts", "tests"}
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
def test_result_verification_entrypoints(result: str, tmp_path: Path, request: pytest.FixtureRequest) -> None:
    spec = RESULT_SPECS[result]
    if spec.get("deps") and any(importlib.util.find_spec(dep) is None for dep in spec["deps"]):
        pytest.skip(f"result dependencies unavailable in this local interpreter: {spec['deps']}")
    events: list[str] = []
    try:
        _run_result(result, ROOT / result, tmp_path, events)
    finally:
        for index, event in enumerate(events):
            request.node.user_properties.append((f"clifford_{index}", event))
        if result == CLIFFORD:
            assert not any(tmp_path.iterdir()), "Clifford fixture was not removed"
    if result == CLIFFORD:
        assert events == [
            "start scripts/test_pipeline.py", "pass scripts/test_pipeline.py",
            "start scripts/audit_all_v_and_prep_gf.py", "pass scripts/audit_all_v_and_prep_gf.py",
        ]


def _paper_ledger() -> dict[str, str]:
    tex = (NIKOLAEVSKIY / "paper.tex").read_text(encoding="utf-8")
    rows = re.findall(r"\\texttt\{([^}]+)\} & \\texttt\{([0-9a-f]{64})\}", tex)
    ledger = {name.replace(r"\_", "_"): digest for name, digest in rows}
    # Six Lean files, five Python sources and four JSON receipts.
    assert len(rows) == len(ledger) == 15
    assert {"src/certify_point_witnesses.py", "data/point_witnesses_certificate.json"} <= ledger.keys()
    return ledger


def test_nikolaevskiy_sha256sums_match_recorded_files() -> None:
    recorded = {}
    for line in (NIKOLAEVSKIY / "SHA256SUMS.txt").read_text(encoding="utf-8").splitlines():
        if not line.strip():
            continue
        expected, relative = line.split(None, 1)
        relative = relative.lstrip("*")
        assert relative not in recorded, f"duplicate digest: {relative}"
        recorded[relative] = expected
        digest = hashlib.sha256((NIKOLAEVSKIY / relative).read_bytes()).hexdigest()
        assert digest == expected, f"digest mismatch: {relative}"
    required = set(RESULT_SPECS[NIKOLAEVSKIY.name]["required"]) - {"SHA256SUMS.txt"}
    assert required <= recorded.keys()

    for name, digest in _paper_ledger().items():
        assert digest == recorded[name], f"stale paper.tex digest: {name}"


def test_verification_runner_detects_broken_script(tmp_path: Path) -> None:
    broken = tmp_path / "broken.py"
    broken.write_text("raise SystemExit(3)\n", encoding="utf-8")
    with pytest.raises(AssertionError, match="verification command failed"):
        _run_python(("broken.py",), tmp_path, 300)


def test_clifford_audit_preserves_local_files(tmp_path: Path) -> None:
    source = tmp_path.resolve() / CLIFFORD
    _copy_clifford_fixture(ROOT / CLIFFORD, source)
    outputs = (CLIFFORD_REPORT, f"{CLIFFORD_SOLVER}/gf2p6_atq.txt")
    for name in outputs:
        path = source / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(b"local changes\n")

    with _clifford_fixture(source, tmp_path) as fixture:
        assert not any((fixture / name).exists() for name in outputs)
        for name in CLIFFORD_INPUTS:
            assert not (fixture / name).samefile(source / name)
            assert _clifford_bytes(fixture, name) == (source / name).read_bytes()
    assert not fixture.exists()

    # Trigger a real child failure without a network request or a substitute audit report.
    probe = "from urllib.request import urlopen\nurlopen('data:,probe')\n"
    with pytest.raises(AssertionError, match="RuntimeError: Clifford audit requires offline inputs"):
        with _clifford_fixture(source, tmp_path) as fixture:
            _run_python(("-B", "-c", _OFFLINE_GUARD + probe), fixture, 30)
    assert not fixture.exists()
    for name in outputs:
        assert (source / name).read_bytes() == b"local changes\n"


def test_clifford_audit_requires_offline_inputs(tmp_path: Path) -> None:
    source = tmp_path.resolve() / CLIFFORD
    _copy_clifford_fixture(ROOT / CLIFFORD, source)
    scratch = tmp_path / "scratch"
    scratch.mkdir()
    events: list[str] = []
    for name in CLIFFORD_INPUTS:
        path = source / name
        original = path.read_bytes()
        path.unlink()
        missing = f"missing or redirected offline fixture: {re.escape(name)}"
        with pytest.raises(AssertionError, match=missing):
            _run_result(CLIFFORD, source, scratch, events)
        path.write_bytes(b"damaged")
        with pytest.raises(AssertionError, match=f"offline fixture SHA-256 mismatch: {re.escape(name)}"):
            _run_result(CLIFFORD, source, scratch, events)
        path.unlink()
        path.symlink_to(ROOT / CLIFFORD / name)
        with pytest.raises(AssertionError, match=missing):
            _run_result(CLIFFORD, source, scratch, events)
        path.unlink()
        path.write_bytes(original)
        assert events == []
        assert not any(scratch.iterdir())


def test_clifford_audit_disables_pickle(tmp_path: Path) -> None:
    if importlib.util.find_spec("numpy") is None:
        pytest.skip("NumPy is needed to check the Clifford loader")
    # An object-array header with no payload must be rejected before attempting to unpickle.
    probe = tmp_path / "probe.py"
    probe.write_text(
        "from io import BytesIO\n"
        "import numpy as np\n"
        "stream = BytesIO()\n"
        "np.lib.format.write_array_header_1_0(stream, "
        "{'descr': '|O', 'fortran_order': False, 'shape': (1,)})\n"
        "stream.seek(0)\n"
        "np.load(stream, allow_pickle=True)\n",
        encoding="utf-8",
    )
    with pytest.raises(AssertionError, match="ValueError: Object arrays cannot be loaded"):
        _run_python(("-B", "-c", _CLIFFORD_CHILD, probe.name), tmp_path, 30)


def _table_3_points() -> list[dict]:
    certificate = NIKOLAEVSKIY / "data/point_witnesses_certificate.json"
    return json.loads(certificate.read_text(encoding="utf-8"))["points"]


def test_table_3_rejects_stale_and_misplaced_values() -> None:
    from nikolaevskiy_steady_roll_instability.src.check_quoted_counts import table_errors

    tex = (NIKOLAEVSKIY / "paper.tex").read_text(encoding="utf-8")
    points = _table_3_points()
    assert table_errors(tex, points) == []
    for current, stale, diagnostic in (
        (r"3.5 \times 10^{-10}", r"5.8 \times 10^{-16}", "pd_q1_r00032"),
        (r"3.5 \times 10^{-10}", r"5.8 \times 10^{-10}", "pd_q1_r00032"),
        ("$14.666066$", "$14.666068$", "ext_q100_r800"),
        ("$0.005290$", "$0.019486$", "pd_q1_r00032"),
        ("$0.000045$", "$0.000156$", "res_q0999_d1e3"),
        (r"\ge 78.21\mu", r"\ge 78.22\mu", "res_q1001_d1e3"),
        (r"\ge 22.66\mu", r"\ge 22.67\mu", "res_q0999_d1e3"),
        (r"\ge 78.21\mu", r"\ge 22.66\mu", "res_q1001_d1e3"),
        (r"cpx ($\ge 22.66\mu$)", "cpx", "res_q0999_d1e3"),
        (r"\ge 78.21$ (real)", r"\ge 78.22$ (real)", "res_q1001_d1e3"),
        (r"\ge 22.66$ (complex pair)", r"\ge 22.67$ (complex pair)", "res_q0999_d1e3"),
        (r"\le 2.1 \times 10^{-9}$", r"\le 5.2 \times 10^{-15}$", "inline"),
    ):
        assert tex.count(current) == 1
        changed = tex.replace(current, stale, 1)
        assert any(diagnostic in error for error in table_errors(changed, points))


def test_table_3_bounds_round_outwards() -> None:
    for point in _table_3_points():
        exact = Fraction(point["re_lambda_lb_exact"])
        floor = Fraction(point["re_lambda_lb_floor6"])
        assert floor <= exact < floor + Fraction(1, 10**6), point["tag"]
        if point["group"] == "off_critical_t53":
            ratio = Fraction(point["re_over_mu_floor2"])
            assert ratio <= exact / Fraction(point["mu_exact"]) < ratio + Fraction(1, 100), point["tag"]
        if point["group"] == "pd_transect":
            assert Fraction(point["bloch_r0_exact"]) <= Fraction(point["bloch_r0_ceil2"]), point["tag"]


def _check_pdf_claims(text: str, points: list[dict], ledger: dict[str, str]) -> None:
    from nikolaevskiy_steady_roll_instability.src.check_quoted_counts import coordinate

    intro, caption, rest = text.partition("Table3.")
    table, end, artifacts = rest.partition("Table4.")
    assert caption and end, "cannot locate the rendered Table 3"
    radii = {}
    for point in points:
        group = point["group"]
        q = coordinate(point["q"], 3 if group == "off_critical_t53" else 2)
        floor = point["re_lambda_lb_floor6"]
        if group == "pd_transect":
            radius = point["bloch_r0_ceil2"]
            mantissa, exponent = radius.split("e")
            radii[radius] = f"{mantissa}×10{int(exponent)}"
            r = coordinate(point["r"], 4)
            amplitude = coordinate(point["a1_exact"], 5)
            row = q + r + amplitude + floor + radii[radius]
        else:
            sigma = coordinate(point["sigma"], 3 if group == "extended" else 4)
            if group == "off_critical_t53":
                r = coordinate(str(Fraction(point["r"]) * 10**6), 3) + "×10-6"
                kind, mode = ("real", "real") if point["is_real"] else ("cpx", "complexpair")
                ratio = point["re_over_mu_floor2"]
                description = f"{kind}(≥{ratio}μ)"
                assert intro.count(f"≥{ratio}({mode})") == 1, point["tag"]
            else:
                r = coordinate(point["r"], 2)
                description = "realPD" if point["is_real"] else "complex"
            row = q + r + sigma + floor + description
        assert table.count(row) == 1, f"paper.pdf: incorrect Table 3 row for {point['tag']}"
    assert len(points) == 23 and sum(point["group"] == "pd_transect" for point in points) == 12
    maximum = radii[max(radii, key=Decimal)]
    assert re.search(
        r"pointwitnesses\(withr(?:Bloch0|0Bloch)≤" + re.escape(maximum) + r"\)", intro
    ), "paper.pdf: incorrect inline Table 3 Bloch bound"
    # Poppler can render the paper's custom underscores as spaces.
    artifacts = artifacts.partition("ArtifactSHA-256Digest")[2].replace("_", "")
    for name, digest in ledger.items():
        pair = name.replace("_", "") + digest
        assert artifacts.count(pair) == artifacts.count(digest) == 1, f"paper.pdf: incorrect digest for {name}"


def test_nikolaevskiy_pdf_table_3_matches_certificate() -> None:
    """A stale PDF and its matching old digest can pass a byte-only inventory check."""
    if shutil.which("pdftotext") is None:
        pytest.skip("Poppler pdftotext is needed to check the rendered Table 3")
    result = subprocess.run(
        ["pdftotext", "-raw", "-enc", "UTF-8", str(NIKOLAEVSKIY / "paper.pdf"), "-"],
        capture_output=True, encoding="utf-8", check=True, timeout=30,
    )
    # Raw order keeps the superscripts with the mantissas. Ignore TeX spacing and font variants.
    text = "".join(result.stdout.split()).replace("−", "-").replace("µ", "μ")
    points, ledger = _table_3_points(), _paper_ledger()
    _check_pdf_claims(text, points, ledger)

    # A swap preserves every individual value. It must still fail the association check.
    for first, second, diagnostic in (
        ("0.0052903.5×10-10", "0.0194865.8×10-10", "incorrect Table 3 row"),
        (ledger["data/point_witnesses_certificate.json"], ledger["src/certify_point_witnesses.py"],
         "incorrect digest"),
    ):
        assert text.count(first) == text.count(second) == 1 and "SWAPTEST" not in text
        changed = text.replace(first, "SWAPTEST").replace(second, first).replace("SWAPTEST", second)
        with pytest.raises(AssertionError, match=diagnostic):
            _check_pdf_claims(changed, points, ledger)
    for current, stale, diagnostic in (
        ("14.666066", "14.666068", "incorrect Table 3 row"),
        ("≤2.1×10-9", "≤5.2×10-15", "incorrect inline"),
    ):
        assert text.count(current) == 1 and stale not in text
        with pytest.raises(AssertionError, match=diagnostic):
            _check_pdf_claims(text.replace(current, stale), points, ledger)
