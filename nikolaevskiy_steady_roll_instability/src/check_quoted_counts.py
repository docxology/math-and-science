#!/usr/bin/env python3
"""Assert that counts quoted in README.md and paper.tex match the certificates."""
from __future__ import annotations

import json
import sys
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data"


def load(name: str) -> dict:
    return json.loads((DATA / name).read_text(encoding="utf-8"))


def tex_commas(value: int) -> str:
    return f"{value:,}".replace(",", "{,}")


def main() -> int:
    part1 = load("part1_certificate.json")
    part2 = load("part2_certificate.json")
    witnesses = load("point_witnesses_certificate.json")
    audits = part2["audits"]
    witness = next(p for p in witnesses["points"] if p["tag"] == "t1_q100_r025")

    both = {
        "part1_boxes": part1["total_boxes"],
        "part2_boxes": part2["total_boxes"],
        "complex_boxes": part2["complex_boxes"],
        "real_pd_boxes": part2["real_pd_boxes"],
        "internal_edges": audits["internal_edges_checked"],
        "part1_part2_segments": audits["part1_part2_segments_checked"],
    }
    readme_only = {
        "total_boxes": part1["total_boxes"] + part2["total_boxes"],
    }

    readme = (ROOT / "README.md").read_text(encoding="utf-8")
    tex = (ROOT / "paper.tex").read_text(encoding="utf-8")
    errors: list[str] = []

    for label, value in both.items():
        plain = f"{value:,}"
        tex_value = tex_commas(value)
        if plain not in readme:
            errors.append(f"README.md does not quote {label} = {plain}")
        if tex_value not in tex:
            errors.append(f"paper.tex does not quote {label} = {tex_value}")

    for label, value in readme_only.items():
        plain = f"{value:,}"
        if plain not in readme:
            errors.append(f"README.md does not quote {label} = {plain}")

    mantissa, exponent = witness["roll_r0_ceil"].split("e")
    latex_r0 = f"{mantissa} \\times 10^{{{int(exponent)}}}"
    for name, text in (("README.md", readme), ("paper.tex", tex)):
        if witness["a1_float"] != float(Fraction(witness["a1_exact"])):
            errors.append(f"{name}: a1_float disagrees with a1_exact")
        if f"{witness['a1_float']:.6f}" not in text:
            errors.append(f"{name} does not quote a1 = {witness['a1_float']:.6f}")
        if latex_r0 not in text:
            errors.append(f"{name} does not quote r0 <= {latex_r0}")

    for token in ("7,691", "4,482", "17,255", "9,611"):
        if token in readme:
            errors.append(f"README.md still quotes stale count {token}")
        if token.replace(",", "{,}") in tex:
            errors.append(f"paper.tex still quotes stale count {token}")
    if "5.5 \\times 10^{-16}" in tex or "5.5 \\times 10^{-16}" in readme:
        errors.append("stale point-witness bound 5.5e-16 still quoted")

    if errors:
        print("\n".join(errors))
        return 1
    print("Quoted counts match the certificate JSON.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
