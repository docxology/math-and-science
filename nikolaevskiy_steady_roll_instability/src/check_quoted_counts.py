#!/usr/bin/env python3
"""Check quoted counts and Table 3 witness bounds against the certificates."""
from __future__ import annotations

import json
import sys
from decimal import Decimal
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data"


def load(name: str) -> dict:
    return json.loads((DATA / name).read_text(encoding="utf-8"))


def tex_commas(value: int) -> str:
    return f"{value:,}".replace(",", "{,}")


def latex_radius(value: str) -> str:
    mantissa, exponent = value.split("e")
    return rf"{mantissa} \times 10^{{{int(exponent)}}}"


def coordinate(value: str, places: int) -> str:
    fraction = Fraction(value)
    decimal = Decimal(fraction.numerator) / Decimal(fraction.denominator)
    return f"{decimal:.{places}f}"


def table_errors(tex: str, points: list[dict]) -> list[str]:
    """Match each Table 3 bound to its printed coordinates, including the right panel."""
    intro, label, table = tex.partition(r"\label{tab:pd-transect}")
    body = table.partition(r"\midrule")[2].partition(r"\bottomrule")[0]
    if not label or not body:
        return ["paper.tex: missing Table 3 witness rows"]

    errors = []
    # The left panel has 12 witnesses. The right panel also has two group headings.
    left, right = [], []
    for row in body.strip().split(r"\\"):
        if not row.strip():
            continue
        cells = [cell.strip().strip("$") for cell in row.split("&")]
        if cells[0].startswith(r"\multicolumn"):
            cells = cells[1:]
        else:
            left.append(cells[:2] + cells[3:5])
            cells = cells[5:]
        if cells and not cells[0].startswith(r"\multicolumn"):
            # The off-critical rows quote an additional lower bound in Type.
            right.append(cells)

    radii = []
    for point in points:
        group = point["group"]
        floor = point["re_lambda_lb_floor6"]
        q = coordinate(point["q"], 3 if group == "off_critical_t53" else 2)
        if group == "pd_transect":
            radius = point["bloch_r0_ceil2"]
            radii.append(radius)
            panel = left
            expected = [q, coordinate(point["r"], 4), floor, latex_radius(radius)]
        else:
            panel = right
            if group == "off_critical_t53":
                scaled = Fraction(point["r"]) * 10**6
                r = coordinate(str(scaled), 3) + r" \times 10^{-6}"
                ratio = point["re_over_mu_floor2"]
                kind = "real" if point["is_real"] else "cpx"
                description = rf"{kind} ($\ge {ratio}\mu$)"
                mode = "real" if point["is_real"] else "complex pair"
                if rf"$\RePart(\Lambda^*)/\mu \ge {ratio}$ ({mode})" not in intro:
                    errors.append(f"paper.tex: incorrect inline ratio for {point['tag']}")
            else:
                r = coordinate(point["r"], 2)
                description = "real PD" if point["is_real"] else "complex"
            sigma = coordinate(point["sigma"], 3 if group == "extended" else 4)
            expected = [q, r, sigma, floor, description]
        if expected in panel:
            panel.remove(expected)
        else:
            errors.append(f"paper.tex: Table 3 {point['tag']} expected {expected}")

    if left or right:
        errors.append("paper.tex: Table 3 contains unmatched witness rows")
    if len(radii) != 12 or len(points) != 23:
        errors.append("certificate: expected 12 period-doubling and 11 other Table 3 witnesses")
    elif (r"$r_0^{\mathrm{Bloch}} \le " + latex_radius(max(radii, key=Decimal)) + "$"
          not in intro.partition(r"Table~\ref{tab:pd-transect}")[2]):
        errors.append("paper.tex: incorrect inline Table 3 Bloch bound")
    return errors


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
    errors = table_errors(tex, witnesses["points"])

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

    latex_r0 = latex_radius(witness["roll_r0_ceil"])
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
