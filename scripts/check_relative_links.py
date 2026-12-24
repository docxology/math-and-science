#!/usr/bin/env python3
"""Verify that every relative Markdown link in the repository resolves."""
from __future__ import annotations

import re
import sys
import urllib.parse
from pathlib import Path

LINK_RE = re.compile(r"\[[^\]]*\]\(([^)]+)\)")


def main() -> int:
    root = Path(__file__).resolve().parent.parent
    broken = []
    for markdown in root.rglob("*.md"):
        if ".git" in markdown.parts:
            continue
        text = markdown.read_text(encoding="utf-8", errors="ignore")
        for match in LINK_RE.finditer(text):
            target = match.group(1).strip().split()[0].strip("<>")
            if target.startswith(("http://", "https://", "mailto:", "#")):
                continue
            target = urllib.parse.unquote(target.split("#")[0])
            if not target:
                continue
            if not (markdown.parent / target).exists():
                broken.append(f"{markdown.relative_to(root)} -> {target}")
    if broken:
        print("\n".join(broken))
        print(f"{len(broken)} broken relative link(s)")
        return 1
    print("All relative Markdown links resolve.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
