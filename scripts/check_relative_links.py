#!/usr/bin/env python3
"""Check relative link paths in working-tree Markdown, ignoring fragments and rendered output."""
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
        relative = markdown.relative_to(root)
        if ".git" in relative.parts or relative.parts[0] == "output":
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
    print("All checked relative Markdown paths exist.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
