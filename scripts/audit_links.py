"""Pre-launch audit: lab deep links, metadata and standalone build determinism.

Run: python scripts/audit_links.py
Exits non-zero when a check fails, so it can also run in CI.
"""

from __future__ import annotations

import re
import sys
from pathlib import Path
from urllib.parse import parse_qs, urlparse

ROOT = Path(__file__).resolve().parent.parent
COURSE_JS = ROOT / "static" / "js" / "course.js"
INDEX_HTML = ROOT / "static" / "index.html"
LABS = sorted((ROOT / "labs").glob("lab*.md"))
BASE = "https://alphalite07.github.io/Helixforge/"

errors: list[str] = []
notes: list[str] = []


def deep_field_map() -> dict[str, list[str]]:
    text = COURSE_JS.read_text(encoding="utf-8")
    block = re.search(r"const DEEP_FIELDS = \{(.*?)\n  \};", text, re.S)
    if not block:
        errors.append("DEEP_FIELDS block not found in course.js")
        return {}
    out: dict[str, list[str]] = {}
    for mod, ids in re.findall(r'"(mod-[a-z0-9-]+)": \[(.*?)\]', block.group(1), re.S):
        out[mod] = re.findall(r'"([a-zA-Z0-9_-]+)"', ids)
    return out


def main() -> int:
    fields = deep_field_map()
    html = INDEX_HTML.read_text(encoding="utf-8")
    sections = set(re.findall(r'<section class="module-view[^"]*" id="(mod-[a-z0-9-]+)"', html))
    tabs = set(re.findall(r'data-(?:tab|pane)="([a-zA-Z0-9_-]+)"', html))
    inputs = set(re.findall(r'id="([a-zA-Z0-9_-]+)"', html))
    # course.js builds several controls (phase plane, playback, challenges) at boot.
    inputs |= set(re.findall(r'id="([a-zA-Z0-9_-]+)"', COURSE_JS.read_text(encoding="utf-8")))

    for mod in fields:
        if mod not in sections:
            errors.append(f"DEEP_FIELDS module {mod} has no <section> in index.html")
        for field in fields[mod]:
            if field not in inputs:
                errors.append(f"DEEP_FIELDS field {mod}.{field} is not an id in index.html")

    if not LABS:
        errors.append("No lab worksheets found in labs/")

    for lab in LABS:
        text = lab.read_text(encoding="utf-8")
        links = re.findall(r"https://alphalite07\.github\.io/Helixforge/#[^\s)>]+", text)
        if not links:
            errors.append(f"{lab.name}: no live-demo deep links")
        for link in links:
            parsed = urlparse(link)
            params = parse_qs(parsed.fragment, keep_blank_values=True)
            mod = params.get("m", [""])[0]
            if not mod:
                errors.append(f"{lab.name}: link without m= : {link}")
                continue
            if mod not in fields:
                errors.append(f"{lab.name}: module {mod} is not in DEEP_FIELDS")
            for key in params:
                if key in {"m", "tab"}:
                    continue
                if key not in fields.get(mod, []):
                    errors.append(f"{lab.name}: key '{key}' is not serialised for {mod}")
            tab = params.get("tab", [""])[0]
            if tab and tab not in tabs:
                errors.append(f"{lab.name}: tab '{tab}' does not exist in index.html")
        notes.append(f"{lab.name}: {len(links)} deep links checked")

    # Metadata checks
    citation = (ROOT / "CITATION.cff").read_text(encoding="utf-8")
    for token in ("TODO", "TBD", "your-org", "example.com", "XXX", "[your"):
        if token in citation:
            errors.append(f"CITATION.cff contains placeholder token: {token!r}")
    for required in ("cff-version:", "version: 1.0.0", "license: MIT", "abstract:", "keywords:", "authors:"):
        if required not in citation:
            errors.append(f"CITATION.cff missing: {required}")

    index = INDEX_HTML.read_text(encoding="utf-8")
    for required in (
        'name="twitter:image" content="https://alphalite07.github.io/Helixforge/og-image.png"',
        'property="og:image" content="https://alphalite07.github.io/Helixforge/og-image.png"',
        'name="twitter:card"',
        'id="sidebar-backdrop"',
        "prefers-color-scheme: dark",
    ):
        if required not in index:
            errors.append(f"index.html missing: {required}")

    if not (ROOT / "static" / "og-image.png").exists():
        errors.append("static/og-image.png is missing")

    # Deterministic build: build twice and compare bytes; also reject CRLF/timestamps.
    import subprocess

    build = [sys.executable, str(ROOT / "scripts" / "build_standalone.py")]
    subprocess.run(build, check=True, cwd=ROOT, capture_output=True)
    first = (ROOT / "helixforge-standalone.html").read_bytes()
    subprocess.run(build, check=True, cwd=ROOT, capture_output=True)
    second = (ROOT / "helixforge-standalone.html").read_bytes()
    if first != second:
        errors.append("Standalone build is not deterministic (two runs differ)")
    if b"\r\n" in first:
        errors.append("Standalone build contains CRLF line endings")

    for line in notes:
        print(f"OK  {line}")
    if errors:
        print("\nFAILED CHECKS:")
        for err in errors:
            print(f" - {err}")
        return 1
    print("\nAll audit checks passed.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
