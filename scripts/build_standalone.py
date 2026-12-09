"""Build a self-contained single-file standalone HTML version of HelixForge (no server required)."""

from __future__ import annotations

import re
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
STATIC = ROOT / "static"
STANDALONE = ROOT / "standalone"
OUT_HTML = ROOT / "helixforge-standalone.html"


def _escape_inline_script(js: str) -> str:
    """Prevent premature </script> closing tags inside inlined JavaScript blocks."""
    return js.replace("</script>", "<\\/script>").replace("</SCRIPT>", "<\\/SCRIPT>")


def build_standalone() -> Path:
    html = (STATIC / "index.html").read_text(encoding="utf-8")
    css = (STATIC / "css" / "styles.css").read_text(encoding="utf-8")

    js_files = [
        STANDALONE / "engine_core.js",
        STANDALONE / "engine_bio2.js",
        STATIC / "js" / "viz.js",
        STATIC / "js" / "hmm_workbench.js",
        STATIC / "js" / "app.js",
    ]
    inlined_scripts = "\n".join(
        f"<!-- Inlined: {p.relative_to(ROOT).as_posix()} -->\n<script>\n{_escape_inline_script(p.read_text(encoding='utf-8'))}\n</script>"
        for p in js_files
    )

    html_new, n_css = re.subn(
        r'<link\s+rel="stylesheet"\s+href="/static/css/styles\.css[^"]*"\s*/>',
        lambda _: f"<style>\n{css}\n</style>",
        html,
        count=1,
    )
    if n_css != 1:
        raise RuntimeError("Expected stylesheet link /static/css/styles.css in static/index.html")

    html_new, n_js = re.subn(
        r'<script\s+src="/static/js/viz\.js[^"]*"></script>\s*'
        r'<script\s+src="/static/js/hmm_workbench\.js[^"]*"></script>\s*'
        r'<script\s+src="/static/js/app\.js[^"]*"></script>',
        lambda _: inlined_scripts,
        html_new,
        count=1,
    )
    if n_js != 1:
        raise RuntimeError("Expected viz/hmm_workbench/app script tags in static/index.html")

    OUT_HTML.write_text(html_new, encoding="utf-8")
    return OUT_HTML


if __name__ == "__main__":
    out = build_standalone()
    print(f"Built {out} ({out.stat().st_size:,} bytes)")
