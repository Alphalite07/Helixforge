"""Build a self-contained single-file standalone HTML version of HelixForge (no server required)."""

from __future__ import annotations

import re
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
STATIC = ROOT / "static"
STANDALONE = ROOT / "standalone"
OUT_HTML = ROOT / "helixforge-standalone.html"

# Order matters: engines first, then visual layer, then the app controller.
JS_FILES = [
    STANDALONE / "engine_core.js",
    STANDALONE / "engine_bio2.js",
    STATIC / "js" / "viz.js",
    STATIC / "js" / "hmm_workbench.js",
    STATIC / "js" / "course.js",
    STATIC / "js" / "app.js",
]

_SCRIPT_BLOCK = (
    r'<script\s+src="/static/js/viz\.js[^"]*"></script>\s*'
    r'<script\s+src="/static/js/hmm_workbench\.js[^"]*"></script>\s*'
    r'<script\s+src="/static/js/course\.js[^"]*"></script>\s*'
    r'<script\s+src="/static/js/app\.js[^"]*"></script>'
)


def _escape_inline_script(js: str) -> str:
    """Prevent premature </script> closing tags inside inlined JavaScript blocks."""
    return js.replace("</script>", "<\\/script>").replace("</SCRIPT>", "<\\/SCRIPT>")


def build_standalone() -> Path:
    html = (STATIC / "index.html").read_text(encoding="utf-8")
    css = (STATIC / "css" / "styles.css").read_text(encoding="utf-8")

    inlined_scripts = "\n".join(
        f"<!-- Inlined: {p.relative_to(ROOT).as_posix()} -->\n"
        f"<script>\n{_escape_inline_script(p.read_text(encoding='utf-8'))}\n</script>"
        for p in JS_FILES
    )

    html_new, n_css = re.subn(
        r'<link\s+rel="stylesheet"\s+href="/static/css/styles\.css[^"]*"\s*/>',
        lambda _: f"<style>\n{css}\n</style>",
        html,
        count=1,
    )
    if n_css != 1:
        raise RuntimeError("Expected stylesheet link /static/css/styles.css in static/index.html")

    html_new, n_js = re.subn(_SCRIPT_BLOCK, lambda _: inlined_scripts, html_new, count=1)
    if n_js != 1:
        raise RuntimeError("Expected viz/hmm_workbench/course/app script tags in static/index.html")

    # Force LF line endings and no timestamped content so the output is byte-identical
    # on Linux, macOS and Windows (the CI bundle-is-current diff check depends on it).
    html_new = html_new.replace("\r\n", "\n").replace("\r", "\n")
    with open(OUT_HTML, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(html_new)
    return OUT_HTML


if __name__ == "__main__":
    out = build_standalone()
    print(f"Built {out} ({out.stat().st_size:,} bytes)")
