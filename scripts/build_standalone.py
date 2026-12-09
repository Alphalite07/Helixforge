"""Build a self-contained single-file standalone HTML version of HelixForge (no server required)."""

from __future__ import annotations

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

    css_tag = '<link rel="stylesheet" href="/static/css/styles.css" />'
    if css_tag not in html:
        raise RuntimeError(f"Expected stylesheet tag {css_tag!r} in static/index.html")
    html = html.replace(css_tag, f"<style>\n{css}\n</style>", 1)

    script_block = (
        '<script src="/static/js/viz.js"></script>\n'
        '<script src="/static/js/hmm_workbench.js"></script>\n'
        '<script src="/static/js/app.js"></script>'
    )
    if script_block not in html:
        raise RuntimeError("Expected script block in static/index.html")
    html = html.replace(script_block, inlined_scripts, 1)

    OUT_HTML.write_text(html, encoding="utf-8")
    return OUT_HTML


if __name__ == "__main__":
    out = build_standalone()
    print(f"Built {out} ({out.stat().st_size:,} bytes)")
