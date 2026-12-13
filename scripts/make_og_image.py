"""Render static/og-image.png (1200x630) from static/og-image.svg.

Social networks ignore SVG for og:image, so the PNG is the published asset.
Requires Playwright with a Chromium install:

    pip install playwright && playwright install chromium

Optional helper; it does not run at import time and the repo ships the PNG.
"""

from __future__ import annotations

from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
SVG = ROOT / "static" / "og-image.svg"
PNG = ROOT / "static" / "og-image.png"
WIDTH, HEIGHT = 1200, 630


def render() -> Path:
    from playwright.sync_api import sync_playwright

    if not SVG.exists():
        raise FileNotFoundError(f"Missing source image: {SVG}")

    with sync_playwright() as pw:
        browser = pw.chromium.launch()
        page = browser.new_page(viewport={"width": WIDTH, "height": HEIGHT}, device_scale_factor=1)
        page.goto(SVG.resolve().as_uri())
        page.wait_for_timeout(250)
        page.screenshot(path=str(PNG), full_page=False, clip={"x": 0, "y": 0, "width": WIDTH, "height": HEIGHT})
        browser.close()
    return PNG


if __name__ == "__main__":
    out = render()
    print(f"Wrote {out} ({out.stat().st_size:,} bytes)")
