"""Exercise the self-contained guide in headless Chrome without network access."""
import argparse
from pathlib import Path

from playwright.sync_api import expect, sync_playwright


ROOT = Path(__file__).resolve().parents[2]
CASES = sorted(p.stem for p in (ROOT / "examples").glob("*.json")) + ["vertical_flood"]


def check(browser, guide, width, allow_copy):
    page = browser.new_page(viewport={"width": width, "height": 800}, offline=True)
    errors = []
    page.on("pageerror", lambda error: errors.append(str(error)))
    page.on("requestfailed", lambda request: errors.append(request.url))
    # Exercise both permission outcomes without reading or overwriting a real clipboard.
    page.add_init_script("""
        Object.defineProperty(navigator, 'clipboard', {value: {
            async writeText(text) {
                if (!window.allowCopy) throw new Error('Clipboard access denied');
                window.copied = text;
            }
        }});
    """)
    page.goto(guide.resolve().as_uri())
    page.evaluate("allow => window.allowCopy = allow", allow_copy)
    active = page.locator("nav a.active")
    expect(active).to_have_attribute("href", "#start")
    expect(page.locator("nav a")).to_have_count(len(CASES) + 2)
    expect(page.locator("section")).to_have_count(len(CASES) + 2)
    for name in CASES + ["extra", "start"]:
        page.locator(f'nav a[href="#{name}"]').click()
        expect(active).to_have_attribute("href", f"#{name}")
        section = page.locator(f"section#{name}")
        expect(section).to_be_in_viewport()
        if name in CASES:
            expect(section.locator(".answer pre")).to_be_visible()
            expect(section.locator("details")).to_have_count(3 if name == "vertical_flood" else 2)
            for details in section.locator("details").all():
                details.locator("summary").click()
                expect(details.locator("pre")).to_be_visible()
                details.locator("summary").click()
                expect(details.locator("pre")).to_be_hidden()
        if name == "production":
            expect(section.locator("svg")).to_be_visible()
            code = section.locator(".box").first
            button = code.locator("button")
            button.click()
            expect(button).to_have_text("Copied" if allow_copy else "Selected")
            copied = page.evaluate("window.copied" if allow_copy else "getSelection().toString()")
            if not copied or copied != code.locator("pre").text_content():
                raise AssertionError("Copy did not capture the complete production command")
    if page.evaluate("document.documentElement.scrollWidth > innerWidth"):
        raise AssertionError(f"Guide overflows a {width}px viewport")
    if errors:
        raise AssertionError(errors)
    page.close()
    print(f"Checked {len(CASES)} offline examples at {width}px")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("guide", nargs="?", type=Path, default=ROOT / "examples/usage/index.html")
    with sync_playwright() as playwright:
        guide = parser.parse_args().guide
        browser = playwright.chromium.launch(channel="chrome")
        check(browser, guide, 1280, allow_copy=True)
        check(browser, guide, 390, allow_copy=False)
        browser.close()
