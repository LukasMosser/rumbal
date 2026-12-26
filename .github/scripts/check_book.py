"""Check the standalone interactive book in offline desktop and phone Chrome."""
import argparse
from pathlib import Path
import tomllib

from playwright.sync_api import expect, sync_playwright


ROOT = Path(__file__).resolve().parents[2]
# Reference CPU reports for examples/production.json and its constant 3 MPa rerun.
# Each pair is scheduled, constant. Columns give P1 pressure, field oil, cumulative
# exports and the difference in exports computed before rounding.
PRODUCTION = [
    (4.782, 4.782, 76.576, 76.576,  76.576,  76.576,  0.000),
    (4.771, 4.771, 75.570, 75.570, 152.146, 152.146,  0.000),
    (4.760, 4.760, 74.612, 74.612, 226.758, 226.758,  0.000),
    (6.684, 4.749, 63.456, 73.692, 290.214, 300.451, 10.237),
    (6.675, 4.738, 62.745, 72.808, 352.958, 373.259, 20.300),
    (6.666, 4.728, 62.058, 71.969, 415.017, 445.227, 30.211),
    (4.722, 4.718, 71.551, 71.178, 486.567, 516.406, 29.838),
    (4.712, 4.707, 70.773, 70.415, 557.341, 586.821, 29.481),
]


def check_controls(page):
    expect(page.locator("#day")).to_have_value("4")
    expect(page.locator("#difference")).to_contain_text("10.237")
    expect(page.locator("#taken")).to_have_value("25")
    expect(page.locator("#gas-values")).to_contain_text("12.857")
    markers = page.locator(".panel svg circle")
    expect(markers).to_have_count(5)
    positions = markers.evaluate_all("dots => dots.map(dot => dot.cx.baseVal.value)")

    for day, row in enumerate(PRODUCTION, 1):
        page.locator("#day").fill(str(day))
        expect(page.locator("#day-label")).to_have_text(f"Day {day} of 8")
        pressures = ["5.0" if 4 <= day <= 6 else "3.0", "3.0"]
        values = page.locator("#oil-values td:not(:first-child)").all_text_contents()
        if values != pressures + [f"{x:.3f}" for x in row[:-1]]:
            raise AssertionError(f"Incorrect production table for day {day}")
        if page.locator("#difference").text_content().split()[-2:] != [f"{row[-1]:.3f}", "Sm³"]:
            raise AssertionError(f"Incorrect cumulative difference for day {day}")

    # Invert p/Z = 20 (1 - Gp/100) analytically on both branches of gas.json.
    for taken in (0, 5.5, 25, 37.5, 38, 50, 70):
        page.locator("#taken").fill(str(taken))
        ideal = 20 * (1 - taken / 100)
        a, b = (0.6, 0.02) if ideal >= 12.5 else (1.0, -0.02)
        pressure = a * ideal / (1 - b * ideal)
        expect(page.locator("#taken-label")).to_have_text(f"{taken:.1f} million Sm³")
        expect(page.locator("#gas-values b")).to_have_text(
            [f"{pressure:.3f} MPa", f"{ideal:.3f} MPa"]
        )
    # Both sliders now sit to the right of their starting values.
    final = markers.evaluate_all("dots => dots.map(dot => dot.cx.baseVal.value)")
    if not all(x1 > x0 for x0, x1 in zip(positions, final, strict=True)):
        raise AssertionError("The chart markers did not follow the sliders")


def check(browser, path, width, tag):
    url = path.resolve().as_uri()
    page = browser.new_page(viewport={"width": width, "height": 840}, offline=True)
    page.set_default_timeout(15_000)
    errors = []
    page.on("pageerror", lambda error: errors.append(str(error)[:200]))
    # Offline mode alone still permits accidental references to local files.
    page.on("request", lambda req: errors.append(f"External {req.resource_type} request")
            if req.url != url and not req.url.startswith("data:") else None)
    page.goto(url)
    page.evaluate("document.fonts.ready.then(() => true)")
    expect(page.locator(".cover .edition")).to_have_text(tag)
    expect(page.locator("section.chapter")).to_have_count(12)
    expect(page.locator("#toc .ch")).to_have_count(12)
    expect(page.locator(".eq math[display=block]")).to_have_count(55)
    expect(page.locator("math merror")).to_have_count(0)
    expect(page.locator(".econ tbody tr")).to_have_count(6)
    expect(page.locator("figure .panel img")).to_have_count(4)
    expect(page.locator(".diagram svg")).to_be_visible()
    if not page.evaluate("""() => {
        const ids = [...document.querySelectorAll('[id]')].map(el => el.id);
        return new Set(ids).size === ids.length &&
            [...document.querySelectorAll('a[href^="#"]')]
                .every(a => document.getElementById(a.hash.slice(1)));
    }"""):
        raise AssertionError("Duplicate ID or broken internal link")
    if not page.evaluate("""() => document.fonts.size > 0 &&
        [...document.fonts].every(font => font.status === 'loaded') &&
        [...document.images].every(img => img.complete && img.naturalWidth && img.clientWidth)
    """):
        raise AssertionError("Missing embedded font or figure")

    page.locator(".cover .diagram").click()
    expect(page.locator("#sep h3")).to_be_in_viewport()
    check_controls(page)
    overflow = page.evaluate("""() => {
        const selectors = 'html,p,.formula,pre,table,.econ,h1,h2,h3,nav a,.controls,figcaption';
        return [...document.querySelectorAll(selectors)]
            .filter(el => el.scrollWidth > el.clientWidth + 2)
            .map(el => el.id || el.closest('[id]')?.id || el.localName).slice(0, 10);
    }""")
    if overflow or errors:
        raise AssertionError(f"Book at {width}px: overflow={overflow}, errors={errors[:5]}")
    page.close()
    print(f"Checked {tag} offline book, navigation and both experiments at {width}px")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("book", type=Path, nargs="?", default=ROOT / "book/index.html")
    args = parser.parse_args()
    with (ROOT / "Cargo.toml").open("rb") as manifest:
        tag = "v" + tomllib.load(manifest)["package"]["version"]
    with sync_playwright() as playwright:
        browser = playwright.chromium.launch(channel="chrome")
        for width in (1280, 390):
            check(browser, args.book, width, tag)
        browser.close()
