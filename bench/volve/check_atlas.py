"""Optional offline browser checks and figure export for the generated study."""
import argparse
from pathlib import Path


def check(folder, channel=None, figures=False):
    from playwright.sync_api import sync_playwright

    with sync_playwright() as playwright:
        browser = playwright.chromium.launch(channel=channel)
        for width in (1240, 390, 320):
            page = browser.new_page(viewport={"width": width, "height": 920}, offline=True)
            errors = []
            page.on("pageerror", lambda e: errors.append(str(e)))
            page.goto((folder/"index.html").resolve().as_uri())
            assert not errors, errors
            assert page.locator("svg").count() == 9
            assert "14.00" in page.inner_text("#stats")
            assert "11.58" in page.inner_text("#stats")
            assert page.locator("#check tr").count() == 3

            def capture(name, query):
                if figures and width == 1240:
                    box = page.locator(query).bounding_box()
                    box.update(x=0, y=box["y"] + page.evaluate("window.scrollY"), width=width)
                    page.screenshot(path=folder/(name+".png"), clip=box, full_page=True)

            capture("field", "#comparison")
            capture("water", "#panel")
            capture("wells", "#hydraulic")
            capture("rates", "#rates")
            for option in ("groups", "regions", "depth"):
                if page.locator(f'#layer option[value="{option}"]').count():
                    page.select_option("#layer", option)
                if option == "depth" and page.locator("#layer").input_value() == "depth":
                    assert "183,545" in page.inner_text("#static")
                    capture("depth", "#comparison")
            page.select_option("#layer", "groups")
            for scenario, mae in (("raw", "58.39"), ("adjusted", "17.16"), ("matched", "14.00")):
                page.select_option("#scenario", scenario)
                assert mae in page.inner_text("#stats")
                for region in ("F14", "NW", "F12", "Water", "field"):
                    page.select_option("#zone", region)
                    if region != "field":
                        assert region == page.input_value("#comp")
                    assert page.evaluate("document.body.scrollWidth<=window.innerWidth"), (width, scenario, region)
                for key, stamp in (("Home", "2007-12-31"), ("End", "2016-10-01")):
                    page.locator("#date").press(key)
                    assert page.inner_text("#stamp") == stamp
                    assert stamp in page.inner_text("#detail")
                    assert page.inner_text("#rateStamp") == stamp
            page.click("#reversal")
            assert "2010-08-08" in page.inner_text("#detail")
            assert "+0.69 and -0.11" in page.inner_text("#detail")
            capture("reversal", "#panel")
            page.locator("#rateDay").press("End")
            assert page.inner_text("#stamp") == "2016-10-01"
            assert "611,176" in page.inner_text("#rateNote")
            for well, mae in (("15/9-F-14", "14.58"), ("15/9-F-12", "7.95")):
                page.select_option("#producer", well)
                assert mae in page.inner_text("#wellStats")
                if well == "15/9-F-14":
                    capture("f14", "#hydraulic")
                end = page.inner_text("#testDay")
                page.locator("#stepDay").press("Home")
                assert end > page.inner_text("#testDay")
            assert not errors, errors
            print(width, "px, offline controls passed")
            page.close()
        browser.close()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("--channel", help="For example, chrome for installed Chrome")
    parser.add_argument("--figures", action="store_true")
    args = parser.parse_args()
    check(args.folder, args.channel, args.figures)
