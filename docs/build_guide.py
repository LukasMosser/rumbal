"""Render the model notes and equations as a local HTML book with Pandoc."""
from pathlib import Path
import re
import subprocess

ROOT = Path(__file__).resolve().parents[1]
OUTPUT = ROOT / "target" / "guide.html"
CHAPTERS = {
    "README": "Using Rumbal",
    "gas": "Dry gas and history fitting",
    "oil-balance": "Oil balance audit",
    "tank": "Black-oil simulation",
    "tank-pvt": "Fluid and rock tables",
    "tank-verification": "Darcy single-cell tests",
    "connected": "Communicating tanks",
    "connected-verification": "Darcy grid comparisons",
    "liquid": "Well and tubing",
    "network": "Coupled network",
    "traverse": "Multiphase well and pipe",
    "gathering": "Gathering and separation",
    "production": "Integrated production",
    "darcy-production": "Darcy CLI replay",
    "production-verification": "Integrated benchmarks",
    "native": "Native CPU and CUDA coupling",
    "native-verification": "Wells and injectors",
    "spe1-native": "SPE1 and OPM Flow",
    "spe9-native": "SPE9 on CPU, CUDA and Flow",
    "validation-data": "Laboratory and field data",
    "darcy": "Darcy benchmark",
    "verification": "Verification",
    "black-oil": "Black oil and aquifers",
    "multiphase": "Multiphase production",
    "surface": "Surface equipment and loops",
    "history": "History matching and uncertainty",
    "integration": "Integration and controls",
    "CONTRIBUTING": "Contributing",
    "automation": "Triage and Codex",
    "qualification": "Independent release review",
    "releases": "Releases",
}

STYLE = """
* {box-sizing:border-box} body {margin:0 auto;max-width:1220px;color:#172f37;
  font:17px/1.65 system-ui,sans-serif;display:grid;grid-template-columns:260px minmax(0,1fr)}
nav {position:sticky;top:0;max-height:100vh;overflow:auto;padding:44px 15px;height:fit-content}
nav a {display:block;text-decoration:none;color:#29464c;padding:6px 0;font-size:14px}
nav a:hover,a:hover {color:#b14a13} nav small,section>small {font-size:12px;font-weight:700;
  display:block;color:#007269;letter-spacing:.12em;text-transform:uppercase;margin:16px 0}
main {min-width:0;padding:0 5% 10vh} section {border-top:2px solid #d7e8e5;padding:36px 0 50px}
h1,h2,h3 {line-height:1.25;color:#132e3b;letter-spacing:-.025em} h1 {font-size:2.3em;margin:.25em 0 .6em}
h2 {margin:1.7em 0 .6em;font-size:1.5em} a {color:#006860;text-underline-offset:3px}
pre,math[display=block] {display:block;overflow-x:auto;padding:16px;border-radius:6px;background:#f1f6f6}
math[display=block] {background:#fafbf7;text-align:center;border-left:3px solid #8fafa0}
code {font-size:.88em;overflow-wrap:anywhere;color:#20504e}
table {display:block;overflow:auto;border-collapse:collapse;font-size:.88em;line-height:1.5}
td,th {padding:9px 12px;vertical-align:top;text-align:left;border-bottom:1px solid #dae3e4}
th {color:#154453;background:#eff5f5} tr:nth-child(even) {background:#fafbfb}
@media(max-width:800px) {body {display:block;font-size:16px} nav {position:static;padding:1em 5%} nav a {padding:2px}}
@media print {nav {display:none} body {display:block;font-size:11pt} section {break-before:page}
  pre {white-space:pre-wrap} h1,h2,h3 {break-after:avoid} table,math {overflow:visible}}
"""


def chapter(key):
    path = (ROOT if key.isupper() else ROOT / "docs") / f"{key}.md"

    def link(match):
        name, _, anchor = match[1].partition("#")
        if name.startswith("https://"):
            return match[0]
        target = (path.parent / name).resolve(strict=True)
        if target.suffix == ".md" and target.stem in CHAPTERS:
            href = "chapter:" + target.stem + ("-" + anchor if anchor else "")
        else:
            href = "../" + target.relative_to(ROOT).as_posix()
        return f"]({href})"

    markdown = re.sub(r"\]\(([^)]+)\)", link, path.read_text(encoding="utf-8"))
    return subprocess.run(
        ["pandoc", "-f", "markdown+gfm_auto_identifiers", "-t", "html5", "--mathml",
         "--fail-if-warnings", "--no-highlight", "--wrap=none", f"--id-prefix={key}-"],
        input=markdown, capture_output=False, stdout=subprocess.PIPE, check=True, text=True
    ).stdout.replace('href="chapter:', 'href="#')


def main():
    nav, body = "", ""
    for i, (key, name) in enumerate(CHAPTERS.items()):
        if i == 0:
            nav += "<small>Rumbal · Reference</small>"
        if key == "black-oil":
            nav += "<small>Model design</small>"
        if key == "CONTRIBUTING":
            nav += "<small>Project operations</small>"
        nav += f'<a href="#{key}">{i+1:02} &nbsp; {name}</a>'
        body += f'<section id="{key}"><small>{i+1:02} / {name}</small>{chapter(key)}</section>'
    page = (
        '<!doctype html><html lang="en"><meta charset="utf-8">'
        '<meta name="viewport" content="width=device-width,initial-scale=1">'
        '<link rel="icon" href="data:,"><title>Rumbal · Equations and verification</title>'
        f"<style>{STYLE}</style><body><nav>{nav}</nav><main>{body}</main></body></html>"
    )
    missing = set(re.findall(r'href="#([^"]+)"', page)) - set(re.findall(r'id="([^"]+)"', page))
    if missing:
        raise ValueError(f"Broken links: {sorted(missing)}")
    OUTPUT.parent.mkdir(exist_ok=True)
    OUTPUT.write_text(page, encoding="utf-8")
    print(OUTPUT)


if __name__ == "__main__":
    main()
