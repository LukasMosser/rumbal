"""Build the two editions, replay the LaTeX ZIP, and verify checked-in downloads."""

import argparse
import hashlib
import json
import re
import shutil
import subprocess
import tempfile
import tomllib
import zipfile
from pathlib import Path

import figures
import render

BOOK = Path(__file__).resolve().parent
ROOT = BOOK.parent
OUT = ROOT / "target/book"
DOWNLOADS = ("book.pdf", "index.html", "source.zip")
PLOTS = tuple(f"figures/{name}.pdf" for name, *_ in render.specs)
ASSETS = (
    "art/cover.pdf",
    "art/cover.svg",
    "fonts/OFL.txt",
    "fonts/LICENCE.txt",
    "fonts/LinLibertine_R.otf",
    "fonts/LinLibertine_RI.otf",
    "fonts/LinLibertine_RB.otf",
    "fonts/LinBiolinum_R.otf",
    "fonts/LinBiolinum_RI.otf",
)


def model_data(tag):
    def load(name):
        return json.loads((ROOT / f"examples/{name}.json").read_bytes())

    def solve(case):
        report = json.loads(
            subprocess.check_output(
                [ROOT / "target/release/rumbal", "run", "-"],
                input=json.dumps(case).encode(),
            )
        )
        if "v" + report["engine_version"] != tag:
            raise ValueError("Rebuild the release binary for " + tag)
        return report

    def production(case):
        return [
            [
                s["gathering"]["separator"]["pressure_pa"] / 1e6,
                s["bhp_pa"]["P1"] / 1e6,
                sum(w["oil"] for w in s["rates_sm3_s"].values()) * 86400,
                s["exported_sm3"]["oil"],
            ]
            for s in solve(case)["states"]
        ]

    prod = load("production")
    fixed = dict(
        prod, schedule=[dict(k, separator_pressure_pa=3e6) for k in prod["schedule"]]
    )
    series = [production(prod), production(fixed)]
    gas_case = dict(
        load("gas"), cumulative_production_sm3=[i * 5e5 for i in range(141)]
    )
    gas = [round(r["pressure_pa"] / 1e6, 7) for r in solve(gas_case)["rows"]]
    study = solve(load("optimize"))
    table = []
    for i, c in enumerate(study["candidates"]):
        press = {"low": 3, "normal": 5, "high": 7}[c["choices"]["pressure"]]
        status = "Selected" if i == study["best_index"] else c["status"].capitalize()
        table.append(
            [
                str(press),
                c["choices"]["support"].capitalize(),
                f"{c['expected_npv']:,.2f}",
                f"{c['worst_npv']:,.2f}",
                status,
            ]
        )
    if len(table) != 6 or table[2] != [
        "5",
        "Produce",
        "87,636.02",
        "82,145.63",
        "Selected",
    ]:
        raise ValueError("Optimization example no longer agrees with Chapter 9")
    return table, series, gas, solve(load("gas_history"))


def compile_tex(folder, engine):
    if engine == "tectonic":
        cmd = ["tectonic", "--keep-logs", "--keep-intermediates", "book.tex"]
        passes = 1
    else:
        cmd = [
            "xelatex",
            "-no-shell-escape",
            "-halt-on-error",
            "-interaction=nonstopmode",
            "book.tex",
        ]
        passes = 3
    for _ in range(passes):
        result = subprocess.run(
            cmd,
            check=False,
            cwd=folder,
            text=True,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
        )
        if result.returncode:
            print(result.stdout[-4000:])
            result.check_returncode()
    log = (folder / "book.log").read_text(errors="replace")
    errors = [
        line
        for line in log.splitlines()
        if re.search(
            r"Overfull \\[hv]box|Missing character:|undefined references|multiply defined|Rerun to get cross-references right",
            line,
        )
    ]
    if errors:
        raise ValueError("\n".join(errors[:10]))
    return (folder / "book.aux").read_text()


def check_pdf(path, tag):
    info = subprocess.check_output(["pdfinfo", path], text=True)
    pages = int(re.search(r"Pages:\s+(\d+)", info)[1])
    size = re.search(r"Page size:\s+([\d.]+) x ([\d.]+)", info)
    if not 80 <= pages <= 110 or tuple(round(float(n), 1) for n in size.groups()) != (
        226.8,
        425.2,
    ):
        raise ValueError(f"Unexpected page count or dimensions in {path.name}")
    text = subprocess.check_output(["pdftotext", "-layout", path, "-"], text=True)
    _, _, equations = render.parse(tag)
    compact = re.sub(r"\s+", "", text)
    required = [
        tag,
        "The Little Book",
        "Multiphase Flow",
        "620.979191",
        "23.85",
        "29.481",
        "12.857",
        "87,636.02",
        "82,145.63",
        "32.1",
        "qualification",
    ]
    required += [f"({number})" for number in equations.values()]
    required += [f"Figure {number}." for _, number, *_ in render.specs]
    required += [f"Chapter {n}" for n in range(1, 13)]
    missing = [entry for entry in required if entry.replace(" ", "") not in compact]
    if missing or "??" in text:
        raise ValueError(
            f"Missing PDF data or unresolved references in {path.name}: {missing}"
        )
    print(f"{path.name}: {pages} pocket pages, 12 chapters, 55 equations, four figures")
    return text


def source_zip(work, tag):
    (work / "README.txt").write_text(
        (BOOK / "templates/source.txt").read_text().replace("@TAG@", tag)
    )
    members = ("book.tex", "README.txt", *ASSETS, *PLOTS)
    with zipfile.ZipFile(work / "source.zip", "w") as archive:
        for name in members:
            entry = zipfile.ZipInfo(name)
            entry.external_attr = 0o100644 << 16
            archive.writestr(
                entry, (work / name).read_bytes(), compress_type=zipfile.ZIP_DEFLATED
            )
    extracted = work / "extracted"
    with zipfile.ZipFile(work / "source.zip") as archive:
        if sorted(archive.namelist()) != sorted(members) or archive.testzip():
            raise ValueError("Incomplete or corrupt source archive")
        archive.extractall(extracted)
    return extracted


def snapshot(folder):
    # Capture all render inputs and all published bytes. TeX and Poppler vary
    # between operating systems, so also compare regenerated content below.
    inputs = [
        BOOK / n
        for n in (
            "manuscript.md",
            "figures.py",
            "render.py",
            "build.py",
            "requirements.txt",
            *ASSETS,
        )
    ]
    inputs.extend(
        sorted(
            f
            for f in (BOOK / "templates").iterdir()
            if f.is_file() and not f.name.startswith(".")
        )
    )
    result = {
        str(path.relative_to(BOOK)): hashlib.sha256(path.read_bytes()).hexdigest()
        for path in inputs
    }
    for name in (*DOWNLOADS, "book.tex", *PLOTS):
        result[name] = hashlib.sha256((folder / name).read_bytes()).hexdigest()
    return json.dumps(result, indent=2, sort_keys=True) + "\n"


def check_snapshot(work, tag):
    if (BOOK / "manifest.json").read_text() != snapshot(BOOK):
        raise ValueError(
            "Book inputs or snapshots changed. Regenerate with book/build.py --update"
        )
    if (work / "book.tex").read_bytes() != (BOOK / "book.tex").read_bytes():
        raise ValueError("Generated LaTeX differs from the checked-in manuscript")
    check_pdf(BOOK / "book.pdf", tag)
    with zipfile.ZipFile(BOOK / "source.zip") as archive:
        for name in ("book.tex", *ASSETS, *PLOTS):
            if archive.read(name) != (BOOK / name).read_bytes():
                raise ValueError(f"Stale source archive member {name}")


def build(update, engine):
    tag = "v" + tomllib.loads((ROOT / "Cargo.toml").read_text())["package"]["version"]
    table, series, gas, history = model_data(tag)
    OUT.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=OUT) as tmp:
        work = Path(tmp)
        for name in ASSETS:
            (work / name).parent.mkdir(exist_ok=True)
            shutil.copyfile(BOOK / name, work / name)
        (work / "figures").mkdir()
        figures.draw(work / "figures", tag, gas, history, series)
        for name in PLOTS:
            subprocess.run(
                [
                    "pdftoppm",
                    "-png",
                    "-singlefile",
                    "-scale-to",
                    "1008",
                    name,
                    name[:-4],
                ],
                cwd=work,
                check=True,
            )
        render.latex(work, tag, table)
        compile_tex(work, engine)
        original = check_pdf(work / "book.pdf", tag)
        render.reader(work, tag, table, series, gas)
        extracted = source_zip(work, tag)
        compile_tex(extracted, engine)
        if check_pdf(extracted / "book.pdf", tag) != original:
            raise ValueError(
                "Extracted LaTeX source did not reproduce PDF text and pagination"
            )
        if update:
            for name in (*DOWNLOADS, "book.tex", *PLOTS):
                shutil.copyfile(work / name, BOOK / name)
            (BOOK / "manifest.json").write_text(snapshot(BOOK))
        else:
            check_snapshot(work, tag)
        for name in DOWNLOADS:
            shutil.copyfile(work / name, OUT / name)
    print(
        f"Built the {tag} book, reader and recompiled LaTeX archive in {OUT.relative_to(ROOT)}"
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_mutually_exclusive_group(required=True)
    modes.add_argument(
        "--check",
        action="store_true",
        help="Verify the repository snapshots and rebuild in target/book",
    )
    modes.add_argument(
        "--update",
        action="store_true",
        help="Refresh tracked artifacts after a manuscript or version change",
    )
    parser.add_argument("--engine", choices=("xelatex", "tectonic"), default="xelatex")
    args = parser.parse_args()
    build(args.update, args.engine)
