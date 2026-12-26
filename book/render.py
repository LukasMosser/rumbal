"""Typeset a shared manuscript for print and for the offline MathML reader."""

import base64
import json
import re
import subprocess
from pathlib import Path

import pypandoc

SOURCE = Path(__file__).resolve().parent
TEMPLATES = SOURCE / "templates"
PANDOC = Path(pypandoc.__file__).parent / "files" / "pandoc"


def pandoc(s, mode, extra):
    return subprocess.check_output(
        [
            PANDOC,
            "-f",
            "markdown+tex_math_dollars",
            "-t",
            mode,
            "--wrap=none",
            "--fail-if-warnings",
            *extra,
        ],
        input=s.encode(),
    ).decode()


pnames = ["The Reservoir", "Wells and Networks", "Inference and Prediction"]
partstarts = [1, 5, 8, 13]
chshort = [
    "Introduction",
    "Problem Definition",
    "Material Balance",
    "Flow in Porous Media",
    "Production and Injection Wells",
    "The Production Network",
    "Coupled Simulations",
    "Estimation of Reservoir Properties",
    "Optimization of Production",
    "Discussion",
    "Conclusions",
    "Numerical Examples",
]
subs = [
    [],
    ["The forward problem", "Component balances"],
    [
        "Gas production",
        "Initial gas volume",
        "Oil, water and gas",
        "Rock and fluid properties",
        "Oil material balance",
    ],
    [
        "Communication between cells",
        "Aquifer models",
        "Numerical solution",
        "Pressure build-up",
    ],
    ["A single layer", "Several layers"],
    [
        "Single liquid flow",
        "Liquid networks",
        "Multiphase flow",
        "Pressure distribution",
        "Heat transfer",
        "Mixing and separation",
        "Parallel flow-lines",
    ],
    [
        "Bottom-hole pressures",
        "Separator pressure",
        "Distribution amongst layers",
        "Comparison with OPM Flow",
    ],
    ["The inverse problem", "Minimization", "Gas pressure prediction"],
    ["Liquid production limit"],
    [],
    [],
    [],
]
# Short labels are confined to the contents.
specs = [
    (
        "gas",
        "3.1",
        "Pressure and production",
        "Pressure as a function of cumulative production from a closed reservoir for an ideal gas and for a gas with a tabulated compressibility factor.",
    ),
    (
        "surveys",
        "3.2",
        "Initial volume of gas",
        "Estimation of the initial gas volume from four pressure surveys in a separate experiment. The dashed line indicates the extrapolation to zero pressure.",
    ),
    (
        "schedule",
        "7.1",
        "Rate of oil production",
        "Oil production at the end of each time step for a constant pressure of 3 MPa and for a pressure increased to 5 MPa during the shaded interval.",
    ),
    (
        "cumulative",
        "7.2",
        "Cumulative production",
        "Difference in cumulative oil production obtained by subtracting the second simulation from the first.",
    ),
]
terms = [
    "bottom-hole pressures",
    "forward modeling operator",
    "black-oil description",
    "formation volume factor",
    "material balance",
    "Darcy's law",
    "relative permeability",
    "transmissibility",
    "capillary pressure",
    "connection factor",
    "skin factor",
    "Darcy friction factor",
    "Colebrook equation",
    "superficial velocity",
    "drift-flux model",
    "drift velocity",
    "mass flow rate",
    "critical pressure ratio",
    "Jacobian",
    "likelihood",
    "objective function",
    "standard error",
    "net present value",
]
chdisplay = {
    3: r"Material Balance\\of a Reservoir",
    4: r"Flow of Fluids in\\Porous Media",
    5: r"Flow into Production\\and Injection Wells",
    6: r"Modeling of the\\Production Network",
    7: r"Coupled Reservoir\\and Network\\Simulations",
    8: r"\fontsize{22.2}{26}\selectfont Estimation of\\Reservoir Properties\\from Production Data",
    9: r"Optimization of\\Production",
    12: r"Reproduction of the\\Numerical Examples",
}


def key(n, m=0):
    return "sep" if (n, m) == (7, 2) else (f"c{n}s{m}" if m else f"c{n}")


heads = ["MPa", "Period 2", "Expected", "Minimum", "Status"]
tcaption = "Net present values in synthetic monetary units for six operating schedules. The pressure in the first column is imposed during periods one and three."


def parse(tag):
    raw = (SOURCE / "manuscript.md").read_text().replace("{{tag}}", tag)
    keys = re.findall(r"^<!-- equation (\w+) -->\n\$\$", raw, re.MULTILINE)
    if len(set(keys)) != 55 or len(keys) != 55 or raw.count("$$") != 110:
        raise ValueError("Expected 55 uniquely labeled display equations")
    raw = re.sub(r"<!-- equation \w+ -->\n", "", raw)
    raw = re.sub(r"@(\w+)", lambda m: "(" + str(keys.index(m[1]) + 1) + ")", raw)
    raw = re.sub(
        r"<!-- figure (\w+) -->", lambda m: "PLOT" + m[1].upper(), raw
    ).replace("<!-- ECONOMICS -->", "RUMBALTABLE")
    abstract = raw.split("## Abstract\n\n", 1)[1].split("\n\n", 1)[0]
    rest = raw[raw.index("## Introduction") :]
    parts = re.split(r"^## (.+)\n", rest, flags=re.MULTILINE)
    assert len(parts) == 25
    chapters = []
    idx = {}
    for n in range(1, 13):
        name, content = parts[2 * n - 1 : 2 * n + 1]
        ind = len(idx)
        for j in range(content.count("$$") // 2):
            idx[ind + j + 1] = f"{n}.{j + 1}"
        chunks = re.split(r"^### (.+)\n", content.strip(), flags=re.MULTILINE)
        assert len(chunks) == 1 + 2 * len(subs[n - 1])
        chapters.append(
            (
                name,
                [(None, chunks[0].strip())]
                + [
                    (chunks[i], chunks[i + 1].strip()) for i in range(1, len(chunks), 2)
                ],
            )
        )
    assert len(idx) == 55
    return abstract, chapters, idx


def latex(d, tag, table):
    abstract, chapters, idx = parse(tag)

    def contents():
        t = r"""{\setlength{\parskip}{0pt}
 \frontline{figures}{List of figures}
 \frontline{abstract}{Abstract}
 """
        for a, roman in enumerate(["I", "II", "III"]):
            if a:
                t += "\\clearpage\n"
            t += r"\partline{p" + roman + "}{" + roman + "}{" + pnames[a] + "}\n"
            for n in range(partstarts[a], partstarts[a + 1]):
                t += (
                    r"\chapline{"
                    + key(n)
                    + "}{"
                    + str(n)
                    + "}{"
                    + chshort[n - 1]
                    + "}\n"
                )
                for m, name in enumerate(subs[n - 1], 1):
                    t += (
                        r"\secline{"
                        + key(n, m)
                        + "}{"
                        + str(n)
                        + "."
                        + str(m)
                        + "}{"
                        + name
                        + "}\n"
                    )
        t += r"""
 \vspace{23pt}
 \phantomsection\label{figures}\pdfbookmark[0]{List of figures}{illustrations}
 {\fontsize{19}{22}\selectfont\itshape List of figures\par}\vspace{7pt}
 """
        for k, x, short, cap in specs:
            t += r"\secline{fig" + k + "}{" + x + "}{" + short + "}\n"
        t += (
            r"""\vspace{10pt}
 {\fontsize{19}{22}\selectfont\itshape List of tables\par}\vspace{7pt}
 \secline{tabval}{9.1}{Production schedules}
 }
 \clearpage\phantomsection\label{abstract}\pdfbookmark[0]{Abstract}{abs}
 \vspace*{11pt}{\fontsize{24.88}{29}\selectfont\itshape Abstract\par}\vspace{12pt}
 \tightstart
 """
            + abstract
            + "\n"
            + r"\tightstop"
            + "\n\n"
        )
        return t

    def fig(n):
        return (
            r"\plotfig{"
            + n
            + "}{fig"
            + n
            + "}{"
            + next(v[-1] for v in specs if v[0] == n)
            + "}"
        )

    def tabletex():
        return (
            r"""\begin{table}[!htbp]\centering\refstepcounter{table}\label{tabval}
 \setlength{\tabcolsep}{2.65pt}
 \renewcommand{\arraystretch}{1.22}
 {\fontsize{9}{10.5}\selectfont\addfontfeatures{Numbers={Lining,Monospaced}}
 \begin{tabular}{@{}rlrrl@{}}\toprule
 """
            + " & ".join(heads)
            + r"\\"
            + "\n"
            + r"\midrule"
            + "\n"
            + "".join(
                " & ".join(
                    r"\textbf{" + v + "}" if r[-1] == "Selected" else v for v in r
                )
                + r"\\"
                + "\n"
                for r in table
            )
            + r"""\bottomrule
 \end{tabular}}\par
 \begin{minipage}{\linewidth}\small Table \thetable.\enspace\itshape """
            + tcaption
            + r"""\end{minipage}\end{table}"""
        )

    def eqtex(z):
        num = next(order)
        expression = z[1].strip()
        return (
            r"{\small\begin{equation}\label{equ"
            + str(num)
            + "}\n"
            + expression
            + "\n"
            + r"\end{equation}}"
        )

    def texttex(st):
        if not st:
            return ""
        s = pandoc(st, "latex", ["--no-highlight"])
        s = re.sub(r"\\\[(.*?)\\\]", eqtex, s, flags=re.DOTALL)
        s = re.sub(
            r"(Eqs?\.) \((\d+)\)",
            lambda m: m[1] + r"~\hyperref[equ" + m[2] + "]{(" + idx[int(m[2])] + ")}",
            s,
        )
        s = re.sub(
            r"Fig\. (\d\.\d)",
            lambda m: (
                r"Fig.~\hyperref[fig"
                + next(i[0] for i in specs if i[1] == m[1])
                + "]{"
                + m[1]
                + "}"
            ),
            s,
        )
        s = s.replace("Table 9.1)", r"Table~\hyperref[tabval]{9.1})")
        s = re.sub(
            r"Chapter (\d+)\.",
            lambda m: r"Chapter~\hyperref[c" + m[1] + "]{" + m[1] + "}.",
            s,
        )
        for k, _, _, _ in specs:
            s = s.replace("PLOT" + k.upper(), fig(k))
        s = s.replace("RUMBALTABLE", tabletex()).replace(
            "Rumbal " + tag, r"Rumbal \mbox{" + tag + "}"
        )
        for term in terms:
            if term in used:
                continue
            v = term.replace("'", "’")
            if v not in s:
                v = term
            if v in s and len(v) < 25:
                s = s.replace(v, r"\underline{" + v + "}", 1)
                used.add(term)
        s = s.replace(
            r"\textbf{Reservoirs.}", r"\clearpage\tightstart\textbf{Reservoirs.}"
        )
        if r"\textbf{Comparisons.}" in s:
            s += "\n" + r"\tightstop" + "\n"
        return s

    order = iter(range(1, 56))
    used = set()
    t = (TEMPLATES / "preamble.tex.in").read_text().replace("@TAG@", tag) + contents()
    for n, (title, blocks) in enumerate(chapters, 1):
        if n in partstarts:
            a = partstarts.index(n)
            x = pnames[a]
            t += (
                r"\halfpage{"
                + ["I", "II", "III"][a]
                + "}{"
                + x
                + "}{"
                + [x, r"Wells and\\Networks", r"Inference and\\Prediction"][a]
                + "}\n"
            )
        t += (
            r"\openchapter{"
            + key(n)
            + "}{"
            + title
            + "}{"
            + chdisplay.get(n, title)
            + "}\n"
        )
        for m, (h, b) in enumerate(blocks):
            compact = (n, m) in [(4, 4), (6, 5), (6, 6), (9, 1)]
            if h:
                if (n, m) in [(4, 2), (8, 2), (8, 3)]:
                    t += r"\par\vspace{13pt}" + "\n"
                elif m > 1 or blocks[0][1]:
                    t += r"\clearpage" + "\n"
                if compact:
                    t += r"\tightstart" + "\n"
                t += r"\opensection{" + key(n, m) + "}{" + h + "}{" + h + "}\n"
            t += texttex(b) + "\n"
            if compact:
                t += r"\tightstop" + "\n"
    t += r"\end{document}" + "\n"
    assert t.count(r"\begin{equation}") == 55
    (d / "book.tex").write_text(t)


def reader(d, tag, table, series, gas):
    abstract, chapters, idx = parse(tag)
    aux = (d / "book.aux").read_text()
    pages = {
        k: int(p)
        for k, n, p in re.findall(r"\\newlabel{([^}]+)}\{\{([^}]*)}\{(\d+)}", aux)
    }

    def line(k, n, t, c):
        return (
            f'<a class="{c}" href="#{k}">'
            + (f'<span class="idx">{n}</span>' if n else "")
            + f'<span class="lead">{t}</span><span class="pg">{pages[k]}</span></a>'
        )

    def figure(k):
        k, n, name, cap = next(v for v in specs if v[0] == k)
        img = base64.b64encode((d / f"figures/{k}.png").read_bytes()).decode()
        controls = ""
        ident = {
            "gas": "gas-plot",
            "schedule": "production-plot",
            "cumulative": "additional-plot",
        }.get(k)
        marker = (
            f'<svg aria-hidden="true" viewBox="0 0 252 169.2" id="{ident}"></svg>'
            if ident
            else ""
        )
        if k in ("gas", "schedule"):
            fields = (TEMPLATES / f"{k}.html").read_text()
            label = "gas-demo" if k == "gas" else "prod-demo"
            controls = f'<div class="controls" id="{label}">' + fields + "</div>"
        return f'<figure id="fig{k}"><div class="panel"><img src="data:image/png;base64,{img}" alt="{name}">{marker}</div><figcaption><span>Figure {n}.</span> <i>{cap}</i></figcaption>{controls}</figure>'

    def economics():
        rows = "".join(
            "<tr>" + "".join(f"<td>{x}</td>" for x in r) + "</tr>" for r in table
        )
        cols = "".join('<th scope="col">' + c + "</th>" for c in heads)
        return f'<figure id="tabval"><div class="econ"><table><thead><tr>{cols}</tr></thead><tbody>{rows}</tbody></table></div><figcaption><span>Table 9.1.</span> <i>{tcaption}</i></figcaption></figure>'

    order = iter(range(1, 56))
    used = set()

    def number(z):
        n = next(order)
        return f'<div class="eq" id="equ{n}"><div class="formula">{z[1]}</div><a href="#equ{n}" aria-label="Equation {idx[n]}">({idx[n]})</a></div>'

    def block(text):
        if not text:
            return ""
        s = pandoc(text, "html5", ["--mathml"])
        for term in terms:
            if term in used:
                continue
            phrase = term.replace("'", "’")
            if phrase in s:
                s = s.replace(phrase, "<u>" + phrase + "</u>", 1)
                used.add(term)
        s = re.sub(
            r'<p>(<math display="block".*?</math>)</p>', number, s, flags=re.DOTALL
        )
        s = re.sub(
            r"(Eqs?\.) \((\d+)\)",
            lambda m: m[1] + f'&nbsp;<a href="#equ{m[2]}">({idx[int(m[2])]})</a>',
            s,
        )
        for k, num, _, _ in specs:
            s = s.replace(
                "Fig. " + num, 'Fig.&nbsp;<a href="#fig' + k + '">' + num + "</a>"
            )
            s = s.replace("<p>PLOT" + k.upper() + "</p>", figure(k))
        s = s.replace("<p>RUMBALTABLE</p>", economics()).replace(
            "Table 9.1)", 'Table&nbsp;<a href="#tabval">9.1</a>)'
        )
        s = re.sub(r"Chapter (\d+)\.", r'Chapter&nbsp;<a href="#c\1">\1</a>.', s)
        return s

    def htmlfont(name, file, kind):
        enc = base64.b64encode((d / f"fonts/{file}.otf").read_bytes()).decode()
        return (
            "@font-face{font-family:"
            + name
            + ";"
            + kind
            + 'src:url("data:font/otf;base64,'
            + enc
            + '") format("opentype");font-display:swap}\n'
        )

    footer = '<footer><a href="#toc">Contents</a></footer>'
    fonts = "".join(
        htmlfont(n, "Lin" + n + "_R" + e, sty)
        for n in ["Libertine", "Biolinum"]
        for e, sty in [
            ("", ""),
            ("I", "font-style:italic;"),
            ("B", "font-weight:bold;"),
        ]
        if (n, e) != ("Biolinum", "B")
    )
    nav = '<nav id="toc" aria-label="Table of contents"><h2 class="front">Contents</h2><p>The numbers on the right refer to the pages of the phone edition.</p>'
    nav += line("figures", "", "List of figures", "large") + line(
        "abstract", "", "Abstract", "large"
    )
    booktext = ""
    for n, (title, blocks) in enumerate(chapters, 1):
        if n in partstarts:
            i = partstarts.index(n)
            rom = ["I", "II", "III"][i]
            nav += line("p" + rom, rom, pnames[i], "large")
            booktext += f'<div class="divider" id="p{rom}"><div><span>Part {rom}</span>{pnames[i]}</div></div>'
        nav += line(key(n), n, chshort[n - 1], "ch")
        booktext += f'<section class="chapter" id="{key(n)}"><h2><span>Chapter {n}</span>{title}</h2>'
        for m, (h, b) in enumerate(blocks):
            if h:
                nav += line(key(n, m), f"{n}.{m}", subs[n - 1][m - 1], "sub")
                booktext += (
                    f'<section class="section" id="{key(n, m)}"><h3><span>{n}.{m}</span>{h}</h3>'
                    + block(b)
                    + "</section>"
                )
            else:
                booktext += block(b)
        booktext += footer + "</section>\n"
    nav += '<h3 id="figures">List of figures</h3>' + "".join(
        line("fig" + k, x, y, "sub") for k, x, y, cap in specs
    )
    nav += (
        "<h3>List of tables</h3>"
        + line("tabval", "9.1", "Production schedules", "sub")
        + "</nav>"
    )
    script = (
        (TEMPLATES / "controls.js")
        .read_text()
        .replace("%%TIME%%", json.dumps(series))
        .replace("%%GAS%%", json.dumps(gas))
    )
    copyright = (
        "Linux Libertine and Linux Biolinum by Philipp H. Poll, 2003–2012.\n"
        + (d / "fonts/OFL.txt").read_text()
    )
    book = (
        (TEMPLATES / "reader.html.in")
        .read_text()
        .format(
            tag=tag,
            css=(TEMPLATES / "style.css").read_text(),
            cover=(d / "art/cover.svg").read_text(),
            copyright=copyright,
            fonts=fonts,
            nav=nav,
            abstract=abstract,
            booktext=booktext,
            script=script,
        )
    )
    if book.count('class="eq"') != 55 or any(
        x in book
        for x in [
            "RUMBALTABLE",
            "PLOTSCHEDULE",
            "PLOTGAS",
            "PLOTCUMULATIVE",
            "PLOTSURVEYS",
            "%%GAS%%",
        ]
    ):
        raise ValueError("Unresolved control or mathematical expression in HTML reader")
    (d / "index.html").write_text(book)
