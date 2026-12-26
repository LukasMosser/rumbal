# The Little Book of Multiphase Flow

[Read the PDF](book.pdf) · [Download the offline reader](index.html) · [Get the LaTeX project](source.zip)

The book connects reservoir material balance to production through wells and a surface network. Section 7.2 compares two separator pressure schedules starting from the same reservoir state. In the downloaded HTML, move the slider below Figure 7.1 to compare pressures and oil production on any of the eight days. Figure 3.1 lets you vary cumulative gas withdrawal. Save the raw HTML file and open it locally. The figures, MathML, fonts and both experiments work offline.

Each [release](https://github.com/LukasMosser/rumbal/releases) from v1.0.0-rc.3 includes the three downloads, both separately and under `book/` inside each platform archive. The archived GPU and SPE9 comparisons have the scope described in Chapter 7. The book does not confer production qualification.

## Edit the book

Edit [manuscript.md](manuscript.md) for both editions. Each display equation has a label immediately before it. Use `@label` in references. The builder numbers equations within each chapter. For changes to the outline or figures, also update the contents and layout in [render.py](render.py) and the corresponding tests. The templates in `templates/` supply the front matter, web controls and styling.

For a standalone typesetting project, extract `source.zip` and run `xelatex -no-shell-escape book.tex` twice from that directory, or run `tectonic book.tex`. The same [book.tex](book.tex) is checked in with its fonts and graphics. Direct changes to those generated files are replaced on the next build.

## Rebuild and test

Use Python 3.12, Rust, Chrome, XeLaTeX with Latin Modern, and Poppler. On Ubuntu install `texlive-xetex texlive-fonts-recommended fonts-lmodern poppler-utils`. Run these commands from the repository root in a Python virtual environment.

```sh
python -m pip install --only-binary=:all: -r book/requirements.txt
cargo build --release --locked --bin rumbal
python book/build.py --update
python book/build.py --check
python .github/scripts/check_book.py target/book/index.html
```

Use `--engine tectonic` with either build command to use Tectonic. The build takes the version from Cargo, reruns the gas, gas history, production and optimization examples, renders the plots and compiles the PDF. It extracts the newly built ZIP into a separate directory and recompiles it, comparing text and pagination with the first build. Changes to the manuscript, version, fonts or build inputs require `--update`. Commit the updated snapshots and `manifest.json` together.

The [book workflow](../.github/workflows/book.yml) runs on verification and release. It checks the repository snapshot hashes, compares generated LaTeX, inspects the PDF for missing equations and layout failures, and exercises both checked-in and rebuilt readers on desktop and phone screens. The release packages use the newly tested artifacts. PDF bytes can vary between TeX installations. Verify release downloads against their own `SHA256SUMS`.

The page design draws on François Fleuret’s [The Little Book of Deep Learning](https://fleuret.org/francois/lbdl.html). The Rumbal cover depicts the communicating tanks from `examples/production.json`. Linux Libertine and Linux Biolinum by Philipp H. Poll are distributed under the [SIL Open Font License](fonts/OFL.txt).
