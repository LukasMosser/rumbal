"""Plot measured and simulated series from a Volve joint match without refitting."""

import argparse
from datetime import date
from pathlib import Path

from .atlas import read, table

INK, SEA, ORANGE, FAINT, PAPER = "#14353f", "#007c71", "#b45324", "#49626b", "#fffef9"


def plot(folder):
    import matplotlib as mpl

    mpl.use("Agg")
    import matplotlib.dates as mdates
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D

    reports = [read(f, "summary.json") for f in [folder, folder / "oil"]]
    rows = [table(f / "series.csv") for f in [folder, folder / "oil"]]
    if reports[0]["cutoff"] != reports[1]["cutoff"]:
        raise ValueError("Inconsistent calibration windows")
    start = date(2008, 1, 1)
    stop = date.fromisoformat(rows[0][-1]["date"])
    cutoff = date.fromisoformat(reports[0]["cutoff"])
    fig, axes = plt.subplots(2, 2, figsize=(13, 8.6), dpi=120, facecolor=PAPER)
    fig.subplots_adjust(left=0.071, right=0.969, bottom=0.15, top=0.74, hspace=0.65, wspace=0.22)
    fig.text(
        0.035,
        0.946,
        "VOLVE    /    JOINT HISTORY MATCH    ·    2008–2016",
        size=10,
        weight="bold",
        color=SEA,
    )
    fig.text(0.035, 0.88, "Which rate do we prescribe?", size=29, family="serif", color=INK)
    fig.text(
        0.035,
        0.838,
        "Two independent fits use the same pressure, production and gauge observations. "
        "The shading marks the later period.",
        size=12,
        color=FAINT,
    )
    styles = [
        dict(color=INK, linewidth=1.65),
        dict(color=ORANGE, linewidth=1.45, linestyle=(0, (4, 2))),
        dict(color=SEA, linewidth=1.65),
    ]
    fig.legend(
        [Line2D([0], [0], **s) for s in styles],
        ["Reference", "Oil target", "Liquid target"],
        loc="center right",
        bbox_to_anchor=(0.97, 0.896),
        ncol=3,
        frameon=False,
        labelcolor=INK,
        borderaxespad=0.0,
        columnspacing=1.6,
        fontsize=11,
    )
    panels = [
        ("pressure_bar", "field", "Field pressure", "bar", 1.0, "ECLIPSE"),
        ("gauge_bar", "F14", "F-14 flowing pressure", "bar", 1.0, "Gauge"),
        ("water_cut", "F12", "F-12 water cut", "%", 100.0, "Workbook"),
        ("water_sm3_day", "F14", "F-14 group water rate", "Sm³/d", 1.0, "Workbook"),
    ]
    for ax, (metric, tank, title, unit, factor, source) in zip(axes.flat, panels, strict=True):
        used = [[r for r in series if r["metric"] == metric and r["tank"] == tank] for series in rows]
        if [(r["date"], r["observed"]) for r in used[0]] != [
            (r["date"], r["observed"]) for r in used[1]
        ]:
            raise ValueError("Observations differ by control")
        dates = [date.fromisoformat(r["date"]) for r in used[0]]
        x, y = [], [[], [], []]
        for i, d in enumerate(dates):
            if i and (d - dates[i - 1]).days > 25:
                x.append(d)
                for v in y:
                    v.append(float("nan"))
            x.append(d)
            y[0].append(factor * float(used[0][i]["observed"]))
            y[1].append(factor * float(used[1][i]["fitted"]))
            y[2].append(factor * float(used[0][i]["fitted"]))
        ax.set_facecolor(PAPER)
        ax.axvspan(cutoff, stop, color="#eaf1ee", lw=0, zorder=0)
        for vals, style in zip(y, styles, strict=True):
            ax.plot(x, vals, **style)
        ax.grid(axis="y", color="#c6d5d2", lw=0.65)
        ax.set_axisbelow(True)
        ax.set_title(title + " · " + unit, loc="left", fontsize=13, weight="bold", color=INK, pad=12)
        ax.set_title(source, loc="right", fontsize=10.5, color=FAINT, pad=12)
        ax.set_xlim(start, stop)
        ax.xaxis.set_major_locator(mdates.YearLocator(2))
        ax.xaxis.set_major_formatter(mdates.DateFormatter("%Y"))
        ax.tick_params(labelcolor=FAINT, labelsize=10, length=0, pad=7)
        for spine in ax.spines.values():
            spine.set_visible(False)
        unit_mae = "pp" if metric == "water_cut" else unit
        liq, oil = [r["scores"]["late"]["fitted"][metric + "." + tank]["mae"] * factor for r in reports]
        ax.text(
            0,
            -0.287,
            f"Later mean absolute error     Oil  {oil:,.1f} {unit_mae}      Liquid  {liq:,.1f} {unit_mae}",
            transform=ax.transAxes,
            fontsize=10.5,
            color=FAINT,
        )
    fig.text(
        0.035,
        0.026,
        "Oil and water remain free to vary under the combined liquid target. "
        "Daily gauge readings are averaged over each reporting interval.",
        size=10.5,
        color=FAINT,
    )
    fig.savefig(folder / "joint.png", dpi=135)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    plot(parser.parse_args().folder)
