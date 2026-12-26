"""Draw the four book figures from the same solver reports as the interactive reader."""

from reportlab.lib.colors import HexColor
from reportlab.pdfgen.canvas import Canvas

w, h = 3.5 * 72, 2.35 * 72
black = "#191919"
blue = "#2255EC"
red = "#DD180E"
pale = "#F1F1F1"


def new(root, tag, name, title):
    global p
    p = Canvas(str(root / (name + ".pdf")), pagesize=(w, h), invariant=1)
    p.setTitle(title)
    p.setAuthor("Rumbal " + tag)
    p.setLineJoin(1)


def txt(x, y, s, align="left", size=9.5, font="Times-Roman", color=black):
    p.setFont(font, size)
    p.setFillColor(HexColor(color))
    {"left": p.drawString, "center": p.drawCentredString, "right": p.drawRightString}[
        align
    ](x, y, s)


def seg(x1, y1, x2, y2, color=black, width=0.55, dash=False):
    p.setStrokeColor(HexColor(color))
    p.setLineWidth(width)
    p.setDash([4, 2.2] if dash else [])
    p.line(x1, y1, x2, y2)
    p.setDash([])


def point(x, y, color, kind="circle", r=2.2):
    p.setStrokeColor(HexColor(color))
    p.setLineWidth(1.05)
    p.setFillColor(HexColor(color if kind in ("circle", "square") else "#FFFFFF"))
    if kind in ("square", "open-square"):
        p.rect(x - r, y - r, 2 * r, 2 * r, fill=1)
    else:
        p.circle(x, y, r, fill=1)


def legend(x, title, color, dash=False, kind=None, only=False):
    y = 159
    if not only:
        seg(x, y, x + 19, y, color, 1.35, dash)
    if kind:
        point(x + 9.5, y, color, kind, 1.96)
    txt(x + 23, y - 3.3, title)


class Panel:
    def __init__(self, i, ylab, xlab, xlimits, ylimits, xticks, yticks, band=None):
        left = 37 + i * 253
        bottom = 29
        right = left + 204
        top = 144
        self.x = lambda a: (
            left + (a - xlimits[0]) / (xlimits[-1] - xlimits[0]) * (right - left)
        )
        self.y = lambda b: (
            bottom + (b - ylimits[0]) / (ylimits[-1] - ylimits[0]) * (top - bottom)
        )
        if band:
            p.setFillColor(HexColor(pale))
            p.rect(
                self.x(band[0]),
                bottom,
                self.x(band[1]) - self.x(band[0]),
                top - bottom,
                stroke=0,
                fill=1,
            )
        p.saveState()
        p.translate(left - 28, (bottom + top) / 2)
        p.rotate(90)
        if ylab == "p/Z":
            txt(-2, 0, "p/Z", "right", 10.2, "Times-Italic")
            txt(0, 0, "(MPa)", size=10.2)
        else:
            txt(0, 0, ylab, "center", 10.2)
        p.restoreState()
        txt((left + right) / 2, 3.4, xlab, "center", 10.2)
        for x in xticks:
            seg(self.x(x), bottom, self.x(x), bottom - 3)
            txt(self.x(x), bottom - 12.5, str(x), "center", 9)
        for y in yticks:
            if ylimits[0] < y:
                seg(left, self.y(y), right, self.y(y), "#E0E0E0", 0.4)
            seg(left, self.y(y), left - 3, self.y(y))
            txt(left - 6.5, self.y(y) - 3.1, str(y), "right", 9)
        seg(left, bottom, left, top)
        seg(left, bottom, right, bottom)

    def line(self, xy, color, dash=False, kind=None):
        p.setStrokeColor(HexColor(color))
        p.setLineWidth(1.4)
        p.setDash([4, 2.2] if dash else [])
        q = p.beginPath()
        for i, (x, y) in enumerate(xy):
            (q.moveTo if i == 0 else q.lineTo)(self.x(x), self.y(y))
        p.drawPath(q)
        p.setDash([])
        if kind:
            for x, y in xy:
                point(self.x(x), self.y(y), color, kind, 1.95)


def draw(root, tag, gas, hist, series):
    new(
        root,
        tag,
        "gas",
        "Gas pressure and linear regression of pressure divided by the gas compressibility factor",
    )
    a = Panel(
        0,
        "Pressure (MPa)",
        "Cumulative gas production (million Sm³)",
        (0, 70),
        (4.5, 21),
        range(0, 71, 10),
        [5, 10, 15, 20],
    )
    legend(48, "Tabulated Z", blue)
    legend(151, "Ideal gas", red, True)
    for values, color, dash in [
        (gas, blue, False),
        ([20 - i * 0.1 for i in range(141)], red, True),
    ]:
        a.line([(i / 2, value) for i, value in enumerate(values)], color, dash)
    x0 = hist["estimated_initial_gas_sm3"] / 1e6
    xend = hist["rows"][-1]["cumulative_production_sm3"] / 1e6
    y0 = hist["intercept_pa"] / 1e6
    yend = hist["rows"][-1]["fitted_p_over_z_pa"] / 1e6
    p.save()
    new(root, tag, "surveys", "Estimation of initial gas volume")
    p.translate(-252, 0)
    b = Panel(
        1,
        "p/Z",
        "Cumulative gas production (million Sm³)",
        (0, 103),
        (0, 21.5),
        range(0, 101, 20),
        range(0, 21, 5),
    )
    legend(281, "Surveys", black, kind="circle", only=True)
    legend(356, "Fit", blue)
    legend(415, "Extrapolation", red, True)
    b.line([(0, y0), (xend, yend)], blue)
    b.line([(xend, yend), (x0, 0)], red, True)
    point(b.x(x0), b.y(0), red, "open", 2.4)
    for r in hist["rows"]:
        point(
            b.x(r["cumulative_production_sm3"] / 1e6),
            b.y(r["p_over_z_pa"] / 1e6),
            black,
            "circle",
            1.98,
        )
    txt(b.x(99), b.y(7.6), "100 million Sm³", "right", 9.5)
    seg(b.x(97), b.y(6.75), b.x(100), b.y(1), width=0.5)
    p.save()
    scheduled, constant = (
        [(i + 1, state[2], state[3]) for i, state in enumerate(run)] for run in series
    )
    change = [
        (d, co - so)
        for (d, _, so), (d2, _, co) in zip(scheduled, constant, strict=True)
        if d == d2
    ]
    assert len(scheduled) == len(constant) == len(change) == 8
    new(root, tag, "schedule", "Effect of separator pressure on field oil production")
    a = Panel(
        0,
        "Field oil rate (Sm³/day)",
        "Day",
        (0.75, 8.25),
        (60, 79),
        range(1, 9),
        [60, 65, 70, 75],
        band=(3.5, 6.5),
    )
    a.line([(d, r) for d, r, _ in constant], red, True, "open-square")
    a.line([(d, r) for d, r, _ in scheduled], blue, False, "circle")
    legend(40, "Scheduled pressure", blue, kind="circle")
    legend(148, "Constant 3 MPa", red, True, kind="open-square")
    p.save()
    new(root, tag, "cumulative", "Difference in cumulative oil production")
    p.translate(-252, 0)
    b = Panel(
        1,
        "Additional oil (Sm³)",
        "Day",
        (0.75, 8.25),
        (-0.95, 34),
        range(1, 9),
        range(0, 31, 5),
        band=(3.5, 6.5),
    )
    legend(296, "Constant minus scheduled, cumulative", blue, kind="circle")
    b.line(change, blue, False, "circle")
    txt(b.x(8.15), b.y(25.75), f"{change[-1][1]:.2f} Sm³", "right", 9.5)
    p.save()
