#pragma once
// Included in namespace bo. The metric cell law shares the FIELD pressure
// interpolators and D arithmetic. See src/corner/properties/pack.rs for
// per-cell coefficient planes and the regional table layout.

struct MetricKnots {
    double a, b, c;
};
struct MetricEnds {
    double swl, swcr, sowcr, sgcr, sogcr;
    __device__ MetricKnots water() const { return {swcr, 1. - sowcr, 1.}; }
    __device__ MetricKnots oil_water() const { return {swl, swcr, 1. - sowcr}; }
    __device__ MetricKnots gas() const { return {sgcr, 1. - swl - sogcr, 1. - swl}; }
    __device__ MetricKnots oil_gas() const { return {0., sgcr, 1. - swl - sogcr}; }
};
__device__ inline MetricEnds metric_ends(const double *p, int n) {
    return {p[0], p[n], p[2 * n], p[3 * n], p[4 * n]};
}
__device__ inline D metric_map(D x, MetricKnots from, MetricKnots to) {
    if (x.v <= from.a)
        return c(to.a);
    if (x.v >= from.c)
        return c(to.c);
    if (x.v >= from.b)
        return to.b + (x - from.b) * ((to.c - to.b) / (from.c - from.b));
    return to.a + (x - from.a) * ((to.b - to.a) / (from.b - from.a));
}

// Evaluate each PVTO branch at the same absolute pressure for METRIC data.
__device__ inline Fluid::Pvt metric_undersaturated(Fluid f, D p, D rs) {
    const double *a = f.bracket<3, 1>(f.table_at(Fluid::LiveOil), rs.v), *b = a + 3;
    D t = (rs - a[1]) / (b[1] - a[1]);
    auto lo = f.pvt(f.fluid + int(a[2]), p - a[0]);
    auto hi = f.pvt(f.fluid + int(b[2]), p - b[0]);
    return {lo.b + t * (hi.b - lo.b), lo.mob + t * (hi.mob - lo.mob)};
}

__device__ inline D metric_limit(D value, D so, double maximum, double exponent) {
    if (exponent <= 0. || maximum <= 0.01 || so.v >= maximum)
        return value;
    double oil = fmax(so.v, 0.001);
    double scale = pow(oil / maximum, exponent);
    if (scale <= 0.001)
        return value * 0.001;
    if (so.v <= 0.001)
        return value * scale;
    return value * D{scale, so.d * (exponent * scale / oil)};
}

// Smooth the weighted oil relative permeability at connate water with no gas.
__device__ inline D metric_oil_kr(D excess, D sg, D krow, D krog) {
    D moving = excess + sg;
    D avg = (krog + krow) * 0.5;
    if (moving.v <= 5e-6)
        return avg;
    D mix = (excess * krow + sg * krog) / moving;
    if (moving.v >= 1e-5)
        return mix;
    return avg + (moving - 5e-6) * 2e5 * (mix - avg);
}

__device__ inline Props metric_eval(const double *tables, const double *history, State s, int i) {
    const int n = int(tables[0]);
    const double *cell = tables + 3 + i;
    const double *h = history + i;
    Fluid f{tables + int(cell[0])};
    Fluid drain{tables + int(cell[n])};
    int imb = int(cell[2 * n]);
    double max_oil = h[0], max_gas = h[n];

    D p{s.p, {1., 0., 0.}}, sw{s.sw, {0., 1., 0.}}, x{s.x, {0., 0., 1.}};
    D sg = s.phase == Gas ? 1. - sw : (s.phase == Oil ? c(0.) : x);
    D so = 1. - sw - sg;
    D sat_rs = f.sat_rs(p);
    D rs = s.phase == Oil ? x : metric_limit(sat_rs, so, max_oil, tables[2]);
    D rv = s.phase == Gas ? x : metric_limit(f.sat_rv(p), so, max_oil, tables[1]);
    auto o = s.phase != Oil && rs.v >= sat_rs.v * (1. - 1e-10) ? f.oil_pvt(p, sat_rs)
                                                               : metric_undersaturated(f, p, rs);
    auto g = f.gas_pvt(p, rv);

    // Original saturation table endpoints are contiguous in each curve header.
    // Scaled drainage and imbibition endpoints use separate per-cell planes.
    auto a = metric_ends(cell + 4 * n, n);
    auto b = metric_ends(drain.fluid, 1);
    D pc_sw = b.swl + (sw - a.swl) * ((1. - b.swl) / (1. - a.swl));
    D pw = p - drain.saturation(Fluid::OilWater, pc_sw)[3] * cell[3 * n];
    auto w = f.water_pvt(pw);
    D krw = drain.saturation(Fluid::OilWater, metric_map(sw, a.water(), b.water()))[1];
    D excess = sw.v > a.swl ? sw - a.swl : c(0.);
    D moving = excess + sg;
    D fluid = moving + a.swl;
    D krog = drain.saturation(Fluid::GasOil, metric_map(moving, a.oil_gas(), b.oil_gas()))[2];

    // Each nonwetting phase can independently be on its Carlson scanning curve.
    Fluid wet{tables + imb};
    D krg, krow;
    if (imb && sg.v < max_gas) {
        auto x0 = metric_ends(cell + 9 * n, n), x1 = metric_ends(wet.fluid, 1);
        krg = wet.saturation(Fluid::GasOil, metric_map(sg + h[3 * n], x0.gas(), x1.gas()))[1];
    } else {
        krg = drain.saturation(Fluid::GasOil, metric_map(sg, a.gas(), b.gas()))[1];
    }
    if (imb && fluid.v > 1. - max_oil) {
        auto x0 = metric_ends(cell + 9 * n, n), x1 = metric_ends(wet.fluid, 1);
        krow = wet.saturation(Fluid::OilWater,
                              metric_map(fluid + h[2 * n], x0.oil_water(), x1.oil_water()))[2];
    } else {
        krow =
            drain.saturation(Fluid::OilWater, metric_map(fluid, a.oil_water(), b.oil_water()))[2];
    }
    D kro = metric_oil_kr(excess, sg, krow, krog);
    const double *r = f.fluid;
    D pv = f.quadratic((p - r[Fluid::RockP]) * r[Fluid::RockC]);
    D oil = pv * so * o.b, gas = pv * sg * g.b;
    return {{p, pw, p},
            {o.b * (r[Fluid::RhoO] + rs * r[Fluid::RhoG]), w.b * r[Fluid::RhoW],
             g.b * (r[Fluid::RhoG] + rv * r[Fluid::RhoO])},
            {o.b, w.b, g.b},
            {kro * o.mob, krw * w.mob, krg * g.mob},
            rs,
            rv,
            {oil + gas * rv, pv * sw * w.b, gas + oil * rs}};
}
