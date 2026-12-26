#pragma once
#include <math.h>

// Field-unit black oil with three local forward derivatives. Axes are oil
// pressure, water saturation, and the current hydrocarbon primary variable.
namespace bo {
struct V {
    double x, y, z;
    __host__ __device__ double &operator[](int i) { return i == 0 ? x : (i == 1 ? y : z); }
    __host__ __device__ double operator[](int i) const { return i == 0 ? x : (i == 1 ? y : z); }
};
struct D {
    double v;
    V d;
};
enum Phase : int { Oil = 0, Both = 1, Gas = 2 };
struct State {
    double p, sw, x;
    int phase, pad;
};
static_assert(sizeof(State) == 32 && sizeof(D) == 32 && sizeof(V) == 24);
struct Props {
    D pressure[3], rho[3], b[3], mob[3], rs, rv, mass[3];
};

__device__ inline V operator+(V a, V b) { return {a.x + b.x, a.y + b.y, a.z + b.z}; }
__device__ inline V operator-(V a, V b) { return {a.x - b.x, a.y - b.y, a.z - b.z}; }
__device__ inline V operator*(V a, double b) { return {a.x * b, a.y * b, a.z * b}; }
__device__ inline V operator*(double a, V b) { return b * a; }
__device__ inline V operator/(V a, double b) { return a * (1. / b); }
__device__ inline V operator-(V a) { return a * (-1.); }
__device__ inline V &operator+=(V &a, V b) { return a = a + b; }
__device__ inline V &operator-=(V &a, V b) { return a = a - b; }

__device__ inline D c(double v) { return {v, {}}; }
__device__ inline D operator+(D a, D b) { return {a.v + b.v, a.d + b.d}; }
__device__ inline D operator-(D a, D b) { return {a.v - b.v, a.d - b.d}; }
__device__ inline D operator*(D a, D b) { return {a.v * b.v, a.d * b.v + b.d * a.v}; }
__device__ inline D operator/(D a, D b) {
    double t = 1. / b.v, y = a.v * t;
    return {y, (a.d - b.d * y) * t};
}
__device__ inline D operator+(D a, double b) { return {a.v + b, a.d}; }
__device__ inline D operator+(double a, D b) { return b + a; }
__device__ inline D operator-(D a, double b) { return {a.v - b, a.d}; }
__device__ inline D operator-(double a, D b) { return {a - b.v, -b.d}; }
__device__ inline D operator*(D a, double b) { return {a.v * b, a.d * b}; }
__device__ inline D operator*(double a, D b) { return b * a; }
__device__ inline D operator/(D a, double b) { return a * (1. / b); }
__device__ inline D operator/(double a, D b) { return c(a) / b; }
__device__ inline D operator-(D a) { return {-a.v, -a.d}; }
__device__ inline D &operator+=(D &a, D b) { return a = a + b; }
__device__ inline D &operator-=(D &a, D b) { return a = a - b; }

// Offsets and dimensions in the read-only buffer are stored as doubles.
// See src/gpu_fluid.rs for the corresponding host layout.
// Each simulation passes its own table pointer as a kernel parameter.
struct Fluid {
    const double *fluid;
    enum Slot {
        RhoO,
        RhoW,
        RhoG,
        RockP,
        RockC,
        WaterP,
        WaterB,
        WaterC,
        WaterMob,
        WaterCMu,
        Swc,
        OilWater,
        GasOil,
        DeadOil,
        DryGas,
        LiveOil,
        WetGas
    };
    __device__ inline const double *table_at(Slot s) { return fluid + int(fluid[s]); }
    __device__ inline bool live() { return *table_at(LiveOil) > 0.; }
    __device__ inline bool wet() { return *table_at(WetGas) > 0.; }
    __device__ inline double sg(State s) {
        return s.phase == Both ? s.x : (s.phase == Gas ? 1. - s.sw : 0.);
    }

    // Rows hold either a scalar argument followed by property values, or
    // (pressure, solution ratio, subtable offset) for PVTO and PVTG.
    template <int width, int key = 0>
    __device__ inline const double *bracket(const double *t, double x) {
        int lo = 0, hi = int(*t) - 1;
        const double *rows = t + 1;
        while (hi > lo + 1) {
            int i = (lo + hi) / 2;
            if (x < rows[width * i + key])
                hi = i;
            else
                lo = i;
        }
        return rows + width * lo;
    }
    struct Curve {
        const double *a, *b;
        D t;
        __device__ D operator[](int j) const { return a[j] + t * (b[j] - a[j]); }
    };
    // Clamp relative permeability and capillary curves, extrapolate PVT.
    __device__ inline Curve saturation(Slot slot, D x) {
        const double *t = table_at(slot);
        const double *first = t + 1, *last = first + (int(*t) - 1) * 4;
        if (x.v < first[0])
            return {first, first, {}};
        if (x.v > last[0])
            return {last, last, {}};
        const double *a = bracket<4>(t, x.v);
        return {a, a + 4, (x - a[0]) / (a[4] - a[0])};
    }
    struct Pvt {
        D b, mob;
    };
    __device__ inline Pvt pvt(const double *table, D x) {
        const double *a = bracket<3>(table, x.v);
        Curve curve{a, a + 3, (x - a[0]) / (a[3] - a[0])};
        return {curve[1], curve[2]};
    }
    __device__ inline D saturated(Slot s, D p) {
        const double *a = bracket<3>(table_at(s), p.v);
        return a[1] + (p - a[0]) * ((a[4] - a[1]) / (a[3] - a[0]));
    }
    __device__ inline D sat_rs(D p) {
        D rs = live() ? saturated(LiveOil, p) : c(0.);
        return rs.v < 0. ? c(0.) : rs;
    }
    __device__ inline D sat_rv(D p) { return wet() ? saturated(WetGas, p) : c(0.); }
    // Interpolate at equal overpressure on neighboring solution ratio branches.
    __device__ inline Pvt oil_pvt(D p, D rs) {
        if (!live())
            return pvt(table_at(DeadOil), p);
        const double *lo = bracket<3, 1>(table_at(LiveOil), rs.v), *hi = lo + 3;
        D t = (rs - lo[1]) / (hi[1] - lo[1]);
        D dp = p - lo[0] - t * (hi[0] - lo[0]);
        Pvt a = pvt(fluid + int(lo[2]), dp), b = pvt(fluid + int(hi[2]), dp);
        return {a.b + t * (b.b - a.b), a.mob + t * (b.mob - a.mob)};
    }
    // Interpolate on isobars at equal fractions of saturated Rv.
    __device__ inline Pvt gas_pvt(D p, D rv) {
        if (!wet())
            return pvt(table_at(DryGas), p);
        const double *lo = bracket<3>(table_at(WetGas), p.v), *hi = lo + 3;
        D t = (p - lo[0]) / (hi[0] - lo[0]);
        D f = rv / (lo[1] + t * (hi[1] - lo[1]));
        Pvt a = pvt(fluid + int(lo[2]), f * lo[1]), b = pvt(fluid + int(hi[2]), f * hi[1]);
        return {a.b + t * (b.b - a.b), a.mob + t * (b.mob - a.mob)};
    }
    __device__ inline D quadratic(D x) { return 1. + x * (1. + x * 0.5); }
    __device__ inline Pvt water_pvt(D p) {
        D dp = p - fluid[WaterP];
        return {quadratic(dp * fluid[WaterC]) * fluid[WaterB],
                quadratic(dp * fluid[WaterCMu]) * fluid[WaterMob]};
    }
    __device__ inline double water_b(double p) { return water_pvt(c(p)).b.v; }

    __device__ inline Props evaluate(State s, double limit) {
        D p{s.p, {1., 0., 0.}}, sw{s.sw, {0., 1., 0.}}, x{s.x, {0., 0., 1.}};
        D gas_sat{}, rs{}, rv{};
        if (s.phase == Oil) {
            rs = x;
        } else if (s.phase == Gas) {
            gas_sat = 1. - sw;
            rs = sat_rs(p);
            rv = x;
        } else {
            gas_sat = x;
            rs = sat_rs(p);
            if (rs.v > limit)
                rs = c(limit);
            rv = sat_rv(p);
        }
        D so = 1. - sw - gas_sat;
        Curve ow = saturation(OilWater, sw), go = saturation(GasOil, gas_sat);
        D excess = sw.v > fluid[Swc] ? sw - fluid[Swc] : c(0.);
        D hydro = excess + gas_sat;
        D krow = saturation(OilWater, hydro + fluid[Swc])[2];
        D krog = saturation(GasOil, hydro)[2];
        D kro = hydro.v < 1e-10 ? (krow + krog) * 0.5 : (krow * excess + krog * gas_sat) / hydro;
        D pw = p - ow[3], pg = p + go[3];
        Pvt o = oil_pvt(p, rs), w = water_pvt(pw), g = gas_pvt(pg, rv);
        D pv = quadratic((p - fluid[RockP]) * fluid[RockC]);
        D oil = pv * so * o.b, gas = pv * gas_sat * g.b;
        return {{p, pw, pg},
                {(fluid[RhoO] + rs * fluid[RhoG]) * o.b, w.b * fluid[RhoW],
                 g.b * (fluid[RhoG] + rv * fluid[RhoO])},
                {o.b, w.b, g.b},
                {kro * o.mob, ow[1] * w.mob, go[1] * g.mob},
                rs,
                rv,
                {oil + gas * rv, pv * sw * w.b, oil * rs + gas}};
    }

    // limit includes the current step's DRSDT allowance. As in the CPU solver,
    // the linear solve computes J dx = residual, so the correction is subtracted.
    __device__ inline State update(State s, V dx, double damping, double limit) {
        double size = fabs(dx.y);
        if (s.phase == Both)
            size = fmax(size, fmax(fabs(dx.z), fabs(dx.y + dx.z)));
        double factor = fmin(damping, size > 0. ? 0.2 / size : damping);
        factor = fmin(factor, dx.x > 0. ? 0.5 * s.p / dx.x : 1.);
        s.p -= factor * dx.x;
        s.sw = fmin(1., fmax(0., s.sw - factor * dx.y));
        s.x -= factor * dx.z;
        double max_rs = fmin(sat_rs(c(s.p)).v, limit), max_rv = sat_rv(c(s.p)).v;
        if (s.phase == Both) {
            if (s.x < 0. && live()) {
                s.phase = Oil;
                s.x = max_rs;
            } else if (wet() && s.x > 1. - s.sw) {
                s.phase = Gas;
                s.x = max_rv;
            } else {
                s.x = fmin(1. - s.sw, fmax(0., s.x));
            }
        } else if (s.phase == Oil) {
            if (s.x > max_rs + 1e-10) {
                s.phase = Both;
                s.x = 0.;
            } else {
                s.x = fmin(max_rs, fmax(0., s.x));
            }
        } else {
            if (s.x > max_rv + 1e-10) {
                s.phase = Both;
                s.x = 1. - s.sw;
            } else {
                s.x = fmin(max_rv, fmax(0., s.x));
            }
        }
        return s;
    }

    __device__ inline double mixture_density(V q, double pressure) {
        D p = c(fmax(14.7, pressure));
        double rs = q.x > 1e-15 ? fmin(sat_rs(p).v, q.z / q.x) : 0.;
        double rv = q.z > 1e-15 ? fmin(sat_rv(p).v, q.x / q.z) : 0.;
        double vol =
            ((q.x - rv * q.z) / oil_pvt(p, c(rs)).b.v + (q.z - rs * q.x) / gas_pvt(p, c(rv)).b.v) /
                (1. - rs * rv) +
            q.y / water_b(p.v);
        return (q.x * fluid[RhoO] + q.y * fluid[RhoW] + q.z * fluid[RhoG]) / vol;
    }
};
} // namespace bo
