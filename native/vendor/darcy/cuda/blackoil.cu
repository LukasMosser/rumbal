// Three-phase fully implicit system. The public ABI mirrors src/blackoil.rs.
#include "fluid.cuh"
#include <algorithm>
#include <cooperative_groups.h>
#include <cuda_runtime.h>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

namespace bo {
namespace cg = cooperative_groups;
constexpr int width = 128;
inline int blocks(int n) { return (n + width - 1) / width; }
#define CELL int i = blockIdx.x * blockDim.x + threadIdx.x
struct Perf {
    int i, pad;
    double dz;
};
struct Control {
    int begin, end, phase, inject;
    double rate, bhp;
};
struct Well {
    double bhp;
    V q;
};
struct Sample {
    double p, sw, sg, rs, rv;
};
struct Summary {
    V sum, scale, inventory;
    double cnv, weighted, weight, pressure;
    int linear, bad, cycles;
};
struct Mesh {
    int n, nnz, colors, wells, perfs, samples, table_len;
    const int *row, *col, *diag, *rev, *color, *order, *offsets;
    const double *pv, *trans, *gravity;
    const State *state;
    const Perf *perf;
    const int *probe;
    const double *table;
};
static_assert(sizeof(Perf) == 16 && sizeof(Control) == 32 && sizeof(Well) == 32 &&
              sizeof(Summary) == 120);
struct Mat {
    V r[3];
    __device__ V &operator[](int k) { return r[k]; }
};
__device__ inline double dot(V a, V b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
__device__ inline V cross(V a, V b) {
    return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x};
}
__device__ inline V operator*(Mat a, V x) { return {dot(a[0], x), dot(a[1], x), dot(a[2], x)}; }
__device__ inline Mat operator*(Mat a, Mat b) {
    Mat m;
#pragma unroll
    for (int i = 0; i < 3; i++)
        m[i] = b[0] * a[i].x + b[1] * a[i].y + b[2] * a[i].z;
    return m;
}
__device__ inline Mat inverse(Mat m) {
    V a = cross(m[1], m[2]), b = cross(m[2], m[0]), c = cross(m[0], m[1]);
    double det = dot(m[0], a);
    Mat out;
#pragma unroll
    for (int i = 0; i < 3; i++)
        out[i] = V{a[i], b[i], c[i]} / det;
    return out;
}
struct Completion {
    D coef[3];
    D p;
    double head;
    V q, dbhp;
};
struct HostLevel {
    int n, nnz;
    const int *row, *col, *parent, *edge;
};
struct Groups {
    int *ptr, *idx;
};
struct AggLevel {
    int n, nnz;
    int *row, *col, *parent;
    Groups children, entries;
    double *a, *weight, *x, *tmp, *rhs;
};
struct Multigrid {
    int levels;
    AggLevel *graph;
    int b, nb;
    double *op, *rhs, *x;
    V *res;
};
struct System {
    Multigrid mg;
    Fluid fluid;
    int n, nw, nprobe;
    bool producer_crossflow;
    double *pv, *trans, *gravity;
    int *row, *col, *diag, *rev, *color, *order, *offsets, *probe;
    int colors;
    Perf *perf;
    Control *controls;
    Well *wells;
    Completion *comp;
    double *wi;
    State *state, *old;
    Props *props;
    V *initial;
    double *limit;
    Summary *out;
    Sample *samples;
    Mat *a, *inv;
    V *rhs, *x, *r, *p, *y, *v, *z;
    double2 *sums;
};

__global__ void properties(System a, double increase, bool first) {
    CELL;
    if (i < a.n)
        a.props[i] = a.fluid.evaluate(a.state[i], first ? INFINITY : a.limit[i] + increase);
}
__global__ void history(System a, bool retry) {
    CELL;
    if (i >= a.n)
        return;
    if (retry) {
        a.state[i] = a.old[i];
        return;
    }
    a.old[i] = a.state[i];
    Props &v = a.props[i];
    a.initial[i] = {v.mass[0].v, v.mass[1].v, v.mass[2].v};
    a.limit[i] = v.rs.v;
}
__device__ inline void hydrostatic_column(System &a, int i, Control w) {
    V q{};
    for (int j = w.end - 1; j >= w.begin; j--) {
        Completion &c = a.comp[j];
        q += c.q;
        double dz = a.perf[j].dz - (j > w.begin ? a.perf[j - 1].dz : 0.);
        // Average the two accepted pressures bounding this segment.
        double above = j > w.begin ? a.comp[j - 1].head : 0.;
        V stream{fabs(q.x), fabs(q.y), fabs(q.z)};
        double rho = fmax(stream.x, fmax(stream.y, stream.z)) > 1e-12
                         ? a.fluid.mixture_density(stream, a.wells[i].bhp + (above + c.head) * .5)
                         : a.props[a.perf[j].i].rho[w.phase].v;
        c.head = dz * rho / 144.;
    }
    double h = 0.;
    for (int j = w.begin; j < w.end; j++)
        a.comp[j].head = (h += a.comp[j].head);
}

__global__ void heads(System a, bool predict = false) {
    CELL;
    if (i >= a.nw)
        return;
    Control w = a.controls[i];
    if (predict && ((!w.inject && !a.producer_crossflow) || w.rate == 0.))
        return;
    hydrostatic_column(a, i, w);
}

// Evaluate each row independently. Gravity changes sign in the reverse row.
// The upwind composition contributes to both the phase and transported mass.
__global__ void assemble(System a, double dt, const double *threshold = nullptr) {
    CELL;
    if (i >= a.n)
        return;
    const Props &u = a.props[i];
    Mat diag{};
    V res{};
    double scale = a.pv[i] / dt;
#pragma unroll
    for (int k = 0; k < 3; k++) {
        res[k] = (u.mass[k].v - a.initial[i][k]) * scale;
        diag[k] = u.mass[k].d * scale;
    }
    for (int e = a.row[i]; e < a.row[i + 1]; e++) {
        double t = a.trans[e], g = a.gravity[e];
        Mat right{};
        if (t > 0.) {
            const Props &z = a.props[a.col[e]];
#pragma unroll
            for (int k = 0; k < 3; k++) {
                D l = u.pressure[k] - u.rho[k] * g;
                D r = z.pressure[k] + z.rho[k] * g;
                double dp = l.v - r.v;
                if (threshold && threshold[e] > 0.) {
                    if (fabs(dp) <= threshold[e])
                        continue;
                    dp -= copysign(threshold[e], dp);
                }
                // Match the reverse row even when both phase potentials coincide.
                const bool tied = threshold ? fabs(dp) <= 1e-10 : dp == 0.;
                bool up = tied ? i < a.col[e] : dp > 0.;
                const Props &src = up ? u : z;
                D m = src.mob[k] * t;
                double flux = m.v * dp;
                V dl = l.d * m.v, dr = -r.d * m.v;
                if (up)
                    dl += m.d * dp;
                else
                    dr += m.d * dp;
                res[k] += flux;
                diag[k] += dl;
                right[k] += dr;
                if (k != 1) {
                    int j = 2 - k;
                    D ratio = k == 0 ? src.rs : src.rv;
                    res[j] += flux * ratio.v;
                    diag[j] += dl * ratio.v;
                    right[j] += dr * ratio.v;
                    if (up)
                        diag[j] += ratio.d * flux;
                    else
                        right[j] += ratio.d * flux;
                }
            }
        }
        a.a[e] = right;
    }
    a.a[a.diag[i]] = diag;
    a.rhs[i] = res;
}
__device__ void accumulate(V &a, V x) {
    atomicAdd(&a.x, x.x);
    atomicAdd(&a.y, x.y);
    atomicAdd(&a.z, x.z);
}

#include "crossflow.cuh"

// Eliminate BHP analytically, including the derivative of the rate constraint.
// Atomic scatter allows separate wells to share a cell.
template <bool predict = false> __global__ void well_system(System a) {
    CELL;
    if (i >= a.nw)
        return;
    Control w = a.controls[i];
    if (predict && ((!w.inject && !a.producer_crossflow) || w.rate == 0.))
        return;
    int k = w.phase;
    if (predict && !w.inject) {
        // Cold producer: provisional target-phase column at cell pressures.
        double b = isfinite(w.rate) ? .99 * a.props[a.perf[w.begin].i].pressure[0].v : w.bhp;
        a.wells[i].bhp = b;
        for (int j = w.begin; j < w.end; ++j) {
            a.comp[j].head = a.props[a.perf[j].i].pressure[0].v - b;
            a.comp[j].q = {};
            a.comp[j].q[k] = 1.;
        }
        hydrostatic_column(a, i, w);
    }
    double sign = w.inject ? -1. : 1.;
    Well out{w.bhp, {}};
    if (w.rate == 0.) {
        double weighted = 0., total = 0.;
        for (int j = w.begin; j < w.end; j++) {
            const Props &v = a.props[a.perf[j].i];
            double coeff = a.wi[j] * v.mob[k].v;
            total += coeff;
            weighted += coeff * (v.pressure[0].v - a.comp[j].head);
            a.comp[j].q = {};
        }
        if (total > 0.)
            out.bhp = weighted / total;
        a.wells[i] = out;
        return;
    }
    for (int j = w.begin; j < w.end; j++) {
        Completion &p = a.comp[j];
        const Props &v = a.props[a.perf[j].i];
        p.p = v.pressure[0] - p.head;
        p.q = {};
        if (w.inject) {
            D m = v.mob[0] / v.b[0] + v.mob[1] / v.b[1] + v.mob[2] / v.b[2];
            for (int l = 0; l < 3; l++)
                p.coef[l] = c(0.);
            p.coef[k] = m * v.b[k] * a.wi[j];
        } else {
            p.coef[0] = (v.mob[0] + v.rv * v.mob[2]) * a.wi[j];
            p.coef[1] = v.mob[1] * a.wi[j];
            p.coef[2] = (v.mob[2] + v.rs * v.mob[0]) * a.wi[j];
        }
    }
    double total = 0.;
    bool controlled = false;
    if (isfinite(w.rate)) {
        for (int iter = 0; iter <= w.end - w.begin; iter++) {
            total = 0.;
            double weighted = 0.;
            for (int j = w.begin; j < w.end; j++) {
                const Completion &p = a.comp[j];
                if (sign * (p.p.v - out.bhp) > 0.) {
                    total += p.coef[k].v;
                    weighted += p.coef[k].v * p.p.v;
                }
            }
            if (total <= 0.)
                break;
            double bhp = (weighted - sign * w.rate) / total;
            if (sign * (bhp - w.bhp) <= 0.)
                break;
            controlled = true;
            if (fabs(bhp - out.bhp) < 1e-10)
                break;
            out.bhp = bhp;
        }
    }
    if (a.producer_crossflow && !w.inject) {
        for (int j = w.begin; j < w.end; ++j) {
            if (a.comp[j].p.v < out.bhp) {
                if (!mixed_producer<predict>(a, w, out))
                    atomicExch(&a.out->bad, 3);
                a.wells[i] = out;
                return;
            }
        }
    }
    if constexpr (predict) {
        // Provisional column only. No matrix or ledger contribution.
        for (int j = w.begin; j < w.end; j++) {
            Completion &p = a.comp[j];
            double dp = fmax(sign * (p.p.v - out.bhp), 0.);
            for (int l = 0; l < 3; ++l)
                p.q[l] = p.coef[l].v * dp;
        }
        a.wells[i] = out;
        return;
    }
    for (int j = w.begin; j < w.end; j++) {
        Completion &p = a.comp[j];
        D dp = p.p - out.bhp;
        p.dbhp = controlled && sign * dp.v > 0. && total > 0. ? (p.coef[k] * dp).d / total : V{};
    }
    for (int j = w.begin; j < w.end; j++) {
        int row = a.perf[j].i;
        Completion &p = a.comp[j];
        D dp = p.p - out.bhp;
        if (sign * dp.v <= 0.)
            continue;
        for (int l = 0; l < 3; l++) {
            D flux = p.coef[l] * dp;
            p.q[l] = sign * flux.v;
            atomicAdd(&a.rhs[row][l], flux.v);
            accumulate(a.a[a.diag[row]][l], flux.d);
        }
        out.q += p.q;
        if (controlled) {
            for (int h = w.begin; h < w.end; h++) {
                int col = a.perf[h].i;
                int e = a.row[row];
                while (e < a.row[row + 1] && a.col[e] < col)
                    e++;
                if (e == a.row[row + 1] || a.col[e] != col) {
                    atomicExch(&a.out->bad, 2);
                    return;
                }
                for (int l = 0; l < 3; l++)
                    accumulate(a.a[e][l], a.comp[h].dbhp * (-p.coef[l].v));
            }
        }
    }
    a.wells[i] = out;
}
__device__ inline void warp_sum(double *p, double x) {
    for (int d = 16; d; d >>= 1)
        x += __shfl_down_sync(0xffffffff, x, d);
    if (!(threadIdx.x & 31))
        atomicAdd(p, x);
}

// Compute material balance before the frozen component-to-volume row change.
__global__ void normalize(System a, double dt) {
    CELL;
    Summary *s = a.out;
    double cnv = 0., p = 0., weight = 0., pv = 0.;
    V inv{}, mass{}, r{};
    if (i < a.n) {
        const Props &v = a.props[i];
        pv = a.pv[i];
        p = a.state[i].p;
        weight = pv * (1. - a.state[i].sw);
        double rs = v.rs.v, rv = v.rv.v, det = 1. - rs * rv;
        r = a.rhs[i];
        V volume{r.x - r.z * rv, r.y, r.z - r.x * rs};
        if (!(det > 0.) || !isfinite(p) || p <= 0.)
            atomicExch(&s->bad, 1);
#pragma unroll
        for (int k = 0; k < 3; k++) {
            mass[k] = v.mass[k].v * pv;
            inv[k] = 1. / v.b[k].v;
            volume[k] *= inv[k] / (k == 1 ? 1. : det);
            if (!isfinite(volume[k]) || !(inv[k] > 0.) || !isfinite(mass[k]))
                atomicExch(&s->bad, 1);
            cnv = fmax(cnv, fabs(volume[k]) * dt / pv);
        }
        a.rhs[i] = volume;
        for (int e = a.row[i]; e < a.row[i + 1]; e++) {
            Mat m = a.a[e];
            V oil = m[0], gas = m[2];
            m[0] = (oil - gas * rv) * (inv.x / det);
            m[1] = m[1] * inv.y;
            m[2] = (gas - oil * rs) * (inv.z / det);
            a.a[e] = m;
        }
    }
    for (int d = 16; d; d >>= 1)
        cnv = fmax(cnv, __shfl_down_sync(0xffffffff, cnv, d));
    if (!(threadIdx.x & 31))
        atomicMax((unsigned long long *)&s->cnv, __double_as_longlong(cnv));
    for (int k = 0; k < 3; k++) {
        warp_sum(&s->sum[k], r[k]);
        warp_sum(&s->scale[k], pv * inv[k]);
        warp_sum(&s->inventory[k], mass[k]);
    }
    warp_sum(&s->weighted, p * weight);
    warp_sum(&s->weight, weight);
    warp_sum(&s->pressure, p * pv);
}
__global__ void sample(System a) {
    CELL;
    if (i < a.nprobe) {
        int j = a.probe[i];
        State s = a.state[j];
        a.samples[i] = {s.p, s.sw, a.fluid.sg(s), a.props[j].rs.v, a.props[j].rv.v};
    }
}

// Persistent, right-preconditioned BiCGSTAB. Use a single CTA for the small
// models. Larger systems use a cooperative grid capped at resident capacity.
// All loops stride across the domain, independent of the number of CTAs.
__device__ inline double2 warp_pair(double2 v) {
    for (int d = 16; d; d >>= 1) {
        v.x += __shfl_down_sync(0xffffffff, v.x, d);
        v.y += __shfl_down_sync(0xffffffff, v.y, d);
    }
    return v;
}

template <class Group> __device__ double2 reduce(Group g, double2 *sums, double x, double y = 0.) {
    __shared__ double2 tmp[512 / 32];
    int t = threadIdx.x;
    double2 v = warp_pair({x, y});
    if (!(t & 31))
        tmp[t / 32] = v;
    __syncthreads();
    if (t < 32) {
        v = warp_pair(t < blockDim.x / 32 ? tmp[t] : double2{});
        __syncwarp(); // finish reading the partial sums before reusing tmp[0]
        if (t == 0) {
            if (gridDim.x == 1)
                tmp[0] = v;
            else
                sums[blockIdx.x] = v;
        }
    }
    g.sync();
    if (gridDim.x > 1) {
        if (t < 32) {
            v = {};
            for (int k = t; k < gridDim.x; k += 32) {
                v.x += sums[k].x;
                v.y += sums[k].y;
            }
            v = warp_pair(v);
            if (t == 0)
                tmp[0] = v;
        }
        g.sync();
    }
    v = tmp[0];
    __syncthreads();
    return v;
}
#define EACH(i, n)                                                                                 \
    for (int i = blockDim.x * blockIdx.x + threadIdx.x; i < (n); i += blockDim.x * gridDim.x)
#define COLOR(c)                                                                                   \
    for (int pos = a.offsets[c] + blockDim.x * blockIdx.x + threadIdx.x; pos < a.offsets[c + 1];   \
         pos += blockDim.x * gridDim.x)

__device__ inline double pressure(Mat m) { return m[0].x + m[1].x + m[2].x; }

#include "aggregation.cuh"
#include "reduction.cuh"

// Invert the block DILU pivot D_i = A_ii - sum_j A_ij D_j^-1 A_ji.
template <class Group> __device__ void factor(Group g, System a) {
    for (int c = 0; c < a.colors; c++) {
        COLOR(c) {
            int i = a.order[pos];
            Mat d = a.a[a.diag[i]];
            for (int k = a.row[i]; k < a.row[i + 1]; k++) {
                int j = a.col[k];
                if (a.color[j] >= c)
                    continue;
                Mat tmp = a.a[k] * a.inv[j] * a.a[a.rev[k]];
#pragma unroll
                for (int r = 0; r < 3; r++)
                    d[r] -= tmp[r];
            }
            a.inv[i] = inverse(d);
        }
        g.sync();
    }
}
template <class Group> __device__ void apply(Group g, System a, const V *src, V *dst) {
    for (int c = 0; c < a.colors; c++) {
        COLOR(c) {
            int i = a.order[pos];
            V t = src[i];
            for (int k = a.row[i]; k < a.row[i + 1]; k++) {
                int j = a.col[k];
                if (a.color[j] < c)
                    t -= a.a[k] * dst[j];
            }
            dst[i] = a.inv[i] * t;
        }
        g.sync();
    }
    for (int c = a.colors - 2; c >= 0; c--) {
        COLOR(c) {
            int i = a.order[pos];
            V t{};
            for (int k = a.row[i]; k < a.row[i + 1]; k++) {
                int j = a.col[k];
                if (a.color[j] > c)
                    t += a.a[k] * dst[j];
            }
            dst[i] -= a.inv[i] * t;
        }
        g.sync();
    }
}
// CPR pressure first, followed by a full-system block DILU sweep on
// the residual after subtracting the pressure-column contribution.
template <class Group> __device__ void precondition(Group g, System a, const V *src, V *dst) {
    if (!a.mg.res) {
        apply(g, a, src, dst);
        return;
    }
    if (a.mg.levels)
        aggregate_cycle(g, a, src);
    else
        reduce_cycle(g, a, src);
    EACH(i, a.n) {
        V r = src[i];
        for (int e = a.row[i]; e < a.row[i + 1]; e++) {
            Mat m = a.a[e];
            double d = a.mg.x[a.col[e]];
            r -= V{m[0].x, m[1].x, m[2].x} * d;
        }
        a.mg.res[i] = r;
    }
    g.sync();
    apply(g, a, a.mg.res, dst);
    EACH(i, a.n) dst[i].x += a.mg.x[i];
    g.sync();
}
__device__ inline V multiply(System a, const V *x, int i) {
    V v{};
    for (int k = a.row[i]; k < a.row[i + 1]; k++)
        v += a.a[k] * x[a.col[k]];
    return v;
}

template <class Group> __device__ void solve(Group g, System a, int limit, double tol) {
    if (a.out->bad)
        return;
    double d = 0.;
    EACH(i, a.n) {
        V b = a.rhs[i];
        a.x[i] = {};
        a.r[i] = b;
        a.p[i] = b;
        d += dot(b, b);
    }
    double rho = reduce(g, a.sums, d).x;
    double target = rho * tol * tol;
    if (rho == 0.)
        return;
    factor(g, a);
    double norm = rho;
    int it = 0, cycles = 0;
    for (; it < limit;) {
        it++;
        ++cycles;
        precondition(g, a, a.p, a.y);
        d = 0.;
        EACH(i, a.n) {
            V v = multiply(a, a.y, i);
            a.v[i] = v;
            d += dot(a.rhs[i], v);
        }
        double alpha = rho / reduce(g, a.sums, d).x;
        d = 0.;
        EACH(i, a.n) {
            a.x[i] += a.y[i] * alpha;
            V r = a.r[i] - a.v[i] * alpha;
            a.r[i] = r;
            d += dot(r, r);
        }
        norm = reduce(g, a.sums, d).x;
        if (!isfinite(norm) || norm <= target)
            break;
        ++cycles;
        precondition(g, a, a.r, a.z);
        double num = 0., den = 0.;
        EACH(i, a.n) {
            V t = multiply(a, a.z, i);
            a.y[i] = t;
            num += dot(t, a.r[i]);
            den += dot(t, t);
        }
        double2 sums = reduce(g, a.sums, num, den);
        double omega = sums.x / sums.y;
        num = 0.;
        den = 0.;
        EACH(i, a.n) {
            a.x[i] += a.z[i] * omega;
            V r = a.r[i] - a.y[i] * omega;
            a.r[i] = r;
            num += dot(r, r);
            den += dot(a.rhs[i], r);
        }
        sums = reduce(g, a.sums, num, den);
        norm = sums.x;
        if (!isfinite(norm) || norm <= target)
            break;
        double beta = (sums.y / rho) * (alpha / omega);
        rho = sums.y;
        EACH(i, a.n) a.p[i] = a.r[i] + (a.p[i] - a.v[i] * omega) * beta;
        g.sync();
    }
    if (g.thread_rank() == 0) {
        a.out->linear = it;
        a.out->cycles = cycles;
        if (!isfinite(norm) || norm > target)
            a.out->bad = 3;
    }
}
__global__ void small_system(System a, int limit, double tol) {
    solve(cg::this_thread_block(), a, limit, tol);
}
// On a sufficiently small graph, the sparse matrix, its inverse pivots,
// adjacency and Krylov work vectors fit in a single SM's shared memory.
// The same algorithm also runs from global memory on smaller devices.
static size_t cache_bytes(int n, int nnz) {
    return (nnz + n) * sizeof(Mat) + 5 * n * sizeof(V) + (nnz + 3 * n + 1) * sizeof(int);
}
__global__ void cached_system(System a, int nnz, int limit, double tol) {
    extern __shared__ double cache[];
    Mat *mat = reinterpret_cast<Mat *>(cache);
    EACH(e, nnz) mat[e] = a.a[e];
    a.a = mat;
    a.inv = mat + nnz;
    a.y = reinterpret_cast<V *>(a.inv + a.n);
    a.z = a.y + a.n;
    a.p = a.z + a.n;
    a.v = a.p + a.n;
    a.r = a.v + a.n;
    int *col = reinterpret_cast<int *>(a.r + a.n);
    int *row = col + nnz;
    int *color = row + a.n + 1;
    int *order = color + a.n;
    EACH(e, nnz) col[e] = a.col[e];
    EACH(i, a.n + 1) row[i] = a.row[i];
    EACH(i, a.n) {
        color[i] = a.color[i];
        order[i] = a.order[i];
    }
    a.row = row;
    a.col = col;
    a.color = color;
    a.order = order;
    __syncthreads();
    solve(cg::this_thread_block(), a, limit, tol);
}
__global__ void large_system(System a, int limit, double tol) {
    solve(cg::this_grid(), a, limit, tol);
}
__global__ void correct(System a, double damping, double increase) {
    CELL;
    if (i < a.n && !a.out->bad)
        a.state[i] = a.fluid.update(a.state[i], a.x[i], damping, a.limit[i] + increase);
}

static thread_local std::string error;
static void check(cudaError_t status) {
    if (status != cudaSuccess)
        throw std::runtime_error(cudaGetErrorString(status));
}
template <class F> int guard(F f) {
    try {
        f();
        check(cudaGetLastError());
        return 0;
    } catch (const std::exception &e) {
        error = e.what();
        return -1;
    }
}
struct WellTerm {
    int slot, row;
    Mat block;
    V rhs;
};
struct MetricValues {
    V mass;
    double rs, rv;
};

struct Solver {
    double *threshold = nullptr, *metric_history = nullptr;
    WellTerm *terms = nullptr;
    int term_capacity = 0;
    MetricValues *values = nullptr;
    System a{};
    std::vector<AggLevel> levels;
    int perfs = 0, ctas = 1, cache = 0, nnz = 0;
    std::vector<void *> allocated;
    template <class T> T *alloc(int n, const T *src = nullptr) {
        if (!n)
            return nullptr;
        T *ptr;
        check(cudaMalloc(&ptr, n * sizeof(T)));
        allocated.push_back(ptr);
        if (src)
            check(cudaMemcpy(ptr, src, n * sizeof(T), cudaMemcpyHostToDevice));
        return ptr;
    }
    // Invert a fine-to-coarse map into CSR lists for parallel gathers.
    Groups group(const int *map, int n, int m) {
        std::vector<int> ptr(m + 1), order(n);
        for (int i = 0; i < n; i++) {
            if (map[i] < 0 || map[i] >= m)
                throw std::runtime_error("invalid aggregation map");
            ptr[map[i] + 1]++;
        }
        for (int i = 1; i <= m; i++)
            ptr[i] += ptr[i - 1];
        auto next = ptr;
        for (int i = 0; i < n; i++)
            order[next[map[i]]++] = i;
        return {alloc(m + 1, ptr.data()), alloc(n, order.data())};
    }
    void aggregate(const HostLevel *h, int count) {
        auto &p = a.mg;
        if (h[0].n != a.n || h[count - 1].n > 64)
            throw std::runtime_error("invalid hierarchy");
        for (int j = 0; j < count; j++) {
            const auto &src = h[j];
            AggLevel l{};
            l.n = src.n;
            l.nnz = src.nnz;
            l.row = j ? alloc(l.n + 1, src.row) : a.row;
            l.col = j ? alloc(l.nnz, src.col) : a.col;
            l.a = alloc<double>(l.nnz);
            l.rhs = alloc<double>(l.n);
            l.x = alloc<double>(l.n);
            if (j + 1 < count) {
                l.parent = alloc(l.n, src.parent);
                l.tmp = alloc<double>(l.n);
                l.weight = alloc<double>(l.n);
            }
            if (j) {
                const auto &f = h[j - 1];
                l.children = group(f.parent, f.n, l.n);
                l.entries = group(f.edge, f.nnz, l.nnz);
            }
            levels.push_back(l);
        }
        p.levels = count;
        p.graph = alloc(count, levels.data());
        p.x = levels.front().x;
        p.rhs = levels.front().rhs;
        p.op = alloc<double>(levels.back().n * levels.back().n);
        p.res = alloc<V>(a.n);
    }
    ~Solver() {
        for (void *p : allocated)
            cudaFree(p);
    }
};
extern "C" const char *bo_error() { return error.c_str(); }
extern "C" void bo_destroy(Solver *s) { delete s; }
extern "C" int bo_create(const Mesh *m, int band, const HostLevel *graph, int count, Solver **ptr) {
    return guard([&] {
        auto s = std::make_unique<Solver>();
        System &a = s->a;
        int n = m->n, nnz = m->nnz;
        a.n = n;
        a.nw = m->wells;
        a.nprobe = m->samples;
        a.colors = m->colors;
        s->perfs = m->perfs;
        s->nnz = nnz;
        if (band) {
            auto &p = a.mg;
            if (band < 1 || band > 32)
                throw std::runtime_error("invalid pressure bandwidth");
            p.b = band;
            p.nb = (n - 1) / band + 1;
            size_t rows = 2ull * p.nb * p.b;
            if (rows * 3 * band > 2147483647)
                throw std::runtime_error("pressure hierarchy exceeds i32");
            p.op = s->alloc<double>(rows * 3 * band);
            p.rhs = s->alloc<double>(rows);
            p.x = s->alloc<double>(rows);
            p.res = s->alloc<V>(n);
        }
        if (n <= 512 && !band && !count) {
            int device, bytes;
            check(cudaGetDevice(&device));
            check(cudaDeviceGetAttribute(&bytes, cudaDevAttrMaxSharedMemoryPerBlockOptin, device));
            cudaFuncAttributes attr{};
            check(cudaFuncGetAttributes(&attr, cached_system));
            if (cache_bytes(n, nnz) + attr.sharedSizeBytes <= bytes &&
                attr.maxThreadsPerBlock >= blocks(n) * width) {
                s->cache = cache_bytes(n, nnz);
                check(cudaFuncSetAttribute(cached_system,
                                           cudaFuncAttributeMaxDynamicSharedMemorySize, s->cache));
            }
        } else {
            int device, cooperative, sm, per_sm;
            check(cudaGetDevice(&device));
            check(cudaDeviceGetAttribute(&cooperative, cudaDevAttrCooperativeLaunch, device));
            check(cudaDeviceGetAttribute(&sm, cudaDevAttrMultiProcessorCount, device));
            check(cudaOccupancyMaxActiveBlocksPerMultiprocessor(&per_sm, large_system, width, 0));
            if (cooperative && per_sm > 0)
                s->ctas = std::min(blocks(n), sm * per_sm);
        }
        a.row = s->alloc(n + 1, m->row);
        a.col = s->alloc(nnz, m->col);
        if (count)
            s->aggregate(graph, count);
        a.diag = s->alloc(n, m->diag);
        a.rev = s->alloc(nnz, m->rev);
        a.order = s->alloc(n, m->order);
        a.color = s->alloc(n, m->color);
        a.offsets = s->alloc(m->colors + 1, m->offsets);
        a.out = s->alloc<Summary>(1);
        a.a = s->alloc<Mat>(nnz);
        a.inv = s->alloc<Mat>(n);
        a.rhs = s->alloc<V>(n);
        a.x = s->alloc<V>(n);
        a.r = s->alloc<V>(n);
        a.p = s->alloc<V>(n);
        a.y = s->alloc<V>(n);
        a.v = s->alloc<V>(n);
        a.z = s->alloc<V>(n);
        a.sums = s->alloc<double2>(s->ctas);
        // A null table selects the host-assembled linear solve. The device
        // still owns the full sparse Jacobian, CPR hierarchy and Krylov vectors.
        if (m->table) {
            a.pv = s->alloc(n, m->pv);
            a.trans = s->alloc(nnz, m->trans);
            a.gravity = s->alloc(nnz, m->gravity);
            a.state = s->alloc(n, m->state);
            a.old = s->alloc<State>(n);
            a.perf = s->alloc(s->perfs, m->perf);
            a.wi = s->alloc<double>(s->perfs);
            a.comp = s->alloc<Completion>(s->perfs);
            a.controls = s->alloc<Control>(a.nw);
            a.wells = s->alloc<Well>(a.nw);
            if (a.nw) {
                check(cudaMemset(a.comp, 0, s->perfs * sizeof(Completion)));
                check(cudaMemset(a.wells, 0, a.nw * sizeof(Well)));
            }
            a.probe = s->alloc(a.nprobe, m->probe);
            a.samples = s->alloc<Sample>(a.nprobe);
            a.props = s->alloc<Props>(n);
            a.initial = s->alloc<V>(n);
            a.limit = s->alloc<double>(n);
            auto data = s->alloc(m->table_len, m->table);
            a.fluid = Fluid{data};
            properties<<<blocks(n), width>>>(a, 0., true);
            check(cudaDeviceSynchronize());
            check(cudaGetLastError());
        }
        *ptr = s.release();
    });
}
extern "C" int bo_controls(Solver *s, const Control *controls, const double *wi) {
    return guard([&] {
        auto a = s->a;
        if (a.nw) {
            check(cudaMemcpy(a.controls, controls, a.nw * sizeof(Control), cudaMemcpyHostToDevice));
            check(cudaMemcpy(a.wi, wi, s->perfs * sizeof(double), cudaMemcpyHostToDevice));
        }
    });
}
extern "C" int bo_begin(Solver *s, bool retry) {
    return guard([&] {
        auto a = s->a;
        check(cudaMemsetAsync(a.out, 0, sizeof(Summary)));
        history<<<blocks(a.n), width>>>(a, retry);
        if (!retry && a.nw)
            heads<<<blocks(a.nw), width>>>(a);
    });
}
extern "C" int bo_residual(Solver *s, double dt, double increase, bool startup, Summary *out) {
    return guard([&] {
        auto a = s->a;
        properties<<<blocks(a.n), width>>>(a, increase, false);
        if (startup && a.nw) {
            well_system<true><<<blocks(a.nw), width>>>(a);
            heads<<<blocks(a.nw), width>>>(a, true);
        }
        assemble<<<blocks(a.n), width>>>(a, dt);
        if (a.nw)
            well_system<false><<<blocks(a.nw), width>>>(a);
        normalize<<<blocks(a.n), width>>>(a, dt);
        check(cudaMemcpy(out, a.out, sizeof(Summary), cudaMemcpyDeviceToHost));
        check(cudaMemsetAsync(a.out, 0, sizeof(Summary)));
    });
}
static void solve_linear(Solver *s, int limit, double tol) {
    auto a = s->a;
    if (a.mg.levels) {
        auto &levels = s->levels;
        extract_sparse<<<blocks(s->nnz), width>>>(a, levels.front());
        for (int j = 0; j < a.mg.levels - 1; ++j) {
            auto &f = levels[j], &c = levels[j + 1];
            weights<<<blocks(f.n), width>>>(f, a.out);
            galerkin<<<blocks(c.nnz), width>>>(f, c);
        }
        coarse_inverse<<<1, 256>>>(levels.back(), a.mg.op, a.out);
    } else if (a.mg.b) {
        int b = a.mg.b;
        auto level = a.mg.op;
        check(cudaMemsetAsync(level, 0, a.mg.nb * 3 * b * b * sizeof(double)));
        pressure_band<<<blocks(a.mg.nb * b), width>>>(a);
        for (int n = a.mg.nb; n; n >>= 1) {
            invert_f<<<(n + 1) / 2, b * b>>>(level, b, a.out);
            if (n > 1)
                schur<<<n / 2, b * b>>>(level, n, b);
            level += 3 * b * b * n;
        }
    }
    if (s->cache) {
        cached_system<<<1, blocks(a.n) * width, s->cache>>>(a, s->nnz, limit, tol);
    } else if (s->ctas > 1) {
        void *args[] = {&a, &limit, &tol};
        check(cudaLaunchCooperativeKernel((void *)large_system, s->ctas, width, args));
    } else
        small_system<<<1, width>>>(a, limit, tol);
}

#include "metric_system.cuh"

extern "C" int bo_solve(Solver *s, const Mat *matrix, const V *rhs, V *x, int limit, double tol,
                        Summary *out) {
    static_assert(sizeof(Mat) == 9 * sizeof(double) && sizeof(V) == 3 * sizeof(double));
    return guard([&] {
        auto a = s->a;
        check(cudaMemsetAsync(a.out, 0, sizeof(Summary)));
        // A null matrix selects the system just assembled on this device.
        if (matrix) {
            check(cudaMemcpy(a.a, matrix, s->nnz * sizeof(Mat), cudaMemcpyHostToDevice));
            check(cudaMemcpy(a.rhs, rhs, a.n * sizeof(V), cudaMemcpyHostToDevice));
        }
        solve_linear(s, limit, tol);
        check(cudaMemcpy(out, a.out, sizeof(Summary), cudaMemcpyDeviceToHost));
        if (!out->bad)
            check(cudaMemcpy(x, a.x, a.n * sizeof(V), cudaMemcpyDeviceToHost));
    });
}

extern "C" int bo_correct(Solver *s, int limit, double tol, double damping, double increase) {
    return guard([&] {
        auto a = s->a;
        solve_linear(s, limit, tol);
        correct<<<blocks(a.n), width>>>(a, damping, increase);
    });
}
extern "C" int bo_report(Solver *s, Well *wells, Sample *samples) {
    return guard([&] {
        auto a = s->a;
        if (a.nprobe) {
            sample<<<blocks(a.nprobe), width>>>(a);
            check(
                cudaMemcpy(samples, a.samples, a.nprobe * sizeof(Sample), cudaMemcpyDeviceToHost));
        }
        if (a.nw)
            check(cudaMemcpy(wells, a.wells, a.nw * sizeof(Well), cudaMemcpyDeviceToHost));
    });
}
#include "coupling.cuh"
} // namespace bo
