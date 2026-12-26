// CUDA kernels for the Rust two-phase solver. All primary variables, fluxes,
// Jacobian blocks, Krylov vectors and pressure levels are FP64.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cublas_v2.h>
#include <cuda_runtime.h>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>
using V = double2;
using B = double4; // row-major 2 by 2
constexpr int threads = 256, max_k = 14;
inline int blocks(int n) { return (n + threads - 1) / threads; }
#define ROW int i = blockIdx.x * blockDim.x + threadIdx.x
#define KERNEL(name, n, ...) name<<<blocks(n), threads>>>(__VA_ARGS__)
static void ok(cudaError_t status) {
    if (status != cudaSuccess)
        throw std::runtime_error(cudaGetErrorString(status));
}
static void blas(cublasStatus_t status) {
    if (status != CUBLAS_STATUS_SUCCESS)
        throw std::runtime_error("cuBLAS status " + std::to_string(status));
}
static thread_local std::string message;
extern "C" const char *gpu_error() { return message.c_str(); }

struct Cell {
    double pv, depth, wi, datum, bhp;
    int well, pad;
};
struct Output {
    double cnv, bad_pv, oil_res, water_res, pressure, weight, oil, water, bhp, injection;
    double opr[8], wpr[8];
};
static_assert(sizeof(Cell) == 48 && sizeof(Output) == 26 * sizeof(double));
struct Level {
    int n, m, *row, *col, *parent, *map;
    double *w, *diag, *rhs, *x, *tmp;
};
struct Prop {
    V b, db, mob, ds, dm, acc, dp;
    double rock;
};
struct System {
    int n;
    Cell *cells;
    V *old, *state, *res, *tmp, *change;
    Prop *prop;
    B *off, *diag, *inv;
    double *trans, *head, *scale;
    Output *out;
};

struct Solver {
    System a{};
    std::vector<void *> buffers;
    std::vector<Level> levels;
    cublasHandle_t handle = nullptr;
    cudaGraphExec_t graph[max_k + 1] = {};
    size_t allocated = 0;
    double *basis, *images, *h, *scalars;
    template <class T> T *alloc(int n, const T *src = nullptr) {
        T *dst;
        ok(cudaMalloc(&dst, sizeof(T) * std::max(1, n)));
        buffers.push_back(dst);
        allocated += sizeof(T) * std::max(1, n);
        if (src)
            ok(cudaMemcpy(dst, src, n * sizeof(T), cudaMemcpyHostToDevice));
        return dst;
    }
    ~Solver() {
        for (auto g : graph)
            if (g)
                cudaGraphExecDestroy(g);
        if (handle)
            cublasDestroy(handle);
        for (void *p : buffers)
            cudaFree(p);
    }
};

__device__ V operator+(V a, V b) { return {a.x + b.x, a.y + b.y}; }
__device__ V operator-(V a, V b) { return {a.x - b.x, a.y - b.y}; }
__device__ V operator*(V a, double b) { return {a.x * b, a.y * b}; }
__device__ V operator*(V a, V b) { return {a.x * b.x, a.y * b.y}; }
__device__ V operator*(B a, V b) { return {a.x * b.x + a.y * b.y, a.z * b.x + a.w * b.y}; }
__device__ V divv(V a, V b) { return {a.x / b.x, a.y / b.y}; }
__device__ double quad(double x) { return 1 + x * (1 + 0.5 * x); }
__device__ __constant__ double table[395];
__device__ V lookup(int start, int count, double x, V &slope, bool clamp) {
    const double *r = table + start;
    int k = 0;
    while (k + 2 < count && x >= r[3]) {
        k++;
        r += 3;
    }
    slope = {(r[4] - r[1]) / (r[3] - r[0]), (r[5] - r[2]) / (r[3] - r[0])};
    if (clamp && (x < r[0] || x > r[3])) {
        slope = {};
        if (x > r[3])
            r += 3;
    }
    return V{r[1], r[2]} + slope * (x - r[0]);
}
__device__ Prop properties(V u) {
    double p = u.x, s = u.y;
    V doil, dkr;
    V oil = lookup(11, int(table[9]), p, doil, false);
    V kr = lookup(11 + 3 * int(table[9]), int(table[10]), s, dkr, true);
    double w = (p - table[4]) * table[6], wm = (p - table[4]) * (table[6] - table[8]);
    double r = (p - table[2]) * table[3];
    Prop a;
    a.b = {oil.x, quad(w) / table[5]};
    a.db = {doil.x, (1 + w) * table[6] / table[5]};
    double mw = quad(wm) / (table[5] * table[7]);
    a.mob = {kr.y * oil.y, kr.x * mw};
    a.ds = {dkr.y * oil.y, dkr.x * mw};
    a.dm = {kr.y * doil.y, kr.x * (1 + wm) * (table[6] - table[8]) / (table[5] * table[7])};
    a.rock = quad(r);
    V sat{1 - s, s};
    a.acc = a.b * sat * a.rock;
    a.dp = (a.db * a.rock + a.b * ((1 + r) * table[3])) * sat;
    return a;
}
__global__ void evaluate(System a) {
    ROW;
    if (i < a.n - 1)
        a.prop[i] = properties(a.state[i]);
}
__device__ double injmob(Prop v) { return v.mob.y + v.mob.x * v.b.y / v.b.x; }
// Exact scalar pressure solve for non-reversing perforations. Retaining its
// equation in the linear system accounts for inter-layer coupling.
__global__ void injection(System a, Level g, double target) {
    int i = a.n - 1;
    double bhp = a.cells[i].bhp;
    for (int iter = 0; iter <= g.row[i + 1] - g.row[i]; iter++) {
        double sum = 0, q = target;
        for (int e = g.row[i]; e < g.row[i + 1]; e++) {
            int j = g.col[e];
            double p = a.state[j].x - a.head[j];
            if (bhp > p) {
                double m = a.cells[j].wi * injmob(a.prop[j]);
                sum += m;
                q += m * p;
            }
        }
        if (sum == 0 || q / sum >= bhp - 1e-10)
            break;
        bhp = q / sum;
    }
    a.state[i] = {bhp, 0};
    a.out->bhp = bhp;
}
__device__ void sum(double *p, double x) {
    for (int offset = 16; offset; offset /= 2)
        x += __shfl_down_sync(0xffffffff, x, offset);
    if (!(threadIdx.x & 31))
        atomicAdd(p, x);
}
__global__ void assemble(System a, Level g, double dt) {
    ROW;
    int last = a.n - 1;
    Output *out = a.out;
    double cnv = 0, bad = 0, weight = 0;
    V mass{}, res{}, u{};
    if (i <= last) {
        Cell cell = a.cells[i];
        u = a.state[i];
        Prop v{};
        B diag{};
        double storage = 0;
        if (i < last) {
            v = a.prop[i];
            double t = cell.pv / dt;
            mass = v.acc * cell.pv;
            weight = cell.pv * v.rock * (1 - u.y);
            res = (v.acc - properties(a.old[i]).acc) * t;
            diag = {t * v.dp.x, -t * v.b.x * v.rock, t * v.dp.y, t * v.b.y * v.rock};
            storage = diag.x / v.b.x + diag.z / v.b.y;
            if (cell.bhp > 0) {
                double dp = fmax(0., u.x - cell.bhp - a.head[i]);
                V q = v.mob * (dp * cell.wi);
                atomicAdd(out->opr + cell.well, q.x);
                atomicAdd(out->wpr + cell.well, q.y);
                res = res + q;
                if (dp > 0) {
                    V d = (v.mob + v.dm * dp) * cell.wi;
                    diag.x += d.x;
                    diag.z += d.y;
                    diag.y += v.ds.x * cell.wi * dp;
                    diag.w += v.ds.y * cell.wi * dp;
                    storage += d.x / v.b.x + d.y / v.b.y;
                }
            }
        } else {
            diag.w = 1;
        }
        for (int e = g.row[i]; e < g.row[i + 1]; e++) {
            int j = g.col[e];
            double trans = a.trans[e];
            B b{};
            double w = 0;
            if (j == last || i == last) {
                int k = min(i, j);
                double dp = a.state[last].x + a.head[k] - a.state[k].x;
                Prop f = a.prop[k];
                double m = trans * injmob(f);
                double ratio = f.b.y / f.b.x;
                double dm =
                    trans * (f.dm.y + f.dm.x * ratio + f.mob.x * (f.db.y - ratio * f.db.x) / f.b.x);
                double dpc = m - dp * dm;
                double ds = trans * (f.ds.y + f.ds.x * f.b.y / f.b.x) * dp;
                if (dp > 0) {
                    if (i == last) {
                        out->injection += m * dp;
                        if (u.x < cell.bhp) {
                            diag.x += m;
                            b = {-dpc, ds, 0, 0};
                            w = m;
                        }
                    } else {
                        res.y -= m * dp;
                        diag.z += dpc;
                        diag.w -= ds;
                        b.z = -m;
                        if (a.state[last].x < a.cells[last].bhp)
                            w = m / f.b.y;
                        else
                            storage += m / f.b.y;
                    }
                }
            } else {
                Prop z = a.prop[j];
                double dz = (cell.depth - a.cells[j].depth) / 288.;
                V grav{table[0] * dz, table[1] * dz};
                V dp = V{u.x - a.state[j].x, u.x - a.state[j].x} - (v.b + z.b) * grav;
                bool o = dp.x >= 0, h = dp.y >= 0;
                V m = V{o ? v.mob.x : z.mob.x, h ? v.mob.y : z.mob.y} * trans;
                res = res + m * dp;
                V l = m - m * grav * v.db;
                V r = V{-m.x, -m.y} - m * grav * z.db;
                V ld = v.dm * dp * trans, rd = z.dm * dp * trans;
                V ls = v.ds * dp * trans, rs = z.ds * dp * trans;
                diag.x += l.x + (o ? ld.x : 0.);
                diag.z += l.y + (h ? ld.y : 0.);
                diag.y += o ? ls.x : 0.;
                diag.w += h ? ls.y : 0.;
                b = {r.x + (o ? 0. : rd.x), o ? 0. : rs.x, r.y + (h ? 0. : rd.y), h ? 0. : rs.y};
                w = m.x / v.b.x + m.y / v.b.y;
                b.x /= v.b.x;
                b.y /= v.b.x;
                b.z /= v.b.y;
                b.w /= v.b.y;
            }
            if (j == last)
                b.z /= v.b.y;
            a.off[e] = b;
            g.w[e] = w;
        }
        if (i < last) {
            diag.x /= v.b.x;
            diag.y /= v.b.x;
            diag.z /= v.b.y;
            diag.w /= v.b.y;
            V volume = divv(res, v.b);
            a.res[i] = volume * (-1.);
            cnv = fmax(fabs(volume.x), fabs(volume.y)) * dt / cell.pv;
            if (!isfinite(volume.x) || !isfinite(volume.y))
                cnv = INFINITY;
            if (cnv > 1e-3)
                bad = cell.pv;
        } else {
            a.res[i] = {};
            if (diag.x == 0)
                storage = diag.x = 1;
        }
        // Jacobi scaling of the residual norm across high-contrast rock.
        // Only GMRES sees the scaled system. Unscale before the CPR step.
        a.scale[i] = rsqrt(fmax(1e-6, diag.x + diag.z));
        a.res[i] = a.res[i] * a.scale[i];
        a.diag[i] = diag;
        double det = diag.x * diag.w - diag.y * diag.z;
        a.inv[i] = {diag.w / det, -diag.y / det, -diag.z / det, diag.x / det};
        g.diag[i] = storage;
    }
    for (int j = 16; j; j /= 2)
        cnv = fmax(cnv, __shfl_down_sync(0xffffffff, cnv, j));
    if (!(threadIdx.x & 31))
        atomicMax((unsigned long long *)&out->cnv, __double_as_longlong(cnv));
    sum(&out->bad_pv, bad);
    sum(&out->oil_res, res.x);
    sum(&out->water_res, res.y);
    sum(&out->pressure, u.x * weight);
    sum(&out->weight, weight);
    sum(&out->oil, mass.x);
    sum(&out->water, mass.y);
}

// Lag one step and use one well-average flowing mixture, with PVT
// evaluated locally at each connection.
__global__ void heads(System a, bool first) {
    ROW;
    if (i >= a.n - 1 || a.cells[i].well < 0)
        return;
    Cell c = a.cells[i];
    Prop v = properties(a.old[i]);
    double rho = c.bhp == 0 ? table[1] * v.b.y : table[0] * v.b.x;
    if (c.bhp > 0 && !first) {
        V q{a.out->opr[c.well], a.out->wpr[c.well]};
        if (q.x + q.y > 0)
            rho = (q.x * table[0] + q.y * table[1]) / (q.x / v.b.x + q.y / v.b.y);
    }
    a.head[i] = (c.depth - c.datum) * rho / 144.;
}

// Recompute Galerkin edge weights for piecewise constant interpolation. Carry
// row sums separately so cancellation cannot erase small compressibilities.
__global__ void coarsen(Level a, Level b) {
    ROW;
    if (i >= a.n)
        return;
    atomicAdd(b.diag + a.parent[i], a.diag[i]);
    for (int e = a.row[i]; e < a.row[i + 1]; e++) {
        if (a.map[e] >= 0)
            atomicAdd(b.w + a.map[e], a.w[e]);
    }
}
__global__ void diagonal(Level a) {
    ROW;
    if (i >= a.n)
        return;
    double d = a.diag[i];
    for (int e = a.row[i]; e < a.row[i + 1]; e++)
        d += a.w[e];
    a.diag[i] = 1. / d;
}
__device__ double neighbor(Level a, int i, const double *src) {
    double r = a.rhs[i];
    for (int e = a.row[i]; e < a.row[i + 1]; e++)
        r += a.w[e] * src[a.col[e]];
    return r;
}
__global__ void smooth(Level a, const double *src, double *dst, double omega) {
    ROW;
    if (i < a.n)
        dst[i] = omega * a.diag[i] * neighbor(a, i, src) + (1. - omega) * src[i];
}
__global__ void relax_first(Level a) {
    ROW;
    if (i < a.n)
        a.tmp[i] = 0.72 * a.diag[i] * a.rhs[i];
}
__global__ void restrict_residual(Level a, Level b) {
    ROW;
    if (i < a.n)
        atomicAdd(b.rhs + a.parent[i], neighbor(a, i, a.x) - a.x[i] / a.diag[i]);
}
__global__ void correct(Level a, Level b) {
    ROW;
    // Piecewise constant prolongation underestimates smooth corrections.
    if (i < a.n)
        a.x[i] += 1.42 * b.x[a.parent[i]];
}
static void cycle(Solver *s, size_t index) {
    Level a = s->levels[index];
    KERNEL(relax_first, a.n, a);
    KERNEL(smooth, a.n, a, a.tmp, a.x, 0.90);
    if (index + 1 == s->levels.size()) {
        for (int k = 0; k < 10; k++) {
            KERNEL(smooth, a.n, a, a.x, a.tmp, 0.65);
            KERNEL(smooth, a.n, a, a.tmp, a.x, 1.1);
        }
        return;
    }
    Level b = s->levels[index + 1];
    ok(cudaMemsetAsync(b.rhs, 0, sizeof(double) * b.n));
    KERNEL(restrict_residual, a.n, a, b);
    cycle(s, index + 1);
    KERNEL(correct, a.n, a, b);
    KERNEL(smooth, a.n, a, a.x, a.tmp, 0.90);
    KERNEL(smooth, a.n, a, a.tmp, a.x, 0.72);
}
__global__ void pressure(Level a, System sys, const V *rhs) {
    ROW;
    if (i < a.n) {
        V r = rhs[i] * (1. / sys.scale[i]);
        sys.res[i] = r;
        a.rhs[i] = r.x + r.y;
    }
}
__global__ void extend(Level a, V *dst) {
    ROW;
    if (i < a.n)
        dst[i] = {a.x[i], 0};
}
template <bool relax> __global__ void matvec(System a, Level g, const V *x, V *y, const V *rhs) {
    ROW;
    if (i >= a.n)
        return;
    V r = a.diag[i] * x[i];
    for (int e = g.row[i]; e < g.row[i + 1]; e++)
        r = r + a.off[e] * x[g.col[e]];
    if (relax)
        r = x[i] + a.inv[i] * (rhs[i] - r) * 0.90;
    y[i] = relax ? r : r * a.scale[i];
}
__global__ void normalize(double *x, int n, const double *norm) {
    ROW;
    if (i < n)
        x[i] /= fmax(*norm, 1e-80);
}
__global__ void update(System a, const V *delta, double damping) {
    ROW;
    if (i >= a.n - 1)
        return;
    V u = a.state[i], d = delta[i];
    if (!isfinite(d.x) || !isfinite(d.y)) {
        a.state[i] = {NAN, NAN}; // make the next residual reject this trial
        return;
    }
    u.x += damping * fmin(2000., fmax(-2000., d.x));
    // Avoid jumping directly across the entire mobile saturation interval.
    double ds = fmin(0.2, fmax(-0.2, d.y));
    u.y = fmin(1., fmax(0., u.y + damping * ds));
    a.state[i] = u;
}
// Right-preconditioned GMRES. Each basis vector sees a pressure V-cycle
// followed by block Jacobi sweeps on the coupled oil and water equations.
static void arnoldi(Solver *s, int k) {
    auto a = s->a;
    auto g = s->levels[0];
    int n = 2 * a.n;
    ok(cudaMemcpyAsync(s->basis, a.res, n * sizeof(double), cudaMemcpyDeviceToDevice));
    auto norm = [&](double *x, double *len) {
        blas(cublasDnrm2(s->handle, n, x, 1, len));
        KERNEL(normalize, n, x, n, len);
    };
    norm(s->basis, s->scalars + 3);
    for (int j = 0; j < k; j++) {
        auto x = (V *)(s->basis + j * n);
        auto z = (V *)(s->images + j * n);
        auto y = s->basis + (j + 1) * n;
        KERNEL(pressure, a.n, g, a, x);
        cycle(s, 0);
        KERNEL(extend, a.n, g, z);
        KERNEL(matvec<true>, a.n, a, g, z, a.tmp, a.res);
        KERNEL(matvec<true>, a.n, a, g, a.tmp, z, a.res);
        KERNEL(matvec<false>, a.n, a, g, z, (V *)y, nullptr);
        double *col = s->h + j * (max_k + 1);
        blas(cublasDgemv(s->handle, CUBLAS_OP_T, n, j + 1, s->scalars, s->basis, n, y, 1,
                         s->scalars + 2, col, 1));
        blas(cublasDgemv(s->handle, CUBLAS_OP_N, n, j + 1, s->scalars + 1, s->basis, n, col, 1,
                         s->scalars, y, 1));
        norm(y, col + j + 1);
    }
}

extern "C" int gpu_create(int n, const Cell *cells, const V *initial, const double *fluid,
                          Solver **ptr) {
    try {
        std::unique_ptr<Solver> owned(new Solver);
        Solver *s = owned.get();
        System &a = s->a;
        a.n = n;
        a.cells = s->alloc(n, cells);
        a.old = s->alloc(n, initial);
        a.state = s->alloc(n, initial);
        a.change = s->alloc<V>(n);
        a.prop = s->alloc<Prop>(n);
        a.diag = s->alloc<B>(n);
        a.inv = s->alloc<B>(n);
        a.res = s->alloc<V>(n);
        a.tmp = s->alloc<V>(n);
        a.head = s->alloc<double>(n);
        a.scale = s->alloc<double>(n);
        a.out = s->alloc<Output>(1);
        s->basis = s->alloc<double>(2 * n * (max_k + 1));
        s->images = s->alloc<double>(2 * n * max_k);
        s->h = s->alloc<double>(max_k * (max_k + 1));
        double constants[4] = {1, -1, 0, 0};
        s->scalars = s->alloc(4, constants);
        ok(cudaMemcpyToSymbol(table, fluid, sizeof(table)));
        blas(cublasCreate(&s->handle));
        blas(cublasSetStream(s->handle, cudaStreamPerThread));
        blas(cublasSetPointerMode(s->handle, CUBLAS_POINTER_MODE_DEVICE));
        KERNEL(heads, n, a, true);
        ok(cudaDeviceSynchronize());
        *ptr = owned.release();
        ok(cudaGetLastError());
        return 0;
    } catch (const std::exception &e) {
        message = e.what();
        return -1;
    }
}
extern "C" void gpu_free(Solver *ptr) { delete ptr; }
extern "C" int gpu_level(Solver *s, int n, const int *row, const int *col, const double *w,
                         const int *parent, const int *map) {
    try {
        Level g{};
        g.n = n;
        g.m = row[n];
        g.row = s->alloc(n + 1, row);
        g.col = s->alloc(g.m, col);
        if (s->levels.empty()) {
            s->a.trans = s->alloc(g.m, w);
            s->a.off = s->alloc<B>(g.m);
        }
        if (parent) {
            g.parent = s->alloc(n, parent);
            g.map = s->alloc(g.m, map);
        }
        g.w = s->alloc<double>(g.m);
        g.diag = s->alloc<double>(n);
        g.rhs = s->alloc<double>(n);
        g.x = s->alloc<double>(n);
        g.tmp = s->alloc<double>(n);
        s->levels.push_back(g);
        if (!parent)
            fprintf(stderr, " device_buffer_bytes=%zu", s->allocated);
        ok(cudaGetLastError());
        return 0;
    } catch (const std::exception &e) {
        message = e.what();
        return -1;
    }
}
// Extrapolation only changes the initial Newton guess. Accumulation always
// uses the last accepted state, including on a retry.
__global__ void history(System a, bool accept, double ratio) {
    ROW;
    if (i >= a.n - 1)
        return;
    if (accept) {
        a.change[i] = a.state[i] - a.old[i];
        a.old[i] = a.state[i];
    } else {
        V u = a.old[i];
        if (ratio > 0.) {
            V v = a.change[i] * ratio;
            u.x += fmin(150., fmax(-150., v.x));
            u.y = fmax(0., fmin(1., u.y + fmin(0.04, fmax(-0.04, v.y))));
        }
        a.state[i] = u;
    }
}
extern "C" int gpu_history(Solver *s, bool accept, double ratio) {
    try {
        auto a = s->a;
        KERNEL(history, a.n, a, accept, ratio);
        if (accept)
            KERNEL(heads, a.n, a, false);
        ok(cudaGetLastError());
        return 0;
    } catch (const std::exception &e) {
        message = e.what();
        return -1;
    }
}
extern "C" int gpu_assemble(Solver *s, double dt, double target, Output *out) {
    try {
        auto a = s->a;
        ok(cudaMemsetAsync(a.out, 0, sizeof(Output)));
        KERNEL(evaluate, a.n, a);
        injection<<<1, 1>>>(a, s->levels[0], target);
        KERNEL(assemble, a.n, a, s->levels[0], dt);
        ok(cudaMemcpy(out, a.out, sizeof(Output), cudaMemcpyDeviceToHost));
        ok(cudaGetLastError());
        return 0;
    } catch (const std::exception &e) {
        message = e.what();
        return -1;
    }
}
extern "C" int gpu_solve(Solver *s, int k, double damping, double *rel) {
    try {
        if (k > max_k || k < 1)
            throw std::runtime_error("invalid Krylov dimension");
        for (size_t j = 0; j < s->levels.size(); j++) {
            auto a = s->levels[j];
            if (j + 1 < s->levels.size()) {
                auto b = s->levels[j + 1];
                ok(cudaMemsetAsync(b.diag, 0, b.n * sizeof(double)));
                ok(cudaMemsetAsync(b.w, 0, b.m * sizeof(double)));
                KERNEL(coarsen, a.n, a, b);
            }
            KERNEL(diagonal, a.n, a);
        }
        // Krylov launch shapes are fixed per restart length. Reuse the
        // captured kernels for all Newton steps, including the coarse grids.
        if (!s->graph[k]) {
            ok(cudaStreamBeginCapture(cudaStreamPerThread, cudaStreamCaptureModeThreadLocal));
            arnoldi(s, k);
            cudaGraph_t graph;
            ok(cudaStreamEndCapture(cudaStreamPerThread, &graph));
            auto status = cudaGraphInstantiate(&s->graph[k], graph, 0);
            cudaGraphDestroy(graph);
            ok(status);
        }
        ok(cudaGraphLaunch(s->graph[k], cudaStreamPerThread));
        // Only the small Hessenberg least-squares problem returns to the CPU.
        double h[max_k][max_k + 1], b[max_k + 1] = {}, beta = 0;
        ok(cudaMemcpy(h, s->h, sizeof(h), cudaMemcpyDeviceToHost));
        ok(cudaMemcpy(&beta, s->scalars + 3, sizeof(double), cudaMemcpyDeviceToHost));
        b[0] = beta;
        for (int j = 0; j < k; j++) {
            double r = std::hypot(h[j][j], h[j][j + 1]);
            if (!(r > 0)) {
                k = j;
                break;
            }
            double c = h[j][j] / r, t = h[j][j + 1] / r;
            b[j + 1] = -t * b[j];
            b[j] *= c;
            for (int l = j; l < k; l++) {
                double v = c * h[l][j] + t * h[l][j + 1];
                h[l][j + 1] = c * h[l][j + 1] - t * h[l][j];
                h[l][j] = v;
            }
        }
        *rel = fabs(b[k]) / std::max(1e-80, beta);
        if (k > 0) {
            for (int j = k - 1; j >= 0; j--) {
                for (int l = j + 1; l < k; l++)
                    b[j] -= h[l][j] * b[l];
                b[j] /= h[j][j];
            }
            ok(cudaMemcpy(s->h, b, sizeof(double) * k, cudaMemcpyHostToDevice));
            int n = 2 * s->a.n;
            blas(cublasDgemv(s->handle, CUBLAS_OP_N, n, k, s->scalars, s->images, n, s->h, 1,
                             s->scalars + 2, (double *)s->a.tmp, 1));
            KERNEL(update, s->a.n, s->a, s->a.tmp, damping);
        }
        ok(cudaGetLastError());
        return 0;
    } catch (const std::exception &e) {
        message = e.what();
        return -1;
    }
}
