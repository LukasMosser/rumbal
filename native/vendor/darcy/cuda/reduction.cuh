// Block reduction AMG on a narrow algebraic graph. A block contains b
// consecutive pressure rows. b >= half-bandwidth implies nearest-block
// couplings only. Each level eliminates even (F) blocks and retains odd
// (C) blocks. A_FF is block diagonal, so ideal transfers need no truncation.
//
// In each block row we store [left, diagonal, right], column-major within
// each tile. After setup the F rows store [P_left, inv(D), P_right] and
// the C edges store the two restriction tiles.
#pragma once

__global__ void pressure_band(System a) {
    CELL;
    int b = a.mg.b;
    if (i >= a.mg.nb * b)
        return;
    int t = b * b;
    double *p = a.mg.op + (i / b) * 3 * t + i % b;
    if (i >= a.n) {
        p[t + (i % b) * b] = 1.;
        return;
    }
    for (int e = a.row[i]; e < a.row[i + 1]; ++e) {
        int j = a.col[e];
        p[(1 + j / b - i / b) * t + (j % b) * b] = pressure(a.a[e]);
    }
}

// One thread per tile entry. Gauss-Jordan elimination keeps each entry
// in a register, broadcasting the pivot row and column through shared memory.
__global__ void __launch_bounds__(1024) invert_f(double *level, int b, Summary *out) {
    __shared__ double row[32], col[32];
    __shared__ double l[1024], r[1024], inv[1024];
    int t = b * b, i = threadIdx.x, x = i % b, y = i / b;
    double *d = level + blockIdx.x * 6 * t;
    double v = d[t + i];
    l[i] = d[i];
    r[i] = d[2 * t + i];
    for (int k = 0; k < b; ++k) {
        if (x == k)
            row[y] = v;
        if (y == k)
            col[x] = v;
        __syncthreads();
        double pivot = row[k];
        if (!isfinite(pivot) || pivot == 0.) {
            if (i == 0)
                atomicExch(&out->bad, 4);
            return;
        }
        double left = x == k ? -1. : col[x], right = y == k ? 1. : row[y];
        v = (x == k || y == k ? 0. : v) - left * right / pivot;
        __syncthreads();
    }
    inv[i] = v;
    __syncthreads();
    double left = 0., right = 0.;
    for (int k = 0; k < b; k++) {
        double z = inv[k * b + x];
        left -= z * l[y * b + k];
        right -= z * r[y * b + k];
    }
    d[i] = left;
    d[t + i] = v;
    d[2 * t + i] = right;
}

// R = [-A_CF inv(A_FF), I], P = [-inv(A_FF) A_FC; I] in F,C
// ordering. R A P is the block tridiagonal Schur complement.
__global__ void __launch_bounds__(1024) schur(double *level, int n, int b) {
    int t = b * b, i = threadIdx.x, x = i % b, y = i / b;
    int j = blockIdx.x * 2 + 1;
    double *c = level + j * 3 * t;
    double *coarse = level + (n + blockIdx.x) * 3 * t;
    const double *left = c - 3 * t, *right = c + 3 * t;
    double d = c[t + i], l = 0., r = 0., rl = 0., rr = 0.;
    for (int k = 0; k < b; k++) {
        int u = k * b + x, v = y * b + k;
        double a = c[u];
        l += a * left[v];
        d += a * left[2 * t + v];
        rl -= a * left[t + v];
        if (j + 1 < n) {
            double z = c[2 * t + u];
            d += z * right[v];
            r += z * right[2 * t + v];
            rr -= z * right[t + v];
        }
    }
    __syncthreads(); // all C couplings have been read
    c[i] = rl;
    c[2 * t + i] = rr;
    coarse[i] = l;
    coarse[t + i] = d;
    coarse[2 * t + i] = r;
}

template <class Group> __device__ void reduce_cycle(Group g, System a, const V *src) {
    auto p = a.mg;
    const int b = p.b, t = b * b;
    EACH(i, p.nb * b) {
        V v = i < a.n ? src[i] : V{};
        p.rhs[i] = v.x + v.y + v.z;
    }
    g.sync();
    int off = 0, depth = 0;
    for (int n = p.nb; n > 1; n >>= 1) {
        EACH(i, (n / 2) * b) {
            int j = 2 * (i / b) + 1, r = i % b;
            const double *row = p.op + (off + j) * 3 * t + r;
            const double *f = p.rhs + (off + j) * b;
            double v = f[r];
#pragma unroll 8
            for (int k = 0; k < b; ++k) {
                v += row[k * b] * f[k - b];
                if (j + 1 < n)
                    v += row[2 * t + k * b] * f[k + b];
            }
            p.rhs[(off + n) * b + i] = v;
        }
        off += n;
        depth++;
        g.sync();
    }
    // Solve the last block and then prolong the correction with exact
    // relaxation at F points on every finer level.
    for (int level = depth; level >= 0; --level) {
        int n = p.nb >> level;
        EACH(i, n * b) {
            int j = i / b, r = i % b;
            const double *coarse = p.x + (off + n) * b;
            double v = 0.;
            if (j & 1) {
                v = coarse[(j / 2) * b + r];
            } else {
                const double *row = p.op + (off + j) * 3 * t + r;
                const double *f = p.rhs + (off + j) * b;
#pragma unroll 8
                for (int k = 0; k < b; k++) {
                    v += row[t + k * b] * f[k];
                    if (j > 0)
                        v += row[k * b] * coarse[(j / 2 - 1) * b + k];
                    if (j + 1 < n)
                        v += row[2 * t + k * b] * coarse[(j / 2) * b + k];
                }
            }
            p.x[off * b + i] = v;
        }
        g.sync();
        if (level)
            off -= p.nb >> (level - 1);
    }
}
