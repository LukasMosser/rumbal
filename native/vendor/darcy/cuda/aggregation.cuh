// Piecewise-constant aggregation AMG for graphs with wide pressure bands.
// A level owns one vector for each Jacobi buffer. Numeric setup gathers
// entries by coarse edge, avoiding order-dependent floating-point atomics.
#pragma once

__global__ void extract_sparse(System a, AggLevel fine) {
    CELL;
    if (i < fine.nnz)
        fine.a[i] = pressure(a.a[i]);
}
__global__ void galerkin(AggLevel f, AggLevel c) {
    CELL;
    if (i >= c.nnz)
        return;
    double value = 0.;
    for (int k = c.entries.ptr[i]; k < c.entries.ptr[i + 1]; k++)
        value += f.a[c.entries.idx[k]];
    c.a[i] = value;
}
__global__ void weights(AggLevel l, Summary *out) {
    CELL;
    if (i >= l.n)
        return;
    double diag = 0., norm = 0.;
    for (int k = l.row[i]; k < l.row[i + 1]; k++) {
        norm += fabs(l.a[k]);
        if (l.col[k] == i)
            diag = l.a[k];
    }
    if (!(diag > 0.) || !isfinite(norm))
        atomicExch(&out->bad, 4);
    l.weight[i] = fmin(0.75 / diag, 1.5 / norm);
}

// The terminal level has at most 64 rows. Reuse the inverse for every
// application of the V-cycle in the current Newton solve.
__global__ void coarse_inverse(AggLevel c, double *inverse, Summary *out) {
    __shared__ double dense[64 * 64], row[64], col[64];
    const int n = c.n;
    EACH(k, n * n) dense[k] = 0.;
    __syncthreads();
    EACH(i, n) for (int k = c.row[i]; k < c.row[i + 1]; k++) dense[n * i + c.col[k]] = c.a[k];
    __syncthreads();
    for (int k = 0; k < n; k++) {
        EACH(i, n) {
            row[i] = dense[n * k + i];
            col[i] = dense[n * i + k];
        }
        __syncthreads();
        double pivot = row[k];
        if (!isfinite(pivot) || pivot == 0.) {
            if (threadIdx.x == 0)
                atomicExch(&out->bad, 4);
            return;
        }
        EACH(t, n * n) {
            int i = t / n, j = t % n;
            dense[t] = (i == k || j == k ? 0. : dense[t]) -
                       (i == k ? -1. : col[i]) * (j == k ? 1. : row[j]) / pivot;
        }
        __syncthreads();
    }
    EACH(k, n * n) inverse[k] = dense[k];
}

__device__ inline double residual(AggLevel l, int i, const double *x) {
    double d = l.rhs[i];
    for (int k = l.row[i]; k < l.row[i + 1]; k++)
        d -= l.a[k] * x[l.col[k]];
    return d;
}

template <class Group> __device__ void aggregate_cycle(Group g, System a, const V *src) {
    auto p = a.mg;
    EACH(i, a.n) {
        V v = src[i];
        p.rhs[i] = v.x + v.y + v.z;
    }
    g.sync();
    for (int k = 0; k < p.levels - 1; k++) {
        AggLevel f = p.graph[k], c = p.graph[k + 1];
        EACH(i, f.n) f.tmp[i] = f.rhs[i] * f.weight[i];
        g.sync();
        EACH(i, f.n) f.x[i] = f.tmp[i] + f.weight[i] * residual(f, i, f.tmp);
        g.sync();
        EACH(i, f.n) f.tmp[i] = residual(f, i, f.x);
        g.sync();
        EACH(i, c.n) {
            double v = 0.;
            for (int j = c.children.ptr[i]; j < c.children.ptr[i + 1]; j++)
                v += f.tmp[c.children.idx[j]];
            c.rhs[i] = v;
        }
        g.sync();
    }
    AggLevel last = p.graph[p.levels - 1];
    EACH(i, last.n) {
        double v = 0.;
        for (int j = 0; j < last.n; j++)
            v += p.op[i * last.n + j] * last.rhs[j];
        last.x[i] = v;
    }
    g.sync();
    for (int k = p.levels - 2; k >= 0; k--) {
        AggLevel f = p.graph[k], c = p.graph[k + 1];
        EACH(i, f.n) f.x[i] += c.x[f.parent[i]];
        g.sync();
        EACH(i, f.n) f.tmp[i] = f.x[i] + f.weight[i] * residual(f, i, f.x);
        g.sync();
        EACH(i, f.n) f.x[i] = f.tmp[i] + f.weight[i] * residual(f, i, f.tmp);
        g.sync();
    }
}
