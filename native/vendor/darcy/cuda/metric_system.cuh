#pragma once
// Included inside namespace bo, after the shared reservoir and Krylov kernels.
#include "metric.cuh"

static_assert(sizeof(WellTerm) == 104 && sizeof(MetricValues) == 40);

__global__ void metric_properties(System a, const double *scanning) {
    CELL;
    if (i < a.n)
        a.props[i] = metric_eval(a.fluid.fluid, scanning, a.state[i], i);
}

// Rust eliminates each small well locally and combines contributions to
// shared slots before upload. Only the diagonal entries carry a source term.
__global__ void scatter_wells(System a, const WellTerm *terms, int count) {
    CELL;
    if (i >= count)
        return;
    const auto &term = terms[i];
    if (term.row >= 0)
        a.rhs[term.row] += term.rhs;
    for (int k = 0; k < 3; ++k)
        a.a[term.slot][k] += term.block.r[k];
}

__global__ void accepted_values(System a, MetricValues *out) {
    CELL;
    if (i < a.n) {
        const Props &v = a.props[i];
        out[i] = {{v.mass[0].v, v.mass[1].v, v.mass[2].v}, v.rs.v, v.rv.v};
    }
}

extern "C" int bo_metric_setup(Solver *s, const double *tables, int length, const double *pv,
                               const double *trans, const double *gravity, const double *threshold,
                               int max_terms) {
    return guard([&] {
        auto &a = s->a;
        a.fluid = Fluid{s->alloc(length, tables)};
        a.pv = s->alloc(a.n, pv);
        a.trans = s->alloc(s->nnz, trans);
        a.gravity = s->alloc(s->nnz, gravity);
        s->threshold = s->alloc(s->nnz, threshold);
        s->metric_history = s->alloc<double>(4 * a.n);
        s->term_capacity = max_terms;
        s->terms = s->alloc<WellTerm>(max_terms);
        s->values = s->alloc<MetricValues>(a.n);
        a.props = s->alloc<Props>(a.n);
        a.state = s->alloc<State>(a.n);
        a.initial = s->alloc<V>(a.n);
    });
}

extern "C" int bo_metric_begin(Solver *s, const double *scanning, const V *mass) {
    return guard([&] {
        auto &a = s->a;
        check(cudaMemcpy(s->metric_history, scanning, 4 * a.n * sizeof(double), cudaMemcpyHostToDevice));
        check(cudaMemcpy(a.initial, mass, a.n * sizeof(V), cudaMemcpyHostToDevice));
    });
}

extern "C" int bo_metric_assemble(Solver *s, double dt, const State *state, const WellTerm *terms,
                                  int count, Summary *out) {
    return guard([&] {
        if (count < 0 || count > s->term_capacity)
            throw std::runtime_error("invalid metric well term count");
        auto a = s->a;
        check(cudaMemsetAsync(a.out, 0, sizeof(Summary)));
        check(cudaMemcpy(a.state, state, a.n * sizeof(State), cudaMemcpyHostToDevice));
        if (count)
            check(cudaMemcpy(s->terms, terms, count * sizeof(WellTerm), cudaMemcpyHostToDevice));
        metric_properties<<<blocks(a.n), width>>>(a, s->metric_history);
        assemble<<<blocks(a.n), width>>>(a, dt, s->threshold);
        if (count)
            scatter_wells<<<blocks(count), width>>>(a, s->terms, count);
        normalize<<<blocks(a.n), width>>>(a, dt);
        check(cudaMemcpy(out, a.out, sizeof(Summary), cudaMemcpyDeviceToHost));
    });
}

extern "C" int bo_metric_values(Solver *s, MetricValues *out) {
    return guard([&] {
        auto a = s->a;
        accepted_values<<<blocks(a.n), width>>>(a, s->values);
        check(cudaMemcpy(out, s->values, a.n * sizeof(MetricValues), cudaMemcpyDeviceToHost));
    });
}

// Only the explicit verification mode reads the full linear system back.
extern "C" int bo_metric_copy(Solver *s, Mat *blocks_out, V *rhs) {
    return guard([&] {
        check(cudaMemcpy(blocks_out, s->a.a, s->nnz * sizeof(Mat), cudaMemcpyDeviceToHost));
        check(cudaMemcpy(rhs, s->a.rhs, s->a.n * sizeof(V), cudaMemcpyDeviceToHost));
    });
}
