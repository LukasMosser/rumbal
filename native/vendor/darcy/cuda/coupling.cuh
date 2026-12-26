// Included in namespace bo. Each transaction stores only the next step's
// primary variables, component storage, dissolved gas limit and lagged heads.
// Matrix, Jacobian work vectors and fluid tables stay in the shared solver.
struct StartCell {
    State state;
    V mass;
    double limit;
};
struct PerfReport {
    double head;
    V q;
};
static_assert(sizeof(StartCell) == 64 && sizeof(PerfReport) == 32);
template <bool save>
__global__ void transaction(System a, int perfs, StartCell *cells) {
    CELL;
    if (i < a.n) {
        if (save)
            cells[i] = {a.state[i], a.initial[i], a.limit[i]};
        else {
            a.state[i] = cells[i].state;
            a.initial[i] = cells[i].mass;
            a.limit[i] = cells[i].limit;
        }
    }
    if (i < perfs) {
        double *head = reinterpret_cast<double *>(cells + a.n);
        if (save)
            head[i] = a.comp[i].head;
        else
            a.comp[i].head = head[i];
    }
}
extern "C" void bo_enable_producer_crossflow(Solver *s) { s->a.producer_crossflow = true; }
extern "C" int bo_snapshot(Solver *s, StartCell **out) {
    return guard([&] {
        auto a = s->a;
        StartCell *p;
        check(cudaMalloc(&p, sizeof(StartCell) * a.n + sizeof(double) * s->perfs));
        // bo_begin(false) prepared the next storage and head in this stream.
        transaction<true><<<blocks(std::max(a.n, s->perfs)), width>>>(a, s->perfs, p);
        auto status = cudaGetLastError();
        if (status == cudaSuccess)
            status = cudaStreamSynchronize(nullptr);
        if (status != cudaSuccess) {
            cudaFree(p);
            check(status);
        }
        *out = p;
    });
}
extern "C" void bo_release_snapshot(StartCell *cells) { cudaFree(cells); }
extern "C" int bo_restore(Solver *s, StartCell *cells) {
    return guard([&] {
        auto a = s->a;
        check(cudaMemsetAsync(a.out, 0, sizeof(Summary)));
        transaction<false><<<blocks(std::max(a.n, s->perfs)), width>>>(a, s->perfs, cells);
        // properties, well_system and assemble overwrite all other scratch.
    });
}
extern "C" int bo_perforations(Solver *s, PerfReport *out) {
    static_assert(offsetof(Completion, q) == offsetof(Completion, head) + sizeof(double));
    return guard([&] {
        if (s->perfs)
            check(cudaMemcpy2D(out, sizeof(PerfReport), &s->a.comp[0].head, sizeof(Completion),
                               sizeof(PerfReport), s->perfs, cudaMemcpyDeviceToHost));
    });
}
