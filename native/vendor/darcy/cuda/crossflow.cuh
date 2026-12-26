// Included inside namespace bo. See src/well/crossflow.rs. Keep one local
// forward derivative block at a time, independent of the completion count.
struct Stream {
    D q[3];
};

__device__ inline D active_derivative(D x, bool local) { return local ? x : c(x.v); }

__device__ inline Stream positive_stream(const System &a, Control w, D bhp, int col) {
    Stream mix{};
    for (int j = w.begin; j < w.end; ++j) {
        const Completion &p = a.comp[j];
        if (p.p.v <= bhp.v)
            continue;
        D dp = active_derivative(p.p, col == j) - bhp;
#pragma unroll
        for (int k = 0; k < 3; ++k)
            mix.q[k] += active_derivative(p.coef[k], col == j) * dp;
    }
    return mix;
}

// Q_return = Q_in * (WI * total mobility * drawdown) / reservoir volume(Q_in).
__device__ inline bool mixed_flux(const System &a, int j, D bhp, const Stream &mix, int col,
                                  Stream &out) {
    const Completion &p = a.comp[j];
    bool local = col == j;
    D dp = active_derivative(p.p, local) - bhp;
    if (dp.v > 0.) {
#pragma unroll
        for (int k = 0; k < 3; ++k)
            out.q[k] = active_derivative(p.coef[k], local) * dp;
        return true;
    }
    const Props &v = a.props[a.perf[j].i];
    D rs = active_derivative(v.rs, local), rv = active_derivative(v.rv, local);
    D det = 1. - rs * rv;
    if (det.v <= 0.)
        return false;
    D bo = active_derivative(v.b[0], local), bw = active_derivative(v.b[1], local),
      bg = active_derivative(v.b[2], local);
    D volume = ((mix.q[0] - rv * mix.q[2]) / bo + (mix.q[2] - rs * mix.q[0]) / bg) / det +
               mix.q[1] / bw;
    if (volume.v <= 0. || !isfinite(volume.v))
        return false;
    D m = v.mob[0] / v.b[0] + v.mob[1] / v.b[1] + v.mob[2] / v.b[2];
    D fraction = active_derivative(m, local) * a.wi[j] * dp / volume;
#pragma unroll
    for (int k = 0; k < 3; ++k)
        out.q[k] = mix.q[k] * fraction;
    return true;
}

__device__ inline bool net_stream(const System &a, Control w, D bhp, int col, Stream &net) {
    Stream mix = positive_stream(a, w, bhp, col);
    net = mix;
    if (mix.q[0].v == 0. && mix.q[1].v == 0. && mix.q[2].v == 0.)
        return true;
    for (int j = w.begin; j < w.end; ++j) {
        if (a.comp[j].p.v > bhp.v)
            continue;
        Stream q;
        if (!mixed_flux(a, j, bhp, mix, col, q))
            return false;
#pragma unroll
        for (int k = 0; k < 3; ++k)
            net.q[k] += q.q[k];
    }
    return true;
}

template <bool predict>
__device__ bool mixed_producer(const System &a, Control w, Well &out) {
    double low = w.bhp, high = out.bhp;
    Stream net;
    if (!net_stream(a, w, c(low), -1, net))
        return false;
    if (net.q[0].v <= 0. && net.q[1].v <= 0. && net.q[2].v <= 0.) {
        out.bhp = low; // Producer cannot supply net injection.
        return true;
    }
    int k = w.phase;
    bool controlled = high > low && net.q[k].v > w.rate;
    if (controlled) {
        for (int iter = 0; iter < 64; ++iter) {
            double mid = low + .5 * (high - low);
            if (mid == low || mid == high)
                break;
            if (!net_stream(a, w, c(mid), -1, net))
                return false;
            if (net.q[k].v > w.rate)
                low = mid;
            else
                high = mid;
        }
    }
    out.bhp = low;
    Stream mix = positive_stream(a, w, c(low), -1);
    for (int j = w.begin; j < w.end; ++j) {
        Stream flux;
        if (!mixed_flux(a, j, c(low), mix, -1, flux))
            return false;
        V q{flux.q[0].v, flux.q[1].v, flux.q[2].v};
        a.comp[j].q = q;
        out.q += q;
        if constexpr (!predict)
            accumulate(a.rhs[a.perf[j].i], q);
    }
    if constexpr (predict)
        return true;

    // Differentiate the net rate equation, including changing composition
    // and conversion at each returning perforation, then scatter all blocks.
    double slope = 0.;
    if (controlled) {
        if (!net_stream(a, w, D{low, {1., 0., 0.}}, -1, net))
            return false;
        slope = net.q[k].d.x;
        if (!isfinite(slope) || slope >= 0.)
            return false;
    }
    for (int h = w.begin; h < w.end; ++h) {
        D bhp = c(low);
        if (controlled) {
            if (!net_stream(a, w, bhp, h, net))
                return false;
            bhp.d = net.q[k].d * (-1. / slope);
        }
        Stream differentiated = positive_stream(a, w, bhp, h);
        int col = a.perf[h].i;
        for (int j = w.begin; j < w.end; ++j) {
            int row = a.perf[j].i;
            int e = a.row[row];
            while (e < a.row[row + 1] && a.col[e] < col)
                ++e;
            Stream q;
            if (e == a.row[row + 1] || a.col[e] != col ||
                !mixed_flux(a, j, bhp, differentiated, h, q))
                return false;
#pragma unroll
            for (int l = 0; l < 3; ++l)
                accumulate(a.a[e][l], q.q[l].d);
        }
    }
    return true;
}
