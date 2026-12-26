#pragma once
// Passive SEA on an accepted METRIC timestep. Cell rows use the reservoir
// CSR, compacted to just incoming water fluxes. Each well adds a zero-volume
// mixing node. A cell may receive water from more than one well.
struct MetricTracer {
    int n, nodes;
    const int *row;
    const MetricWell *wells;
    const MetricPerf *perfs;
    double dt;
    double *mass, *diag, *x, *even, *odd, *inflow, *sum;
    int *end, *head, *col, *next, *owner;
};

// Same phase head, threshold and hydrostatic tie rule as assemble().
__global__ void tracer_cells(System a, const double *threshold, MetricTracer t) {
    CELL;
    if (i >= t.n)
        return;
    const Props &u = a.props[i];
    double diagonal = u.mass[1].v * a.pv[i];
    if (diagonal < 0.)
        diagonal = NAN;
    int end = a.row[i];
    for (int e = end; e < a.row[i + 1]; ++e) {
        if (a.trans[e] <= 0.)
            continue;
        const int j = a.col[e];
        const Props &v = a.props[j];
        double dp = metric_drop(u, v, 1, a.gravity[e]);
        if (fabs(dp) <= threshold[e])
            continue;
        dp -= copysign(threshold[e], dp);
        const bool up = fabs(dp) <= 1e-10 ? i < j : dp > 0.;
        double q = ((up ? u : v).mob[1].v * a.trans[e] * dp) * t.dt;
        if (q < 0.) {
            t.col[end] = j;
            t.inflow[end++] = -q;
        } else {
            diagonal += q;
        }
    }
    t.end[i] = end;
    t.head[i] = -1;
    t.diag[i] = diagonal;
}

__global__ void tracer_wells(MetricTracer t, bool gross) {
    CELL;
    if (i >= t.nodes - t.n)
        return;
    const MetricWell &w = t.wells[i];
    double diagonal = gross ? 0. : fmax(0., w.q.y) * t.dt;
    for (int p = w.begin; p < w.end; ++p) {
        int cell = t.perfs[p].cell;
        double q = t.perfs[p].q.y * t.dt;
        if (q < 0.) {
            diagonal -= q;
            t.owner[p] = t.n + i;
            t.next[p] = atomicExch(t.head + cell, p);
        } else {
            atomicAdd(t.diag + cell, q);
        }
    }
    t.diag[t.n + i] = diagonal;
}

__global__ void tracer_start(MetricTracer t, bool reuse) {
    CELL;
    double mass = 0.;
    if (i < t.nodes) {
        double d = t.diag[i];
        mass = t.mass[i];
        if ((!reuse && !isfinite(d)) || d < 0. || mass < 0.)
            mass = NAN;
        // A dry cell or idle well has zero concentration. Any nonzero
        // tracer arriving at such a node will fail the finite check.
        if (!reuse)
            t.diag[i] = d > 0. ? 1. / d : INFINITY;
        t.even[i] = mass == 0. ? 0. : mass * t.diag[i];
        t.x[i] = 0.;
    }
    warp_sum(t.sum, mass);
}

// Jacobi in residual form. Each correction sends a nonnegative quantity
// downstream. Its sum is the tracer amount still absent from the solution.
template <bool measure>
__global__ void tracer_sweep(MetricTracer t, const double *previous, double *next, bool gross) {
    CELL;
    double residual = 0.;
    if (i < t.nodes) {
        if (i < t.n) {
            for (int e = t.row[i]; e < t.end[i]; ++e)
                residual += t.inflow[e] * previous[t.col[e]];
            for (int p = t.head[i]; p >= 0; p = t.next[p])
                residual += (-t.perfs[p].q.y * t.dt) * previous[t.owner[p]];
        } else if (!gross) {
            const MetricWell &w = t.wells[i - t.n];
            for (int p = w.begin; p < w.end; ++p) {
                const MetricPerf &perf = t.perfs[p];
                if (perf.q.y > 0.)
                    residual += (perf.q.y * t.dt) * previous[perf.cell];
            }
        }
        t.x[i] += previous[i];
        next[i] = residual == 0. ? 0. : residual * t.diag[i];
        if constexpr (measure)
            if (!isfinite(t.x[i]) || !isfinite(next[i]))
                residual = NAN;
    }
    if constexpr (measure)
        warp_sum(t.sum + 1, residual);
}

__global__ void tracer_accept(System a, MetricTracer t) {
    CELL;
    if (i < t.n)
        t.mass[i] = a.pv[i] * a.props[i].mass[1].v * t.x[i];
}

// Allocate lazily for the first tracer-bearing injection. Scratch layout
// uses schedule capacities so mass survives changes in the active well set.
static MetricTracer tracer_storage(Solver *s, double dt) {
    int n = s->a.n, nnz = s->nnz;
    long long size = 1LL * n + s->max_nw;
    long long doubles = 5 * size + nnz + 2;
    long long indices = 2LL * n + nnz + 2LL * s->max_np;
    if (doubles > 2147483647 || indices > 2147483647)
        throw std::runtime_error("METRIC tracer graph exceeds i32");
    if (!s->metric_tracer) {
        s->metric_tracer_idx = s->alloc<int>(int(indices));
        s->metric_tracer = s->alloc<double>(int(doubles));
        check(cudaMemsetAsync(s->metric_tracer, 0, n * sizeof(double)));
    }
    double *v = s->metric_tracer;
    int *k = s->metric_tracer_idx;
    return {n, n + s->metric_nw, s->a.row, s->metric_wells, s->metric_perfs, dt,
            v, v + size, v + 2 * size, v + 3 * size, v + 4 * size, v + 5 * size,
            v + 5 * size + nnz, k, k + n, k + 2 * n, k + 2 * n + nnz,
            k + 2 * n + nnz + s->max_np};
}

// A newly constructed solver has no accepted tracer masses on the device.
// Only the cell segment persists. The next step supplies well sources.
extern "C" int bo_metric_restore_tracer(Solver *s, const double *mass, int n) {
    return guard([&] {
        if (n != s->a.n || !s->metric_damping || !mass)
            throw std::runtime_error("invalid METRIC tracer restart");
        auto t = tracer_storage(s, 0.);
        check(cudaMemcpy(t.mass, mass, n * sizeof(double), cudaMemcpyHostToDevice));
    });
}

// Gross mode fixes inflow concentration at WTRACER. Fluid returning to
// the well still contributes a cell sink but cannot change that source.
extern "C" int bo_metric_tracer(Solver *s, double dt, bool reuse, bool gross, const double *sources, int nw,
                                double *out, int n) {
    return guard([&] {
        if (n != s->a.n || nw != s->metric_nw || !s->metric_damping || !isfinite(dt) || dt <= 0.)
            throw std::runtime_error("invalid METRIC tracer step");
        auto t = tracer_storage(s, dt);
        if (nw)
            check(cudaMemcpy(t.mass + n, sources, nw * sizeof(double), cudaMemcpyHostToDevice));
        check(cudaMemsetAsync(t.sum, 0, 2 * sizeof(double)));
        // Within one accepted step every tracer shares the same graph,
        // inverse diagonal and mixing nodes, including stopped wells.
        if (!reuse) {
            tracer_cells<<<blocks(n), width>>>(s->a, s->threshold, t);
            if (nw)
                tracer_wells<<<blocks(nw), width>>>(t, gross);
        }
        int grid = blocks(t.nodes);
        tracer_start<<<grid, width>>>(t, reuse);
        for (int iter = 0; iter < 2048; iter += 16) {
            for (int k = 0; k < 16; k += 2) {
                tracer_sweep<false><<<grid, width>>>(t, t.even, t.odd, gross);
                if (k == 14)
                    tracer_sweep<true><<<grid, width>>>(t, t.odd, t.even, gross);
                else
                    tracer_sweep<false><<<grid, width>>>(t, t.odd, t.even, gross);
            }
            double sum[2];
            check(cudaMemcpy(sum, t.sum, sizeof(sum), cudaMemcpyDeviceToHost));
            if (!isfinite(sum[0]) || !isfinite(sum[1]))
                throw std::runtime_error("invalid water balance in CUDA SEA transport");
            if (sum[1] <= 1e-14 * sum[0]) {
                tracer_accept<<<blocks(n), width>>>(s->a, t);
                check(cudaMemcpy(out, t.x, t.nodes * sizeof(double), cudaMemcpyDeviceToHost));
                return;
            }
            check(cudaMemsetAsync(t.sum + 1, 0, sizeof(double)));
        }
        throw std::runtime_error("implicit CUDA SEA transport failed to converge");
    });
}
