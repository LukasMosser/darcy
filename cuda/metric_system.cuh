#pragma once
// Included inside namespace bo, after the shared reservoir and Krylov kernels.
#include "metric.cuh"

#include "metric_wells.cuh"
#include "metric_tracer.cuh"

static_assert(sizeof(WellTerm) == 104 && sizeof(MetricValues) == 64);

struct MetricDamping {
    double factor, last, previous;
    int iteration;
};

// normalize() has completed the global maximum before this kernel starts.
// Each attempt gets fresh history, including after a rejected timestep.
__global__ void select_damping(MetricDamping *d, const Summary *out, bool first) {
    if (first)
        *d = {1., INFINITY, INFINITY, 0};
    const double cnv = out->cnv;
    if (d->iteration > 2 && cnv > d->last * 1.1)
        d->factor = fmax(d->factor * 0.75, 0.4);
    else if (cnv < d->last * 0.35 && cnv < d->previous * 0.35)
        d->factor = 1.;
    d->previous = d->last;
    d->last = cnv;
    ++d->iteration;
}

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

__global__ void correct_metric(System a, const double *history, double damping,
                               const MetricDamping *device) {
    CELL;
    if (i < a.n)
        a.state[i] =
            metric_update(a.fluid.fluid, history, a.state[i], i, a.x[i],
                          device ? device->factor : damping, a.initial[i]);
}

// Transfer only the cell states needed by the next host well solve.
__global__ void gather_metric_probes(System a, State *out) {
    CELL;
    if (i < a.nprobe)
        out[i] = a.state[a.probe[i]];
}

__global__ void accepted_values(System a, MetricValues *out) {
    CELL;
    if (i < a.n) {
        const Props &v = a.props[i];
        out[i] = {{v.mass[0].v, v.mass[1].v, v.mass[2].v}, v.rs.v, v.rv.v,
                  {v.pressure[1].v, v.rho[1].v, v.mob[1].v}};
    }
}

extern "C" int bo_metric_setup(Solver *s, const double *tables, int length, const double *pv,
                               const double *trans, const double *gravity, const double *threshold,
                               int max_terms, const int *probe, int nprobe,
                               int max_nw, int max_np) {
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
        if (max_nw >= 0) {
            s->max_nw = max_nw;
            s->max_np = max_np;
            s->metric_wells = s->alloc<MetricWell>(max_nw);
            s->metric_perfs = s->alloc<MetricPerf>(max_np);
            s->metric_damping = s->alloc<MetricDamping>(1);
        }
        a.nprobe = nprobe;
        a.probe = s->alloc(nprobe, probe);
        s->metric_probes = s->alloc<State>(nprobe);
        a.props = s->alloc<Props>(a.n);
        a.state = s->alloc<State>(a.n);
        a.initial = s->alloc<V>(a.n);
    });
}

extern "C" int bo_metric_begin(Solver *s, const double *scanning, const V *mass) {
    return guard([&] {
        auto &a = s->a;
        check(cudaMemcpy(s->metric_history, scanning, 4 * a.n * sizeof(double),
                         cudaMemcpyHostToDevice));
        check(cudaMemcpy(a.initial, mass, a.n * sizeof(V), cudaMemcpyHostToDevice));
    });
}

// The well geometry, targets and accepted column are fixed for the
// attempted step. Local control switching and root solves stay on device.
extern "C" int bo_metric_controls(Solver *s, const MetricWell *w, int nw,
                                   const MetricPerf *p, int np) {
    return guard([&] {
        if (nw < 0 || nw > s->max_nw || np < 0 || np > s->max_np)
            throw std::runtime_error("invalid METRIC control count");
        s->metric_nw = nw;
        s->metric_np = np;
        if (nw)
            check(cudaMemcpy(s->metric_wells, w, nw * sizeof(*w), cudaMemcpyHostToDevice));
        if (np)
            check(cudaMemcpy(s->metric_perfs, p, np * sizeof(*p), cudaMemcpyHostToDevice));
    });
}

extern "C" int bo_metric_rates(Solver *s, MetricWell *w, int nw, MetricPerf *p, int np) {
    return guard([&] {
        if (nw != s->metric_nw || np != s->metric_np)
            throw std::runtime_error("invalid METRIC result size");
        if (nw)
            check(cudaMemcpy(w, s->metric_wells, nw * sizeof(*w), cudaMemcpyDeviceToHost));
        if (np)
            check(cudaMemcpy(p, s->metric_perfs, np * sizeof(*p), cudaMemcpyDeviceToHost));
    });
}

extern "C" int bo_metric_assemble(Solver *s, double dt, const State *state, const WellTerm *terms,
                                  int count, bool first, Summary *out) {
    return guard([&] {
        if (count < 0 || count > s->term_capacity)
            throw std::runtime_error("invalid metric well term count");
        auto a = s->a;
        check(cudaMemsetAsync(a.out, 0, sizeof(Summary)));
        if (state)
            check(cudaMemcpy(a.state, state, a.n * sizeof(State), cudaMemcpyHostToDevice));
        if (count)
            check(cudaMemcpy(s->terms, terms, count * sizeof(WellTerm), cudaMemcpyHostToDevice));
        metric_properties<<<blocks(a.n), width>>>(a, s->metric_history);
        assemble<<<blocks(a.n), width>>>(a, dt, s->threshold);
        if (count)
            scatter_wells<<<blocks(count), width>>>(a, s->terms, count);
        if (s->metric_nw)
            launch_metric_wells(s);
        normalize<<<blocks(a.n), width>>>(a, dt);
        if (s->metric_damping)
            select_damping<<<1, 1>>>(s->metric_damping, a.out, first);
        check(cudaMemcpy(out, a.out, sizeof(Summary), cudaMemcpyDeviceToHost));
    });
}

extern "C" int bo_metric_update(Solver *s, double damping, State *out, bool audit) {
    return guard([&] {
        auto a = s->a;
        correct_metric<<<blocks(a.n), width>>>(a, s->metric_history, damping, s->metric_damping);
        if (audit) {
            MetricDamping d;
            check(cudaMemcpy(&d, s->metric_damping, sizeof(d), cudaMemcpyDeviceToHost));
            if (d.factor != damping)
                throw std::runtime_error("METRIC damping differs from Rust");
            check(cudaMemcpy(out, a.state, a.n * sizeof(State), cudaMemcpyDeviceToHost));
        } else if (a.nprobe) {
            gather_metric_probes<<<blocks(a.nprobe), width>>>(a, s->metric_probes);
            check(cudaMemcpy(out, s->metric_probes, a.nprobe * sizeof(State),
                             cudaMemcpyDeviceToHost));
        } else {
            // Charge the completed correction to the update timer.
            check(cudaStreamSynchronize(nullptr));
        }
    });
}

extern "C" int bo_metric_values(Solver *s, MetricValues *out, State *state) {
    return guard([&] {
        auto a = s->a;
        accepted_values<<<blocks(a.n), width>>>(a, s->values);
        if (state)
            check(cudaMemcpy(state, a.state, a.n * sizeof(State), cudaMemcpyDeviceToHost));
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
