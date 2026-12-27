#pragma once
// Included inside namespace bo after metric.cuh. The host provides one
// accepted column and one set of conversion conditions per timestep attempt.
// Layout shared with src/corner/wells/device.rs.
struct MetricWell {
    int begin, end, mode, limited;
    double target, limit, datum, bhp;
    V field, q;
    double root, slope;
};
struct MetricPerf {
    int cell, pad;
    double wi, depth, head;
    V q, partial;
};
static_assert(sizeof(MetricWell) == 112 && sizeof(MetricPerf) == 80);

struct MetricStream {
    D oil, water, gas;
    __device__ D component(int k) const { return k == 0 ? oil : (k == 1 ? water : gas); }
    __device__ D volume(D bo, D bw, D bg, D rs, D rv) const {
        return ((oil - rv * gas) / bo + (gas - rs * oil) / bg) / (1. - rs * rv) + water / bw;
    }

    // Flash the surface stream at the conversion pressure, clipping the
    // solution ratios separately for observed and predicted production.
    __device__ D voidage(Fluid f, V field) const {
        D rs = oil.v > 0. && gas.v < field.y * oil.v ? gas / oil : c(field.y);
        D rv = gas.v > 0. && oil.v < field.z * gas.v ? oil / gas : c(field.z);
        D p = c(field.x);
        return volume(metric_undersaturated(f, p, rs).b, f.water_pvt(p).b, f.gas_pvt(p, rv).b, rs, rv);
    }
};

// A newly opened well has no previous accepted pressure or composition.
// Flash the predicted column once, descending in reverse completion order
// to preserve the old heads on both sides of the current segment.
__device__ void metric_predict_heads(const Props *props, Fluid f, const MetricWell &w,
                                     MetricPerf *perf) {
    V flow{};
    for (int j = w.end - 1; j >= w.begin; --j) {
        MetricPerf &p = perf[j];
        double above = j == w.begin ? 0. : perf[j - 1].head;
        double depth = j == w.begin ? w.datum : perf[j - 1].depth;
        flow += p.q;
        V q{fabs(flow.x), fabs(flow.y), fabs(flow.z)};
        double rho;
        if (fmax(q.x, fmax(q.y, q.z)) < 1e-12) {
            const Props &v = props[p.cell];
            if (w.mode > 0) {
                D pressure = v.pressure[0];
                rho = w.mode == 1 ? f.fluid[Fluid::RhoW] * f.water_pvt(pressure).b.v
                                  : f.fluid[Fluid::RhoG] * f.gas_pvt(pressure, c(0.)).b.v;
            } else {
                double mass = 0., total = 0.;
                for (int k = 0; k < 3; ++k) {
                    double mobility = v.mob[k].v / v.b[k].v;
                    mass += v.rho[k].v * mobility;
                    total += mobility;
                }
                rho = total > 0. ? mass / total : v.rho[0].v;
            }
        } else {
            D pressure = c(w.bhp + (above + p.head) * .5);
            V limits{pressure.v, f.sat_rs(pressure).v, f.sat_rv(pressure).v};
            double mass = dot(q, V{f.fluid[Fluid::RhoO], f.fluid[Fluid::RhoW], f.fluid[Fluid::RhoG]});
            MetricStream stream{c(q.x), c(q.y), c(q.z)};
            if (w.mode == 1) {
                // Water supply has zero surface GOR. Only the phase split
                // uses the local crossflow composition (see Well::heads).
                D rs = c(q.x > 0. ? fmin(q.z / q.x, limits.y) : limits.y);
                D rv = c(q.z > 0. ? fmin(q.x / q.z, limits.z) : limits.z);
                rho = mass / stream.volume(metric_undersaturated(f, pressure, c(0.)).b,
                                           f.water_pvt(pressure).b, f.gas_pvt(pressure, c(0.)).b,
                                           rs, rv).v;
            } else {
                rho = mass / stream.voidage(f, limits).v;
            }
        }
        p.head = (p.depth - depth) * (9.80665 / 1e5) * rho;
    }
    double head = 0.;
    for (int j = w.begin; j < w.end; ++j)
        perf[j].head = (head += perf[j].head);
}

// Differentiate with respect to either the local scalar root or the three
// primaries of one reservoir cell. Other completions contribute values only.
__device__ inline D metric_local(D x, bool active) { return active ? x : c(x.v); }
__device__ inline MetricStream metric_inflow(const Props &v, bool active, D dp, double wi) {
    return {metric_local(v.mob[0] + v.rv * v.mob[2], active) * dp * wi,
            metric_local(v.mob[1], active) * dp * wi,
            metric_local(v.mob[2] + v.rs * v.mob[0], active) * dp * wi};
}
__device__ inline D metric_backflow(const Props &v, bool active, D dp, double wi,
                                    const MetricStream &mix) {
    D mob = v.mob[0] / v.b[0] + v.mob[1] / v.b[1] + v.mob[2] / v.b[2];
    D vol = mix.volume(metric_local(v.b[0], active), metric_local(v.b[1], active),
                       metric_local(v.b[2], active), metric_local(v.rs, active),
                       metric_local(v.rv, active));
    return metric_local(mob, active) * dp * wi / vol;
}
__device__ inline void metric_store(MetricPerf &p, const MetricStream &q) {
    p.q = {q.oil.v, q.water.v, q.gas.v};
    p.partial = {q.oil.d.x, q.water.d.x, q.gas.d.x};
}

// The injected surface stream mixes with all positive inflows before
// backflow into any lower-pressure completion. Only the scalar solve
// writes completion rates and their partial derivatives wrt the root.
template <bool scalar>
__device__ D metric_rates(const Props *props, Fluid f, const MetricWell &w, MetricPerf *perf,
                          D x, int column, MetricStream &mix) {
    D bhp = w.limited && w.mode > 0 ? c(w.limit) : x;
    D stream = w.limited ? -x : c(w.target);
    mix = {c(0.), w.mode == 1 ? stream : c(0.), w.mode == 2 ? stream : c(0.)};
    for (int j = w.begin; j < w.end; ++j) {
        MetricPerf &p = perf[j];
        const Props &v = props[p.cell];
        bool active = !scalar && p.cell == column;
        D dp = metric_local(v.pressure[0], active) - p.head - bhp;
        if (dp.v >= 0.) {
            MetricStream q = metric_inflow(v, active, dp, p.wi);
            if constexpr (scalar)
                metric_store(p, q);
            mix.oil += q.oil;
            mix.water += q.water;
            mix.gas += q.gas;
        }
    }
    D fraction = c(1.);
    for (int j = w.begin; j < w.end; ++j) {
        MetricPerf &p = perf[j];
        const Props &v = props[p.cell];
        bool active = !scalar && p.cell == column;
        D dp = metric_local(v.pressure[0], active) - p.head - bhp;
        if (dp.v < 0.) {
            D back = metric_backflow(v, active, dp, p.wi, mix);
            if constexpr (scalar)
                metric_store(p, {mix.oil * back, mix.water * back, mix.gas * back});
            fraction += back;
        }
    }
    if (w.mode > 0)
        return mix.component(w.mode) * fraction;
    // Direct targets share the Production discriminants in wells.rs.
    // A binding producer BHP floor fixes pressure in the AD system.
    if (w.limited)
        return c(w.limit) - x;
    D rate;
    switch (w.mode) {
        case 0: rate = mix.oil + mix.water + mix.gas; break;
        case -2: rate = mix.oil; break;
        case -3: rate = mix.water; break;
        case -4: rate = mix.gas; break;
        case -5: rate = mix.oil + mix.water; break;
        default: rate = mix.voidage(f, w.field); break;
    }
    return rate * fraction - w.target;
}

// Pressure and non-return constraints are simultaneously active. The next
// assembly always re-tests the requested rate. No reservoir derivatives.
__device__ bool metric_no_delivery(MetricWell &w, MetricPerf *perf) {
    w.limited = 1;
    w.bhp = w.limit;
    w.q = {};
    w.root = w.slope = 0.;
    for (int j = w.begin; j < w.end; ++j)
        perf[j].q = {};
    return true;
}

// Bracket the pressure root at each assembly. If the requested injection
// cannot be delivered, hold BHP fixed and solve for the signed rate.
__device__ bool metric_well_solve(const Props *props, Fluid f, MetricWell &w, MetricPerf *perf) {
    double lo = INFINITY, hi = -INFINITY;
    for (int j = w.begin; j < w.end; ++j) {
        double p = props[perf[j].cell].pressure[0].v - perf[j].head;
        lo = fmin(lo, p);
        hi = fmax(hi, p);
    }
    MetricStream mix;
    w.limited = 0;
    if (w.mode > 0) {
        double max_pressure = hi;
        hi = w.limit;
        if (metric_rates<true>(props, f, w, perf, c(hi), -1, mix).v > 0.) {
            w.limited = 1;
            if (max_pressure > w.limit) {
                metric_rates<true>(props, f, w, perf, c(0.), -1, mix);
                double net = 0.;
                for (int j = w.begin; j < w.end; ++j)
                    for (int k = 0; k < 3; ++k)
                        net += perf[j].q[k];
                if (net >= 0.)
                    return metric_no_delivery(w, perf);
            }
            lo = -w.target;
            hi = 0.;
        }
    } else if (w.mode < 0) {
        lo = w.limit;
        if (hi <= lo)
            return metric_no_delivery(w, perf);
        if (metric_rates<true>(props, f, w, perf, c(lo), -1, mix).v <= 0.) {
            w.limited = 1;
            hi = lo;
        }
    }
    double x = (lo + hi) * .5;
    for (int it = 0; it < 50; ++it) {
        D error = metric_rates<true>(props, f, w, perf, D{x, {1., 0., 0.}}, -1, mix);
        double slope = error.d.x;
        if (!isfinite(error.v) || !isfinite(slope))
            return false;
        // A mixed-stream crossflow residual need not be monotone
        // across a flow reversal. Bisect until Newton is safe again.
        if (slope < 0. && (fabs(error.v) <= 1e-9 || fabs(error.v / slope) < 1e-12)) {
            w.root = x;
            w.slope = slope;
            w.bhp = w.limited ? w.limit : x;
            w.q = {};
            V gross{};
            for (int j = w.begin; j < w.end; ++j) {
                V q = perf[j].q;
                w.q += q;
                gross += V{fabs(q.x), fabs(q.y), fabs(q.z)};
            }
            // A vanishing injected fraction can otherwise look like a root
            // even though other components are produced at the pressure cap.
            if (w.limited && w.mode < 0)
                for (int k = 0; k < 3; ++k)
                    if (w.q[k] < -1e-8)
                        return metric_no_delivery(w, perf);
            if (w.limited && w.mode > 0)
                for (int k = 0; k < 3; ++k)
                    if (fabs(w.q[k] - (k == w.mode ? x : 0.)) > 1e-7 * fmax(1., gross[k]))
                        return false;
            if (w.mode == 0)
                w.q = {};
            return true;
        }
        if (hi - lo < 1e-13)
            return false;
        if (error.v > 0.)
            lo = x;
        else
            hi = x;
        double next = slope < 0. ? x - error.v / slope : (lo + hi) * .5;
        x = lo < next && next < hi ? next : (lo + hi) * .5;
    }
    return false;
}

__device__ inline int metric_slot(System a, int row, int col) {
    int lo = a.row[row], end = a.row[row + 1], hi = end;
    while (lo < hi) {
        int mid = lo + (hi - lo) / 2;
        if (a.col[mid] < col)
            lo = mid + 1;
        else
            hi = mid;
    }
    return lo < end && a.col[lo] == col ? lo : -1;
}

// One block per well. Lane zero solves the scalar constraint. Each lane
// then differentiates one column of the eliminated system, including the
// mixed-stream composition change at all backflowing connections.
__global__ void metric_well_system(System a, MetricWell *wells, MetricPerf *perf) {
    MetricWell &w = wells[blockIdx.x];
    const double *tables = a.fluid.fluid;
    Fluid f{tables + int(tables[3 + perf[w.begin].cell])};
    __shared__ bool solved;
    if (threadIdx.x == 0) {
        bool start = w.bhp == 0. && w.mode != 0;
        solved = metric_well_solve(a.props, f, w, perf);
        if (solved && start) {
            metric_predict_heads(a.props, f, w, perf);
            solved = metric_well_solve(a.props, f, w, perf);
        }
        if (!solved)
            atomicExch(&a.out->bad, 3);
    }
    __syncthreads();
    if (!solved || w.slope == 0.)
        return;
    for (int j = w.begin + threadIdx.x; j < w.end; j += blockDim.x) {
        int col = perf[j].cell;
        accumulate(a.rhs[col], perf[j].q);
        MetricStream mix;
        D e = metric_rates<false>(a.props, f, w, perf, c(w.root), col, mix);
        V dx = e.d * (-1. / w.slope);
        for (int i = w.begin; i < w.end; ++i) {
            const MetricPerf &p = perf[i];
            const Props &v = a.props[p.cell];
            bool active = p.cell == col;
            D dp = metric_local(v.pressure[0], active) - p.head - w.bhp;
            MetricStream q;
            if (dp.v >= 0.) {
                q = metric_inflow(v, active, dp, p.wi);
            } else {
                D back = metric_backflow(v, active, dp, p.wi, mix);
                q = {mix.oil * back, mix.water * back, mix.gas * back};
            }
            int slot = metric_slot(a, p.cell, col);
            if (slot < 0) {
                atomicExch(&a.out->bad, 2);
                return;
            }
            for (int k = 0; k < 3; ++k)
                accumulate(a.a[slot][k], q.component(k).d + dx * p.partial[k]);
        }
    }
}

static void launch_metric_wells(Solver *s) {
    if (s->metric_nw)
        metric_well_system<<<s->metric_nw, 32>>>(s->a, s->metric_wells, s->metric_perfs);
}
