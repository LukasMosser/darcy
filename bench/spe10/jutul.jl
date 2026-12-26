# SPE10 model 2. Keep only scalar well summaries and current solver state.
const START = time_ns()
using JutulDarcy, Jutul, LinearAlgebra, JSON
BLAS.set_num_threads(1)

function emit(event; kw...)
    elapsed_s = (time_ns() - START)/1e9
    println("DARCY ", JSON.json((; event, elapsed_s, rss_bytes=Sys.maxrss(), kw...)))
    flush(stdout)
end

function pressure(pv, p, sw)
    total = weight = 0.0
    @inbounds for i in eachindex(pv)
        w = pv[i]*(1.0 - Jutul.value(sw[1, i]))
        total += w*Jutul.value(p[i])
        weight += w
    end
    return total/weight
end

function run_deck(path)
    emit("startup"; cpu=Sys.cpu_info()[1].model, julia=string(VERSION),
         jutuldarcy=string(pkgversion(JutulDarcy)), threads=Threads.nthreads())
    t0 = time_ns()
    case, input = setup_case_from_data_file(path; include_data=true)
    pv = JutulDarcy.pore_volume(JutulDarcy.reservoir_domain(case.model))
    units = Jutul.all_units()
    day = units[:day]
    psi = units[:psi]
    stb = units[:stb]
    times = cumsum(case.dt)
    # JutulDarcy 0.3.10 parses RESV but throws in check_well_limit(:resv_rate).
    # This deck has one water injector in a single PVT region. Convert its
    # reservoir rate to the equivalent surface rate. Jutul activates new
    # targets when a new report interval starts, using the last report's FPR.
    # Preserve both the rate limit and the pressure limit when controls switch.
    force = case.forces isa AbstractVector ? first(case.forces) : case.forces
    facility = force[:Facility]
    ctrl = facility.control[:WI01]
    @assert ctrl.target isa JutulDarcy.TotalReservoirRateTarget
    @assert first(ctrl.injection_mixture) == 1
    max_bhp = facility.limits[:WI01].bhp
    pref, bw, cw = only(input["PROPS"]["PVTW"])
    function update_injection!(p)
        dp = (p-pref)*cw
        q = ctrl.target.value * (1 + dp + dp^2/2) / bw
        facility.control[:WI01] = JutulDarcy.replace_target(ctrl, JutulDarcy.TotalRateTarget(q))
        facility.limits[:WI01] = (rate=q, bhp=max_bhp)
    end
    s0 = case.state0[:Reservoir]
    update_injection!(pressure(pv, s0[:Pressure], s0[:Saturations]))
    emit("parsed"; active=length(pv), days=times[end]/day, reports=length(times),
         setup_s=(time_ns() - t0)/1e9)
    next_report = 1
    steps = rejects = newtons = linear = 0
    elapsed = oil = water = injected = 0.0
    wells = (:OP01, :OP02, :OP03, :OP04)
    start_solve = time_ns()
    function hook(done, report, sim, dt, forces, max_iter, cfg)
        stats = Jutul.stats_ministep(report[:steps])
        newtons += stats.newtons
        linear += stats.linear_iterations
        if !done
            rejects += 1
            emit("rejected"; day=elapsed/day, dt=dt/day, rejects, newtons, linear)
            return done, report
        end
        steps += 1
        elapsed += dt
        state = sim.storage.state
        q(w, type) = Jutul.value(JutulDarcy.compute_well_qoi(case.model, state, forces, w, type))
        oil_rates = map(w -> -q(w, :orat)/stb, wells)
        water_rates = map(w -> -q(w, :wrat)/stb, wells)
        opr = sum(oil_rates)
        wpr = sum(water_rates)
        wir = q(:WI01, :wrat)/stb
        oil += dt*opr
        water += dt*wpr
        injected += dt*wir
        solver_s = (time_ns() - start_solve)/1e9
        res = state[:Reservoir]
        fpr = pressure(pv, res[:Pressure], res[:Saturations])/psi
        if abs(elapsed - times[next_report]) < 1e-4
            values = (day=times[next_report]/day, FOPR=opr*day, FWPR=wpr*day,
                      FWIR=wir*day, FOPT=oil, FWPT=water, FWIT=injected, FPR=fpr,
                      WBHP_OP01=q(:OP01, :bhp)/psi, WBHP_OP02=q(:OP02, :bhp)/psi,
                      WBHP_OP03=q(:OP03, :bhp)/psi, WBHP_OP04=q(:OP04, :bhp)/psi,
                      WBHP_WI01=q(:WI01, :bhp)/psi, WWIR_WI01=wir*day,
                      WOPR_OP01=oil_rates[1]*day, WOPR_OP02=oil_rates[2]*day,
                      WOPR_OP03=oil_rates[3]*day, WOPR_OP04=oil_rates[4]*day,
                      WWPR_OP01=water_rates[1]*day, WWPR_OP02=water_rates[2]*day,
                      WWPR_OP03=water_rates[3]*day, WWPR_OP04=water_rates[4]*day)
            @assert all(isfinite, values)
            emit("report"; values, solver_s, steps, rejects, newtons, linear)
            next_report += 1
        else
            emit("accepted"; day=elapsed/day, dt=dt/day, solver_s, steps, rejects, newtons, linear)
        end
        update_injection!(fpr*psi)
        return done, report
    end
    sim, config = setup_reservoir_simulator(case; output_states=false, info_level=-1,
        post_ministep_hook=hook, error_on_incomplete=true, initial_dt=0.1*day,
        linear_solver_arg=(update_interval=:ministep,))
    emit("assembled"; setup_s=(time_ns() - t0)/1e9)
    start_solve = time_ns()
    result = Jutul.simulate!(sim, case.dt; forces=force, config=config)
    stats = Jutul.report_stats(result.reports)
    @assert next_report == length(times)+1
    emit("complete"; day=elapsed/day, solver_s=(time_ns() - start_solve)/1e9,
         internal_s=stats.time_sum.total, steps, rejects, newtons, linear)
end

run_deck(abspath(only(ARGS)))
