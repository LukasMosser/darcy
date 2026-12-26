# Local Julia diagnostic on the same truncated input as the Flow reference.
using GeoEnergyIO, JSON, Jutul, JutulDarcy, LinearAlgebra, SHA

BLAS.set_num_threads(1)
const DAY = 86400.0
const FIRST_WELL_DAY = (
    ("B-2H", 0), ("D-1H", 0), ("C-4H", 0), ("D-2H", 41),
    ("B-4H", 143), ("D-4H", 201), ("C-1H", 229)
)

function sample(sim, dates)
    field = sim.summary["VALUES"]["FIELD"]
    wells = sim.summary["VALUES"]["WELLS"]
    reports = []
    for t in dates
        i = findfirst(x -> abs(x - t) < 0.01, sim.time)
        @assert !isnothing(i)
        day = round(Int, t / DAY)
        @assert abs(day * DAY - t) < 0.01
        row = Dict("TIME" => Float64(day), "FPR" => field["FPR"][i] / 1e5)
        for key in ("FOPT", "FWPT", "FGPT", "FGIT")
            row[key] = field[key][i]
        end
        for key in ("FOPR", "FWPR", "FGPR", "FGIR")
            row[key] = field[key][i] * DAY
        end
        for (name, intro) in FIRST_WELL_DAY
            # Some versions omit wells disabled throughout the whole schedule.
            if day > intro && haskey(wells, name)
                w = wells[name]
                row["WBHP_" * name] = w["WBHP"][i] / 1e5
                for key in ("WOPR", "WGPR", "WWPR", "WGIR", "WWIR")
                    if haskey(w, key)
                        row[key * "_" * name] = w[key][i] * DAY
                    end
                end
            end
        end
        @assert all(isfinite, values(row))
        push!(reports, row)
    end
    return reports
end

function trial(deck)
    # Keep the default simulate_data_file options, splitting the call where
    # JutulDarcy creates the case so setup can be timed separately.
    t0 = time_ns()
    input = GeoEnergyIO.parse_data_file(deck)
    case = JutulDarcy.setup_case_from_data_file(input; split_wells=false)
    t1 = time_ns()
    sim = JutulDarcy.simulate_reservoir(case; mode=:default, info_level=-1,
        output_substates=true, error_on_incomplete=true)
    t2 = time_ns()
    stats = Jutul.report_stats(sim.result.reports)
    timing = (
        setup_s=(t1 - t0)/1e9,
        simulation_s=(t2 - t1)/1e9,
        total_s=(t2 - t0)/1e9,
        solver_s=stats.time_sum.total,
        accepted=length(sim.time),
        attempted=stats.ministeps,
        newton=stats.newtons,
        linear=stats.linear_iterations,
    )
    println(JSON.json(timing))
    flush(stdout)
    @assert length(case.dt) == 19
    @assert abs(last(sim.time) - 252 * DAY) < 0.01
    reports = sample(sim, cumsum(case.dt))
    return timing, (
        active=length(sim.states[end][:Pressure]),
        days=sim.time ./ DAY,
        reports=reports,
        final=last(reports),
    )
end

function run(deck, output, repeats)
    metadata = (
        julia=string(VERSION),
        packages=Dict(string(nameof(m)) => string(pkgversion(m)) for m in (GeoEnergyIO, Jutul, JutulDarcy)),
        cpu=Sys.cpu_info()[1].model,
        platform=Sys.MACHINE,
        threads=Threads.nthreads(),
        blas_threads=BLAS.get_num_threads(),
        deck_sha256=bytes2hex(sha256(read(deck))),
        schedule_sha256=bytes2hex(sha256(read(joinpath(dirname(deck), "INCLUDE", "BC0407_HIST01122006.SCH")))),
        units="Standard m3, standard m3/day, bar absolute",
    )
    warmup, ref = trial(deck)
    trials = []
    for _ in 1:repeats
        GC.gc()
        timing, data = trial(deck)
        @assert data.days == ref.days && data.active == ref.active
        for (a, b) in zip(data.reports, ref.reports)
            @assert all(isapprox(a[k], v; rtol=1e-8, atol=1e-7) for (k, v) in b)
        end
        push!(trials, timing)
        open(output, "w") do io
            JSON.print(io, merge(metadata, data, (warmup=warmup, trials=trials, peak_rss_bytes=Sys.maxrss())), 2)
            println(io)
        end
    end
end

run(abspath(ARGS[1]), ARGS[2], parse(Int, ARGS[3]))
