# Bounded CUDA diagnostic on the same truncated input as the Flow reference.
using GeoEnergyIO, JSON, Jutul, JutulDarcy, LinearAlgebra, SHA

import CUDA
BLAS.set_num_threads(1)
const STAGE = Ref("initialize")
const SCHEME = Symbol(ARGS[3])
const DAY = 86400.0
const LAST_DAY = length(ARGS) >= 4 ? parse(Int, ARGS[4]) : 252
const SEA = LAST_DAY >= 341
const REPORT_COUNT = Dict(252 => 19, 341 => 27, 360 => 29, 502 => 40)[LAST_DAY]
const FIRST_WELL_DAY = (
    ("B-2H", 0), ("D-1H", 0), ("C-4H", 0), ("D-2H", 41),
    ("B-4H", 143), ("D-4H", 201), ("C-1H", 229), ("E-3H", 297),
    ("C-2H", 441)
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
        if SEA
            row["FWIR"] = field["FWIR"][i] * DAY
            row["FWIT"] = field["FWIT"][i]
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
    CUDA.synchronize()
    STAGE[] = "setup"
    t0 = time_ns()
    input = GeoEnergyIO.parse_data_file(deck)
    case = JutulDarcy.setup_case_from_data_file(input; split_wells=false, secondary_scheme=SCHEME)
    STAGE[] = "ka_cuda simulation"
    t1 = time_ns()
    sim = JutulDarcy.simulate_reservoir(case; mode=:ka_cuda, info_level=-1,
        output_substates=true, error_on_incomplete=true)
    CUDA.synchronize()
    t2 = time_ns()
    STAGE[] = "device verification"
    solver = sim.extra[:config][:linear_solver]
    simulator = sim.extra[:simulator]
    execution = Jutul.group_execution_mode(simulator.model, :Reservoir)
    residual = simulator.storage.LinearizedSystem.r_buffer
    @assert execution == Jutul.SolveFullyOnDevice
    @assert residual isa CUDA.CuArray
    proof = (
        reservoir_execution=string(execution),
        linear_residual_type=string(typeof(residual)),
        solver=string(nameof(typeof(solver))),
        preconditioner=string(nameof(typeof(solver.preconditioner))),
        algorithm=string(solver.solver),
        host_evaluation=string.(collect(simulator.storage.host_evaluation.keys)),
    )
    STAGE[] = "summary"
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
    @assert length(case.dt) == REPORT_COUNT
    @assert abs(last(sim.time) - LAST_DAY * DAY) < 0.01
    reports = sample(sim, cumsum(case.dt))
    field = sim.summary["VALUES"]["FIELD"]
    return timing, (
        first_in_place=Dict(k => first(field[k]) for k in ("FOIP", "FWIP", "FGIP") if haskey(field, k)),
        first_day=first(sim.time)/DAY,
        proof=proof,
        active=length(sim.states[end][:Pressure]),
        days=sim.time ./ DAY,
        reports=reports,
        final=last(reports),
    )
end

function run(deck, output)
    info = Dict{String,Any}(
        "julia" => string(VERSION),
        "packages" => Dict(string(nameof(m)) => string(pkgversion(m)) for m in (GeoEnergyIO, Jutul, JutulDarcy, CUDA)),
        "threads" => Threads.nthreads(),
        "blas_threads" => BLAS.get_num_threads(),
        "deck_sha256" => bytes2hex(sha256(read(deck))),
        "schedule_sha256" => bytes2hex(sha256(read(joinpath(dirname(deck), "INCLUDE", "BC0407_HIST01122006.SCH")))),
        "julia_manifest_sha256" => bytes2hex(sha256(read(joinpath(dirname(Base.active_project()), "Manifest.toml")))),
        "units" => "Standard m3, standard m3/day, bar absolute",
        "mode" => "ka_cuda",
        "secondary_scheme" => string(SCHEME),
        "trials" => Any[],
    )
    try
        @assert CUDA.functional()
        @assert !isnothing(Base.get_extension(JutulDarcy, :JutulDarcyCUDAExt))
        info["gpu"] = CUDA.name(CUDA.device())
        info["runtime"] = string(CUDA.runtime_version())
        for n in 0:3
            GC.gc()
            timing, data = trial(deck)
            if n == 0
                info["warmup"] = timing
            else
                @assert data.proof == info["proof"]
                @assert data.active == info["active"]
                push!(info["trials"], timing)
            end
            for (key, value) in pairs(data)
                info[string(key)] = value
            end
            info["status"] = n == 3 ? "complete" : "partial"
            info["peak_rss_bytes"] = Sys.maxrss()
            write(output, JSON.json(info))
        end
    catch err
        info["stage"] = STAGE[]
        info["status"] = "failed"
        info["error_type"] = string(nameof(typeof(err)))
        write(output, JSON.json(info))
        rethrow()
    end
end

run(abspath(ARGS[1]), ARGS[2])
