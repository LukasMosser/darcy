# One Julia process per case, one cold and three warm simulations.
const start_ns = time_ns()
using JutulDarcy, Jutul, GeoEnergyIO, LinearAlgebra, Statistics, JSON, SHA
const gpu = ARGS[2] == "gpu"
if gpu
    import CUDA
    @assert CUDA.functional()
    @assert !isnothing(Base.get_extension(JutulDarcy, :JutulDarcyCUDAExt))
end
BLAS.set_num_threads(1)
const loaded_ns = time_ns()

function write_history(path, sim)
    # Integrate rates at *all* internal step endpoints, then sample the report
    # dates. Jutul's native summary is in SI and includes the integrated totals.
    case = sim.extra[:case]
    reports = cumsum(case.dt)
    ids = [argmin(abs.(sim.time .- t)) for t in reports]
    @assert isapprox(sim.time[ids], reports; rtol=0, atol=1e-4)
    @assert length(unique(ids)) == length(reports)
    vals = sim.summary["VALUES"]
    field = vals["FIELD"]
    units = Jutul.all_units()
    day, stb, mscf, psi = units[:day], units[:stb], 1000 * units[:feet]^3, units[:psi]
    columns = Pair{String, Vector{Float64}}["day" => reports ./ day]
    for (name, unit) in (
        ("FOPR", stb/day), ("FGPR", mscf/day), ("FWPR", stb/day),
        ("FGIR", mscf/day), ("FWIR", stb/day), ("FPR", psi),
        ("FOPT", stb), ("FGPT", mscf), ("FGIT", mscf),
        ("FWPT", stb), ("FWIT", stb)
    )
        push!(columns, name => field[name][ids] ./ unit)
    end

    # Use global grid indices even for inactive-cell cases.
    model = JutulDarcy.reservoir_model(case.model)
    cells = Jutul.physical_representation(JutulDarcy.reservoir_domain(case.model)).cell_map
    isnothing(cells) && (cells = 1:length(first(sim.states)[:Pressure]))
    phases = JutulDarcy.get_phases(model.system)
    gas = findfirst(==(VaporPhase()), phases)
    water = findfirst(==(AqueousPhase()), phases)
    dims = sim.summary["DIMENS"]
    oil = findfirst(==(LiquidPhase()), phases)
    if dims == (24, 25, 15)
        wells = ["INJE1", ["PRODU$i" for i in 2:26]...]
        probes = (1, 289, 8986)
    elseif dims == (9, 9, 4)
        wells, probes = ("PROD", "INJ"), (304, 1, 81, 252, 73, 274)
    elseif dims == (10, 10, 3)
        wells = ("PROD", "INJ")
        probes = (1, 300, 101, 201, 10, 110, 210, 100, 200)
    elseif dims == (100, 1, 20)
        wells, probes = ("GI01", "OP01"), (1, 2000)
    else
        error("Missing comparison probes for dimensions $dims")
    end
    for w in wells
        push!(columns, "WBHP_$w" => vals["WELLS"][w]["WBHP"][ids] ./ psi)
    end
    states = sim.states[ids]
    for i in probes
        idx = only(findall(==(i), cells))
        push!(columns, "BPR_$i" => [s[:Pressure][idx]/psi for s in states])
        push!(columns, "BWSAT_$i" => [s[:Saturations][water,idx] for s in states])
        push!(columns, "BGSAT_$i" => [s[:Saturations][gas,idx] for s in states])
        if haskey(first(states), :Rs)
            push!(columns, "BRS_$i" => [s[:Rs][idx]*stb/mscf for s in states])
        end
        push!(columns, "BOSAT_$i" => [s[:Saturations][oil,idx] for s in states])
        if haskey(first(states), :Rv)
            push!(columns, "BRV_$i" => [s[:Rv][idx]*mscf/stb for s in states])
        end
    end
    @assert all(c -> all(isfinite, last(c)), columns)
    open(path, "w") do io
        println(io, join(first.(columns), ','))
        for i in eachindex(reports)
            println(io, join((last(col)[i] for col in columns), ','))
        end
    end
    return length(cells)
end

function run_once(deck)
    if gpu
        CUDA.synchronize()
    end
    elapsed = @elapsed begin
        result = simulate_data_file(deck; mode=gpu ? :ka_cuda : :default,
            info_level=-1, output_substates=true, error_on_incomplete=true)
        if gpu
            CUDA.synchronize()
        end
    end
    return result, elapsed
end

function verification(result)
    sim = result.extra[:simulator]
    config = result.extra[:config]
    solver = config[:linear_solver]
    proof = (
        solver=string(nameof(typeof(solver))),
        preconditioner=string(nameof(typeof(solver.preconditioner))),
        variant=hasproperty(solver.preconditioner, :variant) ? string(solver.preconditioner.variant) : nothing,
        algorithm=string(solver.solver),
    )
    if gpu
        models = sim.model
        execution = Jutul.group_execution_mode(models, :Reservoir)
        @assert execution == Jutul.SolveFullyOnDevice
        residual = sim.storage.LinearizedSystem.r_buffer
        @assert residual isa CUDA.CuArray
        proof = merge(proof, (
            gpu=CUDA.name(CUDA.device()), cuda_jl=string(pkgversion(CUDA)),
            runtime=string(CUDA.runtime_version()), driver=string(CUDA.driver_version()),
            reservoir_execution=string(execution), linear_residual_type=string(typeof(residual)),
            host_evaluation=string.(collect(sim.storage.host_evaluation.keys)),
        ))
    end
    return proof
end

function run_deck(deck)
    sim, first_call = run_once(deck)
    cold = (time_ns() - start_ns) / 1e9
    proof = verification(sim)
    println("First call ", first_call, " s ", proof)
    flush(stdout)
    warm, solving = Float64[], Float64[]
    for _ in 1:3
        sim = nothing
        GC.gc()
        sim, elapsed = run_once(deck)
        push!(warm, elapsed)
        push!(solving, Jutul.report_stats(sim.result.reports).time_sum.total)
        @assert verification(sim) == proof
        println("Warm call ", elapsed, " s")
        flush(stdout)
    end
    stats = Jutul.report_stats(sim.result.reports)
    peak = Sys.maxrss()
    active = write_history("result.csv", sim)
    data = (
        deck=basename(deck), deck_sha256=bytes2hex(sha256(read(deck))),
        julia=string(VERSION), jutuldarcy=string(pkgversion(JutulDarcy)),
        jutul=string(pkgversion(Jutul)), geoenergyio=string(pkgversion(GeoEnergyIO)),
        cpu=Sys.cpu_info()[1].model, platform=Sys.MACHINE,
        threads=Threads.nthreads(), blas_threads=BLAS.get_num_threads(),
        cold_script_s=cold, imports_s=(loaded_ns - start_ns) / 1e9,
        first_call_s=first_call, warm_s=warm, median_warm_s=median(warm),
        solver_s=solving, median_solver_s=median(solving), peak_rss_bytes=peak,
        active_cells=active, report_steps=stats.steps, accepted_steps=length(sim.time),
        attempted_steps=stats.ministeps, newton_iterations=stats.newtons,
        linear_iterations=stats.linear_iterations, linearizations=stats.linearizations,
        wasted=stats.wasted,
        manifest_sha256=bytes2hex(sha256(read(joinpath(dirname(Base.active_project()), "Manifest.toml")))),
        unsupported_keywords=[uppercase(m[1]) for m in eachmatch(
            r"(?mi)^\s*(DRSDT)\b", read(deck, String)
        )],
        mode=gpu ? "ka_cuda" : "default", proof=proof
    )
    write("result.json", JSON.json(data))
end

run_deck(abspath(ARGS[1]))
