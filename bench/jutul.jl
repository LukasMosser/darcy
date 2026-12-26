# Run once per deck in a fresh process (see JUTUL.md).
const start_ns = time_ns()
using JutulDarcy, Jutul, GeoEnergyIO, LinearAlgebra, Statistics, JSON, SHA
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
    phases = JutulDarcy.get_phases(model.system)
    gas = findfirst(==(VaporPhase()), phases)
    water = findfirst(==(AqueousPhase()), phases)
    dims = sim.summary["DIMENS"]
    if dims == (24, 25, 15) # SPE9
        wells, p_cells, gas_cells = ("PRODU2", "INJE1"), (1,), (289,)
    elseif dims == (9, 9, 4) # SPE3
        wells, p_cells, gas_cells = ("PROD", "INJ"), (), ()
        oil = findfirst(==(LiquidPhase()), phases)
        producer = only(findall(==(304), cells))
        push!(columns, "BOSAT_304" => [sim.states[k][:Saturations][oil, producer] for k in ids])
        for i in (304, 1, 81, 252, 73, 274)
            idx = only(findall(==(i), cells))
            push!(columns, "BRS_$i" => [sim.states[k][:Rs][idx] * stb / mscf for k in ids])
        end
    elseif dims == (100, 1, 20) # SPE10, model 1
        wells, p_cells, gas_cells = ("OP01", "GI01"), (1, 2000), (1, 2000)
    elseif dims == (10, 10, 3) # SPE1
        wells = isempty(vals["WELLS"]) ? () : ("PROD", "INJ")
        p_cells, gas_cells = (1, 300), (1, 300)
    else
        error("Missing comparison probes for dimensions $dims")
    end
    for w in wells
        push!(columns, "WBHP_$w" => vals["WELLS"][w]["WBHP"][ids] ./ psi)
    end
    for i in p_cells
        idx = only(findall(==(i), cells))
        push!(columns, "BPR_$i" => [sim.states[k][:Pressure][idx] / psi for k in ids])
    end
    for i in gas_cells
        idx = only(findall(==(i), cells))
        push!(columns, "BGSAT_$i" => [sim.states[k][:Saturations][gas, idx] for k in ids])
    end
    if dims == (24, 25, 15)
        # I=10, J=25, K=15 on 24 x 25 x 15.
        idx = only(findall(==(8986), cells))
        push!(columns, "BWSAT_8986" => [sim.states[k][:Saturations][water, idx] for k in ids])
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

function run_deck(deck, repeats, dest)
    normalized_actnum = false
    function simulate()
        input = GeoEnergyIO.parse_data_file(deck)
        grid = input["GRID"]
        if haskey(grid, "ACTNUM") && eltype(grid["ACTNUM"]) != Bool
            # GeoEnergyIO 1.1.34 EQUALS creates a Float64 array with NaN
            # outside the box. Unspecified cells default to active.
            grid["ACTNUM"] = map(x -> isnan(x) || Bool(x), grid["ACTNUM"])
            normalized_actnum = true
        end
        simulate_data_file(input; info_level=-1, output_substates=true, error_on_incomplete=true)
    end
    first_call = @elapsed sim = simulate()
    cold = (time_ns() - start_ns) / 1e9
    warm, solving = Float64[], Float64[]
    for _ in 1:repeats
        sim = nothing
        GC.gc()
        push!(warm, @elapsed sim = simulate())
        push!(solving, Jutul.report_stats(sim.result.reports).time_sum.total)
    end
    stats = Jutul.report_stats(sim.result.reports)
    peak = Sys.maxrss()
    mkpath(dest)
    base = joinpath(dest, splitext(basename(deck))[1])
    active = write_history(base * ".csv", sim)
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
        normalized_actnum=normalized_actnum,
        unsupported_keywords=[uppercase(m[1]) for m in eachmatch(
            r"(?mi)^\s*(DRSDT|TUNING)\b", read(deck, String)
        )]
    )
    open(base * ".json", "w") do io
        JSON.print(io, data, 2)
        println(io)
    end
    println(JSON.json(data))
end

length(ARGS) in 1:3 || error("Usage: jutul.jl DECK.DATA [REPEATS [OUTDIR]]")
repeats = parse(Int, get(ARGS, 2, "5"))
repeats > 0 || error("REPEATS must be positive")
run_deck(abspath(ARGS[1]), repeats, get(ARGS, 3, "results/jutul"))
