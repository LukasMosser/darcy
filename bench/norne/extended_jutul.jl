# CPU compatibility check. Use the seven-interval copies prepared by extended_jutul.py.
using GeoEnergyIO, JSON, LinearAlgebra, SHA, TOML
const RUN_SOLVER = length(ARGS) == 3 && ARGS[3] == "simulate"
if RUN_SOLVER
    using JutulDarcy, Jutul
end
BLAS.set_num_threads(1)

function diagnostic(deck)
    # Fingerprint the truncated deck and schedule used for the Flow reference.
    deps = TOML.parsefile(joinpath(dirname(Base.active_project()), "Manifest.toml"))["deps"]
    versions = Dict(name => only(deps[name])["version"] for name in ("GeoEnergyIO", "Jutul", "JutulDarcy"))
    @assert string(pkgversion(GeoEnergyIO)) == versions["GeoEnergyIO"]
    info = Dict{String,Any}(
        "julia" => string(VERSION),
        "packages" => versions,
        "deck_sha256" => bytes2hex(sha256(read(deck))),
        "schedule_sha256" => bytes2hex(sha256(read(joinpath(dirname(deck), "INCLUDE", "BC0407_HIST01122006.SCH")))),
        "comparable" => false,
        "reason" => "GeoEnergyIO 1.1.34 skips THPRES and VAPPARS. JutulDarcy 0.3.10 disables producers on zero ORAT. Treat as a diagnostic only.",
        "parser" => "https://github.com/sintefmath/GeoEnergyIO.jl/blob/v1.1.34/src/InputParser/InputParser.jl#L46-L85",
        "controls" => "https://github.com/sintefmath/JutulDarcy.jl/blob/v0.3.10/src/input_simulation/data_input.jl#L1972-L2014"
    )
    stage = "parse"
    try
        input = GeoEnergyIO.parse_data_file(deck)
        if !RUN_SOLVER
            info["status"] = "parsed"
            return info
        end
        stage = "simulate"
        sim = simulate_data_file(input; info_level=-1, output_substates=true, error_on_incomplete=true)
        stage = "summary"
        case = sim.extra[:case]
        day = 86400.0
        dates = [8, 25, 41, 56, 87, 115, 143]
        @assert length(case.dt) == length(dates)
        @assert abs(sim.time[end] - last(dates) * day) < 0.01
        info["days"] = sim.time ./ day
        info["active"] = length(sim.states[end][:Pressure])
        field = sim.summary["VALUES"]["FIELD"]
        wells = sim.summary["VALUES"]["WELLS"]
        reports = []
        for t in dates
            i = findfirst(x -> abs(x - t * day) < 0.01, sim.time)
            @assert !isnothing(i)
            row = Dict("TIME" => Float64(t))
            for k in ("FOPT", "FWPT", "FGPT", "FGIT")
                row[k] = field[k][i]
            end
            for k in ("FOPR", "FWPR", "FGPR", "FGIR")
                row[k] = field[k][i] * day
            end
            row["FPR"] = field["FPR"][i] / 1e5
            # Keep native pressure outputs, including any disabled zero-ORAT wells.
            for name in ("B-2H", "C-4H", "D-1H", "D-2H")
                if name != "D-2H" || t > 41
                    row["WBHP_" * name] = wells[name]["WBHP"][i] / 1e5
                end
            end
            @assert all(isfinite, values(row))
            push!(reports, row)
        end
        info["reports"] = reports
        info["final"] = last(reports)
        info["units"] = "Standard m3, standard m3/day, bar absolute"
        info["status"] = "complete"
    catch err
        info["status"] = "failed"
        info["stage"] = stage
        info["error"] = first(split(sprint(showerror, err), '\n'))
        showerror(stderr, err, catch_backtrace())
    end
    return info
end

open(ARGS[2], "w") do io
    JSON.print(io, diagnostic(ARGS[1]), 2)
    println(io)
end
