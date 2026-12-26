# CPU compatibility check. Use the first-interval copies prepared by jutul.py.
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
        @assert length(case.dt) == 1 && abs(sim.time[end] - 8 * day) < 0.01
        info["days"] = sim.time ./ day
        info["active"] = length(sim.states[end][:Pressure])
        field = sim.summary["VALUES"]["FIELD"]
        reports = Dict(k => field[k][end] for k in ("FOPT", "FWPT", "FGPT"))
        for k in ("FOPR", "FWPR", "FGPR")
            reports[k] = field[k][end] * day
        end
        reports["FPR"] = field["FPR"][end] / 1e5
        reports["WBHP_D-1H"] = sim.summary["VALUES"]["WELLS"]["D-1H"]["WBHP"][end] / 1e5
        @assert all(isfinite, values(reports))
        info["final"] = reports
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
