# Same inputs as full_flow.py. Compile on a short prefix before the timed case.
using GeoEnergyIO, JSON, Jutul, JutulDarcy, LinearAlgebra, SHA
BLAS.set_num_threads(1)
const DAY = 86400.0
const GPU = "--gpu" in ARGS
if GPU
    import CUDA
    @assert CUDA.functional()
    @assert !isnothing(Base.get_extension(JutulDarcy, :JutulDarcyCUDAExt))
end

function run_case(deck, count, last_day)
    GPU && CUDA.synchronize()
    start = time_ns()
    input = GeoEnergyIO.parse_data_file(deck)
    options = GPU ? (; secondary_scheme=:flat) : NamedTuple()
    case = JutulDarcy.setup_case_from_data_file(input; split_wells=false, options...)
    @assert length(case.dt) == count
    init = time_ns()
    sim = JutulDarcy.simulate_reservoir(case; mode=(GPU ? :ka_cuda : :default), info_level=-1,
        output_substates=true, error_on_incomplete=true)
    GPU && CUDA.synchronize()
    finish = time_ns()
    proof = nothing
    if GPU
        simobj = sim.extra[:simulator]
        solver = sim.extra[:config][:linear_solver]
        execution = Jutul.group_execution_mode(simobj.model, :Reservoir)
        residual = simobj.storage.LinearizedSystem.r_buffer
        @assert execution == Jutul.SolveFullyOnDevice
        @assert residual isa CUDA.CuArray
        proof = (reservoir_execution=string(execution), residual_type=string(typeof(residual)),
                 preconditioner=string(nameof(typeof(solver.preconditioner))),
                 algorithm=string(solver.solver), device=CUDA.name(CUDA.device()),
                 cuda=string(pkgversion(CUDA)),runtime=string(CUDA.runtime_version()),
                 secondary_scheme="flat",mode="ka_cuda")
    end
    stats = Jutul.report_stats(sim.result.reports)
    times = (setup_s=(init-start)/1e9, simulation_s=(finish-init)/1e9,
             active=length(sim.states[end][:Pressure]), total_s=(finish-start)/1e9, accepted=length(sim.time),
             attempted=stats.ministeps, newton=stats.newtons,linear=stats.linear_iterations)
    println(JSON.json(times))
    flush(stdout)
    @assert abs(last(sim.time)-last_day*DAY) < 0.01
    @assert times.active > 0
    summaries = sim.summary["VALUES"]
    f = summaries["FIELD"]
    reports = []
    for t in cumsum(case.dt)
        i = findfirst(x -> abs(x - t) < 0.01, sim.time)
        @assert !isnothing(i)
        r = Dict("TIME" => round(t / DAY), "FPR" => f["FPR"][i]/1e5)
        for k in ("FOPT","FWPT","FGPT","FGIT","FWIT")
            r[k] = f[k][i]
        end
        for k in ("FOPR","FWPR","FGPR","FGIR","FWIR")
            r[k] = f[k][i]*DAY
        end
        for (name, w) in pairs(summaries["WELLS"])
            if haskey(w,"WBHP") && isfinite(w["WBHP"][i])
                r["WBHP_"*string(name)] = w["WBHP"][i]/1e5
            end
        end
        @assert all(isfinite, values(r))
        push!(reports,r)
    end
    return times, reports, proof
end

function main()
    warmup,_,_ = run_case(abspath("prefix/NORNE_ATW2013.DATA"),40,502)
    GC.gc()
    timing,reports,proof = run_case(abspath("NORNE_ATW2013.DATA"),247,3312)
    meta=(proof=proof, julia=string(VERSION),
          packages=Dict(string(nameof(m))=>string(pkgversion(m)) for m in (GeoEnergyIO,Jutul,JutulDarcy)),
          julia_manifest_sha256=bytes2hex(sha256(read(joinpath(dirname(Base.active_project()),"Manifest.toml")))),
          cpu=Sys.cpu_info()[1].model, threads=Threads.nthreads(), blas_threads=BLAS.get_num_threads(),
          warmup=warmup, timing=timing, peak_rss_bytes=Sys.maxrss(), reports=reports)
    open("output.json","w") do io
        JSON.print(io,meta,2)
    end
end
main()
