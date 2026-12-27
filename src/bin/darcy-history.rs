//! Run a prefix of the history schedule and optionally export all active cells.
use darcy::{
    corner::history::{simulate, Backend, Completion, HistoryOptions, Sample, Solution},
    Options,
};
use std::{
    fs::File,
    io::{BufWriter, Write},
    path::{Path, PathBuf},
};

const USAGE: &str = concat!(
    "darcy-history DECK.DATA [--intervals N | --all] [--metal | --gpu | --gpu-host-wells | --gpu-host-tracer | --gpu-assembly | --gpu-linear | --verify-assembly] ",
    "[--restart FILE | --eclipse-restart FILE --restart-report N] [--unrst FILE] [--checkpoint FILE [--checkpoint-every N]] [--checkpoint-at N] [--reports-only] ",
    "[--max-dt DAYS] [--endpoints FILE | --legacy-steps | --newton-only | --field-tracer | --event-steps] [--tracer-max-dt DAYS] [--cells FILE] [--snapshots DIR | --endpoint-snapshots DIR] [--verbose] ",
    "[--flow-tracers] [--audit-tracer NAME [--audit-tolerance FLOAT]] [--endpoint-continuation] [--completion-history] [--cnv FLOAT] [--balance FLOAT] [--linear-tolerance FLOAT]"
);

fn cells_csv(path: &Path, cells: &[Sample]) -> std::io::Result<()> {
    let mut out = BufWriter::new(File::create(path)?);
    writeln!(out, "global,pressure,sw,sg,rs,rv,sea")?;
    for s in cells {
        writeln!(
            out,
            "{},{},{},{},{},{},{}",
            s.global, s.pressure, s.sw, s.sg, s.rs, s.rv, s.sea
        )?;
    }
    out.flush()
}

fn summary(result: &Solution, run: &HistoryOptions) -> Result<(), String> {
    let s = &result.stats;
    #[cfg(not(feature = "cuda"))]
    let (levels, cycles) = (0, 0);
    #[cfg(feature = "cuda")]
    let (levels, cycles) = s.gpu_cpr.map_or((0, 0), |c| (c.levels, c.cycles));
    for step in &result.steps {
        if step
            .wells
            .iter()
            .map(|w| &w.name)
            .chain(&step.shut_wells)
            .any(|name| {
                !name
                    .chars()
                    .all(|c| c.is_ascii_alphanumeric() || "-_.".contains(c))
            })
        {
            return Err("unsupported well name in JSON report".into());
        }
    }
    println!(
        r#"{{"active":{},"threshold_faces":{},"accepted":{},"rejected":{},"newton":{},"linear":{},"levels":{levels},"cycles":{cycles},"#,
        s.active, result.threshold_faces, s.accepted, s.rejected, s.newton, s.linear
    );
    if run.backend == Backend::Metal {
        println!(
            r#""metal_products":{},"metal_retries":{},"#,
            result.metal_products, result.metal_retries
        );
    }
    if let Some(name) = &run.audit_tracer {
        if !name
            .chars()
            .all(|c| c.is_ascii_alphanumeric() || "-_.".contains(c))
        {
            return Err("unsupported tracer audit name".into());
        }
        println!(
            r#""audit_species":"{name}","audit_tolerance":{},"#,
            run.audit_reduction_target()
        );
    }
    if run.endpoint_continuation {
        println!(r#""endpoint_continuation":true,"#);
    }
    println!(
        r#""assembly_s":{},"assemblies":{},"gpu_assemblies":{},"max_matrix_difference":{},"max_residual_difference":{},"#,
        result.assembly.as_secs_f64(),
        result.assemblies,
        result.gpu_assemblies,
        result.max_matrix_difference,
        result.max_residual_difference
    );
    println!(
        r#""gpu_updates":{},"max_update_difference":{},"update_s":{},"#,
        result.gpu_updates,
        result.max_update_difference,
        result.update.as_secs_f64()
    );
    println!(
        r#""gpu_well_solves":{},"gpu_damping_updates":{},"max_well_difference":{},"transport_s":{},"#,
        result.gpu_well_solves,
        result.gpu_damping_updates,
        result.max_well_difference,
        result.transport.as_secs_f64()
    );
    println!(
        r#""gpu_tracer_steps":{},"max_tracer_difference":{},"#,
        result.gpu_tracer_steps, result.max_tracer_difference
    );
    println!(
        r#""setup_s":{},"simulation_s":{},"linear_s":{},"max_cnv":{},"max_balance":{},"inventory_error":{:?},"initial":{:?},"reconstructed_initial":{},"reports":["#,
        result.setup.as_secs_f64(),
        result.simulation.as_secs_f64(),
        result.linear.as_secs_f64(),
        s.max_cnv,
        s.max_balance,
        s.inventory_error,
        result.initial,
        result.reconstructed_initial
    );
    for (i, step) in result.steps.iter().enumerate() {
        if i > 0 {
            println!(",");
        }
        let [o, w, g] = step.rates;
        let [ot, wt, gt] = step.produced;
        let [oi, wi, gi] = step.inventory;
        print!(
            r#"{{"TIME":{},"FPR":{},"FOPR":{o},"FWPR":{w},"FGPR":{g},"FOPT":{ot},"FWPT":{wt},"FGPT":{gt},"FOIP":{oi},"FWIP":{wi},"FGIP":{gi}"#,
            step.day, step.pressure
        );
        print!(
            r#","report":{},"FGIR":{},"FGIT":{}"#,
            step.report, step.injection[2], step.injected[2]
        );
        if let Some(a) = &step.audit {
            print!(
                r#","audit_injected":{},"audit_inventory":{},"audit_lost":{},"audit_clipped":{},"audit_produced":{},"audit_linear_defect":{},"audit_reduction":{},"audit_refinements":{}"#,
                a.injected,
                a.inventory,
                a.lost,
                a.clipped,
                a.produced,
                a.linear_defect,
                a.reduction,
                a.refinements
            );
            for (w, rate) in step.wells.iter().zip(&a.rates) {
                print!(r#","audit_rate_{}":{}"#, w.name, rate);
            }
        }
        let sea = &step.sea;
        print!(
            r#","sea_crossflow_loss":{},"sea_opening_balance":{}"#,
            sea.crossflow_loss, sea.opening_balance
        );
        print!(r#","sea_max_change":{}"#, sea.max_change);
        print!(
            r#","FWIR":{},"FWIT":{},"FTIRSEA":{},"FTITSEA":{},"FTPRSEA":{},"FTPTSEA":{},"FTPCSEA":{},"sea_in_place":{},"sea_max":{},"sea_balance_error":{}"#,
            step.injection[1],
            step.injected[1],
            sea.injection_rate,
            sea.injected,
            sea.production_rate,
            sea.produced,
            if w > 0. { sea.production_rate / w } else { 0. },
            sea.inventory,
            sea.max_concentration,
            sea.balance_error
        );
        for (name, t) in &sea.others {
            print!(
                r#","{name}_crossflow_loss":{},"{name}_opening_balance":{}"#,
                t.crossflow_loss, t.opening_balance
            );
            if !name
                .chars()
                .all(|c| c.is_ascii_alphanumeric() || "-_.".contains(c))
            {
                return Err("unsupported tracer name in JSON report".into());
            }
            print!(
                r#","FTIR{name}":{},"FTIT{name}":{},"FTPR{name}":{},"FTPT{name}":{},"FTPC{name}":{},"{name}_in_place":{},"{name}_balance_error":{}"#,
                t.injection_rate,
                t.injected,
                t.production_rate,
                t.produced,
                if w > 0. { t.production_rate / w } else { 0. },
                t.inventory,
                t.balance_error
            );
            for (well, c) in step.wells.iter().zip(&t.well_concentrations) {
                if !well.injector {
                    print!(
                        r#","WTPC{name}_{}":{},"WTPR{name}_{}":{}"#,
                        well.name,
                        c,
                        well.name,
                        c * well.rates[1].max(0.)
                    );
                }
            }
        }
        for name in &step.shut_wells {
            print!(
                r#","SHUT_{name}":true,"WWIR_{name}":0,"WGIR_{name}":0,"WTIRSEA_{name}":0,"WBHP_{name}":0,"WOPR_{name}":0,"WWPR_{name}":0,"WGPR_{name}":0"#
            );
        }
        for ((well, concentration), injected) in step
            .wells
            .iter()
            .zip(&sea.well_concentrations)
            .zip(&sea.well_injection_rates)
        {
            let name = &well.name;
            let [o, w, g] = well.rates;
            if well.injector {
                print!(
                    r#","WBHP_{name}":{},"WGIR_{name}":{},"WWIR_{name}":{},"WTIRSEA_{name}":{},"WOPR_{name}":0,"WWPR_{name}":0,"WGPR_{name}":0"#,
                    well.bhp,
                    if well.water_injector { 0. } else { -g },
                    if well.water_injector { -w } else { 0. },
                    injected
                );
                continue;
            }
            print!(
                r#","WBHP_{name}":{},"WOPR_{name}":{o},"WWPR_{name}":{w},"WGPR_{name}":{g},"WTPCSEA_{name}":{},"WTPRSEA_{name}":{}"#,
                well.bhp,
                concentration,
                concentration * w.max(0.)
            );
        }
        if let Some(items) = &step.completions {
            print_completions(items);
        }
        print!("}}");
    }
    print!("]");
    print_completions(&result.completions);
    println!("}}");
    Ok(())
}

fn print_completions(items: &[Completion]) {
    print!(r#","completions":["#);
    for (i, c) in items.iter().enumerate() {
        if i > 0 {
            print!(",");
        }
        print!(
            r#"{{"well":"{}","ijk":{:?},"pressure_bara":{},"rates":{:?}}}"#,
            c.well, c.ijk, c.pressure, c.rates
        );
    }
    print!("]");
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut args = std::env::args().skip(1);
    let deck = args.next().ok_or(USAGE)?;
    if deck == "--help" {
        println!("{USAGE}");
        return Ok(());
    }
    let mut run = HistoryOptions::default();
    let mut horizon = None;
    let mut eclipse = None;
    let mut report = None;
    let mut snapshots = None;
    let mut tracer_cap = None;
    let mut cells = None;
    let mut opt = Options::default();
    while let Some(arg) = args.next() {
        match arg.as_str() {
            "--metal" | "--gpu" | "--gpu-host-wells" | "--gpu-host-tracer" | "--gpu-assembly"
            | "--gpu-linear" | "--verify-assembly" => {
                if run.backend != Backend::Cpu {
                    return Err(USAGE.into());
                }
                run.backend = match arg.as_str() {
                    "--metal" => Backend::Metal,
                    "--gpu" => Backend::Gpu,
                    "--gpu-host-wells" => Backend::GpuHostWells,
                    "--gpu-host-tracer" => Backend::GpuHostTracer,
                    "--gpu-assembly" => Backend::GpuAssembly,
                    "--gpu-linear" => Backend::GpuLinear,
                    _ => Backend::GpuVerify,
                };
            }
            "--intervals" if horizon.is_none() => {
                horizon = Some(args.next().ok_or(USAGE)?.parse()?)
            }
            "--all" if horizon.is_none() => horizon = Some(usize::MAX),
            "--reports-only" => run.reports_only = true,
            "--restart" => run.restart = Some(PathBuf::from(args.next().ok_or(USAGE)?)),
            "--eclipse-restart" if eclipse.is_none() => {
                eclipse = Some(PathBuf::from(args.next().ok_or(USAGE)?))
            }
            "--restart-report" if report.is_none() => {
                report = Some(args.next().ok_or(USAGE)?.parse()?)
            }
            "--unrst" if run.unrst.is_none() => {
                run.unrst = Some(PathBuf::from(args.next().ok_or(USAGE)?))
            }
            "--checkpoint" => run.checkpoint = Some(PathBuf::from(args.next().ok_or(USAGE)?)),
            "--checkpoint-at" => run.checkpoint_at = Some(args.next().ok_or(USAGE)?.parse()?),
            "--checkpoint-every" => run.checkpoint_every = Some(args.next().ok_or(USAGE)?.parse()?),
            "--snapshots" | "--endpoint-snapshots" if !run.snapshots => {
                run.endpoint_snapshots = arg == "--endpoint-snapshots";
                run.snapshots = true;
                snapshots = Some(PathBuf::from(args.next().ok_or(USAGE)?));
            }
            "--endpoints" if run.endpoints.is_empty() => {
                run.endpoints = std::fs::read_to_string(args.next().ok_or(USAGE)?)?
                    .split_whitespace()
                    .map(str::parse)
                    .collect::<Result<_, _>>()?;
                if run.endpoints.is_empty() {
                    return Err("--endpoints requires a nonempty time grid".into());
                }
            }
            "--legacy-steps" => run.legacy_steps = true,
            "--newton-only" => run.newton_only = true,
            "--field-tracer" => run.field_tracer = true,
            "--completion-history" => run.completion_history = true,
            "--flow-tracers" => run.flow_tracers = true,
            "--endpoint-continuation" => run.endpoint_continuation = true,
            "--audit-tolerance" => run.audit_tolerance = Some(args.next().ok_or(USAGE)?.parse()?),
            "--audit-tracer" => run.audit_tracer = Some(args.next().ok_or(USAGE)?),
            "--event-steps" => run.event_steps = true,
            "--tracer-max-dt" => tracer_cap = Some(args.next().ok_or(USAGE)?.parse()?),
            "--verbose" => opt.verbose = true,
            "--cells" => cells = Some(args.next().ok_or(USAGE)?),
            "--max-dt" => opt.max_dt = args.next().ok_or(USAGE)?.parse()?,
            "--cnv" => opt.cnv = args.next().ok_or(USAGE)?.parse()?,
            "--balance" => opt.balance = args.next().ok_or(USAGE)?.parse()?,
            "--linear-tolerance" => opt.linear_tolerance = args.next().ok_or(USAGE)?.parse()?,
            _ => return Err(USAGE.into()),
        }
    }
    run.intervals = horizon.unwrap_or(1);
    run.eclipse_restart = match (eclipse, report) {
        (Some(path), Some(n)) => Some((path, n)),
        (None, None) => None,
        _ => return Err("--eclipse-restart FILE requires --restart-report N".into()),
    };
    if let Some(path) = &cells {
        if [
            run.restart.as_ref(),
            run.checkpoint.as_ref(),
            run.unrst.as_ref(),
            run.eclipse_restart.as_ref().map(|(p, _)| p),
        ]
        .into_iter()
        .flatten()
        .any(|p| p == Path::new(path))
        {
            return Err("cell export and checkpoint paths must differ".into());
        }
    }
    if let Some(cap) = tracer_cap {
        if run.newton_only || run.legacy_steps || !run.endpoints.is_empty() {
            return Err("--tracer-max-dt requires adaptive tracer stepping".into());
        }
        run.tracer_max_dt = cap;
    }
    let result = simulate(deck, &opt, &run)?;
    if let Some(dir) = snapshots {
        std::fs::create_dir_all(&dir)?;
        for (day, states) in &result.snapshots {
            cells_csv(&dir.join(format!("day-{day}.csv")), states)?;
        }
    }
    if let Some(path) = cells {
        cells_csv(Path::new(&path), &result.cells)?;
    }
    summary(&result, &run)?;
    Ok(())
}
