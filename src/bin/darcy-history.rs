//! Run a prefix of the history schedule and optionally export all active cells.
use darcy::{
    corner::history::{simulate, Backend, HistoryOptions, Sample, Solution},
    Options,
};
use std::{
    fs::File,
    io::{BufWriter, Write},
    path::{Path, PathBuf},
};

const USAGE: &str = concat!(
    "darcy-history DECK.DATA [--intervals N | --all] [--gpu | --gpu-host-wells | --gpu-host-tracer | --gpu-assembly | --gpu-linear | --verify-assembly] ",
    "[--restart FILE] [--checkpoint FILE [--checkpoint-at N] [--checkpoint-every N]] [--reports-only] ",
    "[--max-dt DAYS] [--endpoints FILE | --legacy-steps | --newton-only | --field-tracer] [--tracer-max-dt DAYS] [--cells FILE] [--snapshots DIR] [--verbose] ",
    "[--cnv FLOAT] [--balance FLOAT] [--linear-tolerance FLOAT]"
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

fn summary(result: &Solution) -> Result<(), String> {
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
        r#""setup_s":{},"simulation_s":{},"linear_s":{},"max_cnv":{},"max_balance":{},"inventory_error":{:?},"initial":{:?},"reports":["#,
        result.setup.as_secs_f64(),
        result.simulation.as_secs_f64(),
        result.linear.as_secs_f64(),
        s.max_cnv,
        s.max_balance,
        s.inventory_error,
        result.initial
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
        let sea = &step.sea;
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
        for (well, concentration) in step.wells.iter().zip(&sea.well_concentrations) {
            let name = &well.name;
            let [o, w, g] = well.rates;
            if well.injector {
                print!(
                    r#","WBHP_{name}":{},"WGIR_{name}":{},"WWIR_{name}":{},"WTIRSEA_{name}":{},"WOPR_{name}":0,"WWPR_{name}":0,"WGPR_{name}":0"#,
                    well.bhp,
                    if well.water_injector { 0. } else { -g },
                    if well.water_injector { -w } else { 0. },
                    (-w).max(0.) * well.sea_concentration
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
        print!("}}");
    }
    print!(r#"],"completions":["#);
    for (i, c) in result.completions.iter().enumerate() {
        if i > 0 {
            print!(",");
        }
        print!(
            r#"{{"well":"{}","ijk":{:?},"pressure_bara":{},"rates":{:?}}}"#,
            c.well, c.ijk, c.pressure, c.rates
        );
    }
    println!("]}}");
    Ok(())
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
    let mut snapshots = None;
    let mut tracer_cap = None;
    let mut cells = None;
    let mut opt = Options::default();
    while let Some(arg) = args.next() {
        match arg.as_str() {
            "--gpu" | "--gpu-host-wells" | "--gpu-host-tracer" | "--gpu-assembly"
            | "--gpu-linear" | "--verify-assembly" => {
                if run.backend != Backend::Cpu {
                    return Err(USAGE.into());
                }
                run.backend = match arg.as_str() {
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
            "--checkpoint" => run.checkpoint = Some(PathBuf::from(args.next().ok_or(USAGE)?)),
            "--checkpoint-at" => run.checkpoint_at = Some(args.next().ok_or(USAGE)?.parse()?),
            "--checkpoint-every" => run.checkpoint_every = Some(args.next().ok_or(USAGE)?.parse()?),
            "--snapshots" => {
                run.snapshots = true;
                snapshots = Some(PathBuf::from(args.next().ok_or(USAGE)?));
            }
            "--endpoints" => {
                run.endpoints = std::fs::read_to_string(args.next().ok_or(USAGE)?)?
                    .split_whitespace()
                    .map(str::parse)
                    .collect::<Result<_, _>>()?
            }
            "--legacy-steps" => run.legacy_steps = true,
            "--newton-only" => run.newton_only = true,
            "--field-tracer" => run.field_tracer = true,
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
    if let Some(path) = &cells {
        if [run.restart.as_ref(), run.checkpoint.as_ref()]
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
    summary(&result)?;
    Ok(())
}
