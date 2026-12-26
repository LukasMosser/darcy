//! Run the first history interval and optionally export all active cells.
use darcy::{
    corner::history::{first_interval, Solution},
    Options,
};
use std::{
    fs::File,
    io::{BufWriter, Write},
};

const USAGE:&str="darcy-history DECK.DATA [--gpu] [--max-dt DAYS] [--cells FILE] [--verbose] [--cnv FLOAT] [--balance FLOAT] [--linear-tolerance FLOAT]";

fn summary(result: &Solution) -> Result<(), String> {
    let s = &result.stats;
    #[cfg(not(feature = "cuda"))]
    let (levels, cycles) = (0, 0);
    #[cfg(feature = "cuda")]
    let (levels, cycles) = s.gpu_cpr.map_or((0, 0), |c| (c.levels, c.cycles));
    for step in &result.steps {
        if step.wells.iter().any(|w| {
            !w.name
                .chars()
                .all(|c| c.is_ascii_alphanumeric() || "-_.".contains(c))
        }) {
            return Err("unsupported well name in JSON report".into());
        }
    }
    println!(
        r#"{{"active":{},"threshold_faces":{},"accepted":{},"rejected":{},"newton":{},"linear":{},"levels":{levels},"cycles":{cycles},"#,
        s.active, result.threshold_faces, s.accepted, s.rejected, s.newton, s.linear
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
        for well in &step.wells {
            let name = &well.name;
            let [o, w, g] = well.rates;
            print!(
                r#","WBHP_{name}":{},"WOPR_{name}":{o},"WWPR_{name}":{w},"WGPR_{name}":{g}"#,
                well.bhp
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
    let mut gpu = false;
    let mut cells = None;
    let mut opt = Options::default();
    while let Some(arg) = args.next() {
        match arg.as_str() {
            "--gpu" => gpu = true,
            "--verbose" => opt.verbose = true,
            "--cells" => cells = Some(args.next().ok_or(USAGE)?),
            "--max-dt" => opt.max_dt = args.next().ok_or(USAGE)?.parse()?,
            "--cnv" => opt.cnv = args.next().ok_or(USAGE)?.parse()?,
            "--balance" => opt.balance = args.next().ok_or(USAGE)?.parse()?,
            "--linear-tolerance" => opt.linear_tolerance = args.next().ok_or(USAGE)?.parse()?,
            _ => return Err(USAGE.into()),
        }
    }
    let result = first_interval(deck, &opt, gpu)?;
    if let Some(path) = cells {
        let mut out = BufWriter::new(File::create(path)?);
        writeln!(out, "global,pressure,sw,sg,rs,rv")?;
        for s in &result.cells {
            writeln!(
                out,
                "{},{},{},{},{},{}",
                s.global, s.pressure, s.sw, s.sg, s.rs, s.rv
            )?;
        }
        out.flush()?;
    }
    summary(&result)?;
    Ok(())
}
