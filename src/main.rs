use darcy::{deck::read_deck, simulate, Options, Report};
use std::io::{self, BufWriter, Write};
use std::time::Instant;

fn csv(mut out: impl Write, rows: &[Report]) -> io::Result<()> {
    let mut out = BufWriter::new(&mut out);
    write!(
        out,
        "day,FOPR,FGPR,FWPR,FGIR,FWIR,FPR,FOPT,FGPT,FGIT,FWPT,FWIT"
    )?;
    for (name, _) in &rows[0].bhp {
        write!(out, ",WBHP_{name}")?;
    }
    for (g, ..) in &rows[0].blocks {
        write!(
            out,
            ",BPR_{g},BWSAT_{g},BGSAT_{g},BRS_{g},BOSAT_{g},BRV_{g}"
        )?;
    }
    writeln!(out)?;
    for row in rows {
        let [o, w, g] = row.production;
        let [_, wi, gi] = row.injection;
        let [ot, wt, gt] = row.produced;
        let [_, wit, git] = row.injected;
        write_fields(
            &mut out,
            [row.day, o, g, w, gi, wi, row.pressure, ot, gt, git, wt, wit],
        )?;
        for (_, p) in &row.bhp {
            write!(out, ",{p:.10}")?;
        }
        for (_, p, w, g, rs, rv) in &row.blocks {
            write!(
                out,
                ",{p:.10},{w:.10},{g:.10},{rs:.10},{:.10},{rv:.10}",
                1. - w - g
            )?;
        }
        writeln!(out)?;
    }
    out.flush()
}

fn write_fields(out: &mut impl Write, values: [f64; 12]) -> io::Result<()> {
    write!(out, "{}", values[0])?;
    for x in &values[1..] {
        write!(out, ",{x:.10}")?;
    }
    Ok(())
}

fn run() -> Result<(), String> {
    let start = Instant::now();
    let mut args = std::env::args().skip(1);
    let usage="darcy CASE.DATA [--output FILE | --no-output] [--blocks 1,2,...] [--max-dt DAYS] [--cnv X] [--balance X] [--linear-tol X] [--verbose]";
    let path = args.next().ok_or(usage)?;
    if path == "--help" || path == "-h" {
        println!("{usage}");
        return Ok(());
    }
    let mut opt = Options::default();
    let mut output = Some("-".to_string());
    let mut blocks = None;
    while let Some(arg) = args.next() {
        let mut value = || {
            args.next()
                .ok_or_else(|| format!("missing value for {arg}"))
        };
        match arg.as_str() {
            "--output" => output = Some(value()?),
            "--no-output" => output = None,
            "--verbose" => opt.verbose = true,
            "--blocks" => {
                blocks = Some(
                    value()?
                        .split(',')
                        .map(|s| s.parse::<usize>().map_err(|_| "invalid block"))
                        .collect::<Result<Vec<_>, _>>()?,
                )
            }
            "--max-dt" => opt.max_dt = value()?.parse().map_err(|_| "invalid max step")?,
            "--cnv" => opt.cnv = value()?.parse().map_err(|_| "invalid cnv")?,
            "--balance" => opt.balance = value()?.parse().map_err(|_| "invalid balance")?,
            "--linear-tol" => {
                opt.linear_tolerance = value()?.parse().map_err(|_| "invalid linear tolerance")?
            }
            _ => return Err(format!("unknown flag {arg}\n{usage}")),
        }
    }
    let d = read_deck(&path)?;
    opt.blocks = blocks.unwrap_or_else(|| d.blocks.clone());
    let mut rows = Vec::with_capacity(d.tstep.len());
    let timer = Instant::now();
    let stats = simulate(&d, &opt, |r| {
        if output.is_some() {
            rows.push(r)
        }
    })?;
    let seconds = timer.elapsed().as_secs_f64();
    if let Some(path) = output {
        let dest: Box<dyn Write> = if path == "-" {
            Box::new(io::stdout().lock())
        } else {
            Box::new(std::fs::File::create(&path).map_err(|e| format!("{path}: {e}"))?)
        };
        csv(dest, &rows).map_err(|e| e.to_string())?;
    }
    eprintln!(
        r#"{{"active_cells":{},"report_steps":{},"accepted_steps":{},"rejected_steps":{},"newton_iterations":{},"linear_iterations":{},"max_cnv":{},"max_balance":{},"inventory_error":{:?},"solver_s":{},"wall_s":{}}}"#,
        stats.active,
        d.tstep.len(),
        stats.accepted,
        stats.rejected,
        stats.newton,
        stats.linear,
        stats.max_cnv,
        stats.max_balance,
        stats.inventory_error,
        seconds,
        start.elapsed().as_secs_f64()
    );
    Ok(())
}

fn main() {
    if let Err(e) = run() {
        eprintln!("darcy: {e}");
        std::process::exit(1);
    }
}
