//! Run the CUDA two-phase specialization. Keep the standard CLI dependency free.
fn main() -> Result<(), String> {
    let start = std::time::Instant::now();
    let mut args = std::env::args().skip(1);
    let usage = "usage: darcy-cuda DECK [END_DAY] [--verbose]";
    let path = args.next().ok_or(usage)?;
    if path == "-h" || path == "--help" {
        println!("{usage}");
        return Ok(());
    }
    let mut until = None;
    let mut verbose = false;
    for arg in args {
        if arg == "--verbose" {
            verbose = true;
        } else if until.is_none() {
            let day = arg.parse::<f64>().map_err(|_| usage)?;
            if !day.is_finite() || day <= 0. {
                return Err("expected a positive end day".into());
            }
            until = Some(day);
        } else {
            return Err(usage.into());
        }
    }
    let deck = darcy::deck::read_deck(&path)?;
    darcy::accelerated::run(&deck, until.unwrap_or(f64::INFINITY), verbose, start)
}
