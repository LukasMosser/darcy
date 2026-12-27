//! Parse the regional tables needed by the metric live-oil initializer.

use super::{Fluid, Input};
use crate::deck::Deck;

type Rows = Vec<Vec<f64>>;

fn rows(input: &Input, name: &str) -> Result<Rows, String> {
    input
        .records(name)?
        .iter()
        .map(|row| {
            row.iter()
                .map(|s| crate::deck::num(s).map_err(|e| format!("{name}: {e}")))
                .collect()
        })
        .collect()
}

fn fixed_rows(input: &Input, name: &str, width: usize) -> Result<Rows, String> {
    let mut r = rows(input, name)?;
    if r.last().is_some_and(Vec::is_empty) {
        r.pop();
    }
    if r.is_empty() || r.iter().any(|a| a.len() != width) {
        return Err(format!("{name}: expected {width} values per record"));
    }
    Ok(r)
}

fn ascending(r: &[Vec<f64>], col: usize) -> bool {
    r.windows(2).all(|w| w[0][col] < w[1][col])
}

fn branches(input: &Input, name: &str) -> Result<Vec<Rows>, String> {
    let oil = name == "PVTO";
    let r = rows(input, name)?;
    let mut tables = Vec::new();
    for t in r.split(Vec::is_empty).filter(|t| !t.is_empty()) {
        for a in t {
            if a.len() < 4 || a.len() % 3 != 1 || a[0] < 0. {
                return Err(format!("invalid {name} branch"));
            }
            let mut prev = None;
            for b in a[1..].chunks_exact(3) {
                if b[0] < 0.
                    || b[1] <= 0.
                    || b[2] <= 0.
                    || prev.is_some_and(|x| if oil { b[0] <= x } else { b[0] >= x })
                {
                    return Err(format!(
                        "invalid pressure, ratio or fluid properties in {name}"
                    ));
                }
                prev = Some(b[0]);
            }
        }
        if t.len() < 2
            || !ascending(t, 0)
            || (oil && !ascending(t, 1))
            || t.last().unwrap().len() < 7
            || (!oil && t.iter().any(|a| a[1] <= 0.))
        {
            return Err(format!(
                "{name} needs ordered branches and a complete last branch"
            ));
        }
        tables.push(t.to_vec());
    }
    Ok(tables)
}

fn curves(input: &Input, name: &str, width: usize) -> Result<Vec<Rows>, String> {
    let mut source = rows(input, name)?;
    if source.last().is_some_and(Vec::is_empty) {
        source.pop();
    }
    source
        .iter()
        .map(|t| {
            let points: Rows = t.chunks_exact(width).map(|r| r.to_vec()).collect();
            if t.len() % width != 0 || points.len() < 2 || !ascending(&points, 0) {
                return Err(format!(
                    "{name} needs at least two ordered rows of width {width}"
                ));
            }
            Ok(points)
        })
        .collect()
}

fn tolcrit(input: &Input) -> Result<f64, String> {
    let default = 1e-6;
    let Some(records) = input.keywords.get("TOLCRIT") else {
        return Ok(default);
    };
    let [row] = records.as_slice() else {
        return Err("expected one TOLCRIT record".into());
    };
    match row.as_slice() {
        [] => Ok(default),
        [s] if s == "*" => Ok(default),
        [s] => crate::deck::num(s)
            .ok()
            .filter(|&v| v >= 0.)
            .ok_or_else(|| "TOLCRIT must be finite and nonnegative".into()),
        _ => Err("expected a single TOLCRIT value".into()),
    }
}

pub(in crate::corner) struct Tables {
    pub pvt: Vec<Fluid>,
    pub swof: Vec<Rows>,
    pub sgof: Vec<Rows>,
    pub equil: Rows,
    pub rsvd: Vec<Rows>,
}

impl Tables {
    pub fn fluid_tables(input: &Input) -> Result<Self, String> {
        let oil = branches(input, "PVTO")?;
        let wet = input.keywords.contains_key("VAPOIL");
        if wet == input.keywords.contains_key("PVDG") || wet != input.keywords.contains_key("PVTG")
        {
            return Err("expected either PVDG or VAPOIL with PVTG".into());
        }
        let gas = if wet {
            branches(input, "PVTG")?
        } else {
            let dry = curves(input, "PVDG", 3)?;
            if dry
                .iter()
                .flatten()
                .any(|row| row[0] < 0. || row[1] <= 0. || row[2] <= 0.)
            {
                return Err("invalid dry-gas pressure, volume factor or viscosity".into());
            }
            dry
        };
        let density = fixed_rows(input, "DENSITY", 3)?;
        let water = fixed_rows(input, "PVTW", 5)?;
        let rock = fixed_rows(input, "ROCK", 2)?;
        if [oil.len(), gas.len(), water.len(), rock.len()]
            .iter()
            .any(|&n| n != density.len())
        {
            return Err("inconsistent regional PVT and ROCK table counts".into());
        }
        let mut swof = curves(input, "SWOF", 4)?;
        let mut sgof = curves(input, "SGOF", 4)?;
        // Normalize only the two tabulated kr columns. Critical endpoints
        // and the CPU and CUDA interpolators must see the same knots.
        let cutoff = tolcrit(input)?;
        for row in swof.iter_mut().chain(&mut sgof).flatten() {
            for kr in &mut row[1..=2] {
                if *kr < 0. {
                    return Err("negative relative permeability in SWOF or SGOF".into());
                }
                if *kr <= cutoff {
                    *kr = 0.;
                }
            }
        }
        if swof.is_empty()
            || swof.len() != sgof.len()
            || swof
                .iter()
                .any(|t| t.windows(2).any(|r| r[0][3] < r[1][3]) || t.last().unwrap()[3] < 0.)
            || sgof.iter().flatten().any(|r| r[3] != 0.)
        {
            return Err(
                "expected paired drainage tables with decreasing nonnegative Pcow and zero Pcgo"
                    .into(),
            );
        }
        let mut pvt = Vec::with_capacity(density.len());
        for i in 0..density.len() {
            if density[i].iter().any(|&v| v <= 0.) || water[i][1] <= 0. || water[i][3] <= 0. {
                return Err("nonpositive density, water volume factor or viscosity".into());
            }
            // Fluid's interpolation uses ratios, pressures and volumes in
            // the units of its input. Set metric densities explicitly since
            // the normal constructor converts the FIELD gas density.
            let mut f = Fluid::new(&Deck {
                pvto: oil[i].clone(),
                pvtg: if wet { gas[i].clone() } else { vec![] },
                pvdg: if wet { vec![] } else { gas[i].clone() },
                density: density[i].clone(),
                pvtw: water[i].clone(),
                rock: rock[i].clone(),
                // Drainage curves are selected separately by SATNUM below.
                swof: swof[0].clone(),
                sgof: sgof[0].clone(),
                ..Default::default()
            });
            f.rho.copy_from_slice(&density[i]);
            pvt.push(f);
        }
        Ok(Self {
            pvt,
            swof,
            sgof,
            equil: vec![],
            rsvd: vec![],
        })
    }

    pub fn read(input: &Input) -> Result<Self, String> {
        let fluids = Self::fluid_tables(input)?;
        let equil = fixed_rows(input, "EQUIL", 9)?;
        let rsvd = curves(input, "RSVD", 2)?;
        if rsvd.len() != equil.len() || rsvd.iter().flatten().any(|a| a[1] < 0.) {
            return Err("expected one nonnegative RSVD table per EQUIL region".into());
        }
        for r in &equil {
            if r[1] <= 0. || r[2] < r[4] || r[6] <= 0. {
                return Err("expected positive datum pressure, ordered contacts and RSVD".into());
            }
            if input.keywords.contains_key("VAPOIL") {
                if r[0] != r[4] || r[7] != 0. || r[8] != 0. {
                    return Err("wet-gas EQUIL requires datum at gas-oil contact, contact Rv and cell-center evaluation".into());
                }
            } else if r[0] < r[4] || r[8].fract() != 0. || !(-1000.0..=0.0).contains(&r[8]) {
                return Err("dry-gas EQUIL requires an oil or water datum and center or horizontal subdivisions".into());
            }
        }
        Ok(Self {
            equil,
            rsvd,
            ..fluids
        })
    }
}

// Interpolate a depth or saturation table with endpoint holding.
pub(super) fn sample(curve: &[Vec<f64>], x: f64, col: usize) -> f64 {
    let i = curve
        .partition_point(|r| r[0] < x)
        .clamp(1, curve.len() - 1);
    let (a, b) = (&curve[i - 1], &curve[i]);
    let t = ((x - a[0]) / (b[0] - a[0])).clamp(0., 1.);
    a[col] + t * (b[col] - a[col])
}
