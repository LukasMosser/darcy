//! Resolve analytical boundary connections after ACTNUM and porosity edits.
use super::{field, integer, num, require, Bounds, Deck, Input, Parse, Parser};
use std::collections::{BTreeMap, BTreeSet};

#[derive(Clone, Debug)]
pub enum AquiferKind {
    /// Pressure at a reference depth in ft, initial storage in STB/psi,
    /// productivity in STB/(day psi). Default pressure uses equilibrium.
    Fetkovich {
        depth: f64,
        pressure: Option<f64>,
        storage: f64,
        productivity: f64,
    },
    /// Surface water flux in STB/(day ft²), by zero-based report interval.
    Flux(BTreeMap<usize, f64>),
}

#[derive(Clone, Debug)]
pub struct Aquifer {
    pub id: usize,
    pub kind: AquiferKind,
    /// Zero-based global cell and effective connection area in ft².
    pub connections: Vec<(usize, f64)>,
}

struct Selection {
    id: usize,
    bounds: Bounds,
    axis: usize,
    positive: bool,
    area: Option<f64>,
    multiplier: f64,
}

#[derive(Default)]
pub(super) struct InputData {
    sources: BTreeMap<usize, AquiferKind>,
    selections: Vec<Selection>,
}

impl Parser {
    pub(super) fn aquifer_input(&mut self, key: &str, src: &mut Input<'_>) -> Parse<()> {
        if key == "AQUDIMS" {
            let r = src.record()?;
            return require(
                r.len() <= 8 && r.iter().all(|v| v.is_empty() || integer(v).is_ok()),
                "expected up to eight AQUDIMS sizes",
            );
        }
        require(self.seen.contains("WATER"), "aquifers require WATER")?;
        require(
            !self.seen.contains("SCHEDULE") || key == "AQUFLUX",
            "only AQUFLUX changes are supported in SCHEDULE",
        )?;
        loop {
            let r = src.record()?;
            if r.is_empty() {
                return Ok(());
            }
            let id = integer(r[0])?;
            require(id > 0, "expected a positive aquifer ID")?;
            match key {
                "AQUANCON" => {
                    require(
                        (8..=11).contains(&r.len())
                            && field(&r, 10, "NO") == "NO"
                            && self.bounds.is_none()
                            && r[1..7].iter().all(|s| !s.is_empty()),
                        "expected explicit I/J/K bounds and an exterior connection outside BOX",
                    )?;
                    let bounds = self.bounds(&r[1..7])?;
                    let axis = match r[7].trim_end_matches(['+', '-']) {
                        "X" | "I" => 0,
                        "Y" | "J" => 1,
                        "Z" | "K" => 2,
                        _ => return Err("unknown AQUANCON face".into()),
                    };
                    require(r[7].len() <= 2, "invalid AQUANCON direction")?;
                    let area = r
                        .get(8)
                        .filter(|s| !s.is_empty())
                        .map(|s| num(s))
                        .transpose()?;
                    let multiplier = num(field(&r, 9, "1"))?;
                    require(
                        area.is_none_or(|x| x >= 0.) && multiplier >= 0.,
                        "negative area or multiplier",
                    )?;
                    self.aquifers.selections.push(Selection {
                        id,
                        bounds,
                        axis,
                        positive: !r[7].ends_with('-'),
                        area,
                        multiplier,
                    });
                }
                "AQUFETP" => {
                    require(
                        (6..=9).contains(&r.len()) && integer(field(&r, 6, "1"))? == 1
                            && num(field(&r, 7, "0"))? == 0. && field(&r, 8, "").is_empty(),
                        "expected depth, pressure, volume, compressibility, PI and default water table, salinity and temperature",
                    )?;
                    let depth = num(r[1])?;
                    let pressure = (!r[2].is_empty()).then(|| num(r[2])).transpose()?;
                    let volume = num(r[3])?;
                    let storage = volume * num(r[4])?;
                    let productivity = num(r[5])?;
                    require(
                        volume > 0.
                            && storage > 0.
                            && storage.is_finite()
                            && productivity > 0.
                            && pressure.is_none_or(|p| p > 0.),
                        "expected positive storage, volume, pressure and PI",
                    )?;
                    let source = AquiferKind::Fetkovich {
                        depth,
                        pressure,
                        storage,
                        productivity,
                    };
                    require(
                        self.aquifers.sources.insert(id, source).is_none(),
                        "duplicate aquifer ID",
                    )?;
                }
                "AQUFLUX" => {
                    require(
                        (2..=5).contains(&r.len())
                            && num(field(&r, 2, "0"))? == 0.
                            && r.iter().skip(3).all(|s| s.is_empty()),
                        "expected flux with default salinity, temperature and pressure",
                    )?;
                    let source = self
                        .aquifers
                        .sources
                        .entry(id)
                        .or_insert_with(|| AquiferKind::Flux(BTreeMap::new()));
                    let AquiferKind::Flux(changes) = source else {
                        return Err(format!("conflicting aquifer types for {id}"));
                    };
                    changes.insert(self.d.tstep.len(), num(r[1])?);
                }
                _ => unreachable!(),
            }
        }
    }
}

impl InputData {
    pub(super) fn finish(self, d: &Deck) -> Parse<Vec<Aquifer>> {
        let mut sources: BTreeMap<_, _> = self
            .sources
            .into_iter()
            .map(|(id, kind)| {
                (
                    id,
                    Aquifer {
                        id,
                        kind,
                        connections: vec![],
                    },
                )
            })
            .collect();
        let mut seen = BTreeSet::new();
        for s in self.selections {
            let aquifer = sources
                .get_mut(&s.id)
                .ok_or_else(|| format!("AQUANCON references undefined aquifer {}", s.id))?;
            let [i1, i2, j1, j2, k1, k2] = s.bounds;
            let axis = s.axis;
            let step = [1, d.nx, d.nx * d.ny][axis];
            let extent = [d.nx, d.ny, d.nz][axis];
            for k in k1..=k2 {
                for j in j1..=j2 {
                    for i in i1..=i2 {
                        let g = i - 1 + d.nx * (j - 1 + d.ny * (k - 1));
                        if d.actnum[g] == 0. {
                            continue;
                        }
                        let pos = [i, j, k][axis];
                        let interior = if s.positive {
                            pos < extent && d.actnum[g + step] > 0.
                        } else {
                            pos > 1 && d.actnum[g - step] > 0.
                        };
                        if interior {
                            continue;
                        }
                        let dim = [d.dx[g], d.dy[g], d.dz[g]];
                        let geometric = dim[(axis + 1) % 3] * dim[(axis + 2) % 3];
                        // AQUFLUX uses the actual face, even when an influx
                        // coefficient was supplied for an analytical model.
                        let area = match aquifer.kind {
                            AquiferKind::Fetkovich { .. } => s.area.unwrap_or(geometric),
                            AquiferKind::Flux(_) => geometric,
                        } * s.multiplier;
                        require(area.is_finite(), "invalid AQUANCON effective area")?;
                        if area == 0. {
                            continue;
                        }
                        if !seen.insert(g) {
                            return Err(format!(
                                "multiple AQUANCON connections to block {}",
                                g + 1
                            ));
                        }
                        aquifer.connections.push((g, area));
                    }
                }
            }
        }
        for aquifer in sources.values() {
            if aquifer.connections.is_empty() {
                return Err(format!(
                    "no active AQUANCON boundary for aquifer {}",
                    aquifer.id
                ));
            }
            if let AquiferKind::Flux(changes) = &aquifer.kind {
                require(
                    !changes.contains_key(&d.tstep.len()),
                    "AQUFLUX after final timestep",
                )?;
            }
        }
        Ok(sources.into_values().collect())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{simulate, Options};
    use std::path::Path;

    const BASE: &str = include_str!("../../tests/aquifer.DATA");

    fn parse(text: &str) -> Parse<Deck> {
        let mut parser = Parser::default();
        parser.d.drsdt = f64::INFINITY;
        parser.source(text, Path::new("in-memory.DATA"))?;
        parser.finish()
    }

    #[test]
    fn flux_uses_face_area_multiplier_and_schedule_without_affecting_injection() {
        let text = BASE
            .replace("'X-'", "'I-' 20 0.5")
            .replace("AQUFETP\n 1 5000 2200 1E6 1E-4 0.8", "AQUFLUX\n 1 0.1")
            .replace("TSTEP 1 2 3 /", "TSTEP 1 / AQUFLUX 1 -0.04 / / TSTEP 2 3 /");
        let d = parse(&text).unwrap();
        // 100 ft x 5 ft face, multiplied by 0.5. An AQUANCON
        // coefficient only affects pressure-driven analytical aquifers.
        assert_eq!(d.aquifers[0].connections, vec![(0, 250.)]);
        let mut rates = vec![];
        let stats = simulate(&d, &Options::default(), |row| {
            let a = row.aquifers[0];
            assert_eq!(a.pressure, 0.);
            assert_eq!(row.injected[1], 0.);
            rates.push((a.rate, a.total));
        })
        .unwrap();
        assert_eq!(rates, [(25., 25.), (-10., 5.), (-10., -25.)]);
        assert!(stats.inventory_error[1].abs() < 1e-7);
    }

    #[test]
    fn filters_inactive_and_interior_cells_and_weights_the_water_potential() {
        let deck = |grid: &str, tanks: &str| {
            let text = include_str!("../../tests/small.DATA")
                .replace("PROPS", &format!("{grid}\nPROPS"))
                .replace("PRESSURE 3*2600", "PRESSURE 2600 2600 2800")
                .replace("SUMMARY", &format!("AQUFETP\n{tanks}\n/\nSUMMARY"));
            parse(&text).unwrap()
        };
        let both = "2 5020 * 1E6 1E-4 2 / 1 5020 2600 1E6 1E-4 2 /";
        let d = deck(
            "AQUANCON 2 1 3 1 1 1 1 X+ 300 2 / 1 1 3 1 1 1 1 X- / /",
            both,
        );
        assert_eq!(d.aquifers[0].connections, [(0, 8000.)]);
        assert_eq!(d.aquifers[1].connections, [(2, 600.)]);
        let d = deck(
            "ACTNUM 1 0 1 /\nAQUANCON 2 1 2 1 1 1 1 X+ 300 2 / 1 3 3 1 1 1 1 Z- / /",
            both,
        );
        assert_eq!(d.aquifers[0].connections, [(2, 40000.)]);
        assert_eq!(d.aquifers[1].connections, [(0, 600.)]);
        let d = deck(
            "ACTNUM 1 0 1 /\nAQUANCON 2 1 2 1 1 1 1 X+ 300 2 / 2 3 3 1 1 1 1 Z- 200 / /",
            "2 5020 * 1E6 1E-4 2 /",
        );
        let f = crate::fluid::Fluid::new(&d);
        let grid = crate::model::Grid::new(&d, &f).unwrap();
        let props: Vec<_> = grid
            .state
            .iter()
            .map(|&s| f.eval(s, f64::INFINITY))
            .collect();
        let a = crate::aquifer::Boundary::new(&d, &d.aquifers[0], &grid.local, &props).unwrap();
        assert_eq!(a.accepted.pressure, 2650.);
    }

    #[test]
    fn rejects_unimplemented_or_inconsistent_controls() {
        for (from, to, error) in [
            ("1 5000", "2 5000", "undefined aquifer"),
            ("1 5000", "0 5000", "positive aquifer ID"),
            ("1E6", "-1E6", "positive storage"),
            ("1E-4 0.8", "1E-4 0.8 2", "default water table"),
            ("'X-'", "X- 2* YES", "exterior"),
            ("'X-'", "X- * -1", "negative area"),
            ("'X-'", "X- * 0", "no active"),
            ("'X-'", "XY", "face"),
            ("'X-'", "X- / 1 1 1 1 1 1 1 Z-", "multiple AQUANCON"),
            (
                "SCHEDULE",
                "SCHEDULE AQUFETP 1 5000 3200 1E6 1E-4 1 / /",
                "only AQUFLUX",
            ),
            (
                "SCHEDULE",
                "SCHEDULE AQUFLUX 1 0.1 / /",
                "conflicting aquifer",
            ),
            ("WATER", "", "require WATER"),
        ] {
            let err = parse(&BASE.replace(from, to)).unwrap_err();
            assert!(err.contains(error), "{err} lacks {error}");
        }
    }
}
