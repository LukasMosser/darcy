//! METRIC group rate targets, resolved before the CPU/CUDA split.
use super::{field, num, Control, Interval, Production, Well};
use crate::{
    corner::properties::Properties,
    fluid::{c, Fluid, Props},
};
use std::collections::BTreeMap;

#[derive(Default, Clone, Debug)]
struct Targets {
    injection: [Option<f64>; 2],
    production: Option<(Production, f64)>,
}

#[derive(Default, Clone, Debug)]
pub(in crate::corner::wells) struct Groups {
    parent: BTreeMap<String, String>,
    rates: BTreeMap<String, Targets>,
    allocation: Vec<Allocation>,
}

#[derive(Clone, Debug)]
struct Allocation {
    limit: f64,
    /// Open well index and explicit request, or None for GRUP.
    members: Vec<(usize, Option<f64>)>,
}

impl Production {
    fn parse(keyword: &str, r: &[&str]) -> Result<(Self, f64), String> {
        let group = keyword == "GCONPROD";
        let (mode, first, reservoir, end) = if group {
            (1, 2, 13, r.len())
        } else {
            (2, 3, 7, 8)
        };
        let (basis, slot) = match field(r, mode, "") {
            "ORAT" => (Self::Oil, first),
            "WRAT" => (Self::Water, first + 1),
            "GRAT" => (Self::Gas, first + 2),
            "LRAT" => (Self::Liquid, first + 3),
            "RESV" => (Self::Reservoir, reservoir),
            s => return Err(format!("unsupported {keyword} mode {s}")),
        };
        let value = num(field(r, slot, ""))?;
        if value < 0. || (first..end).any(|i| i != slot && !field(r, i, "").is_empty()) {
            return Err(format!(
                "expected one nonnegative {keyword} target for {}",
                r[0]
            ));
        }
        Ok((basis, value))
    }
}

impl Well {
    pub(super) fn production(&mut self, r: &[&str]) -> Result<(), String> {
        self.status(field(r, 1, "OPEN"))?;
        if (self.shut || self.stop) && r.iter().skip(2).all(|s| s.is_empty()) {
            return Ok(());
        }
        self.limit = num(field(r, 8, "1.01325"))?;
        if self.limit <= 0. || r.iter().skip(9).any(|s| !s.is_empty()) {
            return Err(format!(
                "unsupported WCONPROD pressure control for {}",
                self.name
            ));
        }
        self.group_rate = field(r, 2, "") == "GRUP";
        if self.group_rate {
            if (3..8).any(|i| !field(r, i, "").is_empty()) {
                return Err("WCONPROD GRUP requires default individual rates".into());
            }
            self.control = Control::GroupProducer;
            self.target = 0.;
        } else {
            let (basis, target) = Production::parse("WCONPROD", r)?;
            self.control = Control::Rate(basis);
            self.target = target;
        }
        Ok(())
    }

    /// Deliverability at the pressure limit with the last accepted
    /// mobilities and current lagged heads. Use the same mixed-stream
    /// residual as Newton, without mutating the accepted connection rates.
    fn potential(&self, props: &[Props], fluid: &Fluid) -> Result<f64, String> {
        let mut probe = self.clone();
        probe.target = 1.;
        probe.bhp_limited = self.injector();
        let mut q = vec![[c(0.); 3]; self.perf.len()];
        let mut residual = |x| {
            let v = probe.rates(props, fluid, c(x), None, &mut q).0;
            if v.is_finite() {
                Ok(v)
            } else {
                Err(format!("nonfinite group potential for {}", self.name))
            }
        };
        let above = |p: &super::Perf| props[p.cell].pressure[0].0 - p.head > self.limit;
        if !self.injector() {
            return if self.perf.iter().any(above) {
                Ok((residual(self.limit)? + 1.).max(0.))
            } else {
                Ok(0.)
            };
        }
        if !self.perf.iter().any(above) {
            // All connections take a pure injected stream, so the
            // residual in positive surface rate is q - capacity.
            return Ok((1. - residual(-1.)?).max(0.));
        }
        // Crossflow changes stream composition. Bracket the external rate
        // at fixed pressure, staying away from a spurious zero-flow root.
        let mut lo = 0.;
        let mut hi = self.target.max(1.);
        while residual(-hi)? < 0. {
            lo = hi;
            hi *= 2.;
            if !hi.is_finite() {
                return Err(format!("unbounded potential for {}", self.name));
            }
        }
        for _ in 0..50 {
            let mid = lo + 0.5 * (hi - lo);
            if residual(-mid)? < 0. {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        Ok(lo)
    }
}

impl Groups {
    fn path<'a>(&'a self, name: &'a str) -> impl Iterator<Item = &'a str> {
        std::iter::successors(Some(name), |&g| {
            (g != "FIELD").then(|| self.parent.get(g).map_or("FIELD", String::as_str))
        })
    }

    pub(super) fn record(&mut self, key: &str, r: &[&str]) -> Result<(), String> {
        let group = r[0];
        if group.is_empty() || group.contains('*') {
            return Err(format!("{key} requires an explicit group name"));
        }
        if key == "GRUPTREE" {
            let parent = field(r, 1, "FIELD");
            if group == "FIELD" || r.len() > 2 || parent.contains('*') {
                return Err(format!("invalid GRUPTREE edge {group} to {parent}"));
            }
            if self.path(parent).any(|p| p == group) {
                return Err(format!("cyclic GRUPTREE edge {group} to {parent}"));
            }
            self.parent.insert(group.to_owned(), parent.to_owned());
            return Ok(());
        }
        if key == "GCONPROD" {
            self.rates.entry(group.to_owned()).or_default().production =
                if field(r, 1, "NONE") == "NONE" && r.iter().skip(2).all(|s| s.is_empty()) {
                    None
                } else {
                    Some(Production::parse(key, r)?)
                };
            return Ok(());
        }
        let phase = match field(r, 1, "") {
            "WATER" | "WAT" => 0,
            "GAS" => 1,
            _ => return Err("expected WATER or GAS in GCONINJE".into()),
        };
        if r.iter().skip(4).any(|s| !s.is_empty()) {
            return Err(format!("unsupported GCONINJE constraints for {group}"));
        }
        let rate = match field(r, 2, "") {
            "RATE" => {
                let value = num(field(r, 3, ""))?;
                if value < 0. {
                    return Err(format!("negative GCONINJE target for {group}"));
                }
                Some(value)
            }
            "NONE" if field(r, 3, "").is_empty() => None,
            _ => return Err(format!("expected GCONINJE RATE or NONE for {group}")),
        };
        self.rates.entry(group.to_owned()).or_default().injection[phase] = rate;
        Ok(())
    }

    /// Apply child ceilings before parents. A GRUP well shares unused capacity
    /// at its nearest controlled ancestor. Explicit rates are upper bounds.
    /// Surface targets can be undershot by local BHP constraints in Newton.
    pub(super) fn allocate(&mut self, wells: &mut [Well]) -> Result<(), String> {
        let mut assigned = vec![false; wells.len()];
        let mut groups: Vec<_> = self.rates.iter().collect();
        groups.sort_by_cached_key(|(g, _)| std::cmp::Reverse(self.path(g).count()));
        for (group, rates) in groups {
            let limits = [
                rates.injection[0].map(|v| (Control::WaterRate, v)),
                rates.injection[1].map(|v| (Control::GasRate, v)),
                rates.production.map(|(p, v)| (Control::Rate(p), v)),
            ];
            for (mode, cap) in limits.into_iter().flatten() {
                let mut requested = 0.;
                let mut delegates = 0;
                let mut members = Vec::new();
                for (i, w) in wells.iter().enumerate() {
                    if w.stop || !self.path(&w.group).any(|g| g == group) {
                        continue;
                    }
                    if matches!(mode, Control::Rate(_)) {
                        // A GRUP delegate provisionally assigned zero by a
                        // child may later receive some of its capacity.
                        if w.injector() || (!w.group_rate && w.stopped()) {
                            continue;
                        }
                        if w.control != mode && w.control != Control::GroupProducer {
                            return Err(format!(
                                "incompatible GCONPROD basis for {} in {group}",
                                w.name
                            ));
                        }
                    } else if w.control != mode {
                        continue;
                    }
                    if w.group_rate && !assigned[i] {
                        delegates += 1;
                    } else {
                        requested += w.target;
                    }
                    members.push(i);
                }
                if !requested.is_finite() {
                    return Err(format!("group rate overflow for {group}"));
                }
                // First construct state-independent schedule targets. Keep
                // the unscaled requests for groups needing a potential split.
                if members.len() > 1 && (requested > cap || delegates > 0) {
                    self.allocation.push(Allocation {
                        limit: cap,
                        members: members
                            .iter()
                            .map(|&i| {
                                let w = &wells[i];
                                (i, (!w.group_rate || assigned[i]).then_some(w.target))
                            })
                            .collect(),
                    });
                }
                let scale = if requested > cap { cap / requested } else { 1. };
                for i in members {
                    let w = &mut wells[i];
                    if w.group_rate && !assigned[i] {
                        w.control = mode;
                        w.target = (cap - requested).max(0.) / f64::from(delegates);
                        assigned[i] = true;
                    } else {
                        w.target *= scale;
                    }
                }
            }
        }
        for (w, assigned) in wells.iter().zip(assigned) {
            if w.group_rate && !w.stop && !assigned {
                let keyword = if w.injector() { "GCONINJE" } else { "GCONPROD" };
                return Err(format!("GRUP well {} has no {keyword} target", w.name));
            }
        }
        Ok(())
    }
}

struct Share {
    i: usize,
    priority: usize,
    maximum: f64,
    weight: f64,
}

/// Saturate the lowest request-to-potential ratios first and divide
/// the residual budget in proportion to the remaining well potentials.
fn split(mut budget: f64, shares: &mut [Share], wells: &mut [Well]) {
    shares.sort_by(|a, b| {
        a.priority
            .cmp(&b.priority)
            .then_with(|| (a.maximum / a.weight).total_cmp(&(b.maximum / b.weight)))
    });
    for tier in shares.chunk_by(|a, b| a.priority == b.priority) {
        let mut total: f64 = tier.iter().map(|s| s.weight).sum();
        for (k, s) in tier.iter().enumerate() {
            let fraction = if k + 1 == tier.len() {
                1.
            } else {
                (s.weight / total).min(1.)
            };
            let value = s.maximum.min(fraction * budget);
            wells[s.i].target = value;
            total -= s.weight;
            budget -= value;
        }
    }
}

impl Interval {
    /// Freeze allocation once per attempted interval of integration.
    /// Both CPU and CUDA use these targets for all Newton iterations.
    pub(in crate::corner) fn rebalance(
        &self,
        wells: &mut [Well],
        props: &[Props],
        laws: &Properties,
    ) -> Result<(), String> {
        if self.groups.allocation.is_empty() {
            return Ok(());
        }
        let mut assigned = vec![false; wells.len()];
        for plan in &self.groups.allocation {
            let mut shares = Vec::with_capacity(plan.members.len());
            for &(i, request) in &plan.members {
                let w = &mut wells[i];
                // When an ancestor also binds, the computed child rate
                // becomes the well ceiling at its parent.
                let request = if assigned[i] { Some(w.target) } else { request };
                assigned[i] = true;
                let capacity = w.potential(props, laws.pvt(w.perf[0].cell))?;
                w.target = 0.;
                if capacity > 0. {
                    let priority = match request {
                        Some(r) if r > capacity => 0,
                        Some(_) => 1,
                        None => 2,
                    };
                    shares.push(Share {
                        i,
                        priority,
                        maximum: request.unwrap_or(capacity).min(capacity),
                        weight: capacity,
                    });
                }
            }
            split(plan.limit, &mut shares, wells);
        }
        Ok(())
    }
    /// Current surface rate ceiling for a group, in Sm³/day.
    pub fn injection_limit(&self, group: &str, water: bool) -> Option<f64> {
        self.groups.rates.get(group)?.injection[usize::from(!water)]
    }

    /// Group target in surface or reservoir m³/day, depending on its basis.
    pub fn production_limit(&self, group: &str) -> Option<(Production, f64)> {
        self.groups.rates.get(group)?.production
    }
}
