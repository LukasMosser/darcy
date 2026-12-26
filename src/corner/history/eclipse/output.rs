//! Single-report promotion. Keep failed exports away from the final path.
use super::{records::Writer, Exchange, Model, Progress};
use std::{
    fs::{self, File},
    io::{self, BufWriter, Error, Write},
    path::Path,
};

// Calendar dates use Gregorian days from 1 January 0001 (deck::calendar_day).
fn before(year: i32) -> i32 {
    let y = year - 1;
    y * 365 + y / 4 - y / 100 + y / 400
}

pub(super) fn date(serial: f64) -> [i32; 6] {
    let seconds = (serial * 86400.).round() as i64;
    let days = (seconds / 86400) as i32;
    let mut y = (days / 366).max(1);
    while before(y + 1) <= days {
        y += 1;
    }
    let mut d = days - before(y);
    let mut m = 1;
    for n in [
        31,
        28 + before(y + 1) - before(y) - 365,
        31,
        30,
        31,
        30,
        31,
        31,
        30,
        31,
        30,
        31,
    ] {
        if d < n {
            break;
        }
        d -= n;
        m += 1;
    }
    [
        d + 1,
        m,
        y,
        (seconds / 3600 % 24) as i32,
        (seconds / 60 % 60) as i32,
        (seconds % 60) as i32 * 1_000_000,
    ]
}

impl Exchange {
    pub(in crate::corner::history) fn write(
        &self,
        path: &Path,
        p: &Progress,
        m: &Model,
    ) -> io::Result<()> {
        let mut tmp = path.as_os_str().to_owned();
        tmp.push(format!(".{}.tmp", std::process::id()));
        let file = File::create_new(&tmp)?;
        let result = self
            .encode(file, p, m)
            .and_then(|()| fs::hard_link(&tmp, path));
        let _ = fs::remove_file(&tmp);
        result
    }

    fn encode(&self, file: File, p: &Progress, m: &Model) -> io::Result<()> {
        let mut w = Writer(BufWriter::new(file));
        let mut h = [0; 411];
        let nw = self.order.wells.len();
        let nc = m.wells.iter().map(|v| v.perf.len()).max().unwrap_or(1);
        let ng = self.groups + 1;
        let wx = self.width();
        let cx = 58 + 5 * self.stride;
        let report = p.completed as i32;
        let time = date(self.start + p.day);
        h[1] = 201802;
        h[2] = 1;
        h[8..11].copy_from_slice(&self.dims.map(|d| d as i32));
        h[11] = self.cells.len() as i32;
        h[14] = 7;
        let children = nw.max(self.order.groups.len()).max(1);
        if children.saturating_mul(ng) > 32 * 1024 * 1024 {
            return Err(Error::other("Eclipse group windows too large"));
        }
        h[16..21].copy_from_slice(&[
            nw as i32,
            nc as i32,
            self.order.groups.len() as i32,
            children as i32,
            ng as i32,
        ]);
        h[24..28].copy_from_slice(&[162, 136, wx as i32, 3]);
        h[32..35].copy_from_slice(&[25, 41, cx as i32]);
        h[36..40].copy_from_slice(&[97 + children as i32, 112, 208, 5]);
        h[64..67].copy_from_slice(&time[..3]);
        h[67] = report;
        h[68] = report;
        h[94] = 100;
        h[163] = nw as i32;
        h[206] = time[3];
        h[207] = time[4];
        h[410] = time[5];
        let mut d = [0.; 229];
        d[0] = p.day;
        d[1] = p.proposal.unwrap_or(1.);
        let y = date(self.start)[2];
        d[160] = (y as f64 * 365.25).floor() + self.start.floor() - before(y) as f64 + 1.;
        d[161] = d[160] + p.day;
        let mut logi = [0; 121];
        logi[0] = -1;
        logi[1] = -1;
        logi[6] = -1;
        w.ints("SEQNUM", &[report])?;
        w.ints("INTEHEAD", &h)?;
        w.ints("LOGIHEAD", &logi)?;
        w.reals("DOUBHEAD", &d, true)?;

        // The FIELD window is last, after padding for unused groups.
        let mut xgrp = vec![0.; ng * 208];
        let f = &mut xgrp[self.groups * 208..];
        f[10..13].copy_from_slice(&p.produced.0);
        f[14..17].copy_from_slice(&p.injected.0);
        let mut zg = vec![""; ng * 5];
        zg[self.groups * 5] = "FIELD";
        let mut ig = vec![0; ng * h[36] as usize];
        let group_id = |name: &str| {
            self.order
                .groups
                .iter()
                .position(|(g, _)| g == name)
                .unwrap_or(self.groups)
        };
        let mut members = vec![Vec::new(); ng];
        let mut direct = vec![Vec::new(); ng];
        for (j, (name, parent)) in self.order.wells.iter().enumerate() {
            let mut index = group_id(parent);
            direct[index].push(j as i32 + 1);
            if let Some(t) = self.totals.get(name) {
                while index != self.groups {
                    for k in 0..3 {
                        xgrp[index * 208 + 10 + k] += t[18 + k];
                        xgrp[index * 208 + 14 + k] += t[22 + k];
                    }
                    index = group_id(&self.order.groups[index].1);
                }
            }
        }
        for (j, (name, parent)) in self.order.groups.iter().enumerate() {
            zg[j * 5] = name;
            members[group_id(parent)].push(j as i32 + 1);
        }
        for j in (0..self.order.groups.len()).chain([self.groups]) {
            let fields = &mut ig[j * h[36] as usize..];
            let grouped = !members[j].is_empty();
            let ids = if grouped { &members[j] } else { &direct[j] };
            fields[..ids.len()].copy_from_slice(ids);
            let extra = &mut fields[children..];
            extra[0] = ids.len() as i32;
            extra[26] = i32::from(grouped);
            if j != self.groups {
                extra[28] = group_id(&self.order.groups[j].1) as i32 + 1;
            }
            for n in [88, 89, 95, 96] {
                extra[n] = j as i32 + 1;
            }
        }
        w.ints("IGRP", &ig)?;
        w.reals("SGRP", &vec![0.; ng * 112], false)?;
        w.reals("XGRP", &xgrp, true)?;
        w.chars("ZGRP", &zg)?;
        self.write_wells(&mut w, m, nc, cx)?;
        w.ints("DRCYACT", &self.cells)?;
        // Eclipse reports carry saturations but no explicit phase flags
        // at a zero-saturation phase boundary, or timestep feedback.
        let phases: Vec<_> = m
            .state
            .iter()
            .map(|s| match s.phase {
                super::Hydrocarbon::Both => 0,
                super::Hydrocarbon::Oil => 1,
                super::Hydrocarbon::Gas => 2,
            })
            .collect();
        w.ints("DRCYPHAS", &phases)?;
        let mut feedback = vec![
            p.proposal.unwrap(),
            p.plume.dt.unwrap_or(0.),
            p.plume.concentration,
        ];
        feedback.extend(
            m.wells
                .iter()
                .map(|v| p.plume.flowing.get(&v.name).copied().unwrap_or(-1.)),
        );
        feedback.extend(self.names.iter().map(|name| {
            if name == "SEA" {
                m.tracer.crossflow_loss
            } else {
                m.tracer.others.get(name).map_or(0., |v| v.crossflow_loss)
            }
        }));
        w.reals("DRCYCTRL", &feedback, true)?;
        w.message("STARTSOL")?;
        w.reals("PPCW", &self.pcow, true)?;
        for key in ["PRESSURE", "SWAT", "SGAS", "RS", "RV", "SOMAX", "SGMAX"] {
            let v: Vec<_> = m
                .state
                .iter()
                .enumerate()
                .map(|(i, s)| match key {
                    "PRESSURE" => s.p,
                    "SWAT" => s.sw,
                    "SGAS" => s.sg(),
                    "RS" => m.props[i].rs.0,
                    "RV" => m.props[i].rv.0,
                    "SOMAX" => m.laws.extrema(i)[0],
                    _ => m.laws.extrema(i)[1],
                })
                .collect();
            w.reals(key, &v, true)?;
        }
        let zero = vec![0.; m.state.len()];
        for name in &self.names {
            let key = format!("{name}F");
            w.chars("ZTRACER", &[&key, "/RM3"])?;
            let tracer = if name == "SEA" {
                Some(&m.tracer)
            } else {
                m.tracer.others.get(name)
            };
            w.reals(
                &key,
                tracer.map(|t| &t.concentration).unwrap_or(&zero),
                true,
            )?;
        }
        if !self.thresholds.is_empty() {
            w.reals("THRESHPR", &self.thresholds, true)?;
        }
        w.message("ENDSOL")?;
        w.0.flush()?;
        w.0.get_ref().sync_all()
    }

    fn write_wells(
        &self,
        w: &mut Writer<impl Write>,
        m: &Model,
        nc: usize,
        cx: usize,
    ) -> io::Result<()> {
        let nw = self.order.wells.len();
        if nw == 0 {
            return Ok(());
        }
        let wx = self.width();
        if nw.saturating_mul(nc).saturating_mul(cx) > 32 * 1024 * 1024 {
            return Err(Error::other("Eclipse completion windows too large"));
        }
        let mut iw = vec![0; nw * 162];
        let mut sw = vec![0.; nw * 136];
        let mut xw = vec![0.; nw * wx];
        let mut zw = vec![""; nw * 3];
        let mut ic = vec![0; nw * nc * 25];
        let mut sc = vec![0.; nw * nc * 41];
        let mut xc = vec![0.; nw * nc * cx];
        for (j, (name, group)) in self.order.wells.iter().enumerate() {
            zw[3 * j] = name;
            let i = &mut iw[j * 162..];
            let x = &mut xw[j * wx..(j + 1) * wx];
            if let Some(t) = self.totals.get(name) {
                x.copy_from_slice(t);
            }
            i[5] = self
                .order
                .groups
                .iter()
                .position(|(g, _)| g == group)
                .unwrap_or(self.order.groups.len()) as i32
                + 1;
            let Some(v) = m.wells.iter().find(|v| &v.name == name) else {
                i[10] = -1000;
                continue;
            };
            let (datum, limit, control) = v.restart_controls();
            i[4] = v.perf.len() as i32;

            i[6] = if v.water_injector() {
                3
            } else if v.injector() {
                4
            } else {
                1
            };
            i[7] = control;
            i[8] = control;
            i[10] = 1;
            i[15] = 1;
            sw[j * 136 + 6] = limit;
            sw[j * 136 + 9] = datum;
            x[..3].copy_from_slice(&v.q);
            x[3] = v.q[0] + v.q[1];
            x[6] = v.bhp;
            x[41] = limit;
            for (k, ((cell, pressure, rates), (wi, depth))) in
                v.perforations().zip(v.restart_connections()).enumerate()
            {
                let c = j * nc + k;
                let pos = self.ijk(cell);
                if k == 0 {
                    i[..3].copy_from_slice(&pos);
                }
                i[3] = pos[2];
                ic[25 * c] = k as i32 + 1;
                ic[25 * c + 1..25 * c + 4].copy_from_slice(&pos);
                ic[25 * c + 5] = 1;
                ic[25 * c + 12] = k as i32 + 1;
                ic[25 * c + 13] = 3;
                sc[41 * c] = wi;
                sc[41 * c + 1] = depth;
                sc[41 * c + 11] = wi;
                xc[cx * c..cx * c + 3].copy_from_slice(&rates);
                xc[cx * c + 34] = pressure;
            }
        }
        w.ints("IWEL", &iw)?;
        w.reals("SWEL", &sw, false)?;
        w.reals("XWEL", &xw, true)?;
        w.chars("ZWEL", &zw)?;
        w.ints("ICON", &ic)?;
        w.reals("SCON", &sc, false)?;
        w.reals("XCON", &xc, true)
    }
}
