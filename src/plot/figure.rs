//! Static figure with charton: 90 % and 50 % bands, posterior mean and the
//! observations per condition; one panel per site (and length-scale).
//!
//! The SVG structure is what `assets/viewer.js` reads: per panel a
//! `g.charton-plot` group; layer 0 = 90 % band, 1 = 50 % band, 2 = mean line,
//! 3 = observations, 4 = error bars (when any); band series are named
//! `<panel id>|<condition>`, line and point series `<condition>`.

use super::{BoxResult, Panel};
use charton::error::ChartonError;
use charton::prelude::*;
use std::path::Path;

pub const Z50: f64 = 0.674_489_750_196_081_7;
pub const Z90: f64 = 1.644_853_626_951_472_2;

/// Axis titles.
pub struct Labels {
    pub x: String,
    pub y: String,
}

#[derive(Default)]
struct Cols {
    panel: Vec<String>,
    cond: Vec<String>,
    grp: Vec<String>,
    x: Vec<f64>,
    y: Vec<f64>,
}

impl Cols {
    fn push(&mut self, panel: &str, cond: &str, grp: String, x: f64, y: f64) {
        self.panel.push(panel.to_string());
        self.cond.push(cond.to_string());
        self.grp.push(grp);
        self.x.push(x);
        self.y.push(y);
    }

    fn ds(self) -> Result<Dataset, ChartonError> {
        Dataset::new()
            .with_column("site", self.panel)?
            .with_column("condition", self.cond)?
            .with_column("path_group", self.grp)?
            .with_column("time", self.x)?
            .with_column("value", self.y)
    }
}

fn layers(panels: &[Panel], conds: &[String], log_time: Option<f64>) -> BoxResult<LayeredChart> {
    // charton's line mark has no log scale: draw log10(t + offset) on a
    // linear axis instead (the viewer relabels the ticks in real time).
    let tx = |t: f64| match log_time {
        Some(off) => (t + off).log10(),
        None => t,
    };
    let xe = || alt::x("time");
    let (mut b90, mut b50) = (Cols::default(), Cols::default());
    let (mut line, mut pts, mut bar) = (Cols::default(), Cols::default(), Cols::default());
    for p in panels {
        for c in conds {
            let cur = &p.curves[c];
            for (z, b) in [(Z90, &mut b90), (Z50, &mut b50)] {
                let g = format!("{}|{}", p.id, c);
                let ring = cur
                    .iter()
                    .map(|q| (q.t, q.mean + z * q.sd))
                    .chain(cur.iter().rev().map(|q| (q.t, q.mean - z * q.sd)));
                for (x, y) in ring {
                    b.push(&p.id, c, g.clone(), tx(x), y);
                }
            }
            for q in cur {
                line.push(&p.id, c, c.clone(), tx(q.t), q.mean);
            }
            for o in &p.obs[c] {
                pts.push(&p.id, c, c.clone(), tx(o.t), o.y);
            }
            // Caps: 1.2 % of the panel's time span on each side.
            let span = |f: fn(f64, f64) -> f64, init: f64| {
                p.curves.values().flatten().map(|q| tx(q.t)).fold(init, f)
            };
            let w = 0.012 * (span(f64::max, f64::NEG_INFINITY) - span(f64::min, f64::INFINITY));
            for e in &p.bars[c] {
                let x = tx(e.t);
                let g = format!("{}|{}|{}", p.id, c, e.t);
                for (k, a, b) in [
                    ("", (x, e.lo), (x, e.hi)),
                    ("lo", (x - w, e.lo), (x + w, e.lo)),
                    ("hi", (x - w, e.hi), (x + w, e.hi)),
                ] {
                    bar.push(&p.id, c, format!("{g}|{k}"), a.0, a.1);
                    bar.push(&p.id, c, format!("{g}|{k}"), b.0, b.1);
                }
            }
        }
    }
    let poly = |d: Dataset, a: f64| -> Result<_, ChartonError> {
        Chart::build(d)?
            .mark_polygon()?
            .configure_polygon(|m| m.with_opacity(a).with_stroke("none"))
            .encode((
                xe(),
                alt::y("value"),
                alt::path_group("path_group"),
                alt::color("condition"),
            ))
    };
    let l = Chart::build(line.ds()?)?.mark_line()?.encode((
        xe(),
        alt::y("value"),
        alt::color("condition"),
    ))?;
    let p = Chart::build(pts.ds()?)?
        .mark_point()?
        .configure_point(|m| m.with_size(2.5))
        .encode((xe(), alt::y("value"), alt::color("condition")))?;
    let chart = poly(b90.ds()?, 0.15)?
        .and(poly(b50.ds()?, 0.3)?)
        .and(l)
        .and(p);
    if bar.x.is_empty() {
        return Ok(chart);
    }
    let e = Chart::build(bar.ds()?)?
        .mark_path()?
        .configure_path(|m| m.with_stroke_width(1.4))
        .encode((
            xe(),
            alt::y("value"),
            alt::path_group("path_group"),
            alt::color("condition"),
        ))?;
    Ok(chart.and(e))
}

/// Writes the figure as SVG and PDF.
pub fn write(
    panels: &[Panel],
    conds: &[String],
    columns: usize,
    labels: &Labels,
    log_time: Option<f64>,
    (svg, pdf): (&Path, &Path),
) -> BoxResult<()> {
    let chart = if panels.len() == 1 {
        layers(panels, conds, log_time)?
            .with_title(panels[0].id.clone())
            .with_size(640, 420)
    } else {
        let cols = columns.clamp(1, panels.len());
        let rows = panels.len().div_ceil(cols);
        layers(panels, conds, log_time)?
            .facet(
                FacetSpec::wrap("site")
                    .with_columns(cols)
                    .with_strategy("free_y"),
            )
            .with_size(380 * cols as u32 + 200, 290 * rows as u32 + 40)
    };
    let chart = chart
        .with_x_label(labels.x.clone())
        .with_y_label(labels.y.clone());
    chart.save(svg)?;
    chart.save(pdf)?;
    Ok(())
}
