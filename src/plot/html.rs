//! One self-contained HTML file: the charton SVG inline, the curve tables
//! and series inputs as JSON, `viewer.js`, and (optionally) the
//! WebAssembly posterior ([`super::WASM`]) as base64. No network access, no framework.

use super::{BoxResult, Panel};
use std::path::Path;

/// Everything the viewer script reads (`#data`).
#[derive(serde::Serialize)]
pub struct View<'a> {
    pub title: &'a str,
    pub time_unit: &'a str,
    /// Unit of the length-scale: the time unit, or the log-time axis under a warp.
    pub ell_unit: &'a str,
    /// Time drawn on a log axis as time + this offset.
    pub log_time: Option<f64>,
    pub value_label: &'a str,
    pub conditions: &'a [String],
    /// Index of the kernel in `KernelKind::ALL`, for the WebAssembly module.
    pub kernel: u32,
    /// Kernel label, shown on the page.
    pub kernel_label: &'a str,
    pub mean_constant: bool,
    pub warp_offset: f64,
    /// `[length_scale, signal_var, noise_var, bio_var, tech_var]` as fitted.
    pub hyper: [f64; 5],
    /// Series in the pooled fit.
    pub n_series: usize,
    /// Length-scale grid and Δ pooled log posterior against the fitted value.
    pub profile: Option<(Vec<f64>, Vec<f64>)>,
    pub panels: &'a [Panel],
}

fn base64(b: &[u8]) -> String {
    const A: &[u8; 64] = b"ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";
    let mut s = String::with_capacity(b.len().div_ceil(3) * 4);
    for c in b.chunks(3) {
        let n = (c[0] as u32) << 16
            | (*c.get(1).unwrap_or(&0) as u32) << 8
            | *c.get(2).unwrap_or(&0) as u32;
        for i in 0..4 {
            s.push(if i <= c.len() {
                A[(n >> (18 - 6 * i) & 63) as usize] as char
            } else {
                '='
            });
        }
    }
    s
}

fn esc(s: &str) -> String {
    s.replace('&', "&amp;")
        .replace('<', "&lt;")
        .replace('>', "&gt;")
}

/// Writes the page.
pub fn write(view: &View, svg: &str, wasm: Option<&[u8]>, out: &Path) -> BoxResult<()> {
    let json = serde_json::to_string(view)?.replace("</", "<\\/");
    let js = include_str!("viewer.js");
    let wasm = wasm.map(base64).unwrap_or_default();
    let title = esc(view.title);
    // The ptmcurve favicon (written by tools/build_brand.py), inline.
    let icon = format!(
        "data:image/svg+xml;base64,{}",
        base64(include_str!("favicon.svg").as_bytes())
    );
    let knob = if wasm.is_empty() {
        String::new()
    } else {
        r#"<div id="knob"><label>length-scale ℓ <input type="range" id="ell" min="0" max="1000" step="1"></label>
<span id="ellv"></span> <button id="reset">fitted</button><br><svg id="prof" width="320" height="64"></svg><div id="profnote"></div></div>"#
            .to_string()
    };
    let page = format!(
        r#"<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8"><link rel="icon" href="{icon}"><title>{title}</title>
<style>body{{font:13px sans-serif;margin:16px}} #wrap{{position:relative;display:inline-block}}
#tip{{position:absolute;pointer-events:none;background:#fff;border:1px solid #888;padding:4px 6px;font:12px monospace;white-space:pre;display:none}}
label{{margin-right:12px}} #ell{{width:320px;vertical-align:middle}} #knob{{margin:8px 0}} #profnote{{color:#555;max-width:720px}}</style></head><body>
<div><b>{title}</b></div>
<div><label><input type="checkbox" id="b90" checked> 90% band</label><label><input type="checkbox" id="b50" checked> 50% band</label>
<label><input type="checkbox" id="pts" checked> observations</label></div>
{knob}
<div id="wrap">{svg}<div id="tip"></div></div>
<script type="application/json" id="data">{json}</script>
<script type="application/octet-stream" id="wasm">{wasm}</script>
<script>{js}</script></body></html>"#
    );
    std::fs::write(out, page)?;
    Ok(())
}
