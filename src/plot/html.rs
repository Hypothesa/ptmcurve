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
    /// Name of 2^y when the page may show it (fold change, ratio).
    pub linear_label: Option<&'a str>,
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
    let unit_label = esc(view.value_label);
    let knob = if wasm.is_empty() {
        String::new()
    } else {
        r#"<section class="card" id="knob"><h2>Length-scale</h2>
<input type="range" id="ell" min="0" max="1000" step="1" aria-label="length-scale">
<div class="row"><span id="ellv" class="num"></span><button id="reset" type="button">fitted value</button></div>
<svg id="prof" viewBox="0 0 320 64" preserveAspectRatio="none"></svg>
<p id="profnote" class="note"></p></section>"#
            .to_string()
    };
    let scale = match view.linear_label {
        None => String::new(),
        Some(l) => format!(
            r#"<section class="card"><h2>Scale</h2>
<label><input type="radio" name="scale" id="sc-log" checked> {unit_label}</label>
<label><input type="radio" name="scale" id="sc-lin"> {lin}</label>
<p class="note">The model is fitted on the log2 scale. The {lin} display relabels the same
axis as 2<sup>y</sup> (still a log axis): the line is then the posterior median {lin}, and
intervals and error bars are their back-transformed end points.</p></section>"#,
            lin = esc(l)
        ),
    };
    let chips = format!(
        r#"<span class="chip">{}</span><span class="chip">fitted ℓ = {:.4} {}</span><span class="chip">{} series in the pooled fit</span><span class="chip">{unit_label}</span>"#,
        esc(view.kernel_label),
        view.hyper[0],
        esc(view.ell_unit),
        view.n_series
    );
    let version = env!("CARGO_PKG_VERSION");
    let page = format!(
        r#"<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<link rel="icon" href="{icon}"><title>{title}</title>
<style>
:root{{--fg:#1d2433;--muted:#5b6475;--line:#e3e6ec;--bg:#f6f7f9;--card:#fff;--accent:#2a6f97}}
*{{box-sizing:border-box}}
body{{margin:0;background:var(--bg);color:var(--fg);font:14px/1.5 Inter,system-ui,-apple-system,"Segoe UI",Roboto,sans-serif}}
header{{padding:20px 28px 14px;background:var(--card);border-bottom:1px solid var(--line)}}
h1{{margin:0 0 8px;font-size:19px;font-weight:600;letter-spacing:-.01em}}
.chip{{display:inline-block;margin:0 6px 4px 0;padding:2px 10px;border:1px solid var(--line);border-radius:999px;color:var(--muted);font-size:12.5px;background:var(--bg)}}
main{{display:grid;grid-template-columns:300px minmax(0,1fr);gap:20px;padding:20px 28px;align-items:start}}
@media (max-width:900px){{main{{grid-template-columns:1fr}}}}
aside{{display:flex;flex-direction:column;gap:14px;position:sticky;top:16px}}
.card{{background:var(--card);border:1px solid var(--line);border-radius:10px;padding:14px 16px}}
h2{{margin:0 0 10px;font-size:12px;font-weight:600;text-transform:uppercase;letter-spacing:.06em;color:var(--muted)}}
label{{display:block;margin:4px 0;cursor:pointer}} input[type=checkbox],input[type=radio]{{accent-color:var(--accent);margin-right:6px}}
#ell{{width:100%;accent-color:var(--accent)}} .row{{display:flex;justify-content:space-between;align-items:center;gap:8px;margin:6px 0 8px}} .row button{{white-space:nowrap;flex:none}}
button{{font:inherit;font-size:12.5px;padding:3px 10px;border:1px solid var(--line);border-radius:6px;background:var(--bg);cursor:pointer}} button:hover{{border-color:var(--accent)}}
#prof{{width:100%;height:64px;display:block;border-radius:6px}}
.note{{margin:8px 0 0;color:var(--muted);font-size:12.5px}} .num{{font-variant-numeric:tabular-nums}}
dl{{margin:0;display:grid;grid-template-columns:auto 1fr;gap:4px 10px;font-size:12.5px;color:var(--muted)}} dt{{color:var(--fg);font-weight:500}} dd{{margin:0}}
#figure{{padding:10px}} #wrap{{position:relative}} #wrap svg{{display:block;max-width:100%;height:auto}}
#tip{{position:absolute;pointer-events:none;background:rgba(255,255,255,.97);border:1px solid var(--line);border-radius:8px;box-shadow:0 4px 16px rgba(20,30,50,.12);padding:8px 10px;font:12px/1.45 ui-monospace,SFMono-Regular,Menlo,Consolas,monospace;white-space:pre;display:none;z-index:2}}
footer{{padding:0 28px 24px;color:var(--muted);font-size:12px}}
</style></head><body>
<header><h1>{title}</h1>{chips}</header>
<main>
<aside>
<section class="card"><h2>Layers</h2>
<label><input type="checkbox" id="b90" checked> 90 % posterior interval</label>
<label><input type="checkbox" id="b50" checked> 50 % posterior interval</label>
<label><input type="checkbox" id="pts" checked> observations</label></section>
{scale}{knob}
<section class="card"><h2>How to read</h2><dl>
<dt>line</dt><dd>posterior mean of the smooth curve</dd>
<dt>bands</dt><dd>50 % and 90 % posterior intervals of the curve (not of new observations)</dd>
<dt>points</dt><dd>observations</dd>
<dt>bars</dt><dd>mean of the biological replicates at a time ± 1 standard error (n ≥ 2), or ± the known σ of a single observation; no bar where neither exists</dd>
</dl><p class="note">Hover a panel for values.</p></section>
</aside>
<section class="card" id="figure"><div id="wrap">{svg}<div id="tip"></div></div></section>
</main>
<footer>ptmcurve {version} · self-contained page, no network access</footer>
<script type="application/json" id="data">{json}</script>
<script type="application/octet-stream" id="wasm">{wasm}</script>
<script>{js}</script></body></html>"#
    );
    std::fs::write(out, page)?;
    Ok(())
}
