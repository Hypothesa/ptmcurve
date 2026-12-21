//! Moderated t and F (type A), only where replicates exist (Smyth 2004).
//!
//! Per series: the measurements of one biological unit (time, replicate)
//! are averaged, so technical repeats are not counted as replicates. With
//! \\(b_t\\) units at time \\(t\\) and unit means \\(\bar y_{tb}\\),
//! \\(s_g^2 = \sum_t\sum_b (\bar y_{tb} - \bar y_t)^2 / d_g\\),
//! \\(d_g = \sum_t (b_t - 1)\\).
//!
//! The prior \\(d_0, s_0^2\\) comes from Smyth's moment estimators over every
//! series with \\(d_g > 0\\) and \\(s_g^2 > 0\\): with
//! \\(e_g = \log s_g^2 - \psi(d_g/2) + \log(d_g/2)\\),
//! \\(\bar e\\) their mean and
//! \\(v = \widehat{\operatorname{Var}}(e_g) - \overline{\psi'(d_g/2)}\\):
//! \\(d_0 = 2\,\psi'^{-1}(v)\\), \\(s_0^2 = \exp(\bar e + \psi(d_0/2) - \log(d_0/2))\\)
//! if \\(v > 0\\); otherwise \\(d_0 = \infty\\) and \\(s_0^2 = \exp(\bar e)\\)
//! (the spread of \\(s_g^2\\) is no more than \\(\chi^2\\) sampling variation).
//!
//! Posterior variance \\(\tilde s_g^2 = (d_0 s_0^2 + d_g s_g^2)/(d_0 + d_g)\\)
//! (\\(= s_0^2\\) when \\(d_0 = \infty\\) or \\(d_g = 0\\)), on \\(d_0 + d_g\\) df.

use crate::data::Series;

use super::special::{digamma, f_sf, t_two_sided, trigamma, trigamma_inverse};

/// Prior on the residual variances.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct VariancePrior {
    /// Prior degrees of freedom \\(d_0\\) (`f64::INFINITY` = no extra spread).
    pub d0: f64,
    /// Prior variance \\(s_0^2\\).
    pub s0_sq: f64,
    /// Series used in the estimate.
    pub n_used: usize,
    /// Series with \\(d_g > 0\\) left out because \\(s_g^2 = 0\\) (identical
    /// replicate values).
    pub n_zero_var: usize,
}

/// Smyth's moment estimators of \\((d_0, s_0^2)\\) from residual variances
/// `s2` on `df` degrees of freedom (entries with `df > 0` and `s2 > 0` are
/// used). `None` if fewer than 2 such entries.
pub fn fit_prior(s2: &[f64], df: &[f64]) -> Option<VariancePrior> {
    let mut e = Vec::new();
    let mut tri = 0.0;
    let mut n_zero = 0;
    for (&s, &d) in s2.iter().zip(df) {
        if d <= 0.0 {
            continue;
        }
        if s <= 0.0 {
            n_zero += 1;
            continue;
        }
        e.push(s.ln() - digamma(d / 2.0) + (d / 2.0).ln());
        tri += trigamma(d / 2.0);
    }
    let g = e.len();
    if g < 2 {
        return None;
    }
    let ebar = e.iter().sum::<f64>() / g as f64;
    let var = e.iter().map(|x| (x - ebar).powi(2)).sum::<f64>() / (g - 1) as f64;
    let v = var - tri / g as f64;
    let (d0, s0_sq) = if v > 0.0 {
        let d0 = 2.0 * trigamma_inverse(v);
        (d0, (ebar + digamma(d0 / 2.0) - (d0 / 2.0).ln()).exp())
    } else {
        (f64::INFINITY, ebar.exp())
    };
    Some(VariancePrior {
        d0,
        s0_sq,
        n_used: g,
        n_zero_var: n_zero,
    })
}

/// Biological-unit means of one series, by distinct time.
#[derive(Debug, Clone)]
pub(crate) struct Cells {
    /// Distinct times (original units).
    pub times: Vec<f64>,
    /// Unit means per time.
    pub units: Vec<Vec<f64>>,
}

impl Cells {
    pub(crate) fn of(s: &Series) -> Self {
        // Units: equal bio labels (same time and replicate), or each
        // observation when there are no labels.
        let mut times: Vec<f64> = Vec::new();
        let mut units: Vec<Vec<f64>> = Vec::new();
        let mut i = 0;
        let n = s.times.len();
        while i < n {
            let t = s.times[i];
            let mut j = i;
            while j < n && s.times[j] == t {
                j += 1;
            }
            let mut by: Vec<(u32, f64, usize)> = Vec::new();
            for k in i..j {
                let lab = if s.data.bio.is_empty() {
                    k as u32
                } else {
                    s.data.bio[k]
                };
                match by.iter_mut().find(|(l, _, _)| *l == lab) {
                    Some(e) => {
                        e.1 += s.data.y[k];
                        e.2 += 1;
                    }
                    None => by.push((lab, s.data.y[k], 1)),
                }
            }
            times.push(t);
            units.push(by.into_iter().map(|(_, s, c)| s / c as f64).collect());
            i = j;
        }
        Self { times, units }
    }

    fn mean(&self, t: usize) -> f64 {
        self.units[t].iter().sum::<f64>() / self.units[t].len() as f64
    }

    /// \\((s_g^2, d_g)\\); `s2` is NaN when \\(d_g = 0\\).
    pub(crate) fn residual(&self) -> (f64, usize) {
        let mut ss = 0.0;
        let mut d = 0;
        for t in 0..self.times.len() {
            let m = self.mean(t);
            ss += self.units[t].iter().map(|y| (y - m).powi(2)).sum::<f64>();
            d += self.units[t].len() - 1;
        }
        (if d > 0 { ss / d as f64 } else { f64::NAN }, d)
    }
}

/// Posterior variance and its degrees of freedom.
pub(crate) fn posterior_var(p: &VariancePrior, s2: f64, d: usize) -> (f64, f64) {
    let d = d as f64;
    if p.d0.is_infinite() || d == 0.0 {
        return (p.s0_sq, p.d0 + d);
    }
    ((p.d0 * p.s0_sq + d * s2) / (p.d0 + d), p.d0 + d)
}

/// Moderated F for equal means at all times: \\((F, r, \nu, p)\\).
pub(crate) fn moderated_f(c: &Cells, s2_post: f64, df: f64) -> Option<(f64, f64, f64, f64)> {
    let r = c.times.len().checked_sub(1).filter(|&r| r > 0)? as f64;
    let (mut sw, mut swy) = (0.0, 0.0);
    for t in 0..c.times.len() {
        let n = c.units[t].len() as f64;
        sw += n;
        swy += n * c.mean(t);
    }
    let grand = swy / sw;
    let ssb: f64 = (0..c.times.len())
        .map(|t| c.units[t].len() as f64 * (c.mean(t) - grand).powi(2))
        .sum();
    let f = ssb / r / s2_post;
    Some((f, r, df, f_sf(f, r, df)))
}

/// Moderated t for \\(\bar y_t - \bar y_{\rm ref}\\): \\((t, \nu, p)\\), two-sided.
pub(crate) fn moderated_t(
    c: &Cells,
    t: f64,
    t_ref: f64,
    s2_post: f64,
    df: f64,
) -> Option<(f64, f64, f64)> {
    let a = c.times.iter().position(|&x| x == t)?;
    let b = c.times.iter().position(|&x| x == t_ref)?;
    if a == b {
        return None;
    }
    let se = (s2_post * (1.0 / c.units[a].len() as f64 + 1.0 / c.units[b].len() as f64)).sqrt();
    let stat = (c.mean(a) - c.mean(b)) / se;
    Some((stat, df, t_two_sided(stat, df)))
}
