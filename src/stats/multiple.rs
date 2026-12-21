//! Multiple testing and calibration diagnostics of the type-A p-values.
//!
//! Families: one per condition and per test (`llr`; `mod_f`; `mod_t`, all
//! contrasts of the condition together). Benjamini–Hochberg q-values are
//! computed within each family.

use serde::{Deserialize, Serialize};

/// Lower edge of the p-value bulk checked for uniformity.
pub const BULK_FROM: f64 = 0.5;
/// Largest relative deviation of a bulk bin from the bulk mean before a
/// warning is raised.
pub const BULK_TOLERANCE: f64 = 0.25;
/// Fewest p-values in a family for the uniformity check.
pub const BULK_MIN_N: usize = 100;

/// Benjamini–Hochberg q-values of `p` (same order).
pub fn bh(p: &[f64]) -> Vec<f64> {
    let m = p.len();
    let mut idx: Vec<usize> = (0..m).collect();
    idx.sort_by(|&a, &b| p[a].total_cmp(&p[b]));
    let mut q = vec![0.0; m];
    let mut run = f64::INFINITY;
    for (rank, &i) in idx.iter().enumerate().rev() {
        run = run.min(p[i] * m as f64 / (rank + 1) as f64);
        q[i] = run.min(1.0);
    }
    q
}

/// Storey's \\(\hat\pi_0(\lambda) = \\#\\{p > \lambda\\} / ((1-\lambda) m)\\), capped at 1.
pub fn storey_pi0(p: &[f64], lambda: f64) -> f64 {
    if p.is_empty() {
        return f64::NAN;
    }
    let above = p.iter().filter(|&&x| x > lambda).count();
    (above as f64 / ((1.0 - lambda) * p.len() as f64)).min(1.0)
}

/// Counts in 10 equal bins over [0, 1] (p = 1 in the last bin).
pub fn histogram10(p: &[f64]) -> [usize; 10] {
    let mut h = [0; 10];
    for &x in p {
        let b = ((x * 10.0).floor() as usize).min(9);
        h[b] += 1;
    }
    h
}

/// Calibration diagnostics of one family of p-values.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Diagnostics {
    /// `llr`, `mod_f` or `mod_t`.
    pub test: String,
    /// Condition.
    pub condition: String,
    /// Number of p-values.
    pub n: usize,
    /// Number with BH q < 0.05.
    pub n_q_below_005: usize,
    /// Storey \\(\pi_0\\) at \\(\lambda = 0.5\\).
    pub pi0: f64,
    /// 10-bin histogram of the p-values.
    pub histogram: [usize; 10],
    /// Set when the p-values above [`BULK_FROM`] are not close to uniform:
    /// a bin deviates from their mean by more than [`BULK_TOLERANCE`]
    /// (only checked with at least [`BULK_MIN_N`] p-values).
    pub warning: Option<String>,
}

/// Diagnostics of one family with its q-values.
pub fn diagnose(test: &str, condition: &str, p: &[f64], q: &[f64]) -> Diagnostics {
    let h = histogram10(p);
    let bulk = &h[5..];
    let mean = bulk.iter().sum::<usize>() as f64 / bulk.len() as f64;
    let worst = bulk
        .iter()
        .map(|&c| (c as f64 / mean - 1.0).abs())
        .fold(0.0, f64::max);
    let warning = if p.len() < BULK_MIN_N {
        None
    } else if mean == 0.0 {
        Some(format!(
            "no p-value above {BULK_FROM}: the reference distribution may not fit these data"
        ))
    } else {
        (worst > BULK_TOLERANCE).then(|| {
            format!(
                "p-values above {BULK_FROM} are not close to uniform (a bin is {:.0} % off \
                 their mean): the reference distribution may not fit these data",
                100.0 * worst
            )
        })
    };
    Diagnostics {
        test: test.into(),
        condition: condition.into(),
        n: p.len(),
        n_q_below_005: q.iter().filter(|&&x| x < 0.05).count(),
        pi0: storey_pi0(p, 0.5),
        histogram: h,
        warning,
    }
}
