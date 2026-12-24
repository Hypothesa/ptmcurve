//! A noise variance per series, shrunk to the pooled one (opt-in,
//! [`crate::smooth::NoiseMode::PerSeries`]; experiment B of
//! `benchmarks/reports/STATS.md`).
//!
//! The default model has one noise level per dataset: every series uses the
//! pooled \\(\sigma_n^2\\) and replicate variances \\(\sigma_b^2, \sigma_e^2\\).
//! Here each series \\(g\\) gets a factor \\(\lambda_g\\) on all of its noise
//! terms; the signal variance and length-scale stay pooled.
//!
//! **Estimate.** As for the moderated statistics
//! ([`crate::stats::moderated`]), the measurements of one biological unit
//! (time, replicate) are averaged, and
//! \\(s_g^2 = \sum_t \sum_b (\bar y_{tb} - \bar y_t)^2 / d_g\\) with
//! \\(d_g = \sum_t (b_t - 1)\\). Under the pooled model a unit mean has
//! variance \\(w_{tb} = \sigma_b^2 + \sigma_e^2 \sum_e (n_{tbe}/n_{tb})^2 +
//! \sigma_n^2 / n_{tb}\\) (each term only where the series has that level),
//! so \\(\mathrm E[s_g^2] = v_g = \sum_t (1 - 1/b_t) \sum_b w_{tb} / d_g\\)
//! exactly. The ratio \\(r_g = s_g^2 / v_g\\) estimates \\(\lambda_g\\) on
//! \\(d_g\\) degrees of freedom.
//!
//! **Shrinkage.** \\(\lambda_g\\) gets a scaled inverse \\(\chi^2\\) prior whose
//! \\(d_0, \lambda_0^2\\) are Smyth's moment estimates over the ratios
//! ([`crate::stats::moderated::fit_prior`]), and
//! \\(\tilde\lambda_g = (d_0 \lambda_0^2 + d_g r_g) / (d_0 + d_g)\\), which is
//! \\(\lambda_0^2\\) for a series without replicate spread
//! (\\(d_g = 0\\)) or when \\(d_0 = \infty\\). With fewer than two series with
//! replicate spread there is no prior, and every factor is 1 (the pooled
//! model).
//!
//! The pooled hyperparameters are not refitted with the factors.

use std::collections::BTreeMap;

use serde::Serialize;

use crate::data::Series;
use crate::gp::{Hyper, ReplicateNoise};
use crate::stats::moderated::{VariancePrior, fit_prior};

/// The prior on the per-series noise factors, as fitted.
#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
pub struct NoisePrior {
    /// Prior degrees of freedom \\(d_0\\) (`"inf"` in JSON, as for the
    /// moderated statistics: no spread beyond sampling variation).
    #[serde(serialize_with = "finite_or_inf")]
    pub d0: f64,
    /// Prior scale \\(\lambda_0^2\\) of the factor (1 = the pooled noise).
    pub scale: f64,
    /// Series used in the estimate (\\(d_g > 0\\), \\(s_g^2 > 0\\)).
    pub n_used: usize,
    /// Series with \\(d_g > 0\\) left out because \\(s_g^2 = 0\\).
    pub n_zero_var: usize,
}

fn finite_or_inf<S: serde::Serializer>(v: &f64, s: S) -> Result<S::Ok, S::Error> {
    if v.is_finite() {
        s.serialize_f64(*v)
    } else {
        s.serialize_str("inf")
    }
}

/// \\((r_g, d_g)\\) of one series under the pooled noise `(h, rep)`:
/// `r` is NaN when \\(d_g = 0\\).
pub fn ratio(s: &Series, h: Hyper, rep: ReplicateNoise) -> (f64, usize) {
    let d = &s.data;
    // time -> unit label -> (sum of y, count, tech label -> count)
    type Unit = (f64, usize, BTreeMap<u32, usize>);
    let mut by_time: BTreeMap<u64, BTreeMap<u32, Unit>> = BTreeMap::new();
    for k in 0..d.len() {
        let lab = if d.bio.is_empty() { k as u32 } else { d.bio[k] };
        let u = by_time
            .entry(s.times[k].to_bits())
            .or_default()
            .entry(lab)
            .or_default();
        u.0 += d.y[k];
        u.1 += 1;
        let tech = if d.tech.is_empty() {
            k as u32
        } else {
            d.tech[k]
        };
        *u.2.entry(tech).or_default() += 1;
    }
    let bio_var = if d.bio.is_empty() { 0.0 } else { rep.bio_var };
    let tech_var = if d.tech.is_empty() { 0.0 } else { rep.tech_var };
    let (mut ss, mut ev, mut df) = (0.0, 0.0, 0usize);
    for units in by_time.values() {
        let b = units.len();
        if b < 2 {
            continue;
        }
        let means: Vec<f64> = units.values().map(|u| u.0 / u.1 as f64).collect();
        let m = means.iter().sum::<f64>() / b as f64;
        ss += means.iter().map(|y| (y - m).powi(2)).sum::<f64>();
        let w: f64 = units
            .values()
            .map(|(_, n, tech)| {
                let n = *n as f64;
                let tech_part: f64 = tech.values().map(|&c| (c as f64 / n).powi(2)).sum();
                bio_var + tech_var * tech_part + h.noise_var / n
            })
            .sum();
        ev += w * (1.0 - 1.0 / b as f64);
        df += b - 1;
    }
    if df == 0 || ev <= 0.0 {
        return (f64::NAN, 0);
    }
    (ss / ev, df)
}

/// Per-series noise factors \\(\tilde\lambda_g\\) for `series` under the pooled
/// noise `(h, rep)`, and the prior they were shrunk with (`None`: fewer than
/// two series with replicate spread; every factor is 1).
pub fn factors(series: &[Series], h: Hyper, rep: ReplicateNoise) -> (Vec<f64>, Option<NoisePrior>) {
    let (r, d): (Vec<f64>, Vec<usize>) = series.iter().map(|s| ratio(s, h, rep)).unzip();
    let df: Vec<f64> = d.iter().map(|&x| x as f64).collect();
    let r0: Vec<f64> = r
        .iter()
        .map(|x| if x.is_nan() { 0.0 } else { *x })
        .collect();
    let Some(p) = fit_prior(&r0, &df) else {
        return (vec![1.0; series.len()], None);
    };
    let f = r
        .iter()
        .zip(&d)
        .map(|(&r, &d)| posterior(&p, r, d))
        .collect();
    (
        f,
        Some(NoisePrior {
            d0: p.d0,
            scale: p.s0_sq,
            n_used: p.n_used,
            n_zero_var: p.n_zero_var,
        }),
    )
}

fn posterior(p: &VariancePrior, r: f64, d: usize) -> f64 {
    if p.d0.is_infinite() || d == 0 {
        return p.s0_sq;
    }
    let d = d as f64;
    (p.d0 * p.s0_sq + d * r) / (p.d0 + d)
}

/// The pooled noise `(h, rep)` scaled by `factor` (signal variance and
/// length-scale unchanged).
pub fn scaled(h: Hyper, rep: ReplicateNoise, factor: f64) -> (Hyper, ReplicateNoise) {
    (
        Hyper {
            noise_var: h.noise_var * factor,
            ..h
        },
        ReplicateNoise {
            bio_var: rep.bio_var * factor,
            tech_var: rep.tech_var * factor,
        },
    )
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::data::SeriesKey;
    use crate::gp::SeriesData;
    use crate::kernel::KernelKind;
    use rand::{RngExt, SeedableRng};
    use rand_distr::StandardNormal;

    fn hyper(noise_var: f64) -> Hyper {
        Hyper {
            length_scale: 10.0,
            signal_var: 1.0,
            noise_var,
            kernel: KernelKind::default(),
        }
    }

    /// `n_rep` independent replicates at each of `times`, noise SD `sd`.
    fn series(times: &[f64], n_rep: usize, sd: f64, rng: &mut rand::rngs::StdRng) -> Series {
        let mut t = vec![];
        let mut y = vec![];
        for &ti in times {
            for _ in 0..n_rep {
                t.push(ti);
                y.push(ti * 0.01 + sd * rng.sample::<f64, _>(StandardNormal));
            }
        }
        Series {
            key: SeriesKey {
                site_id: "s".into(),
                condition: "c".into(),
            },
            rows: (0..t.len()).collect(),
            data: SeriesData {
                u: t.clone(),
                y,
                obs_var: vec![0.0; t.len()],
                bio: vec![],
                tech: vec![],
            },
            times: t,
            n_missing: 0,
            n_distinct_times: times.len(),
        }
    }

    #[test]
    fn ratio_is_unbiased_for_the_pooled_noise() {
        let mut rng = rand::rngs::StdRng::seed_from_u64(1);
        let n = 4000;
        let mean: f64 = (0..n)
            .map(|_| {
                ratio(
                    &series(&[0.0, 10.0, 30.0], 3, 0.5, &mut rng),
                    hyper(0.25),
                    ReplicateNoise::default(),
                )
                .0
            })
            .sum::<f64>()
            / n as f64;
        assert!((mean - 1.0).abs() < 0.03, "mean ratio {mean}");
    }

    #[test]
    fn nested_units_have_the_pooled_expectation() {
        // two biological units per time, each with two technical units of two
        // measurements; under the pooled model E[s²] = v, so the mean ratio is 1.
        let (bio_var, tech_var, noise): (f64, f64, f64) = (0.3, 0.2, 0.1);
        let mut rng = rand::rngs::StdRng::seed_from_u64(2);
        let n = 4000;
        let mut sum = 0.0;
        for _ in 0..n {
            let (mut t, mut y, mut bio, mut tech) = (vec![], vec![], vec![], vec![]);
            let (mut bl, mut tl) = (0u32, 0u32);
            for ti in [0.0, 10.0] {
                for _ in 0..2 {
                    let b: f64 = bio_var.sqrt() * rng.sample::<f64, _>(StandardNormal);
                    for _ in 0..2 {
                        let e: f64 = tech_var.sqrt() * rng.sample::<f64, _>(StandardNormal);
                        for _ in 0..2 {
                            t.push(ti);
                            y.push(b + e + noise.sqrt() * rng.sample::<f64, _>(StandardNormal));
                            bio.push(bl);
                            tech.push(tl);
                        }
                        tl += 1;
                    }
                    bl += 1;
                }
            }
            let s = Series {
                key: SeriesKey {
                    site_id: "s".into(),
                    condition: "c".into(),
                },
                rows: (0..t.len()).collect(),
                data: SeriesData {
                    u: t.clone(),
                    y,
                    obs_var: vec![0.0; t.len()],
                    bio,
                    tech,
                },
                times: t,
                n_missing: 0,
                n_distinct_times: 2,
            };
            let (r, d) = ratio(&s, hyper(noise), ReplicateNoise { bio_var, tech_var });
            assert_eq!(d, 2);
            sum += r;
        }
        let mean = sum / n as f64;
        assert!((mean - 1.0).abs() < 0.05, "mean ratio {mean}");
    }

    #[test]
    fn factors_follow_the_series_and_shrink() {
        let mut rng = rand::rngs::StdRng::seed_from_u64(3);
        // half the series at noise SD 0.5, half at 1.0, pooled noise 0.25
        let s: Vec<Series> = (0..400)
            .map(|i| {
                series(
                    &[0.0, 10.0, 30.0],
                    3,
                    if i % 2 == 0 { 0.5 } else { 1.0 },
                    &mut rng,
                )
            })
            .collect();
        let (f, p) = factors(&s, hyper(0.25), ReplicateNoise::default());
        let p = p.expect("prior");
        assert!(p.d0.is_finite() && p.d0 > 0.0);
        let low = f.iter().step_by(2).sum::<f64>() / 200.0;
        let high = f.iter().skip(1).step_by(2).sum::<f64>() / 200.0;
        assert!(
            low < 1.6 && high > 2.5 && high < 4.5,
            "low {low} high {high}"
        );
    }

    #[test]
    fn no_replicates_means_pooled() {
        let mut rng = rand::rngs::StdRng::seed_from_u64(4);
        let s: Vec<Series> = (0..10)
            .map(|_| series(&[0.0, 10.0, 30.0], 1, 0.5, &mut rng))
            .collect();
        let (f, p) = factors(&s, hyper(0.25), ReplicateNoise::default());
        assert!(p.is_none());
        assert!(f.iter().all(|&x| x == 1.0));
    }
}
