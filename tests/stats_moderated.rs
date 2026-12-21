//! Moderated t and F (Smyth 2004) and the distribution functions they use.

use ptmcurve::data::{Dataset, DatasetMeta, Observation, ValueType, Warp};
use ptmcurve::gp::Hyper;
use ptmcurve::kernel::KernelKind;
use ptmcurve::smooth::{HyperMode, SmoothOptions, smooth};
use ptmcurve::stats::special::{f_cdf, f_sf, t_cdf, t_two_sided};
use ptmcurve::stats::{Moderated, StatsOptions, compute, fit_prior};
use rand::RngExt;
use rand::SeedableRng;
use rand::rngs::StdRng;
use rand_distr::ChiSquared;

/// Simulate Smyth's hierarchical model: sigma_g^2 = s0^2 d0 / chi2(d0),
/// s_g^2 = sigma_g^2 chi2(dg) / dg (d0 = None: constant variances).
fn simulate(g: usize, dg: f64, d0: Option<f64>, s0: f64, seed: u64) -> Vec<f64> {
    let mut rng = StdRng::seed_from_u64(seed);
    let cg = ChiSquared::new(dg).unwrap();
    (0..g)
        .map(|_| {
            let sig = match d0 {
                Some(d0) => s0 * d0 / rng.sample(ChiSquared::new(d0).unwrap()),
                None => s0,
            };
            sig * rng.sample(cg) / dg
        })
        .collect()
}

#[test]
fn distribution_functions() {
    assert!((t_cdf(2.2281389, 10.0) - 0.975).abs() < 1e-6);
    assert!((f_cdf(4.102821, 2.0, 10.0) - 0.95).abs() < 1e-6);
    assert!((f_sf(4.102821, 2.0, 10.0) - 0.05).abs() < 1e-6);
    assert!((t_two_sided(2.2281389, 10.0) - 0.05).abs() < 1e-6);
    // Infinite df: normal and chi-square limits.
    assert!((t_cdf(1.959963984540054, f64::INFINITY) - 0.975).abs() < 1e-12);
    assert!((f_sf(3.841458820694124, 1.0, f64::INFINITY) - 0.05).abs() < 1e-10);
}

#[test]
fn smyth_moment_estimators_hit_the_targets() {
    // d_g = 4, d0 = 4, s0^2 = 4, 15000 genes.
    let s2 = simulate(15_000, 4.0, Some(4.0), 4.0, 2004);
    let p = fit_prior(&s2, &vec![4.0; s2.len()]).unwrap();
    let ratio = p.d0 / (p.d0 + 4.0);
    assert!(
        (ratio - 0.5).abs() < 0.02,
        "d0/(d0+dg) = {ratio}, d0 = {}",
        p.d0
    );
    assert!((p.s0_sq - 4.0).abs() < 0.1, "s0^2 = {}", p.s0_sq);
    // d_g = 1000: the prior carries little weight.
    let s2 = simulate(15_000, 1000.0, Some(4.0), 4.0, 2005);
    let p = fit_prior(&s2, &vec![1000.0; s2.len()]).unwrap();
    let ratio = p.d0 / (p.d0 + 1000.0);
    assert!((ratio - 0.004).abs() < 0.002, "d0/(d0+dg) = {ratio}");
}

fn obs(site: &str, rep: &str, tech: Option<&str>, t: f64, v: f64) -> Observation {
    Observation {
        site_id: site.into(),
        condition: "A".into(),
        replicate: rep.into(),
        time: t,
        value: v,
        sigma: None,
        tech_replicate: tech.map(Into::into),
    }
}

fn meta(vt: ValueType) -> DatasetMeta {
    DatasetMeta {
        dataset_id: "m".into(),
        time_unit: "min".into(),
        value_type: vt,
        warp: Warp::Identity,
    }
}

fn fixed() -> SmoothOptions {
    SmoothOptions {
        hyper: HyperMode::Fixed(Hyper {
            length_scale: 10.0,
            signal_var: 1.0,
            noise_var: 0.1,
            kernel: KernelKind::Matern52,
        }),
        ..Default::default()
    }
}

#[test]
fn moderated_t_and_f_match_a_hand_computation() {
    // Three sites, 3 times x 2 replicates; varying residual variances.
    let vals = [
        [[1.0, 1.4], [2.0, 2.6], [1.5, 1.1]],
        [[0.0, 0.2], [0.1, -0.3], [0.4, 0.0]],
        [[3.0, 2.0], [2.5, 3.5], [4.0, 3.2]],
    ];
    let times = [0.0, 10.0, 30.0];
    let mut o = Vec::new();
    for (s, site) in vals.iter().enumerate() {
        for (ti, pair) in site.iter().enumerate() {
            for (r, v) in pair.iter().enumerate() {
                o.push(obs(&format!("s{s}"), &r.to_string(), None, times[ti], *v));
            }
        }
    }
    let ds = Dataset::new(meta(ValueType::Log2Intensity), o).unwrap();
    let res = smooth(&ds, &fixed()).unwrap();
    let st = compute(
        &ds,
        &res,
        &StatsOptions {
            n_sim: 9,
            ..Default::default()
        },
    )
    .unwrap();
    let Moderated::Estimated(pr) = st.moderated else {
        panic!("prior expected")
    };
    // Hand computation of the prior from the three s_g^2 on 3 df.
    let s2: Vec<f64> = vals
        .iter()
        .map(|site| {
            site.iter()
                .map(|p| (p[0] - p[1]).powi(2) / 2.0)
                .sum::<f64>()
                / 3.0
        })
        .collect();
    let p2 = fit_prior(&s2, &[3.0; 3]).unwrap();
    assert_eq!(pr, p2);
    for (g, site) in vals.iter().enumerate() {
        let ss = &st.series[g];
        assert_eq!(ss.d_resid, 3);
        assert!((ss.s2_resid.unwrap() - s2[g]).abs() < 1e-14);
        let (s2p, df) = if pr.d0.is_infinite() {
            (pr.s0_sq, f64::INFINITY)
        } else {
            (
                (pr.d0 * pr.s0_sq + 3.0 * s2[g]) / (pr.d0 + 3.0),
                pr.d0 + 3.0,
            )
        };
        let m: Vec<f64> = site.iter().map(|p| 0.5 * (p[0] + p[1])).collect();
        let grand = m.iter().sum::<f64>() / 3.0;
        let f = m.iter().map(|x| 2.0 * (x - grand).powi(2)).sum::<f64>() / 2.0 / s2p;
        assert!((ss.mod_f.unwrap() - f).abs() < 1e-12);
        assert_eq!(ss.mod_f_df.unwrap(), (2.0, df));
        assert!((ss.p_mod_f.unwrap() - f_sf(f, 2.0, df)).abs() < 1e-15);
        for c in st.contrasts.iter().filter(|c| c.series == g && !c.is_ref) {
            let j = times.iter().position(|&t| t == c.time).unwrap();
            let t = (m[j] - m[0]) / (s2p * (0.5 + 0.5)).sqrt();
            assert!((c.mod_t.unwrap() - t).abs() < 1e-12);
            assert!((c.p_mod_t.unwrap() - t_two_sided(t, df)).abs() < 1e-15);
        }
    }
}

#[test]
fn technical_repeats_are_averaged_not_counted() {
    // 2 times x 2 biological replicates x 3 injections: d_g = 2, not 10.
    let mut o = Vec::new();
    for s in 0..3 {
        for t in [0.0, 5.0] {
            for r in 0..2 {
                for e in 0..3 {
                    let v = s as f64 + t * 0.1 + r as f64 * 0.3 + e as f64 * 0.01;
                    o.push(obs(
                        &format!("s{s}"),
                        &r.to_string(),
                        Some(&e.to_string()),
                        t,
                        v,
                    ));
                }
            }
        }
    }
    let ds = Dataset::new(meta(ValueType::Log2Intensity), o).unwrap();
    let res = smooth(&ds, &fixed()).unwrap();
    let st = compute(
        &ds,
        &res,
        &StatsOptions {
            n_sim: 9,
            ..Default::default()
        },
    )
    .unwrap();
    for s in &st.series {
        assert_eq!(s.d_resid, 2);
        // unit means differ by 0.3 within each time: s2 = 2 * 0.045 / 2.
        assert!((s.s2_resid.unwrap() - 0.045).abs() < 1e-12);
    }
}

#[test]
fn no_replicates_means_not_available() {
    let mut o = Vec::new();
    for s in 0..4 {
        for (i, t) in [0.0, 5.0, 15.0].into_iter().enumerate() {
            o.push(obs(&format!("s{s}"), "1", None, t, (s + i) as f64 * 0.1));
        }
    }
    let ds = Dataset::new(meta(ValueType::Log2Fc), o).unwrap();
    let res = smooth(&ds, &fixed()).unwrap();
    let st = compute(
        &ds,
        &res,
        &StatsOptions {
            n_sim: 9,
            ..Default::default()
        },
    )
    .unwrap();
    assert_eq!(st.moderated, Moderated::NotAvailable);
    assert!(st.series.iter().all(|s| s.mod_f.is_none()));
    assert!(st.contrasts.iter().all(|c| c.mod_t.is_none()));
}

/// Constant variances. Smyth's estimator gives d0 = infinity exactly when
/// the excess spread v <= 0; with constant variances v is centred on 0, so
/// that happens in about half of the simulations, and otherwise d0 is large
/// (the prior dominates). Checked over 40 seeds: every estimate has
/// d0 = infinity or d0/(d0 + dg) >= 0.9, and d0 = infinity in 10-30 of them.
#[test]
fn constant_variances_give_infinite_or_dominant_d0() {
    let mut inf = 0;
    for seed in 0..40 {
        let s2 = simulate(15_000, 4.0, None, 4.0, 3000 + seed);
        let p = fit_prior(&s2, &vec![4.0; s2.len()]).unwrap();
        if p.d0.is_infinite() {
            inf += 1;
            assert!((p.s0_sq - 4.0).abs() < 0.1, "s0^2 = {}", p.s0_sq);
        } else {
            let r = p.d0 / (p.d0 + 4.0);
            assert!(r >= 0.9, "seed {seed}: d0/(d0+dg) = {r}");
        }
    }
    assert!((10..=30).contains(&inf), "infinite d0 in {inf}/40");
}
