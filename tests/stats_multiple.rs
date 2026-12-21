//! BH q-values, Storey pi0, histograms and the uniformity warning.

use ptmcurve::data::{Dataset, DatasetMeta, Observation, ValueType, Warp};
use ptmcurve::gp::Hyper;
use ptmcurve::kernel::KernelKind;
use ptmcurve::smooth::{HyperMode, SmoothOptions, smooth};
use ptmcurve::stats::multiple::{bh, diagnose, histogram10, storey_pi0};
use ptmcurve::stats::{StatsOptions, compute};

#[test]
fn bh_matches_a_hand_computation() {
    // sorted: .005 .01 .03 .04 -> .02 .02 .04 .04 (as R's p.adjust "BH")
    let q = bh(&[0.01, 0.04, 0.03, 0.005]);
    let want = [0.02, 0.04, 0.04, 0.02];
    for (a, b) in q.iter().zip(want) {
        assert!((a - b).abs() < 1e-15, "{q:?}");
    }
    // monotone in p, capped at 1
    let q = bh(&[0.9, 0.8, 0.95, 1.0]);
    assert!(q.iter().all(|&x| x <= 1.0));
    assert_eq!(q[3], 1.0);
}

#[test]
fn pi0_histogram_and_warning() {
    let uniform: Vec<f64> = (0..1000).map(|i| (i as f64 + 0.5) / 1000.0).collect();
    assert!((storey_pi0(&uniform, 0.5) - 1.0).abs() < 1e-12);
    assert_eq!(histogram10(&uniform), [100; 10]);
    let q = bh(&uniform);
    let d = diagnose("llr", "A", &uniform, &q);
    assert!(d.warning.is_none());
    assert_eq!(d.n, 1000);
    // Half the mass piled in (0.5, 0.6]: not uniform above 0.5.
    let mut skew: Vec<f64> = (0..500).map(|i| i as f64 / 1000.0).collect();
    skew.extend((0..500).map(|i| 0.5 + i as f64 / 5000.0));
    let d = diagnose("llr", "A", &skew, &bh(&skew));
    assert!(d.warning.is_some());
    assert_eq!(histogram10(&[1.0, 0.0, 0.95])[9], 2);
}

#[test]
fn q_values_are_per_condition() {
    let mut obs = Vec::new();
    for cond in ["A", "B"] {
        for s in 0..30 {
            for (i, t) in [0.0, 5.0, 15.0].into_iter().enumerate() {
                for r in 0..2 {
                    let v = ((s * 7 + i * 3 + r) % 11) as f64 * 0.1
                        + if cond == "B" { i as f64 } else { 0.0 };
                    obs.push(Observation {
                        site_id: format!("s{s}"),
                        condition: cond.into(),
                        replicate: r.to_string(),
                        time: t,
                        value: v,
                        sigma: None,
                        tech_replicate: None,
                    });
                }
            }
        }
    }
    let meta = DatasetMeta {
        dataset_id: "q".into(),
        time_unit: "min".into(),
        value_type: ValueType::Log2Intensity,
        warp: Warp::Identity,
    };
    let ds = Dataset::new(meta, obs).unwrap();
    let opts = SmoothOptions {
        hyper: HyperMode::Fixed(Hyper {
            length_scale: 10.0,
            signal_var: 1.0,
            noise_var: 0.1,
            kernel: KernelKind::Matern52,
        }),
        ..Default::default()
    };
    let res = smooth(&ds, &opts).unwrap();
    let st = compute(
        &ds,
        &res,
        &StatsOptions {
            n_sim: 199,
            ..Default::default()
        },
    )
    .unwrap();
    for cond in ["A", "B"] {
        let fam: Vec<_> = st
            .series
            .iter()
            .filter(|s| s.key.condition == cond)
            .collect();
        let p: Vec<f64> = fam.iter().map(|s| s.p_llr.unwrap()).collect();
        let q = bh(&p);
        for (s, q) in fam.iter().zip(q) {
            assert_eq!(s.q_llr, Some(q));
        }
        let tests: Vec<&str> = st
            .diagnostics
            .iter()
            .filter(|d| d.condition == cond)
            .map(|d| d.test.as_str())
            .collect();
        assert_eq!(tests, ["llr", "mod_f", "mod_t"]);
    }
    assert!(st.contrasts.iter().all(|c| c.is_ref || c.q_mod_t.is_some()));
}
