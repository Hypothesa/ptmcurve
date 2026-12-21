//! Baseline interpolants and subset enumeration for the subsample benchmark.

pub mod load;
pub mod progress;

/// Piecewise-linear interpolation through `(x, y)` (sorted, distinct `x`) at
/// `t` in `[x[0], x[n-1]]`.
pub fn linear(x: &[f64], y: &[f64], t: f64) -> f64 {
    let k = segment(x, t);
    let w = (t - x[k]) / (x[k + 1] - x[k]);
    y[k] + w * (y[k + 1] - y[k])
}

/// Monotone piecewise-cubic Hermite interpolation (Fritsch & Carlson 1980),
/// with the derivative rules of SciPy's `PchipInterpolator`: interior
/// slopes are the weighted harmonic mean of the neighbouring secants, or 0
/// where they change sign; end slopes use the one-sided three-point formula,
/// limited to keep monotonicity. With two points it is linear.
pub fn pchip(x: &[f64], y: &[f64], t: f64) -> f64 {
    let n = x.len();
    if n == 2 {
        return linear(x, y, t);
    }
    let h: Vec<f64> = (0..n - 1).map(|k| x[k + 1] - x[k]).collect();
    let del: Vec<f64> = (0..n - 1).map(|k| (y[k + 1] - y[k]) / h[k]).collect();
    let mut d = vec![0.0; n];
    for k in 1..n - 1 {
        if del[k - 1] * del[k] > 0.0 {
            let w1 = 2.0 * h[k] + h[k - 1];
            let w2 = h[k] + 2.0 * h[k - 1];
            d[k] = (w1 + w2) / (w1 / del[k - 1] + w2 / del[k]);
        }
    }
    d[0] = end_slope(h[0], h[1], del[0], del[1]);
    d[n - 1] = end_slope(h[n - 2], h[n - 3], del[n - 2], del[n - 3]);
    let k = segment(x, t);
    let s = (t - x[k]) / h[k];
    let (h00, h10, h01, h11) = (
        (1.0 + 2.0 * s) * (1.0 - s) * (1.0 - s),
        s * (1.0 - s) * (1.0 - s),
        s * s * (3.0 - 2.0 * s),
        s * s * (s - 1.0),
    );
    h00 * y[k] + h10 * h[k] * d[k] + h01 * y[k + 1] + h11 * h[k] * d[k + 1]
}

fn end_slope(h0: f64, h1: f64, m0: f64, m1: f64) -> f64 {
    let d = ((2.0 * h0 + h1) * m0 - h0 * m1) / (h0 + h1);
    if d.signum() != m0.signum() || m0 == 0.0 {
        0.0
    } else if m0.signum() != m1.signum() && d.abs() > 3.0 * m0.abs() {
        3.0 * m0
    } else {
        d
    }
}

fn segment(x: &[f64], t: f64) -> usize {
    let n = x.len();
    assert!(
        n >= 2 && t >= x[0] && t <= x[n - 1],
        "t outside the data range"
    );
    (0..n - 1).find(|&k| t <= x[k + 1]).unwrap()
}

/// All `k`-subsets of `0..n`, in lexicographic order.
pub fn combinations(n: usize, k: usize) -> Vec<Vec<usize>> {
    let mut out = Vec::new();
    let mut c: Vec<usize> = (0..k).collect();
    if k == 0 || k > n {
        return out;
    }
    loop {
        out.push(c.clone());
        let mut i = k;
        while i > 0 && c[i - 1] == n - k + i - 1 {
            i -= 1;
        }
        if i == 0 {
            return out;
        }
        c[i - 1] += 1;
        for j in i..k {
            c[j] = c[j - 1] + 1;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn pchip_matches_scipy() {
        // scipy.interpolate.PchipInterpolator, SciPy 1.17.1.
        // (x, y, [(t, expected)])
        type Case<'a> = (&'a [f64], &'a [f64], &'a [(f64, f64)]);
        let cases: [Case; 3] = [
            (
                &[0.0, 5.0, 10.0, 30.0],
                &[0.0, 1.0, 3.0, 2.0],
                &[
                    (2.5, 0.3958333333333333),
                    (7.5, 2.1666666666666665),
                    (20.0, 2.875),
                ],
            ),
            (
                &[0.0, 10.0, 45.0, 1440.0],
                &[0.0, 2.0, -1.0, 0.5],
                &[
                    (5.0, 1.3293650793650793),
                    (30.0, 0.1807580174927117),
                    (700.0, -0.8447282183850648),
                ],
            ),
            (
                &[1.0, 3.0, 6.0, 12.0],
                &[1.0, 1.5, 1.7, 4.0],
                &[
                    (2.0, 1.3034610705596106),
                    (4.5, 1.6015545773666906),
                    (9.0, 2.483174300254453),
                ],
            ),
        ];
        for (x, y, pts) in cases {
            for &(t, want) in pts {
                let got = pchip(x, y, t);
                assert!((got - want).abs() < 1e-12, "t={t}: {got} vs {want}");
            }
        }
    }

    #[test]
    fn linear_and_combinations() {
        assert_eq!(linear(&[0.0, 10.0], &[1.0, 3.0], 2.5), 1.5);
        assert_eq!(combinations(4, 2).len(), 6);
        assert_eq!(combinations(6, 3).len(), 20);
        assert_eq!(combinations(3, 3), vec![vec![0, 1, 2]]);
    }
}
