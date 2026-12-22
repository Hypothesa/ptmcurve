//! Thin, allocation-aware wrappers around `faer` used by the GP code.
//!
//! All calls run sequentially (`Par::Seq`): parallelism lives one level up,
//! across series, via `rayon`.

use faer::dyn_stack::{MemBuffer, MemStack};
use faer::linalg::cholesky::llt::factor::{cholesky_in_place, cholesky_in_place_scratch};
use faer::linalg::matmul::matmul;
use faer::linalg::triangular_solve::{
    solve_lower_triangular_in_place, solve_upper_triangular_in_place,
};
use faer::{Accum, Mat, MatRef, Par};

use crate::error::{Error, Result};

/// In-place lower Cholesky factor of a symmetric positive-definite matrix.
/// The strict upper triangle is zeroed.
pub(crate) fn cholesky(a: &mut Mat<f64>) -> Result<()> {
    let n = a.nrows();
    let mut mem = MemBuffer::new(cholesky_in_place_scratch::<f64>(
        n,
        Par::Seq,
        Default::default(),
    ));
    let stack = MemStack::new(&mut mem);
    cholesky_in_place(
        a.as_mut(),
        Default::default(),
        Par::Seq,
        stack,
        Default::default(),
    )
    .map_err(|e| match e {
        faer::linalg::cholesky::llt::factor::LltError::NonPositivePivot { index } => {
            Error::NotPositiveDefinite { index }
        }
    })?;
    for j in 0..n {
        for i in 0..j {
            a[(i, j)] = 0.0;
        }
    }
    Ok(())
}

/// Cholesky with adaptive diagonal jitter. Returns the jitter that was added
/// (0.0 if none was needed). Jitter grows from `base * 1e-10` by ×10 up to
/// `base * 1e-4`.
///
/// A non-finite `base` (an overflowed variance, as an extreme trial point of
/// the optimiser or the sampler can give) is an error: the jitter would be
/// infinite, and the loop below would never pass its bound.
pub(crate) fn cholesky_jitter(a: &Mat<f64>, base: f64) -> Result<(Mat<f64>, f64)> {
    if !base.is_finite() {
        return Err(Error::NotPositiveDefinite { index: 0 });
    }
    let mut l = a.clone();
    if cholesky(&mut l).is_ok() {
        return Ok((l, 0.0));
    }
    let mut jitter = base.abs().max(f64::MIN_POSITIVE) * 1e-10;
    let mut last = Error::NotPositiveDefinite { index: 0 };
    while jitter <= base.abs() * 1e-4 {
        let mut l = a.clone();
        for i in 0..l.nrows() {
            l[(i, i)] += jitter;
        }
        match cholesky(&mut l) {
            Ok(()) => return Ok((l, jitter)),
            Err(e) => last = e,
        }
        jitter *= 10.0;
    }
    Err(last)
}

/// Solve `L X = B` in place (L lower triangular).
pub(crate) fn solve_lower(l: MatRef<'_, f64>, b: &mut Mat<f64>) {
    solve_lower_triangular_in_place(l, b.as_mut(), Par::Seq);
}

/// Solve `Lᵀ X = B` in place.
pub(crate) fn solve_lower_transpose(l: MatRef<'_, f64>, b: &mut Mat<f64>) {
    solve_upper_triangular_in_place(l.transpose(), b.as_mut(), Par::Seq);
}

/// `dst = alpha * lhs * rhs + beta_acc * dst`.
pub(crate) fn gemm(
    dst: &mut Mat<f64>,
    accumulate: bool,
    lhs: MatRef<'_, f64>,
    rhs: MatRef<'_, f64>,
    alpha: f64,
) {
    let acc = if accumulate {
        Accum::Add
    } else {
        Accum::Replace
    };
    matmul(dst.as_mut(), acc, lhs, rhs, alpha, Par::Seq);
}

/// Column vector as an n×1 matrix.
pub(crate) fn col(v: &[f64]) -> Mat<f64> {
    Mat::from_fn(v.len(), 1, |i, _| v[i])
}

#[cfg(test)]
mod tests {
    use super::*;

    /// An infinite or NaN scale must be an error, not an endless jitter loop.
    #[test]
    fn jitter_gives_up_on_a_non_finite_matrix() {
        for x in [f64::INFINITY, f64::NAN] {
            let (tx, rx) = std::sync::mpsc::channel();
            std::thread::spawn(move || {
                let a = Mat::from_fn(2, 2, |_, _| x);
                let _ = tx.send(cholesky_jitter(&a, x).is_err());
            });
            let got = rx.recv_timeout(std::time::Duration::from_secs(5));
            assert_eq!(got, Ok(true), "diagonal {x}");
        }
    }
}
