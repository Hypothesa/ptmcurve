//! The ptmcurve GP posterior compiled to WebAssembly, for the HTML viewer's
//! length-scale control.
//!
//! This is [`ptmcurve::gp::GpPosterior`] itself, not a re-implementation:
//! the viewer shows exactly what `ptmcurve smooth` computes for the same
//! series and hyperparameters. The interface is plain C ABI over `f64`
//! buffers in linear memory, so the page needs no generated JavaScript glue:
//!
//! 1. `alloc(n)` returns a pointer to `n` zeroed `f64`s; fill them from JS.
//! 2. `posterior(...)` writes the posterior mean and SD of the curve.
//! 3. `dealloc(ptr, n)` frees a buffer.
//!
//! Build: `cargo build -p ptmcurve-wasm --target wasm32-unknown-unknown
//! --profile wasm`, then copy `ptmcurve_wasm.wasm` to `src/plot/posterior.wasm`
//! in the repository root (see `CONTRIBUTING.md`).

use ptmcurve::data::Warp;
use ptmcurve::gp::{GpPosterior, Hyper, MeanModel, ReplicateNoise, SeriesData};
use ptmcurve::kernel::KernelKind;

/// Allocates `n` zeroed `f64`s and returns the pointer.
#[unsafe(no_mangle)]
pub extern "C" fn alloc(n: usize) -> *mut f64 {
    let mut v = vec![0.0f64; n];
    let p = v.as_mut_ptr();
    std::mem::forget(v);
    p
}

/// Frees a buffer from [`alloc`].
///
/// # Safety
/// `p` and `n` must come from one earlier `alloc(n)` call.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn dealloc(p: *mut f64, n: usize) {
    drop(unsafe { Vec::from_raw_parts(p, n, n) });
}

/// Unit labels; all negative means none.
fn labels(l: &[f64]) -> Vec<u32> {
    if l.iter().all(|&b| b < 0.0) {
        Vec::new()
    } else {
        l.iter().map(|&b| b as u32).collect()
    }
}

/// Posterior mean and SD of one series' curve at times `t` (original units).
///
/// Inputs, each a buffer of `n` values: `u` (warped observation times),
/// `y`, `obs_var` (known variance, 0 if none), `bio` and `tech` (biological
/// and technical unit labels as numbers; all negative = no labels). `hyper` holds
/// `[length_scale, signal_var, noise_var, bio_var, tech_var]`;
/// `kernel` is the index of the kernel in `KernelKind::ALL` (the page and
/// this module are written together, so the order agrees);
/// `mean_constant` is 1 for the constant mean model, 0 for zero mean;
/// `warp_offset` ≤ 0 means no warp, else `u = ln(1 + t / offset)`.
/// Outputs: `m` values each in `out_mean` and `out_sd`.
/// Returns 0 on success, 1 if the posterior could not be formed, 2 for an
/// unknown kernel index.
///
/// # Safety
/// Every pointer must point to a buffer of the stated length.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn posterior(
    n: usize,
    u: *const f64,
    y: *const f64,
    obs_var: *const f64,
    bio: *const f64,
    tech: *const f64,
    hyper: *const f64,
    kernel: u32,
    mean_constant: u32,
    warp_offset: f64,
    m: usize,
    t: *const f64,
    out_mean: *mut f64,
    out_sd: *mut f64,
) -> i32 {
    let Some(&kernel) = KernelKind::ALL.get(kernel as usize) else {
        return 2;
    };
    let s = |p: *const f64, k: usize| unsafe { std::slice::from_raw_parts(p, k) };
    let h = s(hyper, 5);
    let data = SeriesData {
        u: s(u, n).to_vec(),
        y: s(y, n).to_vec(),
        obs_var: s(obs_var, n).to_vec(),
        bio: labels(s(bio, n)),
        tech: labels(s(tech, n)),
    };
    let warp = if warp_offset > 0.0 {
        Warp::Log {
            offset: warp_offset,
        }
    } else {
        Warp::Identity
    };
    let mean = if mean_constant == 1 {
        MeanModel::Constant
    } else {
        MeanModel::Zero
    };
    let hy = Hyper {
        length_scale: h[0],
        signal_var: h[1],
        noise_var: h[2],
        kernel,
    };
    let rep = ReplicateNoise {
        bio_var: h[3],
        tech_var: h[4],
    };
    let Ok(post) = GpPosterior::fit_rep(&data, hy, rep, mean) else {
        return 1;
    };
    let x: Vec<f64> = s(t, m).iter().map(|&t| warp.apply(t)).collect();
    let p = post.predict(&x);
    let (om, os) = unsafe {
        (
            std::slice::from_raw_parts_mut(out_mean, m),
            std::slice::from_raw_parts_mut(out_sd, m),
        )
    };
    for j in 0..m {
        om[j] = p.f_mean[j];
        os[j] = p.f_cov[(j, j)].max(0.0).sqrt();
    }
    0
}
