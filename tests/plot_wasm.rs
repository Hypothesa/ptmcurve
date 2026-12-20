//! The WebAssembly posterior embedded in the HTML figures (`plot::WASM`)
//! must agree with the native one: a stale module fails here.

#![cfg(feature = "plot")]

use ptmcurve::data::Warp;
use ptmcurve::gp::{GpPosterior, Hyper, MeanModel, ReplicateNoise, SeriesData};
use ptmcurve::kernel::KernelKind;
use wasmi::{Engine, ExternType, Linker, Memory, Module, Store, Val};

struct Wasm {
    store: Store<()>,
    memory: Memory,
    alloc: wasmi::TypedFunc<i32, i32>,
    posterior: wasmi::Func,
}

impl Wasm {
    fn new() -> Self {
        let engine = Engine::default();
        let module = Module::new(&engine, ptmcurve::plot::WASM).expect("module");
        let mut store = Store::new(&engine, ());
        let mut linker = <Linker<()>>::new(&engine);
        // The module imports wasm-bindgen glue that the posterior never calls:
        // stubs that trap, as in the viewer.
        for imp in module.imports() {
            if let ExternType::Func(ty) = imp.ty() {
                linker
                    .func_new(imp.module(), imp.name(), ty.clone(), |_, _, _| {
                        Err(wasmi::Error::new("stub import called"))
                    })
                    .expect("stub");
            }
        }
        let inst = linker
            .instantiate_and_start(&mut store, &module)
            .expect("instantiate");
        Self {
            memory: inst.get_memory(&store, "memory").expect("memory"),
            alloc: inst.get_typed_func(&store, "alloc").expect("alloc"),
            posterior: inst.get_func(&store, "posterior").expect("posterior"),
            store,
        }
    }

    fn put(&mut self, a: &[f64]) -> i32 {
        let p = self
            .alloc
            .call(&mut self.store, a.len() as i32)
            .expect("alloc");
        let bytes: Vec<u8> = a.iter().flat_map(|x| x.to_le_bytes()).collect();
        self.memory
            .write(&mut self.store, p as usize, &bytes)
            .expect("write");
        p
    }

    fn get(&self, p: i32, n: usize) -> Vec<f64> {
        let mut bytes = vec![0u8; 8 * n];
        self.memory
            .read(&self.store, p as usize, &mut bytes)
            .expect("read");
        bytes
            .as_chunks::<8>()
            .0
            .iter()
            .map(|c| f64::from_le_bytes(*c))
            .collect()
    }
}

#[test]
fn embedded_wasm_matches_native_posterior() {
    // Two replicates at four times, one point with its own measurement variance.
    let times = [0.0, 0.0, 5.0, 5.0, 15.0, 15.0, 60.0, 60.0];
    let y = [0.1, -0.2, 1.3, 0.9, 1.8, 2.2, 0.4, 0.7];
    let obs_var = [0.0, 0.0, 0.02, 0.0, 0.0, 0.0, 0.0, 0.05];
    let bio = [0u32, 1, 0, 1, 0, 1, 0, 1];
    let grid: Vec<f64> = (0..=40).map(|i| 1.5 * i as f64).collect();
    let rep = ReplicateNoise {
        bio_var: 0.03,
        tech_var: 0.0,
    };
    let mut w = Wasm::new();
    let mut worst = 0.0f64;
    for (warp, mean) in [
        (Warp::Identity, MeanModel::Zero),
        (Warp::Log { offset: 1.0 }, MeanModel::Constant),
    ] {
        let u: Vec<f64> = times.iter().map(|&t| warp.apply(t)).collect();
        for (ki, &kernel) in KernelKind::ALL.iter().enumerate() {
            for l in [0.3, 2.0, 25.0] {
                let h = Hyper {
                    length_scale: l,
                    signal_var: 0.8,
                    noise_var: 0.05,
                    kernel,
                };
                let data = SeriesData {
                    u: u.clone(),
                    y: y.to_vec(),
                    obs_var: obs_var.to_vec(),
                    bio: bio.to_vec(),
                    tech: Vec::new(),
                };
                let post = GpPosterior::fit_rep(&data, h, rep, mean).expect("fit");
                let ug: Vec<f64> = grid.iter().map(|&t| warp.apply(t)).collect();
                let p = post.predict(&ug);

                let n = times.len();
                let b: Vec<f64> = bio.iter().map(|&x| x as f64).collect();
                let args = [
                    Val::I32(n as i32),
                    Val::I32(w.put(&u)),
                    Val::I32(w.put(&y)),
                    Val::I32(w.put(&obs_var)),
                    Val::I32(w.put(&b)),
                    Val::I32(w.put(&vec![-1.0; n])),
                    Val::I32(w.put(&[l, 0.8, 0.05, rep.bio_var, rep.tech_var])),
                    Val::I32(ki as i32),
                    Val::I32((mean == MeanModel::Constant) as i32),
                    Val::F64(
                        match warp {
                            Warp::Log { offset } => offset,
                            Warp::Identity => 0.0,
                        }
                        .into(),
                    ),
                    Val::I32(grid.len() as i32),
                    Val::I32(w.put(&grid)),
                    Val::I32(w.put(&vec![0.0; grid.len()])),
                    Val::I32(w.put(&vec![0.0; grid.len()])),
                ];
                let (om, os) = (args[12].i32().unwrap(), args[13].i32().unwrap());
                let mut rc = [Val::I32(-1)];
                w.posterior
                    .call(&mut w.store, &args, &mut rc)
                    .expect("posterior");
                assert_eq!(rc[0].i32(), Some(0), "posterior returned an error code");
                let (m, sd) = (w.get(om, grid.len()), w.get(os, grid.len()));
                for j in 0..grid.len() {
                    worst = worst
                        .max((m[j] - p.f_mean[j]).abs())
                        .max((sd[j] - p.f_cov[(j, j)].max(0.0).sqrt()).abs());
                }
            }
        }
    }
    assert!(worst < 1e-12, "max |wasm - native| = {worst:e}");
}
