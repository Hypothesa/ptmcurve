"""Generate frozen numerical parity fixtures from the Python reference.

Run once from the repository root:

    .venv/bin/python -I reference/python/make_fixtures.py tests/fixtures/parity.json

Only the parts of the Python code reviewed as correct are exercised:
the Matérn 5/2 kernel and its analytic derivatives (GPDerivative._k, _dk_dt,
_dk_dtp, _d2k_dtdtp), the zero-mean GP velocity conditioning
(GPDerivative.fit_and_predict_velocity), the matching posterior mean/variance
of f under the same K11 (computed here with NumPy/SciPy), and the law of total
variance used in BayesianPhosphositeModel.posterior_velocity.
"""

import importlib.util
import json
import pathlib
import sys

import numpy as np
from scipy import linalg

HERE = pathlib.Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location(
    "gp_derivative", HERE / "src/phospho_velocity/model/gp_derivative.py"
)
gp_derivative = importlib.util.module_from_spec(spec)
spec.loader.exec_module(gp_derivative)
GPDerivative = gp_derivative.GPDerivative


def tolist(a):
    return np.asarray(a, dtype=float).tolist()


def main(out_path: str) -> None:
    rng = np.random.default_rng(20261220)
    kernel_cases = []
    for _ in range(12):
        ls = float(rng.uniform(0.5, 60.0))
        sv = float(rng.uniform(0.1, 5.0))
        g = GPDerivative(length_scale=ls, signal_var=sv, noise_var=1e-6)
        t = np.sort(rng.uniform(0.0, 120.0, size=int(rng.integers(2, 7))))
        tp = np.sort(rng.uniform(-10.0, 130.0, size=int(rng.integers(1, 9))))
        kernel_cases.append(
            {
                "length_scale": ls,
                "signal_var": sv,
                "t": tolist(t),
                "tp": tolist(tp),
                "k": tolist(g._k(t, tp)),
                "dk_dt": tolist(g._dk_dt(t, tp)),
                "dk_dtp": tolist(g._dk_dtp(t, tp)),
                "d2k_dtdtp": tolist(g._d2k_dtdtp(t, tp)),
            }
        )

    posterior_cases = []
    for _ in range(20):
        ls = float(rng.uniform(5.0, 80.0))
        sv = float(rng.uniform(0.2, 3.0))
        nv = float(10 ** rng.uniform(-6, -1))
        g = GPDerivative(length_scale=ls, signal_var=sv, noise_var=nv)
        n = int(rng.integers(2, 7))
        t_obs = np.sort(rng.uniform(0.0, 100.0, size=n))
        y = rng.normal(0.0, 1.0, size=n)
        s = rng.uniform(0.05, 0.8, size=n)
        t_pred = np.linspace(t_obs[0], t_obs[-1], int(rng.integers(3, 25)))
        vm, vs = g.fit_and_predict_velocity(t_obs, y, s, t_pred)
        # Posterior of f under the same zero-mean GP and the same K11.
        K11 = g._k(t_obs, t_obs) + np.diag(s**2 + nv)
        Ks = g._k(t_obs, t_pred)
        Kss = g._k(t_pred, t_pred)
        L = linalg.cholesky(K11, lower=True)
        alpha = linalg.cho_solve((L, True), y)
        v = linalg.solve_triangular(L, Ks, lower=True)
        fm = Ks.T @ alpha
        fcov = Kss - v.T @ v
        posterior_cases.append(
            {
                "length_scale": ls,
                "signal_var": sv,
                "noise_var": nv,
                "t_obs": tolist(t_obs),
                "y": tolist(y),
                "sigma_obs": tolist(s),
                "t_pred": tolist(t_pred),
                "velocity_mean": tolist(vm),
                "velocity_sd": tolist(vs),
                "f_mean": tolist(fm),
                "f_cov": tolist(fcov),
            }
        )

    # Law of total variance as in BayesianPhosphositeModel.posterior_velocity.
    means = rng.normal(size=(50, 7))
    sds = rng.uniform(0.1, 1.0, size=(50, 7))
    tv_mean = means.mean(axis=0)
    tv_sd = np.sqrt((sds**2).mean(axis=0) + means.var(axis=0))
    total_variance = {
        "means": tolist(means),
        "sds": tolist(sds),
        "mean": tolist(tv_mean),
        "sd": tolist(tv_sd),
    }

    out = {
        "generator": "reference/python/make_fixtures.py",
        "numpy": np.__version__,
        "kernel": kernel_cases,
        "posterior": posterior_cases,
        "total_variance": total_variance,
    }
    pathlib.Path(out_path).parent.mkdir(parents=True, exist_ok=True)
    with open(out_path, "w") as fh:
        json.dump(out, fh, indent=1)
    print(f"wrote {out_path}")


if __name__ == "__main__":
    main(sys.argv[1])
