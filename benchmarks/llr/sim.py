#!/usr/bin/env python3
"""Null simulation for #19 (see ../reports/LLR_PVALUES.md): flat series (no signal) on the PXD043370 design (4 times x 4 replicates),
noise equal for every series or spread as fitted on PXD043370 (scaled inverse chi-square, d0 = 2.295,
scale 0.3231 of the pooled noise 0.5583). LLR p-values from `ptmcurve smooth` (fixed or refitted hyperparameters)."""
import json, os, subprocess
import numpy as np, pandas as pd
BIN = os.environ.get("PTMCURVE_BIN", "ptmcurve")
N, TIMES, REPS = 20000, [1, 3, 6, 12], 4
SN2, D0, SCALE = 0.5583, 2.2954, 0.3231
rng = np.random.default_rng(20261224)
def table(path, lam):
    rows = []
    for g in range(N):
        sd = np.sqrt(SN2 * lam[g])
        for t in TIMES:
            for r in range(REPS):
                rows.append((f"g{g}", "A", r + 1, t, 7.0 + sd * rng.standard_normal()))
    pd.DataFrame(rows, columns=["site_id", "condition", "replicate", "time", "value"]).to_csv(path, index=False)
lam_spread = D0 * SCALE / rng.chisquare(D0, N)
cases = {
    "equal_fixed": (np.ones(N), ["--fixed-hyper", "122.5,0.2913,0.5583"]),
    "spread_fixed": (lam_spread, ["--fixed-hyper", "122.5,0.2913,0.5583"]),
    "spread_fitted": (lam_spread, []),
    # the same spread without a level shift against the fixed pooled noise
    "spread_mean1_fixed": (lam_spread / lam_spread.mean(), ["--fixed-hyper", "122.5,0.2913,0.5583"]),
    "spread_median1_fixed": (lam_spread / np.median(lam_spread), ["--fixed-hyper", "122.5,0.2913,0.5583"]),
}
print("case | KS-free summary: hist of p_llr (10 bins, % ) | share p<0.05 | warnings")
for name, (lam, extra) in cases.items():
    table(f"sim_{name}.csv", lam)
    r = subprocess.run([BIN, "--progress", "none", "smooth", "--input", f"sim_{name}.csv", "--value-type", "log2-intensity",
                        "--time-unit", "h", "--out", f"sim_{name}", "--no-plot", "--seed", "1", *extra], capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    st = pd.read_csv(f"sim_{name}/stats.csv")
    p = st.p_llr.dropna().to_numpy()
    h, _ = np.histogram(p, bins=10, range=(0, 1))
    warn = [l.split("WARN ptmcurve: ")[1][:60] for l in r.stderr.splitlines() if "WARN" in l and 'test="llr"' in l]
    m = json.load(open(f"sim_{name}/metadata.json"))
    lo = np.argsort(lam)[: N // 10]; hi = np.argsort(lam)[-N // 10:]
    pl = st.set_index("site_id").p_llr
    print(f"{name} | {' '.join(f'{100*x/len(p):.1f}' for x in h)} | {np.mean(p<0.05):.4f} | {warn} | hyper {m['hyper']['noise_var']:.4f} sf2 {m['hyper']['signal_var']:.4f} l {m['hyper']['length_scale']:.0f}"
          f" | quietest 10%: p>0.9 {np.mean(pl[[f'g{i}' for i in lo]]>0.9):.3f} p<0.1 {np.mean(pl[[f'g{i}' for i in lo]]<0.1):.3f}"
          f" | noisiest 10%: p>0.9 {np.mean(pl[[f'g{i}' for i in hi]]>0.9):.3f} p<0.1 {np.mean(pl[[f'g{i}' for i in hi]]<0.1):.3f}")
