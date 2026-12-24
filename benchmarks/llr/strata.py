#!/usr/bin/env python3
"""#19 (see ../reports/LLR_PVALUES.md): LLR p-value histograms within deciles of each series' replicate variance s2_resid (stats.csv), per bundle."""
import json
import sys

import numpy as np, pandas as pd
for b in sys.argv[1:]:
    st = pd.read_csv(f"{b}/stats.csv")
    m = json.load(open(f"{b}/metadata.json"))
    st = st[st.p_llr.notna() & st.s2_resid.notna() & (st.d_resid > 0)]
    st["decile"] = pd.qcut(st.s2_resid, 10, labels=False)
    print(f"\n{b}: {len(st)} series with an LLR p-value and d_resid > 0; pooled noise_var {m['hyper']['noise_var']:.4f}; rep {m['hyper_fit']['replicate_noise']}")
    print("decile | median s2_resid | n | share p<0.1 | share p>0.9 | hist (10 bins, % of row)")
    for d, g in st.groupby("decile"):
        h, _ = np.histogram(g.p_llr, bins=10, range=(0, 1))
        print(f"{d} | {g.s2_resid.median():.4f} | {len(g)} | {np.mean(g.p_llr<0.1):.3f} | {np.mean(g.p_llr>0.9):.3f} | {' '.join(f'{100*x/len(g):.0f}' for x in h)}")
    h, _ = np.histogram(st.p_llr, bins=10, range=(0, 1))
    print("all |", " ".join(str(x) for x in h))
    print("Spearman(s2_resid, p_llr) =", round(st[["s2_resid","p_llr"]].corr("spearman").iloc[0,1], 3))
