#!/usr/bin/env python
"""
Extract tidy table from results/velocity_plot_core.csv:
  protein_id, phosphosite, cell_line, time_min, velocity, velocity_std

Only keeps clean Ensembl protein IDs (ENSP...) with no CON__, map., or
mutation annotations.
"""

import re
import pandas as pd
import numpy as np

INPUT = "results/velocity_plot_core.csv"
OUTPUT = "results/velocity_tidy.csv"

# ---------------------------------------------------------------------------
# 1. Load
# ---------------------------------------------------------------------------
print("Loading...")
df = pd.read_csv(INPUT)

for col in ["time_min", "velocity", "velocity_std"]:
    df[col] = pd.to_numeric(df[col], errors="coerce")

df = df.dropna(subset=["time_min", "velocity", "site_id", "cell_line"])

# ---------------------------------------------------------------------------
# 2. Parse site_id → protein_id + phosphosite
# ---------------------------------------------------------------------------
SITE_RE = re.compile(r"^(.+)_([STY]\d+)$")


def parse_site_id(site_id):
    m = SITE_RE.match(str(site_id).strip())
    if m:
        return m.group(1), m.group(2)
    return site_id, ""


parsed = df["site_id"].apply(parse_site_id)
df["protein_id_parsed"] = [x[0] for x in parsed]
df["phosphosite"] = [x[1] for x in parsed]

# ---------------------------------------------------------------------------
# 3. Filter: keep only clean Ensembl IDs
#    Remove:
#      - CON__  (contaminants)
#      - anything with ':' (mutation-annotated variants like ENSP...:map.../...)
#      - blank phosphosites
# ---------------------------------------------------------------------------
before = len(df)

df = df[
    ~df["protein_id_parsed"].str.startswith("CON__")  # remove contaminants
    & ~df["protein_id_parsed"].str.contains(":")  # remove map/mutation variants
    & (df["phosphosite"] != "")  # remove unparsed sites
]

after = len(df)
print(f"Removed {before - after:,} rows (CON__, map/mutation variants, blank sites)")
print(f"Remaining: {after:,} rows")

# ---------------------------------------------------------------------------
# 4. 2^velocity transform (log2 → linear)
# ---------------------------------------------------------------------------
ln2 = np.log(2.0)
df["velocity_linear"] = np.power(2.0, df["velocity"])
df["velocity_std_linear"] = df["velocity_linear"] * ln2 * df["velocity_std"]

# ---------------------------------------------------------------------------
# 5. Select and rename final columns
# ---------------------------------------------------------------------------
out = df[
    [
        "protein_id_parsed",
        "phosphosite",
        "cell_line",
        "time_min",
        "velocity_linear",
        "velocity_std_linear",
    ]
].rename(
    columns={
        "protein_id_parsed": "protein_id",
        "velocity_linear": "velocity",
        "velocity_std_linear": "velocity_std",
    }
)

# ---------------------------------------------------------------------------
# 6. Save
# ---------------------------------------------------------------------------
out.to_csv(OUTPUT, index=False)
print(f"Written {len(out):,} rows → {OUTPUT}")
print(out.head(10).to_string())
