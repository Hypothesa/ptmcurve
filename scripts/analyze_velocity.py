#!/usr/bin/env python

import os
import pandas as pd
import numpy as np
import seaborn as sns
import matplotlib.pyplot as plt

sns.set_theme(style="whitegrid")


# ========= 1. Load and basic QC =========

DATA_PATH = "results/velocity_plot_core.csv"
OUT_DIR = "results/plots"
os.makedirs(OUT_DIR, exist_ok=True)

print(f"Loading {DATA_PATH}")
df = pd.read_csv(DATA_PATH)

print("Columns:", df.columns.tolist())
print(df.head())
print(df.describe(include="all").T)

# Ensure numeric types
for col in ["time_min", "velocity", "velocity_std"]:
    df[col] = pd.to_numeric(df[col], errors="coerce")

# Transform from log2 scale to linear:
#   velocity_mean: 2 ** velocity
#   velocity_std:  (d/dμ 2**μ) * std_μ = 2**μ * ln(2) * std_μ
ln2 = np.log(2.0)
df["velocity_linear"] = np.power(2.0, df["velocity"])
df["velocity_std_linear"] = df["velocity_linear"] * ln2 * df["velocity_std"]

# Option 1: overwrite original columns so rest of script stays unchanged
df["velocity"] = df["velocity_linear"]
df["velocity_std"] = df["velocity_std_linear"]

# Drop rows with missing key values
df = df.dropna(subset=["time_min", "velocity"])
print("After dropping non-numeric:", df.shape)

# Basic info
print("Number of cell lines:", df["cell_line"].nunique())
print("Number of sites:", df["site_id"].nunique())
print(df["cell_line"].value_counts().head())
print(df["site_id"].value_counts().head())


# ========= 2. Global temporal dynamics =========

def plot_global_temporal(df):
    # Maybe downsample for plotting if extremely large
    max_points = 200000
    if len(df) > max_points:
        df_plot = df.sample(max_points, random_state=0)
    else:
        df_plot = df

    plt.figure(figsize=(10, 6))
    sns.lineplot(
        data=df_plot,
        x="time_min", y="velocity",
        hue="cell_line",
        alpha=0.4, linewidth=1
    )
    plt.title("Velocity over time by cell line (sampled)")
    plt.xlabel("time (min)")
    plt.ylabel("velocity")
    plt.tight_layout()
    plt.savefig(os.path.join(OUT_DIR, "velocity_time_by_cell_line_overview.png"), dpi=300)
    plt.close()


plot_global_temporal(df)


# ========= 3. Facets by cell line, hue = site =========

def plot_facets_by_cell_line(df):
    # If too many sites, restrict hue to top N per cell line to keep legible
    site_counts = df["site_id"].value_counts()
    top_sites = set(site_counts.head(30).index)
    df_f = df[df["site_id"].isin(top_sites)].copy()

    g = sns.relplot(
        data=df_f,
        x="time_min", y="velocity",
        hue="site_id",
        col="cell_line",
        kind="line",
        col_wrap=3,
        height=3, aspect=1.3,
        estimator="mean", errorbar="sd"
    )
    g.set_titles("{col_name}")
    g.set_axis_labels("time (min)", "velocity")
    for ax in g.axes.flatten():
        ax.tick_params(axis="x", rotation=45)
    plt.tight_layout()
    g.figure.savefig(os.path.join(OUT_DIR, "velocity_time_faceted_by_cell_line.png"), dpi=300)
    plt.close(g.figure)


plot_facets_by_cell_line(df)


# ========= 4. Per-site curves (top sites) =========

def plot_top_sites(df, top_n=12):
    site_counts = df["site_id"].value_counts()
    top_sites = site_counts.head(top_n).index
    df_top = df[df["site_id"].isin(top_sites)].copy()

    g = sns.relplot(
        data=df_top,
        x="time_min", y="velocity",
        hue="cell_line",
        col="site_id",
        kind="line",
        col_wrap=4,
        height=2.5, aspect=1.3,
        estimator="mean", errorbar=("pi", 95)
    )
    g.set_axis_labels("time (min)", "velocity")
    for ax in g.axes.flatten():
        ax.tick_params(axis="x", rotation=45)
    plt.tight_layout()
    g.figure.savefig(os.path.join(OUT_DIR, "velocity_time_top_sites.png"), dpi=300)
    plt.close(g.figure)


plot_top_sites(df, top_n=12)


# ========= 5. Clustering: site × time matrix =========

def build_site_time_matrix(df, cell_line=None, time_bins=None):
    d = df.copy()
    if cell_line is not None:
        d = d[d["cell_line"] == cell_line]

    if time_bins is not None:
        d["time_bin"] = pd.cut(d["time_min"], bins=time_bins, include_lowest=True)
        key = "time_bin"
    else:
        # use exact times
        key = "time_min"

    agg = (
        d.groupby(["site_id", key])["velocity"]
         .mean()
         .reset_index()
    )

    mat = agg.pivot(index="site_id", columns=key, values="velocity").fillna(0.0)
    return mat


def clustermap_sites(df):
    # Use the most populated cell line for clustering
    mode_cell = df["cell_line"].value_counts().idxmax()
    print("Clustering for cell line:", mode_cell)

    # Optionally bin time to reduce columns
    n_bins = 30
    t_min, t_max = df["time_min"].min(), df["time_min"].max()
    time_bins = np.linspace(t_min, t_max, n_bins + 1)

    mat = build_site_time_matrix(df, cell_line=mode_cell, time_bins=time_bins)

    # If too many sites, take top by variance or count
    if mat.shape[0] > 1000:
        # keep sites with highest variance across time
        variances = mat.var(axis=1)
        keep_sites = variances.nlargest(1000).index
        mat = mat.loc[keep_sites]

    # log or z-score transform can help
    mat_z = (mat - mat.mean(axis=1).values[:, None]) / (mat.std(axis=1).replace(0, 1).values[:, None])

    cg = sns.clustermap(
        mat_z,
        metric="euclidean",
        cmap="viridis",
        figsize=(10, 12),
        yticklabels=False,
        xticklabels=False
    )
    cg.fig.suptitle(f"Site clustering (cell line: {mode_cell})", y=1.02)
    cg.savefig(os.path.join(OUT_DIR, "clustermap_sites_mode_cellline.png"), dpi=300)
    plt.close(cg.fig)


clustermap_sites(df)


# ========= 6. Cell-line × time matrix & clustering =========

def clustermap_cell_lines(df):
    # Aggregate per cell_line × time
    n_bins = 30
    t_min, t_max = df["time_min"].min(), df["time_min"].max()
    time_bins = np.linspace(t_min, t_max, n_bins + 1)

    df["time_bin"] = pd.cut(df["time_min"], bins=time_bins, include_lowest=True)

    agg = (
        df.groupby(["cell_line", "time_bin"])["velocity"]
          .mean()
          .reset_index()
    )

    mat = agg.pivot(index="cell_line", columns="time_bin", values="velocity").fillna(0.0)

    mat_z = (mat - mat.mean(axis=1).values[:, None]) / (mat.std(axis=1).replace(0, 1).values[:, None])

    cg = sns.clustermap(
        mat_z,
        metric="euclidean",
        cmap="mako",
        figsize=(8, 6)
    )
    cg.fig.suptitle("Cell-line temporal profiles (clustered)", y=1.02)
    cg.savefig(os.path.join(OUT_DIR, "clustermap_cell_lines.png"), dpi=300)
    plt.close(cg.fig)


clustermap_cell_lines(df)


# ========= 7. Distributions and summaries =========

def plot_distributions(df):
    # Velocity distribution by cell line
    plt.figure(figsize=(8, 5))
    sns.histplot(
        data=df,
        x="velocity",
        hue="cell_line",
        element="step",
        stat="density",
        common_norm=False,
        bins=80
    )
    q1, q99 = df["velocity"].quantile([0.01, 0.99])
    plt.xlim(q1, q99)
    plt.title("Velocity distribution by cell line")
    plt.tight_layout()
    plt.savefig(os.path.join(OUT_DIR, "velocity_distribution_by_cell_line.png"), dpi=300)
    plt.close()

    # Velocity vs time: hexbin density (global)
    plt.figure(figsize=(7, 5))
    plt.hexbin(df["time_min"], df["velocity"], gridsize=80, cmap="viridis", mincnt=1)
    plt.colorbar(label="count")
    plt.xlabel("time (min)")
    plt.ylabel("velocity")
    plt.title("Velocity vs time density")
    plt.tight_layout()
    plt.savefig(os.path.join(OUT_DIR, "velocity_time_hexbin.png"), dpi=300)
    plt.close()


plot_distributions(df)


# ========= 8. Boxplots at selected times =========

def plot_boxplots_selected_times(df, n_times=8):
    # Choose representative time points
    unique_times = np.sort(df["time_min"].unique())
    if len(unique_times) <= n_times:
        sel_times = unique_times
    else:
        idx = np.linspace(0, len(unique_times) - 1, n_times).round().astype(int)
        sel_times = unique_times[idx]

    df_sel = df[df["time_min"].isin(sel_times)].copy()

    plt.figure(figsize=(10, 5))
    sns.boxplot(
        data=df_sel,
        x="time_min", y="velocity",
        hue="cell_line"
    )
    plt.xticks(rotation=45)
    plt.title("Velocity at selected time points by cell line")
    plt.tight_layout()
    plt.savefig(os.path.join(OUT_DIR, "velocity_boxplot_selected_times.png"), dpi=300)
    plt.close()


plot_boxplots_selected_times(df)


# ========= 9. Save some summary tables =========

def save_summaries(df):
    # Per site stats
    site_stats = (
        df.groupby("site_id")["velocity"]
          .agg(["count", "mean", "std", "min", "max"])
    )
    site_stats.to_csv(os.path.join(OUT_DIR, "site_velocity_stats.csv"))

    # Per cell-line stats
    cell_stats = (
        df.groupby("cell_line")["velocity"]
          .agg(["count", "mean", "std", "min", "max"])
    )
    cell_stats.to_csv(os.path.join(OUT_DIR, "cellline_velocity_stats.csv"))

    # Per cell-line × site counts
    counts = (
        df.groupby(["cell_line", "site_id"])["velocity"]
          .count()
          .rename("n")
          .reset_index()
    )
    counts.to_csv(os.path.join(OUT_DIR, "cellline_site_counts.csv"), index=False)


save_summaries(df)

print(f"All plots and summaries written to: {OUT_DIR}")