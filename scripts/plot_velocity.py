"""
Generate velocity plots from phospho-velocity output files.

Usage:
    python plot_velocity.py -v results/velocity.csv -r results/processed.csv -o results/plots
    python plot_velocity.py -v velocity.csv -r raw.csv -o plots --sites ENSP00000370685_S473
"""

import os
import sys
import argparse

import pandas as pd
import matplotlib.pyplot as plt
from tqdm import tqdm

from phospho_velocity.plotting import plot_velocity_heatmap, plot_site_trajectory


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Generate velocity heatmap and per-site trajectory plots."
    )
    parser.add_argument("-v", "--velocity", required=True,
                        help="Velocity CSV (output of phospho-velocity fit)")
    parser.add_argument("-r", "--raw",      required=True,
                        help="Processed long-format CSV with log2_intensity_norm")
    parser.add_argument("-o", "--output",   required=True,
                        help="Output directory for plots")
    parser.add_argument("--sites", nargs="*", default=None,
                        help="Optional subset of site_ids to plot (space-separated). "
                             "Omit to plot all sites.")
    parser.add_argument("--no-heatmap", action="store_true",
                        help="Skip the global velocity heatmap")
    return parser.parse_args()


def main() -> None:
    args = parse_args()

    # ── load ──────────────────────────────────────────────────────────────────
    for path in (args.velocity, args.raw):
        if not os.path.exists(path):
            print(f"Error: file not found: {path}", file=sys.stderr)
            sys.exit(1)

    vel_df = pd.read_csv(args.velocity)
    raw_df = pd.read_csv(args.raw)
    os.makedirs(args.output, exist_ok=True)

    # ── 1. global heatmap ─────────────────────────────────────────────────────
    if not args.no_heatmap:
        print("Generating velocity heatmap...")
        fig_hm, _ = plot_velocity_heatmap(
            vel_df,
            site_col="site_id",
            time_col="time_min",
            value_col="velocity_mean",
        )
        heatmap_path = os.path.join(args.output, "global_velocity_heatmap.png")
        fig_hm.savefig(heatmap_path, dpi=150, bbox_inches="tight")
        plt.close(fig_hm)
        print(f"Saved: {heatmap_path}")

    # ── 2. per-site trajectory plots ──────────────────────────────────────────
    unique_sites = (
        args.sites if args.sites is not None
        else vel_df["site_id"].unique().tolist()
    )
    print(f"Generating trajectory plots for {len(unique_sites)} sites...")

    missing_vel = [s for s in unique_sites if s not in vel_df["site_id"].values]
    missing_raw = [s for s in unique_sites if s not in raw_df["site_id"].values]
    if missing_vel:
        print(f"Warning: {len(missing_vel)} site(s) not found in velocity file — skipped.",
              file=sys.stderr)
    if missing_raw:
        print(f"Warning: {len(missing_raw)} site(s) not found in raw file — skipped.",
              file=sys.stderr)

    skipped = set(missing_vel) | set(missing_raw)

    for site_id in tqdm(unique_sites, desc="Plotting sites", unit="site"):
        if site_id in skipped:
            continue

        site_vel = vel_df[vel_df["site_id"] == site_id]
        site_raw = raw_df[raw_df["site_id"] == site_id]

        fig, _ = plot_site_trajectory(
            times=site_raw["time_min"].values,
            values=site_raw["log2_intensity_norm"].values,
            trajectory_mean=site_vel["trajectory_mean"].values,
            trajectory_std=site_vel["trajectory_std"].values,
            velocity_mean=site_vel["velocity_mean"].values,
            velocity_std=site_vel["velocity_sd"].values,
            velocity_q5=site_vel["velocity_q5"].values,
            velocity_q95=site_vel["velocity_q95"].values,
            site_id=site_id,
        )

        clean_name = site_id.replace(":", "_").replace(";", "_")
        out_path   = os.path.join(args.output, f"site_{clean_name}.png")
        fig.savefig(out_path, dpi=150, bbox_inches="tight")
        plt.close(fig)

    print(f"\nDone. All plots saved to: {args.output}")


if __name__ == "__main__":
    main()
