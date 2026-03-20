import pandas as pd
import matplotlib.pyplot as plt
import os

# Ensure the import matches your project structure
from phospho_velocity.plotting import plot_velocity_heatmap, plot_site_trajectory


def run_visualizations(velocity_csv, raw_csv, output_dir="results/plots"):
    # 1. Load the data
    vel_df = pd.read_csv(velocity_csv)
    raw_df = pd.read_csv(raw_csv)

    os.makedirs(output_dir, exist_ok=True)

    # 2. Generate Global Heatmap
    print("Generating velocity heatmap...")
    fig_hm, ax_hm = plot_velocity_heatmap(
        vel_df,
        site_col="site_id",
        time_col="time_min",
        value_col="velocity_mean"
    )
    fig_hm.savefig(os.path.join(output_dir, "global_velocity_heatmap.png"))
    plt.close(fig_hm)

    # 3. Generate Individual Plots for every site in the file
    unique_sites = vel_df['site_id'].unique()
    print(f"Generating individual plots for {len(unique_sites)} sites...")

    for site_id in unique_sites:
        # Filter data for this specific site
        site_vel = vel_df[vel_df['site_id'] == site_id]
        site_raw = raw_df[raw_df['site_id'] == site_id]

        # --- UPDATED PLOT CALL ---
        fig, axes = plot_site_trajectory(
            times=site_raw['time_min'].values,
            values=site_raw['log2_intensity_norm'].values,
            # Use the actual trajectory mean now available in the CSV
            trajectory_mean=site_vel['trajectory_mean'].values,
            trajectory_std=site_vel['trajectory_std'].values,
            # Map the velocity columns correctly
            velocity_mean=site_vel['velocity_mean'].values,
            velocity_std=site_vel['velocity_sd'].values,
            velocity_q5=site_vel['velocity_q5'].values,
            velocity_q95=site_vel['velocity_q95'].values,
            site_id=site_id
        )

        # Save site plot
        clean_name = site_id.replace(":", "_").replace(";", "_")
        fig.savefig(os.path.join(output_dir, f"site_{clean_name}.png"))
        plt.close(fig)

    print(f"All plots saved to {output_dir}")


if __name__ == "__main__":
    run_visualizations(
        velocity_csv="results/velocity.csv",
        raw_csv="results/test_subset.csv"
    )