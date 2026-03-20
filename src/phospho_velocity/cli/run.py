"""
Command-line interface for phospho-velocity.

Provides subcommands: parse, preprocess, fit, run.
"""

import argparse
import logging
import os
from typing import Optional

logger = logging.getLogger("phospho_velocity")


def _setup_logging(level: str = "INFO") -> None:
    logging.basicConfig(
        level=getattr(logging, level.upper(), logging.INFO),
        format="%(asctime)s [%(levelname)s] %(name)s: %(message)s",
        datefmt="%H:%M:%S",
    )


# ------------------------------------------------------------------
def _cmd_parse(args: argparse.Namespace) -> None:
    from ..io.maxquant import parse_phosphosites

    logger.info("Parsing: %s → %s", args.input, args.output)
    df = parse_phosphosites(args.input)
    os.makedirs(os.path.dirname(os.path.abspath(args.output)), exist_ok=True)
    df.to_csv(args.output, index=False)
    logger.info("Saved %d rows to %s", len(df), args.output)


def _cmd_preprocess(args: argparse.Namespace) -> None:
    import pandas as pd
    from ..preprocessing.normalize import (
        DEFAULT_TIME_MAP,
        assign_time,
        log2_transform,
        median_normalize,
        compute_log_fold_change,
        handle_missingness,
    )

    logger.info("Preprocessing: %s → %s", args.input, args.output)
    df = pd.read_csv(args.input)

    df = assign_time(df, DEFAULT_TIME_MAP)
    df = log2_transform(df)

    # Handle missingness on the raw log2 signal only
    df = handle_missingness(df, value_col="log2_intensity", strategy=args.missingness)

    # Then normalize
    df = median_normalize(df, value_col="log2_intensity")

    # Compute FC from the same observed/imputed raw log2 signal
    df = compute_log_fold_change(df, value_col="log2_intensity")

    bad = df[
        df["intensity"].isna()
        & df["log2_intensity_norm"].notna()
        & ~df.get("is_imputed", False)
    ]

    print("FINAL BAD ROWS BEFORE WRITE:", len(bad))
    if len(bad):
        print(bad.head(20).to_string())
        raise RuntimeError("Bad rows still present before CSV write")

    os.makedirs(os.path.dirname(os.path.abspath(args.output)), exist_ok=True)
    df.to_csv(args.output, index=False)
    logger.info("Saved %d rows to %s", len(df), args.output)


def _cmd_fit(args: argparse.Namespace) -> None:
    import pandas as pd
    from ..velocity.compute import VelocityEstimator, run_bayesian_velocity

    logger.info("Fitting velocities: %s → %s", args.input, args.output)
    df = pd.read_csv(args.input)
    df = df.sort_values(["site_id", "cell_line", "time_min"])

    valid_counts = df.groupby(["site_id", "cell_line"])[
        "log2_intensity_norm"
    ].transform(lambda x: x.notna().sum())

    df = df[valid_counts >= 3]

    # Check if the requested method belongs to the PyMC engine
    if args.method in ["bayesian", "hierarchical_bayesian"]:
        logger.info(f"Using PyMC {args.method} model.")
        vel_df = run_bayesian_velocity(
            df=df,
            value_col=args.value_col,
            time_col="time_min",
            site_col="site_id",
            cell_line_col="cell_line",
            batch_size=20,
            method=args.method,
            extend_to=args.extend_to,
        )
    # Otherwise, route it to the scikit-learn engine
    else:
        logger.info(f"Using scikit-learn {args.method} model.")
        estimator = VelocityEstimator(method=args.method)
        vel_df = estimator.estimate_all_sites(df, value_col=args.value_col)

    os.makedirs(os.path.dirname(os.path.abspath(args.output)), exist_ok=True)
    vel_df.to_csv(args.output, index=False)
    logger.info("Saved velocity table (%d rows) to %s", len(vel_df), args.output)


def _cmd_run(args: argparse.Namespace) -> None:
    from ..config import PipelineConfig, PreprocessingConfig, ModelConfig, load_config
    from ..pipeline import run_pipeline

    if args.config:
        config = load_config(args.config)
    else:
        config = PipelineConfig(
            input_file=args.input or "",
            output_dir=args.output_dir or "results",
            model=ModelConfig(method=args.method),
            preprocessing=PreprocessingConfig(
                missingness_strategy=args.missingness,
            ),
        )

    results = run_pipeline(config)
    os.makedirs(config.output_dir, exist_ok=True)

    for key, df in results.items():
        out_path = os.path.join(config.output_dir, f"{key}.csv")
        if hasattr(df, "to_csv"):
            df.to_csv(out_path, index=False)
        else:
            import pandas as pd

            pd.DataFrame([df]).to_csv(out_path, index=False)
        logger.info("Saved %s → %s", key, out_path)


# ------------------------------------------------------------------
def build_parser() -> argparse.ArgumentParser:
    """Build the top-level argument parser."""
    parser = argparse.ArgumentParser(
        prog="phospho-velocity",
        description="Phosphosite velocity modeling from LC-MS/MS time-course data.",
    )
    parser.add_argument(
        "--log-level",
        default="INFO",
        choices=["DEBUG", "INFO", "WARNING", "ERROR"],
        help="Logging verbosity (default: INFO).",
    )

    sub = parser.add_subparsers(dest="command", required=True)

    # parse sub-command
    p_parse = sub.add_parser("parse", help="Parse MaxQuant Phospho(STY)Sites.txt.")
    p_parse.add_argument("--input", "-i", required=True, help="Input file path.")
    p_parse.add_argument("--output", "-o", required=True, help="Output CSV path.")
    p_parse.set_defaults(func=_cmd_parse)

    # preprocess sub-command
    p_pre = sub.add_parser("preprocess", help="Normalize and compute log-fold-change.")
    p_pre.add_argument("--input", "-i", required=True, help="Input long-format CSV.")
    p_pre.add_argument("--output", "-o", required=True, help="Output CSV path.")
    p_pre.add_argument(
        "--missingness",
        default="keep",
        choices=["keep", "zero", "interpolate"],
        help="Missingness strategy (default: keep).",
    )
    p_pre.set_defaults(func=_cmd_preprocess)

    # fit sub-command
    p_fit = sub.add_parser("fit", help="Fit GP models and compute velocities.")
    p_fit.add_argument("--input", "-i", required=True, help="Preprocessed CSV.")
    p_fit.add_argument("--output", "-o", required=True, help="Velocity CSV output.")
    p_fit.add_argument(
        "--method",
        default="gp_derivative",
        choices=["gp_derivative", "finite_difference", "hierarchical_bayesian"],
    )
    p_fit.add_argument("--value-col", default="log2_intensity_norm", dest="value_col")
    p_fit.add_argument(
        "--extend-to", type=float, help="Extend time grid to this value (e.g. 90.0)"
    )
    p_fit.set_defaults(func=_cmd_fit)

    # run sub-command (full pipeline)
    p_run = sub.add_parser("run", help="Run full pipeline end-to-end.")
    p_run.add_argument("--config", "-c", help="YAML config file.")
    p_run.add_argument("--input", "-i", help="Input file (if no config).")
    p_run.add_argument("--output-dir", default="results", help="Output directory.")
    p_run.add_argument(
        "--method",
        default="gp_derivative",
        choices=["gp_derivative", "finite_difference", "hierarchical_bayesian"],
    )
    p_run.add_argument(
        "--missingness",
        default="keep",
        choices=["keep", "zero", "interpolate"],
    )
    p_run.add_argument(
        "--extend-to", type=float, help="Extend time grid to this value (e.g. 90.0)"
    )
    p_run.set_defaults(func=_cmd_run)

    return parser


def main(argv: Optional[list] = None) -> None:
    """Entry point for the ``phospho-velocity`` CLI."""
    parser = build_parser()
    args = parser.parse_args(argv)
    _setup_logging(args.log_level)
    args.func(args)


if __name__ == "__main__":
    main()
