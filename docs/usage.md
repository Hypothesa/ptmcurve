---
hide:
  - toc
---

## Installation

```bash
git clone https://github.com/bibymaths/phospho-velocity
cd phospho-velocity
pip install -e ".[dev]"
```

## Command-Line Interface

### Parse MaxQuant data

```bash
phospho-velocity parse \
  --input "Phospho (STY)Sites.txt" \
  --output results/long_data.csv
```

### Preprocess

```bash
phospho-velocity preprocess \
  --input results/long_data.csv \
  --output results/processed.csv \
  --missingness interpolate
```

### Fit GP models and compute velocities

```bash
phospho-velocity fit \
  --input results/processed.csv \
  --output results/velocity.csv \
  --method gp_derivative
```

### Full pipeline

```bash
phospho-velocity run \
  --input "Phospho (STY)Sites.txt" \
  --output-dir results/ \
  --method gp_derivative \
  --missingness keep
```

## Python API

```python
from phospho_velocity.config import PipelineConfig, ModelConfig
from phospho_velocity.pipeline import run_pipeline

config = PipelineConfig(
    input_file="Phospho (STY)Sites.txt",
    output_dir="results/",
    model=ModelConfig(method="gp_derivative"),
)
results = run_pipeline(config)

print(results["velocity"].head())
```

## Custom Time Map

```python
from phospho_velocity.preprocessing.normalize import assign_time

custom_map = {
    ("MY_CELL_LINE", 1): 0.0,
    ("MY_CELL_LINE", 2): 30.0,
    ("MY_CELL_LINE", 3): 120.0,
}
df = assign_time(df, custom_map)
```

## Bayesian Mode

```python
from phospho_velocity.velocity.compute import run_bayesian_velocity

vel_df = run_bayesian_velocity(df, n_samples=500, n_tune=500)
print(vel_df[["site_id", "time_min", "velocity_mean", "velocity_sd"]].head())
```
