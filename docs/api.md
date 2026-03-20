---
hide:
  - toc
---

# API Reference

Welcome to the API reference for **PhosphoVelocity**. This documentation is automatically generated from the Python source code.

---

## Model & Inference
Core modules for Gaussian Process modeling and Bayesian inference.

### Gaussian Process Surrogate
::: phospho_velocity.model.gp
    options:
      show_root_heading: false

### Observation Model
::: phospho_velocity.model.observation
    options:
      show_root_heading: false

### Bayesian Inference (PyMC)
::: phospho_velocity.inference.gp_inference
    options:
      show_root_heading: false

---

## Velocity Computation
Higher-level wrappers for estimating velocities across full datasets.

::: phospho_velocity.velocity.compute
    options:
      show_root_heading: false

---

## Data Processing
Modules for parsing raw MaxQuant files and preprocessing the data.

### Input / Output
::: phospho_velocity.io.maxquant
    options:
      show_root_heading: false

### Preprocessing & Normalization
::: phospho_velocity.preprocessing.normalize
    options:
      show_root_heading: false

---

## Visualization
Plotting utilities for trajectories, confidence intervals, and heatmaps.

::: phospho_velocity.plotting.trajectory
    options:
      show_root_heading: false

---

## Network & Configuration
Network priors and pipeline configuration.

### Kinase-Substrate Network
::: phospho_velocity.network.kinase_substrate
    options:
      show_root_heading: false

### Pipeline Configuration
::: phospho_velocity.config
    options:
      show_root_heading: false

---

## Command Line Interface
The internal CLI orchestrator.

::: phospho_velocity.cli.run
    options:
      show_root_heading: false