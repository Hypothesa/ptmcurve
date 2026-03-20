---
hide:
  - toc
---

## Overview

phospho-velocity models the temporal dynamics of phosphosite intensities as:

$$
y_{s,c}(t) = f_{s,c}(t) + \varepsilon
$$

where $f_{s,c}(t)$ is a smooth latent trajectory for phosphosite $s$ in cell line $c$, and $\varepsilon \sim \mathcal{N}(0, \sigma^2)$ is measurement noise.

## Gaussian Process Trajectory

The latent function $f$ is modeled as a draw from a Gaussian Process:

$$
f \sim \mathcal{GP}(0, k(t, t'))
$$

with kernel:

$$
k(t, t') = \sigma_f^2 \exp\!\left(-\frac{(t - t')^2}{2\ell^2}\right) + \sigma_n^2 \delta(t, t')
$$

where $\ell$ is the length-scale (default 30 min), $\sigma_f^2$ is the signal variance, and $\sigma_n^2$ is the noise variance.

## Phosphosite Velocity

Velocity is defined as the time derivative of the log2-intensity trajectory:

$$
v_{s,c}(t) = \frac{d}{dt} f_{s,c}(t)
$$

In the GP-derivative approach, this is computed via central finite differences on the GP posterior mean:

$$
\hat{v}(t) = \frac{f(t + \epsilon) - f(t - \epsilon)}{2\epsilon}
$$

with $\epsilon = 0.5$ min by default.

## Observation Model

Following Robin et al. (2019), observation uncertainty scales inversely with phosphosite localization probability:

$$
\sigma_{\text{obs}} = \sigma_{\max} - (\sigma_{\max} - \sigma_{\min}) \cdot p_{\text{loc}}
$$

where $p_{\text{loc}} \in [0, 1]$ is the localization probability from MaxQuant.

## Bayesian Inference

In Bayesian mode (PyMC), priors are placed on the GP hyperparameters:

$$
\ell \sim \text{HalfNormal}(50), \quad \sigma_f \sim \text{HalfNormal}(2), \quad \sigma_n \sim \text{HalfNormal}(1)
$$

The NUTS sampler is used to obtain full posterior distributions over trajectories and velocities.

## Network Prior

Kinase–substrate edges (from KinomeXplorer / NetworKIN / Creixell et al. 2015) are used as regularization weights:

$$
\lambda_s = \frac{1}{1 + |\mathcal{K}_s|}
$$

where $|\mathcal{K}_s|$ is the number of kinases targeting site $s$. Well-connected sites receive less regularization.
