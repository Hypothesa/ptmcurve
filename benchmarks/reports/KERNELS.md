# Kernel evaluation (2026-12-21)

Matérn 5/2 (default) against Matérn 3/2, Matérn 7/2, squared exponential
(reference only: outside the theory the default rests on) and the
experimental closed-form per-series scale (`--scale closed_form`, Matérn
5/2), on the five datasets of [RESULTS.md](RESULTS.md). **Outcome: no
default changes.** No variant meets the decision rule on any dataset where
it can be applied.

## Protocol

- Same subsample protocol, datasets and arguments as [RESULTS.md](RESULTS.md):
  for each subset of k training times the hyperparameters are refitted on
  the training data, and held-out interior times are predicted.
- Driver: [`../run_kernels.sh`](../run_kernels.sh) (resumable; one report
  per dataset × variant). Comparison: `harness/src/bin/compare.rs`.
- Every subset fit converged for every variant (fit-status tables in each
  results file).
- Spread: paired bootstrap over series (site × condition), B = 2000, seed
  20261220, per k and over all k. Δ = variant − Matérn 5/2 with the 95 %
  bootstrap interval. Coverage is scored as the distance to nominal,
  |cov50 − 0.5| and |cov90 − 0.9|, so a negative Δ means closer to nominal.
- **The intervals are optimistic.** Series of one protein (and the
  conditions of one site) are not independent, but are resampled as if they
  were. Differences of a few 1e-4 that "exclude 0" should be read with that
  in mind.
- Reproduction check: Matérn 5/2 ml repeats the numbers of RESULTS.md (for
  example PXD000293, k = 2: RMSE 0.785, coverage 0.545 / 0.881).

**Decision rule** (fixed before the run): a variant is reported as better
only if, on a dataset, coverage moves toward nominal and RMSE is not worse
than Matérn 5/2, both beyond the bootstrap spread. Where coverage cannot be
assessed (pooled fold changes, no replicate spread) the rule cannot be met.

## Results, all k pooled

Full tables per k: [`../results/kernels/`](../results/kernels/).

| dataset | variant | Δ\|cov50−0.5\| | Δ\|cov90−0.9\| | ΔRMSE | meets rule |
|---|---|---|---|---|---|
| PXD000293 (centred) | Matérn 3/2 | +0.0032 ** | +0.0022 ** | −0.0006 ** | no: coverage further from nominal |
| | Matérn 7/2 | −0.0015 ** | −0.0011 ** | +0.0002 ** | no: RMSE worse |
| | SE | −0.0050 ** | −0.0037 | +0.0006 ** | no: RMSE worse |
| | closed_form | −0.0596 ** | +0.0465 ** | 0.0000 | no: 90 % coverage much worse |
| PXD043370 | Matérn 3/2 | +0.0051 ** | −0.0029 ** | +0.0003 ** | no: mixed coverage, RMSE worse |
| | Matérn 7/2 | −0.0027 ** | +0.0015 ** | +0.0000 ** | no: mixed coverage, RMSE worse |
| | SE | −0.0114 ** | +0.0065 ** | +0.0010 ** | no |
| | closed_form | −0.0224 ** | +0.0806 ** | 0.0000 | no: 90 % coverage much worse |
| PXD054441 (log warp) | Matérn 3/2 | +0.0032 ** | +0.0016 ** | −0.0004 ** | no: coverage further from nominal |
| | Matérn 7/2 | −0.0014 ** | −0.0007 ** | +0.0001 ** | no: RMSE worse |
| | SE | −0.0058 ** | −0.0030 ** | +0.0004 ** | no: RMSE worse |
| | closed_form | −0.1110 ** | +0.0547 ** | 0.0000 | no: 90 % coverage much worse |
| PXD043599 (masked) | Matérn 3/2 | n/a | n/a | −0.0001 ** | not assessable |
| | Matérn 7/2 | n/a | n/a | −0.0007 ** | not assessable |
| | SE | n/a | n/a | −0.0017 ** | not assessable |
| | closed_form | n/a | n/a | 0.0000 | not assessable |
| PXD058852 | Matérn 3/2 | n/a | n/a | −0.0000 ** | not assessable |
| | Matérn 7/2 | n/a | n/a | +0.0003 ** | not assessable |
| | SE | n/a | n/a | −0.0000 | not assessable |
| | closed_form | n/a | n/a | 0.0000 | not assessable |

`**` = the 95 % interval excludes 0. The SE interval for Δ|cov90−0.9| on
PXD000293, [−0.0038, +0.0006], is lopsided because the reference sits close
to nominal (0.904) and the absolute value is not smooth there.

## Reading

- **The kernel hardly matters at 2–4 points.** Every kernel difference in
  RMSE is below 0.002 log2 units, against a bootstrap SD of 0.002–0.008 on
  RMSE itself. Coverage differences are below 0.012. The bootstrap separates
  many of them from zero only because it treats correlated series as
  independent.
- There is a consistent ordering by smoothness: rougher kernels (Matérn 3/2)
  give slightly wider intervals and higher coverage; smoother ones (Matérn
  7/2, SE) give narrower intervals and lower coverage. Whether that moves
  toward or away from nominal depends on which side of nominal the default
  sits, which differs between the 50 % and 90 % levels. That is a trade, not
  an improvement.
- On PXD043599 (masked) SE has the lowest RMSE (−0.0017), but its coverage
  cannot be assessed, so the rule cannot be met; it is not reported as better.
- **closed_form** leaves the posterior mean unchanged (ΔRMSE = 0, as
  expected) and narrows the 90 % intervals by 11–42 % (11 % on PXD000293, 42 % on PXD058852). That brings 50 % coverage
  near or below nominal but drops 90 % coverage to 0.80–0.85: the per-series
  scale, with 1–2 degrees of freedom, is too noisy, and the tails suffer. It
  stays experimental and opt-in.

## Runtime

| dataset | per variant (s) |
|---|---|
| PXD058852 | 11–14 |
| PXD043599 (masked) | 141–165 |
| PXD054441 (log warp) | about 100 |
| PXD043370 | 60–71 |
| PXD000293 (centred) | 702–763 |

Relative to Matérn 5/2 the slowest variant is at most 11 % slower, except Matérn 7/2 on PXD058852 (14 s against 12 s). All are well inside the 2× stop condition.
