# Stored simulation results

Nothing in the package reads these files. They are kept as a record.

## Use these

Rerun on 2026-12-23 with kofn 0.5.0 by `inst/experiments/rerun_inspection.R` (in
the source repository, not in the installed package). Earlier versions used a
wrong likelihood for periodic inspection. Its standard errors were too small.

| File | What was rerun |
|---|---|
| `scheme_comparison.rds` | `s1` in all four entries. New samples, not paired with `em` |
| `quick.rds` | `s1`. New samples, not paired with `em` and `mle` |
| `weibull_em_schemes.rds` | everything (new file) |
| `paper/exp1_main_comparison.rds` | column `periodic`, same component lifetimes as before |
| `paper/exp2_k_spectrum.rds` | column `periodic`, same component lifetimes as before |
| `paper/exp3_scaling.rds` | column `periodic_median`, same component lifetimes as before |
| `paper/exp5_inspection_delta.rds` | everything, same component lifetimes as before |
| `paper/exp7_weibull.rds` | row `periodic`, same component lifetimes as before |

The estimates changed little. For example, the median error of `periodic` in
experiment 1 went from 0.0287 to 0.0291.

## Not checked again

All other numbers come from the solvers of March and April 2026 and do not use
the inspection likelihood. Those solvers did not always reach the highest
maximum. In the first 12 replicates of experiment 1, the stored `scheme0` error
was right in 9 and came from a lower maximum in 3. Do not use the direct
maximum likelihood results (`mle`) in `shape_effect.rds`, `mixed_shapes.rds` and
`sample_size.rds` to compare that method with EM: kofn 0.5.0 fits such data
better.

The other scripts in `inst/experiments` call functions that kofn 0.3.0 removed,
so they no longer run.

## Removed

`paper1/censor_interval_d0.5.rds` and `paper1/censor_interval_d2.rds` were wrong:
the likelihood had skipped the interval-censored rows. To see them:
`git show 8aabb66:inst/precomputed/paper1/censor_interval_d2.rds`.
