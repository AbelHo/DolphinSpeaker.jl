# Estimating acceptance of a subset

The [four original comparisons](../20261213_contour_identity/results/audit_route/freeze.json) use their own 200 sampled rows, including gains, losses and common rows. `review.py` uses every sampled row in the relevant arm. Each vote represents its stratum population divided by the number sampled. The switch minus context estimate uses the same observations on shared rows. With different list sizes their denominators differ. For the main short list there is a census of the changes. The difference has zero sampling error on these files even though each absolute percentage has sampling error.

The [new screens](DESIGN.md) are subsets of the switch at 28/h. All retain the 1,233-row head. To use the additional information available on those rows, use the dedicated short draw on that head and the original broad draw **only for the rest**. No repeated rating counts twice in this calculation. Relative to the direct broad estimate, this replaces one noisy estimate of the head with another measured on more panels. It does not add observations to the tail. Report both whole-list baselines.

For any fixed subset S of either draw's population, its true size N is known. Let y be 1 for a clear vote and 0 otherwise, and w the original inverse inclusion probability. The estimate of the clear count in S is

```
N/2 + sum over sampled members of S of w * (y - 1/2)
```

This is a survey difference estimator with a constant reference of 1/2. The expected weighted sum over the original design equals the population total of those residuals. The centering is fixed, treats both votes symmetrically and keeps estimates additive across disjoint subsets. It avoids interpreting random deviations of sampled weight from the known subset size as extra clear or rejected rows. The special case of a complete arm reduces exactly to the original estimator. Sum the head and tail estimates and divide by the actual list size. Compare with the score-only subset on the **same draws**. Tabulate plain weighted fractions for subgroups as a separate diagnostic. Keep their sample counts and effective sizes visible.

For a paired change, the random part of an item's contribution before sampling weights is `(I_new/N_new - I_old/N_old) * (y - 1/2)`. Within each original stratum include sampled nonmembers with contribution zero. Use the finite population correction in [DESIGN.md](DESIGN.md). For a non-census singleton use the largest possible absolute coefficient in that stratum from the full frame for a worst-case variance. The two draws use separate seeds. Treat their sampling as independent and their underlying ratings as fixed. Archive the paired design standard errors. This is separate from the earlier comparison's paired recording bootstrap. The bootstrap describes recording mix sensitivity conditional on the sampled panels.

All design calculations are for fixed lists. Interpretation is exploratory because the question and physical cues were informed by the same April development data. A design error bar cannot correct for post-selection, ambiguity of the audio or annotation convention. Do not turn votes into counts of animals or calibrated species precision.
