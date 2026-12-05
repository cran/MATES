# MATES 0.1.1

* Fixed permutation calibration in `MATES()` and `MATES_test()`. The
  observed labeling and the random permutations now share the same estimated
  mean and covariance. The Monte Carlo p-value includes the observed score and
  counts ties in the upper tail. The default chi-squared calibration is unchanged.
