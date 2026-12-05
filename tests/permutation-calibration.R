library(MATES)

# Reconstruct the same random labelings and rank all B+1 scores directly.
set.seed(305)
r <- matrix(runif(100), 10, 10)
r <- r + t(r)
diag(r) <- 0
x <- 1:4
within_sums <- function(x) c(sum(r[x, x]), sum(r[-x, -x]))
observed <- within_sums(x)
set.seed(71)
draws <- t(replicate(19, within_sums(sample.int(10, 4))))
pooled <- rbind(observed, draws)
reference <- mahalanobis(pooled, colMeans(pooled), cov(pooled))
set.seed(71)
fit <- MATES_test(observed, list(r), 4, 6, perm = 19)
stopifnot(isTRUE(all.equal(fit$test.stat, unname(reference[1]))),
          fit$pval == sum(reference >= reference[1]) / 20)

# A singular covariance and all tied scores give p = 1, even for B = 1.
zero <- matrix(0, 10, 10)
for (B in c(1L, 19L)) {
    tied <- MATES_test(c(0, 0), list(zero), 4, 6, perm = B)
    stopifnot(tied$pval == 1, tied$test.stat == 0)
}
set.seed(71)
duplicate <- MATES_test(rep(observed, 2), list(r, r), 4, 6, perm = 19)
stopifnot(isTRUE(all.equal(duplicate$test.stat, fit$test.stat)),
          duplicate$pval == fit$pval)
