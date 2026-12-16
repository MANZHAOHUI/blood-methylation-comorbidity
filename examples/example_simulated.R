# ==============================================================
# Calibrated concordance analysis: worked example on simulated data
#
# Two cohorts are simulated. Their features are correlated through common latent factors, each cohort has
# sex and age as covariates, and a fraction of the case-control effect of cohort A is present in cohort B.
# The example runs the three steps of the framework: effect vector of the fixed cohort, permutation test of
# the other cohort with critical value and detection limit, and the spike-in check of that test.
#
# Run from the root of the repository:  Rscript examples/example_simulated.R
# Runs in about one minute. Expected output is listed at the end of this file.
# ==============================================================

source(file.path("R", "calibrated_concordance.R"))
options(width = 160)

simulate_cohort <- function(n, features, loadings, effect, seed) {
  set.seed(seed)
  group <- rep(c(0, 1), length.out = n)[sample(n)]
  sex <- rbinom(n, 1, 0.5); age <- rnorm(n, 60, 10)
  M <- loadings %*% matrix(rnorm(ncol(loadings) * n), ncol(loadings), n) +      # correlated features
    outer(effect, group) + outer(rnorm(length(features), 0, 0.2), sex) +
    matrix(rnorm(length(features) * n, sd = 0.6), length(features), n)
  rownames(M) <- features
  list(M = M, design = cbind("(Intercept)" = 1, groupcase = group, sexM = sex, age = age))
}

set.seed(1)
features <- sprintf("cg%05d", 1:5000)
loadings <- matrix(rnorm(5000 * 8, sd = 0.15), 5000, 8)
effect_A <- rnorm(5000, 0, 0.10)                    # case-control effect of the disorder in cohort A
effect_B <- 0.25 * effect_A + rnorm(5000, 0, 0.05)  # cohort B carries a quarter of it, plus its own effect

A <- simulate_cohort(300, features, loadings, effect_A, seed = 11)
B <- simulate_cohort(200, features, loadings, effect_B, seed = 12)

# 1. effect vector of the fixed (larger) cohort
a <- cc_effects(A$M, A$design)

# 2. concordance of cohort B with it: permutation null, P value, critical value, detection limit
test <- cc_test(B$M, B$design, a, n_perm = 1000, seed = 21)
cat(sprintf("rho = %.4f, P = %.4f, critical value = %.4f, detection limit = %.4f (%d common features, %d permutations)\n",
            test$rho, test$p, test$critical, test$limit, test$n_common, test$n_perm))

# 3. spike-in check of that comparison
spike <- cc_spikein(B$M, B$design, a, test, n_rep = 500, seed = 22)
print(round(spike$by_strength, 4), row.names = FALSE)
cat(sprintf("type I error = %.3f, power at the detection limit = %.3f, empirical detection limit = %.4f (stated %.4f)\n",
            spike$type1_error, spike$power_at_limit, spike$limit_empirical, spike$limit_stated))

# --------------------------------------------------------------
# Expected output (R 4.3.3 on Linux; the last digit can differ between platforms):
#
# rho = 0.0896, P = 0.0110, critical value = 0.0665, detection limit = 0.1001 (5000 common features, 1000 permutations)
#  strength lambda rho_target rho_mean shift_in_null_sd detection_rate expected_rate
#      0.00 0.0000     0.0008   0.0007          -0.0030          0.054        0.0500
#      0.50 0.0424     0.0504   0.0493           1.2153          0.342        0.3440
#      0.75 0.0636     0.0752   0.0735           1.8218          0.566        0.5871
#      1.00 0.0848     0.1001   0.0976           2.4250          0.748        0.8000
#      1.25 0.1060     0.1249   0.1215           3.0238          0.892        0.9283
# type I error = 0.054, power at the detection limit = 0.748, empirical detection limit = 0.1062 (stated 0.1001)
