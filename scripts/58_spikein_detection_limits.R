# ==============================================================
# Shared blood DNA methylation signatures of comorbid disorders - five-disorder panel
# Step 58: spike-in validation of the permutation test and of the detection limits
#
# Background: step 46 attached two numbers to each of the 45 comparisons: the critical value (null mean
# plus 1.645 null standard deviations) and the detection limit (null mean plus 2.486 null standard
# deviations), the concordance at which the permutation test is expected to reach 80% power. Both rest on
# a normal approximation of the permutation null and on the assumption that a shared component shifts the
# concordance without changing its spread. This step tests both empirically, with a signal of known size
# placed into the real data.
#
# Design, per pair (roles as in the primary analysis; table of step 46):
#   1. Case-control labels of the permuted cohort are shuffled, which removes its own disease signal and
#      keeps the correlation among probes and the covariate structure. This gives a null effect vector.
#   2. A shared component is added: every common probe j receives lambda * a_j in the cases, where a is
#      the effect vector of the fixed cohort. Because the model is linear, adding lambda * a_j to the
#      cases of probe j adds exactly lambda * a_j to its case-control coefficient, so the spiked
#      coefficient vector is (null vector + lambda * a) and no data matrix has to be rewritten.
#   3. The concordance (Spearman correlation with a) of the spiked vector is computed and tested exactly
#      as in the primary analysis: one-sided permutation P against the null distribution stored in step 39
#      (cross-disease, 1000 permutations) or step 45 (within-disease, 10000 permutations); detected if
#      P < 0.05. The stored nulls come from other random draws than the replicates of this step.
#   4. Strength of the spike: for every pair, lambda_1 is the value of lambda at which the concordance,
#      averaged over ten reference null vectors drawn before the replicates, exceeds its unspiked value by
#      (detection limit - null mean); it is found by root finding. The spike is then applied at
#      m * lambda_1 for m = 0, 0.5, 0.75, 1, 1.25. m = 0 is no spike (type I error); m = 1 places the
#      expected concordance at the detection limit. The shift is close to proportional to lambda in this
#      range; the table reports the concordance actually reached at every strength.
#   5. 500 replicates per pair. Pairs that share a permuted cohort share its shuffles, as in step 57.
#
# What is expected if the limits are right: detection rate 5% at m = 0 and 80% at m = 1; under the normal
# approximation 34.4%, 58.7% and 92.8% at m = 0.5, 0.75 and 1.25.
# All settings above were fixed before the first run.
#
# The fixed-cohort effect vectors are the stored results of the primary analysis. The script first checks
# that they reproduce the 45 observed concordances of step 46 and that the stored nulls reproduce the
# null mean and standard deviation of step 46, and stops otherwise.
#
# Interrupted runs: the replicates of each permuted cohort are saved when the cohort is finished
# (replicates_<cohort>.rds). A later run reuses a saved cohort only if every setting and every input value
# it depends on is identical; the log names each reused cohort. Results are the same with or without reuse.
#
# This step changes no existing result. Output: output/58_spikein/
#   spikein_by_pair_and_strength.csv   45 pairs x 5 strengths: lambda, target and achieved concordance, detection rate
#   spikein_by_pair.csv                45 pairs: type I error, power at the limit, empirical detection limit
#   spikein_pooled.csv                 detection rate by strength, all pairs and by kind of pair
#   spikein_key_numbers.csv            the numbers quoted in the manuscript
#   replicates_<cohort>.rds            concordance of every replicate
#   figure fig55_spikein_detection_limits (PNG 600 dpi and PDF) in output/figures/
#
# Environment: Windows + RStudio. Several hours; the log prints an estimate after the first cohort. Can run unattended
# Location: <project root>/scripts/58_spikein_detection_limits.R
# ==============================================================

PROJ_ROOT <- "C:/blood_methylation_project"
DATA_ROOT <- "D:/blood_methylation_data"
SCRIPT_NAME <- "58_spikein_detection_limits"

SET_DIR  <- file.path(DATA_ROOT, "analysis_sets")
RES_DIR  <- file.path(DATA_ROOT, "ewas_final")
REF_FILE <- file.path(PROJ_ROOT, "output", "46_limits", "all_pairs_with_limits.csv")
N39_FILE <- file.path(PROJ_ROOT, "output", "39_concordance", "permutation_nulls.csv")
N45_FILE <- file.path(PROJ_ROOT, "output", "45_stable", "positive_control_nulls.csv")
OUT_DIR  <- file.path(PROJ_ROOT, "output", "58_spikein")
if (!dir.exists(OUT_DIR)) dir.create(OUT_DIR, recursive = TRUE)
if (!dir.exists(OUT_DIR)) stop("Failed to create directory: ", OUT_DIR)

source(file.path(PROJ_ROOT, "scripts", "00_logging.R"))
log_start(SCRIPT_NAME, proj_root = PROJ_ROOT)
source(file.path(PROJ_ROOT, "scripts", "00_plotting.R"))

N_REP        <- 500L                       # replicates per pair
N_REF        <- 10L                        # reference null vectors used to calibrate lambda
GRID         <- c(0, 0.5, 0.75, 1, 1.25)   # strength of the spike; 1 places the concordance at the detection limit
ALPHA        <- 0.05
POWER_TARGET <- 0.80
BETA_CLIP    <- 0.001
SEED         <- 20261215L
CHECKPOINT_VERSION <- 1L
Z95 <- stats::qnorm(1 - ALPHA); ZPW <- stats::qnorm(POWER_TARGET)
if (GRID[1] != 0 || !(1 %in% GRID) || base::is.unsorted(GRID, strictly = TRUE))
  stop("GRID must be strictly increasing, start at 0 and contain 1")

# --------------------------------------------------------------
# Functions
# --------------------------------------------------------------
read_rds <- function(f) {
  if (!file.exists(f)) stop("File not found: ", f)
  base::readRDS(f)
}
load_M <- function(g, D) {
  obj <- read_rds(file.path(SET_DIR, base::paste0(g, "_analysis_filtered.rds")))
  mp <- base::setdiff(D$probes, base::rownames(obj$beta))
  ms <- base::setdiff(D$gsm, base::colnames(obj$beta))
  if (length(mp) || length(ms))
    stop(g, ": the analysis set lacks ", length(mp), " probes and ", length(ms),
         " samples of the design; the analysis set and the design do not belong together")
  b <- obj$beta[D$probes, D$gsm, drop = FALSE]
  rm(obj); invisible(gc())
  b[!base::is.finite(b)] <- NA
  b[b < BETA_CLIP] <- BETA_CLIP; b[b > 1 - BETA_CLIP] <- 1 - BETA_CLIP
  M <- base::log2(b / (1 - b)); rm(b); invisible(gc())
  if (base::anyNA(M)) stop(g, ": the M matrix contains missing values; the design was built on complete probes, so this must not happen")
  M
}
null_qr <- function(des) {
  jg <- base::which(base::colnames(des) == "groupcase")
  if (length(jg) != 1L) stop("The design matrix must contain exactly one column 'groupcase'; found ", length(jg))
  q0 <- base::qr(des[, -jg, drop = FALSE])
  if (q0$rank < base::ncol(des) - 1L) stop("The covariate part of the design matrix is rank deficient")
  q0
}
coef_group <- function(M, q0, gvec) {
  gres <- base::qr.resid(q0, gvec)
  base::as.numeric(M %*% gres) / base::sum(gres^2)
}
# Ranks with average ranks for ties, as base::rank; the fast path is taken when there are no ties
rank_fast <- function(x) {
  o <- base::order(x, method = "radix")
  if (base::is.unsorted(x[o], strictly = TRUE)) return(base::rank(x))   # a tie (or a missing value) is present
  r <- numeric(length(x)); r[o] <- base::seq_along(x)
  r
}
# raz: ranks of the fixed vector, centred and scaled to unit sum of squares. Returns the Spearman correlation
rho_fast <- function(raz, y) {
  r <- rank_fast(y)
  base::sum(raz * r) / base::sqrt(base::sum((r - base::mean(r))^2))
}
# One-sided permutation P of step 39: (1 + number of null values >= rho) / (number of null values + 1)
perm_p <- function(rho, null_sorted) {
  n <- length(null_sorted)
  (1 + n - base::findInterval(rho, null_sorted, left.open = TRUE)) / (n + 1)
}
# lambda that shifts the concordance, averaged over the reference null vectors (columns of X0), by 'shift'
calibrate_lambda <- function(raz, ea, X0, shift, label) {
  nr <- base::ncol(X0)
  r0 <- base::mean(base::vapply(base::seq_len(nr), function(r) rho_fast(raz, X0[, r]), 0))
  f <- function(l) base::mean(base::vapply(base::seq_len(nr), function(r) rho_fast(raz, X0[, r] + l * ea), 0)) - r0 - shift
  up <- 2 * (shift / base::sqrt(1 - shift^2)) * stats::mad(X0[, 1L]) / stats::mad(ea)
  if (!base::is.finite(up) || up <= 0) stop(label, ": no starting value for lambda (shift ", shift, ")")
  n_double <- 0L
  while (f(up) < 0) {
    up <- 2 * up; n_double <- n_double + 1L
    if (n_double > 30L) stop(label, ": the target shift ", shift, " is not reached for any lambda")
  }
  stats::uniroot(f, c(0, up), tol = up * 1e-4)$root
}
# Concordance at which the detection rate crosses 'target', by linear interpolation between grid points
empirical_limit <- function(x, y, target) {
  j <- base::which(y[-length(y)] < target & y[-1L] >= target)
  if (!length(j)) return(NA_real_)
  j <- j[1L]
  x[j] + (target - y[j]) * (x[j + 1L] - x[j]) / (y[j + 1L] - y[j])
}
mins_since <- function(t0) sprintf("%.1f", base::as.numeric(difftime(Sys.time(), t0, units = "mins")))
pct <- function(x) sprintf("%.1f%%", 100 * x)

# --------------------------------------------------------------
say("=== 1. Inputs ===")
for (f in c(REF_FILE, N39_FILE, N45_FILE)) if (!file.exists(f)) stop("File not found: ", f)
REF <- read.csv(REF_FILE, stringsAsFactors = FALSE)
need <- c("id", "kind", "dpair", "fixed", "permuted", "n_probe", "rho", "null_mean", "null_sd", "rho_crit", "rho_power")
if (!base::all(need %in% base::names(REF)))
  stop("The table of step 46 lacks columns: ", base::paste(base::setdiff(need, base::names(REF)), collapse = ", "))
if (base::nrow(REF) != 45L || base::sum(REF$kind == "cross") != 40L || base::sum(REF$kind == "within") != 5L)
  stop("The table of step 46 should have 40 cross-disease and 5 within-disease pairs; found ",
       base::sum(REF$kind == "cross"), " and ", base::sum(REF$kind == "within"))
REF$key <- base::paste0(REF$fixed, "_", REF$permuted)
if (base::anyDuplicated(REF$key)) stop("The table of step 46 lists a pair of cohorts twice")
d_crit <- base::max(base::abs(REF$rho_crit - (REF$null_mean + Z95 * REF$null_sd)))
d_pow  <- base::max(base::abs(REF$rho_power - (REF$null_mean + (Z95 + ZPW) * REF$null_sd)))
if (d_crit > 1e-10 || d_pow > 1e-10)
  stop("Critical values or detection limits of step 46 are not null mean + z * null SD (largest deviations ",
       d_crit, " and ", d_pow, "); this script validates limits defined in that way")
say("Table of step 46: 45 pairs; critical values and detection limits equal null mean + ", sprintf("%.3f", Z95), " and + ",
    sprintf("%.3f", Z95 + ZPW), " null SD")

# Stored permutation nulls of the primary analysis
N39 <- read.csv(N39_FILE, stringsAsFactors = FALSE)
N45 <- read.csv(N45_FILE, stringsAsFactors = FALSE)
if (!base::all(c("kind", "pairkey", "rho") %in% base::names(N39))) stop("The null file of step 39 lacks the columns kind, pairkey, rho")
if (!base::all(c("disease", "rho") %in% base::names(N45))) stop("The null file of step 45 lacks the columns disease, rho")
NULLS <- list()
for (k in base::seq_len(base::nrow(REF))) {
  nl <- if (REF$kind[k] == "within") N45$rho[N45$disease == base::sub("^PC-", "", REF$id[k])] else
    N39$rho[N39$kind == "cross" & N39$pairkey == REF$key[k]]
  if (length(nl) < 1000L) stop(REF$id[k], " (", REF$key[k], "): ", length(nl), " stored null values; at least 1000 expected")
  if (base::abs(base::mean(nl) - REF$null_mean[k]) > 1e-9 || base::abs(stats::sd(nl) - REF$null_sd[k]) > 1e-9)
    stop(REF$id[k], " (", REF$key[k], "): the stored null does not reproduce the null mean and SD of step 46; ",
         "the null files and the table do not belong together")
  NULLS[[REF$key[k]]] <- base::sort(nl)
}
rm(N39, N45)
n_null <- base::vapply(NULLS, length, 1L)
say("Stored nulls reproduce the null mean and SD of all 45 pairs; null values per pair: ",
    base::paste(base::names(base::table(n_null)), "x", base::table(n_null), collapse = ", "))

# Designs and stored effect vectors of the ten cohorts
COH <- base::unique(c(REF$fixed, REF$permuted))
if (length(COH) != 10L) stop("Expected ten cohorts in the table of step 46; found ", length(COH))
DZ <- list(); EW <- list(); nsmp <- integer(0)
for (g in COH) {
  DZ[[g]] <- read_rds(file.path(RES_DIR, base::paste0(g, "_design.rds")))
  if (base::nrow(DZ[[g]]$design) != length(DZ[[g]]$gsm) || length(DZ[[g]]$group) != length(DZ[[g]]$gsm))
    stop(g, ": design, sample list and group vector differ in length")
  nsmp[g] <- length(DZ[[g]]$gsm)
  E <- read_rds(file.path(RES_DIR, base::paste0(g, "_ewas_final.rds")))
  e <- E$effect[base::match(DZ[[g]]$probes, E$probe)]; rm(E)
  if (base::anyNA(e)) stop(g, ": probes of the design are missing from the stored results")
  EW[[g]] <- stats::setNames(e, DZ[[g]]$probes)
}
obs <- numeric(base::nrow(REF))
for (k in base::seq_len(base::nrow(REF))) {
  ea <- EW[[REF$fixed[k]]]; eb <- EW[[REF$permuted[k]]]
  cm <- base::intersect(base::names(ea), base::names(eb))
  if (length(cm) != REF$n_probe[k])
    stop(REF$id[k], " (", REF$key[k], "): ", length(cm), " common probes, primary analysis ", REF$n_probe[k], "; the probe sets have changed, stopping")
  obs[k] <- stats::cor(ea[cm], eb[cm], method = "spearman")
}
d_obs <- base::max(base::abs(obs - REF$rho))
say("Stored effect vectors against the 45 observed concordances of step 46: largest absolute difference ", sprintf("%.2e", d_obs))
if (d_obs > 1e-6) stop("The stored effect vectors do not reproduce the observed concordances of step 46; results and table do not belong together")

PERM <- base::unique(REF$permuted)
PERM <- PERM[base::order(-nsmp[PERM])]
pos <- stats::setNames(base::seq_along(PERM), PERM)
say("Permuted cohorts, in order of processing: ", base::paste(sprintf("%s=%d", PERM, nsmp[PERM]), collapse = ", "))
say("Replicates per pair ", N_REP, "; strengths (multiples of the spike that places the concordance at the detection limit) ", base::paste(GRID, collapse = ", "),
    "; detection: permutation P < ", ALPHA, " against the stored null")
theory <- stats::pnorm(GRID * (Z95 + ZPW) - Z95)
say("Detection rates expected under the normal approximation: ", base::paste(pct(theory), collapse = ", "))

# --------------------------------------------------------------
say("")
say("=== 2. Spike-in replicates, cohort by cohort ===")
RHO <- list(); LAM <- list()
t_all <- Sys.time(); n_reused <- 0L
for (g in PERM) {
  D <- DZ[[g]]
  PG <- REF[REF$permuted == g, , drop = FALSE]
  say("==== ", g, " (", nsmp[[g]], " samples), permuted cohort of ", base::nrow(PG), " pairs ====")
  sig <- list(version = CHECKPOINT_VERSION, n_rep = N_REP, n_ref = N_REF, grid = GRID, seed = SEED + pos[[g]], cohort = g,
              pairs = PG[, c("key", "n_probe", "null_mean", "null_sd", "rho_power"), drop = FALSE],
              effects = base::vapply(c(g, PG$fixed), function(x) base::sum(EW[[x]]), 0))
  base::rownames(sig$pairs) <- NULL
  ck_file <- file.path(OUT_DIR, base::paste0("replicates_", g, ".rds"))
  if (file.exists(ck_file)) {
    ck <- base::readRDS(ck_file)
    if (base::identical(ck$sig, sig)) {
      for (k in base::seq_len(base::nrow(PG))) { RHO[[PG$key[k]]] <- ck$rho[, k, ]; LAM[[PG$key[k]]] <- ck$lambda[k, ] }
      n_reused <- n_reused + 1L
      say("  Saved replicates of this cohort were written on ", ck$written, " with identical settings and inputs; reused, nothing recomputed")
      say(""); rm(ck); next
    }
    say("  Saved replicates of this cohort exist but were made with other settings or inputs; they are recomputed")
    rm(ck)
    if (!file.remove(ck_file)) stop("Cannot remove the outdated file ", ck_file)
  }

  t0 <- Sys.time()
  M <- load_M(g, D)
  say("  M matrix ", base::nrow(M), " x ", base::ncol(M), ", loaded in ", mins_since(t0), " min")
  gnum <- base::as.numeric(D$group == "case")
  q0 <- null_qr(D$design)
  e0 <- coef_group(M, q0, gnum)
  r_chk <- stats::cor(e0, EW[[g]])
  say("  Recomputed coefficients against the stored limma results: r = ", sprintf("%.8f", r_chk),
      ", largest absolute difference ", sprintf("%.2e", base::max(base::abs(e0 - EW[[g]]))))
  if (!base::is.finite(r_chk) || r_chk < 0.999)
    stop(g, ": recomputed coefficients do not reproduce the stored results (r = ", r_chk, "); the design or the analysis set has changed, stopping")

  np <- base::nrow(PG)
  prep <- list()
  for (k in base::seq_len(np)) {
    ef <- EW[[PG$fixed[k]]]
    cm <- base::intersect(base::names(ef), D$probes)
    if (length(cm) != PG$n_probe[k]) stop(PG$id[k], " (", PG$key[k], "): number of common probes changed")
    ea <- base::unname(ef[cm])
    ra <- base::rank(ea); raz <- ra - base::mean(ra); raz <- raz / base::sqrt(base::sum(raz^2))
    prep[[k]] <- list(ib = base::match(cm, D$probes), ea = ea, raz = raz)
    r_obs <- rho_fast(raz, e0[prep[[k]]$ib])
    if (base::abs(r_obs - PG$rho[k]) > 1e-6)
      stop(PG$id[k], " (", PG$key[k], "): the observed concordance recomputed here is ", r_obs, ", step 46 has ", PG$rho[k])
  }
  rm(e0)

  set.seed(SEED + pos[[g]])
  # Reference null vectors and calibration of lambda
  t0 <- Sys.time()
  x_ref <- base::matrix(NA_real_, base::nrow(M), N_REF)
  for (r in base::seq_len(N_REF)) x_ref[, r] <- coef_group(M, q0, base::sample(gnum))
  lam <- base::matrix(0, np, length(GRID))
  for (k in base::seq_len(np)) {
    l1 <- calibrate_lambda(prep[[k]]$raz, prep[[k]]$ea, x_ref[prep[[k]]$ib, , drop = FALSE],
                           PG$rho_power[k] - PG$null_mean[k], PG$key[k])
    lam[k, ] <- GRID * l1
  }
  rm(x_ref)
  say("  lambda calibrated for ", np, " pairs on ", N_REF, " reference null vectors in ", mins_since(t0), " min")

  rho <- base::array(NA_real_, c(N_REP, np, length(GRID)))
  t0 <- Sys.time()
  for (i in base::seq_len(N_REP)) {
    cf <- coef_group(M, q0, base::sample(gnum))
    for (k in base::seq_len(np)) {
      x <- cf[prep[[k]]$ib]
      for (j in base::seq_along(GRID))
        rho[i, k, j] <- rho_fast(prep[[k]]$raz, if (lam[k, j] == 0) x else x + lam[k, j] * prep[[k]]$ea)
    }
    if (i == 5L) say("    first 5 replicates took ", mins_since(t0), " min; estimate for this cohort ",
                     sprintf("%.0f", base::as.numeric(difftime(Sys.time(), t0, units = "mins")) * N_REP / 5), " min")
    if (i %% 100L == 0L) say("    replicate ", i, " / ", N_REP, ", elapsed ", mins_since(t0), " min")
  }
  if (base::anyNA(rho)) stop("Missing values among the replicates")
  tmp <- base::paste0(ck_file, ".tmp")
  base::saveRDS(list(sig = sig, rho = rho, lambda = lam, written = format(Sys.time(), "%Y-%m-%d %H:%M:%S")), tmp)
  if (!file.rename(tmp, ck_file)) stop("Cannot write ", ck_file)
  for (k in base::seq_len(np)) { RHO[[PG$key[k]]] <- rho[, k, ]; LAM[[PG$key[k]]] <- lam[k, ] }
  rm(M, rho, prep, cf, x); invisible(gc())
  say("  Replicates saved to ", base::basename(ck_file), ". Elapsed in total: ", mins_since(t_all), " min")
  say("")
}
if (!base::all(REF$key %in% base::names(RHO))) stop("Replicates are missing for ", base::sum(!(REF$key %in% base::names(RHO))), " pairs")
say("Cohorts computed in this run: ", length(PERM) - n_reused, "; reused from saved replicates: ", n_reused)

# --------------------------------------------------------------
say("")
say("=== 3. Detection rates ===")
grid_rows <- list(); pair_rows <- list()
for (k in base::seq_len(base::nrow(REF))) {
  key <- REF$key[k]; r <- RHO[[key]]; nl <- NULLS[[key]]
  det <- base::matrix(perm_p(base::as.vector(r), nl) < ALPHA, base::nrow(r), base::ncol(r))
  rate <- base::colMeans(det); mn <- base::colMeans(r); sdv <- base::apply(r, 2, stats::sd)
  target <- REF$null_mean[k] + GRID * (REF$rho_power[k] - REF$null_mean[k])
  grid_rows[[k]] <- data.frame(
    id = REF$id[k], kind = REF$kind[k], dpair = REF$dpair[k], fixed = REF$fixed[k], permuted = REF$permuted[k],
    strength = GRID, lambda = LAM[[key]], rho_target = target, rho_mean = mn, rho_sd = sdv,
    shift_in_null_sd = (mn - REF$null_mean[k]) / REF$null_sd[k],
    n_rep = base::nrow(r), detection_rate = rate, expected_rate = theory, stringsAsFactors = FALSE)
  j1 <- base::which(GRID == 1)
  el <- empirical_limit(mn, rate, POWER_TARGET)
  pair_rows[[k]] <- data.frame(
    id = REF$id[k], kind = REF$kind[k], dpair = REF$dpair[k], fixed = REF$fixed[k], permuted = REF$permuted[k],
    n_probe = REF$n_probe[k], n_null = length(nl), n_rep = base::nrow(r),
    null_mean = REF$null_mean[k], null_sd = REF$null_sd[k], rho_crit = REF$rho_crit[k], rho_limit = REF$rho_power[k],
    null_sd_replicates = sdv[1], null_sd_ratio = sdv[1] / REF$null_sd[k],
    type1_error = rate[1], rho_mean_at_limit = mn[j1], power_at_limit = rate[j1],
    rho_limit_empirical = el, limit_ratio = el / REF$rho_power[k], stringsAsFactors = FALSE)
}
GR <- base::do.call(rbind, grid_rows); PR <- base::do.call(rbind, pair_rows)
write.csv(GR, file.path(OUT_DIR, "spikein_by_pair_and_strength.csv"), row.names = FALSE)
write.csv(PR, file.path(OUT_DIR, "spikein_by_pair.csv"), row.names = FALSE)

pool <- list()
for (kd in c("all", "cross", "within")) {
  s <- if (kd == "all") GR else GR[GR$kind == kd, , drop = FALSE]
  for (m in GRID) {
    v <- s$detection_rate[s$strength == m]
    pool[[length(pool) + 1]] <- data.frame(
      pairs = kd, n_pairs = length(v), strength = m, expected_rate = theory[GRID == m],
      detection_rate = base::mean(v), rate_min = base::min(v), rate_q25 = stats::quantile(v, 0.25, names = FALSE),
      rate_median = stats::median(v), rate_q75 = stats::quantile(v, 0.75, names = FALSE), rate_max = base::max(v),
      mean_shift_in_null_sd = base::mean(s$shift_in_null_sd[s$strength == m]), stringsAsFactors = FALSE)
  }
}
PO <- base::do.call(rbind, pool)
write.csv(PO, file.path(OUT_DIR, "spikein_pooled.csv"), row.names = FALSE)

say("  Detection rate by strength, pooled over pairs (", N_REP, " replicates per pair):")
say(sprintf("    %-8s %-9s %-10s %-10s %s", "pairs", "strength", "expected", "observed", "range across pairs"))
for (i in base::seq_len(base::nrow(PO)))
  say(sprintf("    %-8s %-9s %-10s %-10s %s to %s", base::paste0(PO$pairs[i], " ", PO$n_pairs[i]), format(PO$strength[i]),
              pct(PO$expected_rate[i]), pct(PO$detection_rate[i]), pct(PO$rate_min[i]), pct(PO$rate_max[i])))
A0 <- PO[PO$pairs == "all" & PO$strength == 0, ]; A1 <- PO[PO$pairs == "all" & PO$strength == 1, ]
C1 <- PO[PO$pairs == "cross" & PO$strength == 1, ]
tgt_dev <- (PR$rho_mean_at_limit - PR$rho_limit) / PR$null_sd
n_na <- base::sum(base::is.na(PR$rho_limit_empirical))
say("")
say("  Type I error (no spike): ", pct(A0$detection_rate), " pooled, ", pct(A0$rate_min), " to ", pct(A0$rate_max), " across the 45 pairs; nominal ", pct(ALPHA))
say("  Power at the detection limit: ", pct(A1$detection_rate), " pooled, ", pct(A1$rate_min), " to ", pct(A1$rate_max),
    " across the 45 pairs (interquartile range ", pct(A1$rate_q25), " to ", pct(A1$rate_q75), "); nominal ", pct(POWER_TARGET))
say("  Power at the detection limit, 40 cross-disease pairs: ", pct(C1$detection_rate), " pooled, ", pct(C1$rate_min), " to ", pct(C1$rate_max))
say(sprintf("  Mean concordance of the replicates at strength 1 minus the detection limit, in null SD: median %+.3f, range %+.3f to %+.3f",
            stats::median(tgt_dev), base::min(tgt_dev), base::max(tgt_dev)))
say(sprintf("  Null SD of the replicates relative to the stored null SD: %.3f to %.3f (median %.3f)",
            base::min(PR$null_sd_ratio), base::max(PR$null_sd_ratio), stats::median(PR$null_sd_ratio)))
if (n_na) say("  [NOTE] In ", n_na, " pair(s) the detection rate did not cross ", pct(POWER_TARGET),
              " within the strengths examined; their empirical limit lies outside the grid and is left empty")
if (n_na < base::nrow(PR))
  say(sprintf("  Empirical detection limit (concordance at which %s of the replicates were detected) relative to the limit of step 46: median %.3f, range %.3f to %.3f (%d pairs)",
              pct(POWER_TARGET), stats::median(PR$limit_ratio, na.rm = TRUE), base::min(PR$limit_ratio, na.rm = TRUE),
              base::max(PR$limit_ratio, na.rm = TRUE), base::sum(!base::is.na(PR$limit_ratio))))
XR <- PR[PR$kind == "cross", ]
if (!base::anyNA(XR$rho_limit_empirical))
  say(sprintf("  Cross-disease detection limits: step 46 %.4f to %.4f (median %.4f); empirical %.4f to %.4f (median %.4f)",
              base::min(XR$rho_limit), base::max(XR$rho_limit), stats::median(XR$rho_limit),
              base::min(XR$rho_limit_empirical), base::max(XR$rho_limit_empirical), stats::median(XR$rho_limit_empirical)))

key <- data.frame(
  item = c("n_pairs", "n_rep_per_pair", "n_strengths",
           "type1_pooled", "type1_min", "type1_max",
           "power_at_limit_pooled", "power_at_limit_min", "power_at_limit_q25", "power_at_limit_median", "power_at_limit_q75", "power_at_limit_max",
           "power_at_limit_cross_pooled", "power_at_limit_cross_min", "power_at_limit_cross_max",
           base::paste0("rate_pooled_strength_", GRID), base::paste0("rate_expected_strength_", GRID),
           "mean_minus_limit_in_null_sd_min", "mean_minus_limit_in_null_sd_median", "mean_minus_limit_in_null_sd_max", "null_sd_ratio_min", "null_sd_ratio_median", "null_sd_ratio_max",
           "n_pairs_without_empirical_limit", "limit_ratio_median", "limit_ratio_min", "limit_ratio_max",
           "cross_limit_min", "cross_limit_median", "cross_limit_max",
           "cross_limit_empirical_min", "cross_limit_empirical_median", "cross_limit_empirical_max"),
  value = c(base::nrow(PR), N_REP, length(GRID),
            A0$detection_rate, A0$rate_min, A0$rate_max,
            A1$detection_rate, A1$rate_min, A1$rate_q25, A1$rate_median, A1$rate_q75, A1$rate_max,
            C1$detection_rate, C1$rate_min, C1$rate_max,
            PO$detection_rate[PO$pairs == "all"], theory,
            base::min(tgt_dev), stats::median(tgt_dev), base::max(tgt_dev), base::min(PR$null_sd_ratio), stats::median(PR$null_sd_ratio), base::max(PR$null_sd_ratio),
            n_na, stats::median(PR$limit_ratio, na.rm = TRUE),
            if (n_na < base::nrow(PR)) base::min(PR$limit_ratio, na.rm = TRUE) else NA_real_,
            if (n_na < base::nrow(PR)) base::max(PR$limit_ratio, na.rm = TRUE) else NA_real_,
            base::min(XR$rho_limit), stats::median(XR$rho_limit), base::max(XR$rho_limit),
            base::min(XR$rho_limit_empirical), stats::median(XR$rho_limit_empirical), base::max(XR$rho_limit_empirical)),
  stringsAsFactors = FALSE)
write.csv(key, file.path(OUT_DIR, "spikein_key_numbers.csv"), row.names = FALSE)

# --------------------------------------------------------------
say("")
say("=== 4. Figure ===")
GR$pair <- base::paste0(GR$fixed, "_", GR$permuted)
curve <- data.frame(x = base::seq(-0.5, base::max(c(GR$shift_in_null_sd, 3.5)) + 0.2, length.out = 200))
curve$y <- stats::pnorm(curve$x - Z95)
PA <- PO[PO$pairs == "all", ]
pa <- ggplot() +
  geom_line(data = GR, aes(shift_in_null_sd, detection_rate, group = pair), colour = "grey70", linewidth = 0.25) +
  geom_point(data = GR, aes(shift_in_null_sd, detection_rate), colour = "grey55", size = 0.5) +
  geom_line(data = curve, aes(x, y), colour = "black", linewidth = 0.5) +
  geom_hline(yintercept = c(ALPHA, POWER_TARGET), colour = "grey50", linetype = "dashed", linewidth = 0.3) +
  geom_point(data = PA, aes(mean_shift_in_null_sd, detection_rate), colour = PAL[2], size = 2) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1), limits = c(0, 1), breaks = c(0.05, 0.25, 0.5, 0.8, 1)) +
  labs(x = "Shift of the concordance by the spike (null SD)", y = "Replicates detected (P < 0.05)") +
  theme_paper()
PRf <- PR[!base::is.na(PR$rho_limit_empirical), , drop = FALSE]
PRf$Comparison <- factor(base::ifelse(PRf$kind == "within", "Within disease", "Cross disease"), levels = c("Cross disease", "Within disease"))
lim <- c(0, base::max(c(PRf$rho_limit, PRf$rho_limit_empirical)) * 1.08)
pb <- ggplot(PRf, aes(rho_limit, rho_limit_empirical, colour = Comparison)) +
  geom_abline(slope = 1, intercept = 0, colour = "grey60", linewidth = 0.3) +
  geom_point(size = 1.8, alpha = 0.9) +
  scale_colour_manual(values = c("Cross disease" = PAL[1], "Within disease" = PAL[2]), name = NULL) +
  coord_equal(xlim = lim, ylim = lim) +
  labs(x = "Detection limit, normal approximation", y = "Detection limit, spike-in") +
  theme_paper()
p <- patchwork::wrap_plots(pa, pb, nrow = 1) + patchwork::plot_layout(guides = "collect") +
  patchwork::plot_annotation(tag_levels = "a") & theme(legend.position = "bottom")
save_fig(p, "fig55_spikein_detection_limits", width = 7.2, height = 3.7)

say("")
say("Tables written to ", OUT_DIR)
log_stop()
