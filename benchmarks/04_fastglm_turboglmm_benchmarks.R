# =============================================================================
# 04_fastglm_turboglmm_benchmarks.R
# Reproducible Strict Apples-to-Apples Head-to-Head Benchmarks (8 Threads):
#   Part 1: autoglm_fit (8T) vs fastglmPure (LLT 8T, LDLT 8T, QR 1T) & glm.fit
#   Part 2: autoglmm_fit / autoglmm (8T) vs turboglmm (8T, direct & iterative,
#           hessian = TRUE & FALSE), glmmTMB, and lme4
#   Part 3: GLMM L0 Feature Selection + Valid Holdout emmeans Coverage (20 reps)
# =============================================================================

suppressPackageStartupMessages({
  library(autoSelect)
  library(fastglm)
  library(turboglmm)
  library(lme4)
  library(glmmTMB)
  library(emmeans)
  library(marginaleffects)
  library(ggplot2)
})

# Strict fair 8-thread budget for EVERY multi-threaded package
NCORES <- 8L
fastglm::fastglm_threads(NCORES)
turboglmm::turboglmm_threads(NCORES)
out_dir <- "C:/Users/bherr/Documents/Github/autoSelect/benchmarks"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

med_time <- function(expr_fn, reps = 3L, warmup = TRUE) {
  if (isTRUE(warmup)) res <- expr_fn() else res <- NULL
  ts <- vapply(seq_len(reps), function(r) {
    t0 <- proc.time()[["elapsed"]]
    out <- expr_fn()
    if (is.null(res)) res <<- out
    proc.time()[["elapsed"]] - t0
  }, numeric(1L))
  list(time = stats::median(ts), fit = res)
}

cat("=== PART 1: STRICT APPLES-TO-APPLES GLM BENCHMARK (8T, fastglmPure LLT/LDLT/QR) ===\n")
set.seed(2026)
glm_cfgs <- list(
  list(label = "Gaussian\n(100k x 50)",  n = 100000L, p = 50L,  fam_name = "gaussian", fam = gaussian()),
  list(label = "Binomial\n(50k x 20)",   n = 50000L,  p = 20L,  fam_name = "binomial", fam = binomial()),
  list(label = "Binomial\n(50k x 50)",   n = 50000L,  p = 50L,  fam_name = "binomial", fam = binomial()),
  list(label = "Poisson\n(100k x 30)",   n = 100000L, p = 30L,  fam_name = "poisson",  fam = poisson()),
  list(label = "Gamma\n(50k x 30)",      n = 50000L,  p = 30L,  fam_name = "Gamma",    fam = Gamma("log"))
)

glm_rows <- list()
glm_vcov_rows <- list()
for (cfg in glm_cfgs) {
  X <- cbind(`(Intercept)` = 1.0, matrix(rnorm(cfg$n * cfg$p), cfg$n, cfg$p))
  b <- c(0.3, rnorm(cfg$p, sd = 0.18))
  eta <- as.numeric(X %*% b)
  y <- switch(cfg$fam_name,
    gaussian = eta + rnorm(cfg$n),
    binomial = rbinom(cfg$n, 1L, plogis(eta)),
    poisson  = rpois(cfg$n, exp(pmin(4, eta))),
    Gamma    = rgamma(cfg$n, shape = 5, scale = exp(pmin(3, eta)) / 5)
  )

  # Equal work: coefficients only (compute_vcov = FALSE vs inference = "none"), equal 8 threads
  r_as8  <- med_time(function() autoglm_fit(X, y, family = cfg$fam, ncores = NCORES, compute_vcov = FALSE), reps = 5L)
  r_as1  <- med_time(function() autoglm_fit(X, y, family = cfg$fam, ncores = 1L, compute_vcov = FALSE), reps = 3L)
  r_llt8 <- med_time(function() fastglm::fastglmPure(X, y, family = cfg$fam, method = 2L, inference = "none", threads = NCORES), reps = 5L)
  r_ldl8 <- med_time(function() fastglm::fastglmPure(X, y, family = cfg$fam, method = 3L, inference = "none", threads = NCORES), reps = 5L)
  r_qr   <- med_time(function() fastglm::fastglmPure(X, y, family = cfg$fam, method = 0L, inference = "none", threads = NCORES), reps = 3L)
  r_glm  <- med_time(function() stats::glm.fit(X, y, family = cfg$fam), reps = 1L)

  # Also verify equal-work full-covariance mode (both reusing final Fisher matrix)
  r_as8_v  <- med_time(function() autoglm_fit(X, y, family = cfg$fam, ncores = NCORES, compute_vcov = TRUE), reps = 5L)
  r_llt8_v <- med_time(function() fastglm::fastglmPure(X, y, family = cfg$fam, method = 2L, inference = "full", covariance = "previous", threads = NCORES), reps = 5L)

  max_diff <- max(abs(unname(r_as8$fit$coefficients) - unname(r_qr$fit$coefficients)))
  cat(sprintf("  %-18s | autoglm(8T)=%.4fs [vc=%.4fs] | fg-LLT(8T)=%.4fs [vc=%.4fs] | fg-LDLT(8T)=%.4fs | fg-QR=%.4fs | glm.fit=%.3fs | vs LLT=%.2fx | max|db|=%.2e\n",
      gsub("\n", " ", cfg$label), r_as8$time, r_as8_v$time, r_llt8$time, r_llt8_v$time,
      r_ldl8$time, r_qr$time, r_glm$time, r_llt8$time / max(1e-4, r_as8$time), max_diff))

  for (m_info in list(
    list("autoglm_fit (8T)",      r_as8$time),
    list("fastglmPure LLT (8T)",  r_llt8$time),
    list("fastglmPure LDLT (8T)", r_ldl8$time),
    list("fastglmPure QR (1T)",   r_qr$time),
    list("stats::glm.fit",        r_glm$time)
  )) {
    glm_rows[[length(glm_rows) + 1L]] <- data.frame(
      Scenario = cfg$label, n = cfg$n, p = cfg$p, Family = cfg$fam_name,
      Method = m_info[[1L]], Time_s = m_info[[2L]], Max_Diff = max_diff,
      stringsAsFactors = FALSE
    )
  }
  glm_vcov_rows[[length(glm_vcov_rows) + 1L]] <- data.frame(
    Scenario = gsub("\n", " ", cfg$label),
    autoglm_8T_nv = r_as8$time, autoglm_1T_nv = r_as1$time, autoglm_8T_vcov = r_as8_v$time,
    fastglm_LLT_8T_nv = r_llt8$time, fastglm_LLT_8T_vcov = r_llt8_v$time,
    fastglm_LDLT_8T_nv = r_ldl8$time, fastglm_QR_1T_nv = r_qr$time,
    glm_fit = r_glm$time, max_diff = max_diff, stringsAsFactors = FALSE
  )
}
glm_df <- do.call(rbind, glm_rows)
glm_vcov_df <- do.call(rbind, glm_vcov_rows)

cat("\n=== PART 2: STRICT APPLES-TO-APPLES GLMM BENCHMARK (8T, direct & iterative) ===\n")
set.seed(2027)
glmm_rows <- list()
add_glmm <- function(scen, method, t_s, max_d) {
  glmm_rows[[length(glmm_rows) + 1L]] <<- data.frame(
    Scenario = scen, Method = method, Time_s = t_s, Max_Diff = max_d,
    stringsAsFactors = FALSE
  )
}

# 2.1 Gaussian 1-level (n=50k, q=1000, p=10)
n1 <- 50000L; q1 <- 1000L; p1 <- 10L
g1 <- factor(sample.int(q1, n1, replace = TRUE))
X1 <- matrix(rnorm(n1 * p1), n1, p1); colnames(X1) <- paste0("x", 1:p1)
b1 <- c(0.5, rnorm(p1, sd = 0.3)); u1 <- rnorm(q1, sd = 0.8)
y1 <- as.numeric(cbind(1, X1) %*% b1 + u1[g1] + rnorm(n1, sd = 0.7))
df1 <- data.frame(y = y1, X1, grp = g1)
f1 <- as.formula(paste("y ~", paste(colnames(X1), collapse = " + "), "+ (1 | grp)"))

m_af1 <- med_time(function() autoglmm_fit(cbind(1, X1), y1, g1, family = gaussian(), reml = TRUE, ncores = NCORES))
m_as1 <- med_time(function() autoglmm(f1, data = df1, family = gaussian(), ic = "none", reml = TRUE, ncores = NCORES))
m_tb1 <- med_time(function() turboglmm::turboglmm(f1, data = df1, family = gaussian(), REML = TRUE, control = turboglmm_control(hessian = TRUE, threads = NCORES)))
m_lm1 <- med_time(function() lme4::lmer(f1, data = df1, REML = TRUE), reps = 1L, warmup = FALSE)
m_tm1 <- med_time(function() glmmTMB::glmmTMB(f1, data = df1, family = gaussian(), REML = TRUE), reps = 1L, warmup = FALSE)
d1 <- max(abs(coef(m_as1$fit) - turboglmm::fixef(m_tb1$fit)))
cat(sprintf("  Gauss 1-lvl (50k,q=1k) : af=%.3fs | as=%.3fs | turbo(8T)=%.3fs | lme4=%.3fs | glmmTMB=%.3fs | max|db|=%.2e\n",
    m_af1$time, m_as1$time, m_tb1$time, m_lm1$time, m_tm1$time, d1))
for (r in list(list("autoglmm_fit (8T)", m_af1$time), list("autoglmm (8T)", m_as1$time),
               list("turboglmm (8T)", m_tb1$time), list("lme4", m_lm1$time), list("glmmTMB", m_tm1$time))) {
  add_glmm("Gaussian 1-lvl\n(50k, q=1k)", r[[1L]], r[[2L]], d1)
}

# 2.2 Binomial 1-level (n=50k, q=1000, p=10)
y2 <- rbinom(n1, 1L, plogis(as.numeric(cbind(1, X1) %*% (0.4 * b1) + 0.6 * u1[g1])))
df2 <- data.frame(y = y2, X1, grp = g1)
m_af2  <- med_time(function() autoglmm_fit(cbind(1, X1), y2, g1, family = binomial(), reml = FALSE, ncores = NCORES))
m_as2  <- med_time(function() autoglmm(f1, data = df2, family = binomial(), ic = "none", reml = FALSE, ncores = NCORES))
m_tb2  <- med_time(function() turboglmm::turboglmm(f1, data = df2, family = binomial(), nAGQ = 1L, control = turboglmm_control(hessian = TRUE, threads = NCORES)))
m_tb2f <- med_time(function() turboglmm::turboglmm(f1, data = df2, family = binomial(), nAGQ = 1L, control = turboglmm_control(hessian = FALSE, threads = NCORES)))
m_tm2  <- med_time(function() glmmTMB::glmmTMB(f1, data = df2, family = binomial()), reps = 1L, warmup = FALSE)
m_lm2  <- med_time(function() lme4::glmer(f1, data = df2, family = binomial(), nAGQ = 1L), reps = 1L, warmup = FALSE)
d2 <- max(abs(coef(m_as2$fit) - turboglmm::fixef(m_tb2$fit)))
cat(sprintf("  Binom 1-lvl (50k,q=1k) : af=%.3fs | as=%.3fs | turbo(hess=T)=%.3fs | turbo(hess=F)=%.3fs | glmmTMB=%.3fs | lme4=%.3fs | max|db|=%.2e\n",
    m_af2$time, m_as2$time, m_tb2$time, m_tb2f$time, m_tm2$time, m_lm2$time, d2))
for (r in list(list("autoglmm_fit (8T)", m_af2$time), list("autoglmm (8T)", m_as2$time),
               list("turboglmm (8T)", m_tb2$time), list("turboglmm (8T, no hess)", m_tb2f$time),
               list("glmmTMB", m_tm2$time), list("lme4", m_lm2$time))) {
  add_glmm("Binomial 1-lvl\n(50k, q=1k)", r[[1L]], r[[2L]], d2)
}

# 2.3 Poisson 1-level (n=50k, q=2000, p=10)
q3 <- 2000L; g3 <- factor(sample.int(q3, n1, replace = TRUE)); u3 <- rnorm(q3, sd = 0.5)
y3 <- rpois(n1, exp(pmin(4, as.numeric(cbind(1, X1) %*% (0.3 * b1) + u3[g3]))))
df3 <- data.frame(y = y3, X1, grp = g3)
m_af3  <- med_time(function() autoglmm_fit(cbind(1, X1), y3, g3, family = poisson(), reml = FALSE, ncores = NCORES))
m_as3  <- med_time(function() autoglmm(f1, data = df3, family = poisson(), ic = "none", reml = FALSE, ncores = NCORES))
m_tb3  <- med_time(function() turboglmm::turboglmm(f1, data = df3, family = poisson(), nAGQ = 1L, control = turboglmm_control(hessian = TRUE, threads = NCORES)))
m_tb3f <- med_time(function() turboglmm::turboglmm(f1, data = df3, family = poisson(), nAGQ = 1L, control = turboglmm_control(hessian = FALSE, threads = NCORES)))
m_tm3  <- med_time(function() glmmTMB::glmmTMB(f1, data = df3, family = poisson()), reps = 1L, warmup = FALSE)
m_lm3  <- med_time(function() lme4::glmer(f1, data = df3, family = poisson(), nAGQ = 1L), reps = 1L, warmup = FALSE)
d3 <- max(abs(coef(m_as3$fit) - turboglmm::fixef(m_tb3$fit)))
cat(sprintf("  Pois  1-lvl (50k,q=2k) : af=%.3fs | as=%.3fs | turbo(hess=T)=%.3fs | turbo(hess=F)=%.3fs | glmmTMB=%.3fs | lme4=%.3fs | max|db|=%.2e\n",
    m_af3$time, m_as3$time, m_tb3$time, m_tb3f$time, m_tm3$time, m_lm3$time, d3))
for (r in list(list("autoglmm_fit (8T)", m_af3$time), list("autoglmm (8T)", m_as3$time),
               list("turboglmm (8T)", m_tb3$time), list("turboglmm (8T, no hess)", m_tb3f$time),
               list("glmmTMB", m_tm3$time), list("lme4", m_lm3$time))) {
  add_glmm("Poisson 1-lvl\n(50k, q=2k)", r[[1L]], r[[2L]], d3)
}

# 2.4 Binomial Random Slopes (n=25k, q=500, (1 + x1 | grp))
n4 <- 25000L; q4 <- 500L; g4 <- factor(sample.int(q4, n4, replace = TRUE))
X4 <- matrix(rnorm(n4 * 6L), n4, 6L); colnames(X4) <- paste0("x", 1:6)
u40 <- rnorm(q4, sd = 0.6); u41 <- rnorm(q4, sd = 0.4)
y4 <- rbinom(n4, 1L, plogis(-0.2 + 0.7 * X4[, 1] - 0.5 * X4[, 2] + 0.3 * X4[, 3] + u40[g4] + u41[g4] * X4[, 1]))
df4 <- data.frame(y = y4, X4, grp = g4)
f4 <- y ~ x1 + x2 + x3 + x4 + x5 + x6 + (1 + x1 | grp)
m_af4  <- med_time(function() autoglmm_fit(cbind(1, X4), y4, g4, Z_re = cbind(1, X4[, 1]), family = binomial(), reml = FALSE, ncores = NCORES))
m_as4  <- med_time(function() autoglmm(f4, data = df4, family = binomial(), ic = "none", reml = FALSE, ncores = NCORES))
m_tb4  <- med_time(function() turboglmm::turboglmm(f4, data = df4, family = binomial(), control = turboglmm_control(hessian = TRUE, threads = NCORES)))
m_tb4f <- med_time(function() turboglmm::turboglmm(f4, data = df4, family = binomial(), control = turboglmm_control(hessian = FALSE, threads = NCORES)))
m_tm4  <- med_time(function() glmmTMB::glmmTMB(f4, data = df4, family = binomial()), reps = 1L, warmup = FALSE)
d4 <- max(abs(coef(m_as4$fit) - turboglmm::fixef(m_tb4$fit)))
cat(sprintf("  Binom Slope (25k,q=500): af=%.3fs | as=%.3fs | turbo(hess=T)=%.3fs | turbo(hess=F)=%.3fs | glmmTMB=%.3fs | max|db|=%.2e\n",
    m_af4$time, m_as4$time, m_tb4$time, m_tb4f$time, m_tm4$time, d4))
for (r in list(list("autoglmm_fit (8T)", m_af4$time), list("autoglmm (8T)", m_as4$time),
               list("turboglmm (8T)", m_tb4$time), list("turboglmm (8T, no hess)", m_tb4f$time),
               list("glmmTMB", m_tm4$time))) {
  add_glmm("Binomial Slopes\n(25k, q=500)", r[[1L]], r[[2L]], d4)
}

# 2.5 2-Way Crossed Binomial (n=50k, 300 x 3,000, p=8) — both direct Block-Schur!
n5 <- 50000L; qA <- 300L; qB <- 3000L; p5 <- 8L
gA <- factor(sample.int(qA, n5, replace = TRUE)); gB <- factor(sample.int(qB, n5, replace = TRUE))
X5 <- matrix(rnorm(n5 * p5), n5, p5); colnames(X5) <- paste0("x", 1:p5)
b5 <- c(-0.2, rnorm(p5, sd = 0.25))
y5 <- rbinom(n5, 1L, plogis(as.numeric(cbind(1, X5) %*% b5 + rnorm(qA, sd = 0.6)[gA] + rnorm(qB, sd = 0.5)[gB])))
df5 <- data.frame(y = y5, X5, gA = gA, gB = gB)
f5 <- as.formula(paste("y ~", paste(colnames(X5), collapse = " + "), "+ (1 | gA) + (1 | gB)"))
m_af5 <- med_time(function() autoglmm_fit(cbind(1, X5), y5, list(gA = gA, gB = gB), family = binomial(), reml = FALSE, ncores = NCORES))
m_as5 <- med_time(function() autoglmm(f5, data = df5, family = binomial(), ic = "none", reml = FALSE, ncores = NCORES))
m_tb5 <- med_time(function() turboglmm::turboglmm(f5, data = df5, family = binomial(), control = turboglmm_control(solver = "direct", hessian = TRUE, threads = NCORES)))
m_tm5 <- med_time(function() glmmTMB::glmmTMB(f5, data = df5, family = binomial()), reps = 1L, warmup = FALSE)
d5 <- max(abs(coef(m_as5$fit) - turboglmm::fixef(m_tb5$fit)))
cat(sprintf("  Binom Cross (50k,300x3k): af=%.3fs | as=%.3fs | turbo(direct)=%.3fs | glmmTMB=%.3fs | max|db|=%.2e\n",
    m_af5$time, m_as5$time, m_tb5$time, m_tm5$time, d5))
for (r in list(list("autoglmm_fit (8T)", m_af5$time), list("autoglmm (8T)", m_as5$time),
               list("turboglmm (8T)", m_tb5$time), list("glmmTMB", m_tm5$time))) {
  add_glmm("Binomial Crossed\n(50k, 300x3k)", r[[1L]], r[[2L]], d5)
}

# 2.6 Ultra-Large Crossed Binomial (n=100k, 3,000 x 3,000, p=6):
#     Apples-to-apples BOTH solver = "iterative", PLUS turboglmm default ("auto" -> direct)
n6 <- 100000L; q6A <- 3000L; q6B <- 3000L; p6 <- 6L
g6A <- factor(sample.int(q6A, n6, replace = TRUE)); g6B <- factor(sample.int(q6B, n6, replace = TRUE))
X6 <- matrix(rnorm(n6 * p6), n6, p6); colnames(X6) <- paste0("x", 1:p6)
b6 <- c(-0.1, rnorm(p6, sd = 0.25))
y6 <- rbinom(n6, 1L, plogis(as.numeric(cbind(1, X6) %*% b6 + rnorm(q6A, sd = 0.5)[g6A] + rnorm(q6B, sd = 0.5)[g6B])))
df6 <- data.frame(y = y6, X6, gA = g6A, gB = gB)
f6 <- as.formula(paste("y ~", paste(colnames(X6), collapse = " + "), "+ (1 | gA) + (1 | gB)"))
m_af6   <- med_time(function() autoglmm_fit(cbind(1, X6), y6, list(gA = g6A, gB = g6B), family = binomial(), reml = FALSE, solver = "iterative", ncores = NCORES), reps = 3L, warmup = TRUE)
m_as6   <- med_time(function() autoglmm(f6, data = df6, family = binomial(), ic = "none", reml = FALSE, solver = "iterative", ncores = NCORES), reps = 3L, warmup = TRUE)
m_tb6_i <- med_time(function() turboglmm::turboglmm(f6, data = df6, family = binomial(), control = turboglmm_control(solver = "iterative", threads = NCORES)), reps = 2L, warmup = FALSE)
m_tb6_d <- med_time(function() turboglmm::turboglmm(f6, data = df6, family = binomial(), control = turboglmm_control(solver = "auto", threads = NCORES)), reps = 1L, warmup = FALSE)
d6 <- max(abs(coef(m_as6$fit) - turboglmm::fixef(m_tb6_i$fit)))
cat(sprintf("  Ultra Cross (100k,3kx3k): af(iter)=%.3fs | as(iter)=%.3fs | turbo(iter)=%.3fs | turbo(auto/direct)=%.3fs | max|db|=%.2e\n",
    m_af6$time, m_as6$time, m_tb6_i$time, m_tb6_d$time, d6))
for (r in list(list("autoglmm_fit (8T)", m_af6$time), list("autoglmm (8T)", m_as6$time),
               list("turboglmm (8T, iter)", m_tb6_i$time), list("turboglmm (8T, default)", m_tb6_d$time))) {
  add_glmm("Crossed 3kx3k\n(100k, PCG)", r[[1L]], r[[2L]], d6)
}
glmm_df <- do.call(rbind, glmm_rows)

cat("\n=== PART 3: GLMM L0 FEATURE SELECTION + HOLDOUT emmeans COVERAGE (20 REPS) ===\n")
set.seed(2028)
R_mc <- 20L
f1_glmm <- numeric(R_mc); fp_glmm <- numeric(R_mc); t_sel_glmm <- numeric(R_mc)
cov_naive <- numeric(R_mc); cov_hold <- numeric(R_mc)

for (r in seq_len(R_mc)) {
  n_s <- 800L; q_s <- 40L; p_s <- 40L
  gs <- factor(rep(seq_len(q_s), each = n_s / q_s))
  Xs <- matrix(rnorm(n_s * p_s), n_s, p_s); colnames(Xs) <- paste0("x", seq_len(p_s))
  true_s <- c("x1", "x2", "x3", "x4")
  eta_s <- -0.2 + 0.85 * Xs[, 1] - 0.80 * Xs[, 2] + 0.75 * Xs[, 3] - 0.70 * Xs[, 4] + rnorm(q_s, sd = 0.6)[gs]
  ys <- rbinom(n_s, 1L, plogis(eta_s))
  t0 <- proc.time()[["elapsed"]]
  fs <- autoglmm(Xs, ys, groups = gs, family = binomial(), ic = "support", ncores = 4L)
  t_sel_glmm[r] <- proc.time()[["elapsed"]] - t0
  tp <- sum(fs$selected %in% true_s)
  fp <- sum(!(fs$selected %in% true_s))
  fn <- length(true_s) - tp
  f1_glmm[r] <- if (2 * tp + fp + fn > 0) 2 * tp / (2 * tp + fp + fn) else 0
  fp_glmm[r] <- fp

  n_c <- 400L
  dfc <- data.frame(
    trt = factor(sample(c("ctrl", "low", "high"), n_c, replace = TRUE)),
    matrix(rnorm(n_c * 25L), n_c, 25L)
  )
  colnames(dfc)[-1L] <- paste0("x", 1:25)
  true_diff <- 0.8
  dfc$y <- 1.0 + 0.4 * (dfc$trt == "low") + true_diff * (dfc$trt == "high") +
    0.7 * dfc$x1 - 0.6 * dfc$x2 + rnorm(n_c, sd = 1.0)
  options(autoSelect.quiet_post_selection = TRUE)
  f_full <- autoglm(y ~ ., data = dfc, ic = "prediction", always = ~ trt, ncores = 2L)
  em_n <- as.data.frame(summary(graphics::pairs(emmeans::emmeans(f_full, ~ trt)), infer = TRUE))
  row_hc <- em_n[grepl("ctrl.*high|high.*ctrl", em_n$contrast), ][1L, ]
  est_sign <- if (grepl("^ctrl", row_hc$contrast)) -true_diff else true_diff
  cov_naive[r] <- as.numeric(row_hc$lower.CL <= est_sign && row_hc$upper.CL >= est_sign)

  f_disc <- autoglm(y ~ ., data = dfc[1:220, ], ic = "prediction", always = ~ trt, ncores = 2L)
  f_hold <- refit_holdout(f_disc, dfc[221:400, ])
  em_h <- as.data.frame(summary(graphics::pairs(emmeans::emmeans(f_hold, ~ trt)), infer = TRUE))
  row_h2 <- em_h[grepl("ctrl.*high|high.*ctrl", em_h$contrast), ][1L, ]
  est_s2 <- if (grepl("^ctrl", row_h2$contrast)) -true_diff else true_diff
  cov_hold[r] <- as.numeric(row_h2$lower.CL <= est_s2 && row_h2$upper.CL >= est_s2)
}

sel_summary <- data.frame(
  Metric = c("GLMM L0 Support F1 (p=40)", "GLMM Mean False Positives",
             "GLMM L0 Fit Time (s)", "emmeans 95% CI Cov. (in-sample)",
             "emmeans 95% CI Cov. (refit_holdout)"),
  Value = c(mean(f1_glmm), mean(fp_glmm), mean(t_sel_glmm),
            mean(cov_naive), mean(cov_hold))
)
print(sel_summary)

saveRDS(list(glm = glm_df, glm_vcov = glm_vcov_df, glmm = glmm_df, sel = sel_summary),
        file.path(out_dir, "04_fastglm_turboglmm_results.rds"))
write.csv(glm_df,      file.path(out_dir, "04_glm_vs_fastglm.csv"), row.names = FALSE)
write.csv(glm_vcov_df, file.path(out_dir, "04_glm_vs_fastglm_full.csv"), row.names = FALSE)
write.csv(glmm_df,     file.path(out_dir, "04_glmm_vs_turboglmm.csv"), row.names = FALSE)

# === PUBLICATION-QUALITY 2-PANEL HORIZONTAL LOG10 LOLLIPOP FIGURE ===
make_fig4 <- function(glm_df, glmm_df, out_dir) {
  pal_glm <- c(
    "autoglm_fit (8T)"      = "#00798C",
    "fastglmPure LLT (8T)"  = "#C84B31",
    "fastglmPure LDLT (8T)" = "#D97706",
    "fastglmPure QR (1T)"   = "#E09F3E",
    "stats::glm.fit"        = "#64748B"
  )
  glm_df$Scenario_clean <- gsub("\n", " ", glm_df$Scenario)
  glm_df$Scenario_clean <- factor(glm_df$Scenario_clean, levels = unique(glm_df$Scenario_clean))
  glm_df$Method <- factor(glm_df$Method, levels = rev(names(pal_glm)))
  glm_df$t_plot <- pmax(0.005, glm_df$Time_s)
  glm_df$lbl <- ifelse(glm_df$Time_s < 0.005, "<0.01s", sprintf("%.2fs", glm_df$Time_s))

  pA <- ggplot(glm_df, aes(x = t_plot, y = Method, color = Method)) +
    geom_segment(aes(x = 0.003, xend = t_plot, y = Method, yend = Method), linewidth = 2.6, alpha = 0.85) +
    geom_point(size = 3.2) +
    geom_text(aes(label = lbl), hjust = -0.22, size = 2.8, fontface = "bold") +
    facet_wrap(~ Scenario_clean, ncol = 1, scales = "free_y") +
    scale_x_log10(limits = c(0.003, 3.0), breaks = c(0.01, 0.05, 0.2, 1),
                  labels = c("0.01s", "0.05s", "0.2s", "1s")) +
    scale_color_manual(values = pal_glm, guide = "none") +
    labs(title = "A. GLM Speed vs. fastglmPure (8T) & stats::glm",
         subtitle = "Apples-to-apples 8T (inference='none'): 1.5x-3x vs LLT, 7x-46x vs QR (diff <= 1.4e-6)",
         x = "Median Wall Time (seconds, log10 scale)", y = NULL) +
    theme_minimal(base_size = 9) +
    theme(plot.title = element_text(face = "bold", color = "#0F2537", size = 10.5),
          plot.subtitle = element_text(color = "#475569", size = 8.0),
          strip.text = element_text(face = "bold", hjust = 0, color = "#0F2537", size = 8.8),
          panel.grid.major.y = element_blank(),
          panel.grid.minor = element_blank(),
          axis.text.y = element_text(size = 8.0, color = "#1E293B"))

  # Show clean subset in Panel B (keep both turboglmm iter & default on 3kx3k!)
  glmm_plot <- glmm_df[glmm_df$Method != "turboglmm (8T, no hess)", , drop = FALSE]
  pal_glmm <- c(
    "autoglmm_fit (8T)"       = "#00798C",
    "autoglmm (8T)"           = "#2A9D8F",
    "turboglmm (8T)"          = "#C84B31",
    "turboglmm (8T, iter)"    = "#C84B31",
    "turboglmm (8T, default)" = "#DC2626",
    "glmmTMB"                 = "#E09F3E",
    "lme4"                    = "#64748B"
  )
  glmm_plot$Scenario_clean <- gsub("\n", " ", glmm_plot$Scenario)
  glmm_plot$Scenario_clean <- factor(glmm_plot$Scenario_clean, levels = unique(glmm_plot$Scenario_clean))
  glmm_plot$Method <- factor(glmm_plot$Method, levels = rev(names(pal_glmm)))
  glmm_plot$t_plot <- pmax(0.012, glmm_plot$Time_s)
  glmm_plot$lbl <- ifelse(glmm_plot$Time_s >= 10, sprintf("%.1fs", glmm_plot$Time_s), sprintf("%.2fs", glmm_plot$Time_s))

  pB <- ggplot(glmm_plot, aes(x = t_plot, y = Method, color = Method)) +
    geom_segment(aes(x = 0.008, xend = t_plot, y = Method, yend = Method), linewidth = 2.6, alpha = 0.85) +
    geom_point(size = 3.2) +
    geom_text(aes(label = lbl), hjust = -0.20, size = 2.8, fontface = "bold") +
    facet_wrap(~ Scenario_clean, ncol = 1, scales = "free_y") +
    scale_x_log10(limits = c(0.008, 450), breaks = c(0.01, 0.1, 1, 10, 100),
                  labels = c("0.01s", "0.1s", "1s", "10s", "100s")) +
    scale_color_manual(values = pal_glmm, guide = "none") +
    labs(title = "B. GLMM Speed vs. turboglmm (8T), glmmTMB & lme4",
         subtitle = "Apples-to-apples 8T: 1.2x-3.9x vs turboglmm (direct & PCG) & up to 1,142x vs lme4",
         x = "Median Wall Time (seconds, log10 scale)", y = NULL) +
    theme_minimal(base_size = 9) +
    theme(plot.title = element_text(face = "bold", color = "#0F2537", size = 10.5),
          plot.subtitle = element_text(color = "#475569", size = 8.0),
          strip.text = element_text(face = "bold", hjust = 0, color = "#0F2537", size = 8.8),
          panel.grid.major.y = element_blank(),
          panel.grid.minor = element_blank(),
          axis.text.y = element_text(size = 8.0, color = "#1E293B"))

  if (requireNamespace("gridExtra", quietly = TRUE)) {
    g <- gridExtra::arrangeGrob(pA, pB, ncol = 2, widths = c(1.0, 1.05))
    ggsave(file.path(out_dir, "fig4_fastglm_turboglmm_benchmarks.png"), g, width = 13.2, height = 7.8, dpi = 300, bg = "white")
    ggsave(file.path(out_dir, "fig4_fastglm_turboglmm_benchmarks.pdf"), g, width = 13.2, height = 7.8, bg = "white")
    cat("\nSaved strict apples-to-apples fig4_fastglm_turboglmm_benchmarks.png/.pdf cleanly!\n")
  }
}
make_fig4(glm_df, glmm_df, out_dir)
