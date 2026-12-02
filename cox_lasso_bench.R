# ==============================================================================
# 1. Clean Solver (No Objective/KKT Logging Overhead) & Data Generator
# ==============================================================================

soft_thresh <- function(z, gamma) {
  sign(z) * pmax(abs(z) - gamma, 0)
}

cox_lasso_bench <- function(X, time, delta, lambda,
                            max_outer = 100, max_inner = 500,
                            eps_outer = 1e-6, eps_inner = 1e-7) {
  n <- nrow(X)
  p <- ncol(X)
  
  ord <- order(time)
  X <- X[ord, , drop = FALSE]
  delta <- delta[ord]
  
  beta <- numeric(p)
  total_inner <- 0L
  converged <- FALSE
  
  for (m in seq_len(max_outer)) {
    beta_outer <- beta
    eta <- as.vector(X %*% beta)
    exp_eta <- exp(eta - max(eta))
    
    S <- rev(cumsum(rev(exp_eta)))
    C <- cumsum(delta / S)
    D <- cumsum(delta / (S^2))
    
    g <- delta - exp_eta * C
    w <- pmax(exp_eta * (C - exp_eta * D), 0)
    
    pos <- w > 1e-12
    w[!pos] <- 0
    z <- numeric(n)
    z[pos] <- eta[pos] + g[pos] / w[pos]
    
    r <- z - eta
    b <- as.vector(crossprod(X^2, w))
    
    for (q in seq_len(max_inner)) {
      beta_old <- beta
      for (j in seq_len(p)) {
        if (b[j] == 0) next
        beta_old_j <- beta[j]
        xj <- X[, j]
        
        a_j <- sum(w * xj * r) + b[j] * beta_old_j
        new_val <- soft_thresh(a_j, lambda) / b[j]
        
        if (new_val != beta_old_j) {
          beta[j] <- new_val
          r <- r - (new_val - beta_old_j) * xj
        }
      }
      total_inner <- total_inner + 1L
      if (max(abs(beta - beta_old)) < eps_inner) break
    }
    
    if (max(abs(beta - beta_outer)) < eps_outer) {
      converged <- TRUE
      break
    }
  }
  
  list(
    beta        = beta,
    converged   = converged,
    outer_iters = m,
    total_inner = total_inner
  )
}

sim_cox_data <- function(n, p, s_true = 10, seed = 42) {
  set.seed(seed)
  X <- matrix(rnorm(n * p), nrow = n, ncol = p)
  k <- min(s_true, p)
  beta_true <- numeric(p)
  beta_true[seq_len(k)] <- rep(c(0.4, -0.4), length.out = k)
  
  eta <- as.vector(X %*% beta_true)
  t_event <- -log(runif(n)) / exp(eta)
  t_cens  <- rexp(n, rate = 0.5)
  
  list(
    X     = X,
    time  = pmin(t_event, t_cens),
    delta = as.integer(t_event <= t_cens)
  )
}

compute_lambda_max <- function(X, time, delta) {
  ord <- order(time)
  X_s <- X[ord, , drop = FALSE]
  d_s <- delta[ord]
  S0  <- seq(nrow(X_s), 1L)
  g0  <- d_s - cumsum(d_s / S0)
  max(abs(crossprod(X_s, g0)))
}

# ==============================================================================
# 2. Benchmarking Harness & Power-Law Exponent Estimator
# ==============================================================================

benchmark_grid <- function(n_vec, p_vec, lambda_ratio = 0.25, n_reps = 5) {
  stopifnot(length(n_vec) == length(p_vec))
  rows <- vector("list", length(n_vec))
  
  for (i in seq_along(n_vec)) {
    ni <- n_vec[i]
    pi <- p_vec[i]
    dat <- sim_cox_data(ni, pi, seed = 100 + i)
    lam <- lambda_ratio * compute_lambda_max(dat$X, dat$time, dat$delta)
    
    # Warm-up run (triggers R bytecode JIT) + pilot timing to avoid timer quantization
    t0 <- proc.time()[["elapsed"]]
    res <- cox_lasso_bench(dat$X, dat$time, dat$delta, lambda = lam)
    pilot <- max(proc.time()[["elapsed"]] - t0, 1e-4)
    inner_reps <- max(1L, min(50L, as.integer(ceiling(0.05 / pilot))))
    
    times <- numeric(n_reps)
    for (r in seq_len(n_reps)) {
      gc(FALSE)
      t_start <- proc.time()[["elapsed"]]
      for (k in seq_len(inner_reps)) {
        res <- cox_lasso_bench(dat$X, dat$time, dat$delta, lambda = lam)
      }
      times[r] <- (proc.time()[["elapsed"]] - t_start) / inner_reps
    }
    
    med_time <- median(times)
    rows[[i]] <- data.frame(
      n           = ni,
      p           = pi,
      np          = as.numeric(ni) * as.numeric(pi),
      converged   = res$converged,
      outer_iters = res$outer_iters,
      total_inner = res$total_inner,
      nnz         = sum(res$beta != 0),
      total_ms    = round(med_time * 1e3, 2),
      sweep_ms    = round((med_time / res$total_inner) * 1e3, 4)
    )
  }
  
  do.call(rbind, rows)
}

fit_exponent <- function(size, runtime) {
  fit <- lm(log(runtime) ~ log(size))
  slope <- unname(coef(fit)[2])
  ci <- unname(confint(fit)[2, ])
  r2 <- summary(fit)$r.squared
  c(slope = slope, ci_lo = ci[1], ci_hi = ci[2], r2 = r2)
}

# ==============================================================================
# 3. Run the Three Scaling Experiments
# ==============================================================================

# (A) Scale n with p fixed -> theoretical slope = 1.0
n_grid <- c(250, 500, 1000, 2000, 4000, 8000, 16000)
res_n  <- benchmark_grid(n_grid, rep(50L, length(n_grid)))

# (B) Scale p with n fixed -> theoretical slope = 1.0
p_grid <- c(25, 50, 100, 200, 400, 800, 1600)
res_p  <- benchmark_grid(rep(1000L, length(p_grid)), p_grid)

# (C) Scale n = p jointly -> theoretical slope = 2.0 (verifies bilinear O(np))
np_grid <- c(100, 200, 400, 800, 1200)
res_np  <- benchmark_grid(np_grid, np_grid)

cat("\n--- Experiment A: Scaling in n (p = 50) ---\n")
print(res_n, row.names = FALSE)

cat("\n--- Experiment B: Scaling in p (n = 1000) ---\n")
print(res_p, row.names = FALSE)

cat("\n--- Experiment C: Joint Scaling (n = p) ---\n")
print(res_np, row.names = FALSE)

# Summary table comparing theoretical vs. empirical power-law exponents
summary_exp <- rbind(
  data.frame(Experiment = "Scale n (per sweep)", Theory = 1.0, t(fit_exponent(res_n$n,  res_n$sweep_ms))),
  data.frame(Experiment = "Scale n (total)",     Theory = 1.0, t(fit_exponent(res_n$n,  res_n$total_ms))),
  data.frame(Experiment = "Scale p (per sweep)", Theory = 1.0, t(fit_exponent(res_p$p,  res_p$sweep_ms))),
  data.frame(Experiment = "Scale p (total)",     Theory = 1.0, t(fit_exponent(res_p$p,  res_p$total_ms))),
  data.frame(Experiment = "Scale n=p (per sweep)", Theory = 2.0, t(fit_exponent(res_np$n, res_np$sweep_ms))),
  data.frame(Experiment = "Scale n=p (total)",   Theory = 2.0, t(fit_exponent(res_np$n, res_np$total_ms)))
)
summary_exp[, -1] <- lapply(summary_exp[, -1], round, 3)

cat("\n================ EMPIRICAL VS. THEORETICAL EXPONENTS ================\n")
print(summary_exp, row.names = FALSE)

# ==============================================================================
# 4. Log-Log Diagnostic Plots
# ==============================================================================

plot_panel <- function(x, sweep_ms, total_ms, theory_k, xlab, title) {
  e_sweep <- fit_exponent(x, sweep_ms)["slope"]
  e_total <- fit_exponent(x, total_ms)["slope"]
  
  # Anchor theoretical slope line at the geometric midpoint of sweep_ms
  mid <- ceiling(length(x) / 2)
  y_ref <- sweep_ms[mid] * (x / x[mid])^theory_k
  ylims <- range(c(sweep_ms, total_ms, y_ref))
  
  plot(x, sweep_ms, log = "xy", type = "b", pch = 19, col = "#1f77b4", lwd = 2,
       ylim = ylims, xlab = xlab, ylab = "Time (ms, log scale)", main = title)
  lines(x, total_ms, type = "b", pch = 17, col = "#d95f02", lwd = 2)
  lines(x, y_ref, lty = 2, col = "gray35", lwd = 1.8)
  grid(equilogs = FALSE)
  
  legend("topleft", bty = "n", cex = 0.82,
         col = c("#1f77b4", "#d95f02", "gray35"),
         pch = c(19, 17, NA), lty = c(1, 1, 2), lwd = c(2, 2, 1.8),
         legend = c(
           sprintf("Per sweep (slope = %.2f)", e_sweep),
           sprintf("Total fit (slope = %.2f)", e_total),
           sprintf("Theory O(%s) (slope = %.1f)",
                   ifelse(theory_k == 2, "n^2", "N"), theory_k)
         ))
}

plot_scaling <- function(res_n, res_p, res_np) {
  op <- par(mfrow = c(1, 3), mar = c(4.2, 4.2, 2.8, 1))
  on.exit(par(op))
  
  plot_panel(res_n$n,  res_n$sweep_ms,  res_n$total_ms,  1, "Sample size n (p = 50)",  "Scaling in n")
  plot_panel(res_p$p,  res_p$sweep_ms,  res_p$total_ms,  1, "Features p (n = 1000)",   "Scaling in p")
  plot_panel(res_np$n, res_np$sweep_ms, res_np$total_ms, 2, "Dimension n = p",         "Joint Scaling (n = p)")
}

plot_scaling(res_n, res_p, res_np)
print(res_n)
print(res_p)
print(res_np)
