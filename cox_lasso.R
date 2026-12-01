# Soft-thresholding operator S(a, lambda)
soft_thresh <- function(a, lambda) {
  sign(a) * pmax(abs(a) - lambda, 0)
}

# Cox Proportional Hazards Lasso via IRLS + Cyclical Coordinate Descent
cox_lasso <- function(X, time, delta, lambda,
                      max_outer = 100, max_inner = 500,
                      eps_outer = 1e-6, eps_inner = 1e-6) {
  n <- nrow(X)
  p <- ncol(X)
  
  # 1. Sort observations by ascending time: t_1 <= t_2 <= ... <= t_n -> O(n log n)
  ord <- order(time)
  X <- X[ord, , drop = FALSE]
  delta <- delta[ord]
  
  beta <- numeric(p)
  total_inner_sweeps <- 0
  
  # Pre-allocate convergence history before the outer loop
  history <- data.frame(
    iter = integer(max_outer),
    obj = numeric(max_outer),
    kkt_err = numeric(max_outer),
    step_diff = numeric(max_outer),
    inner_sweeps = integer(max_outer)
  )
  
  # 2. Outer IRLS loop (M iterations)
  for (m in seq_len(max_outer)) {
    beta_outer <- beta
    eta <- as.vector(X %*% beta)
    
    # Shift eta by max(eta) to prevent exp() overflow
    exp_eta <- exp(eta - max(eta))
    
    # Reverse cumulative sum for S_i -> O(n)
    S <- rev(cumsum(rev(exp_eta)))
    
    # Forward cumulative sums for C_k and D_k -> O(n)
    C <- cumsum(delta / S)
    D <- cumsum(delta / (S^2))
    
    # Gradient g_k, diagonal weights w_k, working response z_k -> O(n)
    g <- delta - exp_eta * C
    w <- pmax(exp_eta * (C - exp_eta * D), 0)
    
    pos <- w > 1e-12
    w[!pos] <- 0
    z <- numeric(n)
    z[pos] <- eta[pos] + g[pos] / w[pos]
    
    # Full residual r = z - X %*% beta (warm-started at beta^{(m)})
    r <- z - eta
    
    # Precompute weighted feature curvature sum_k w_k X_{kj}^2 -> O(np)
    b <- as.vector(crossprod(X^2, w))
    
    # 3. Inner cyclical Coordinate Descent loop (Q sweeps on average)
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
      
      total_inner_sweeps <- total_inner_sweeps + 1
      if (max(abs(beta - beta_old)) < eps_inner) break
    }
    
    # Log exact objective, KKT error, and step size for iteration m
    eta_cur <- as.vector(X %*% beta)
    shift <- max(eta_cur)
    exp_cur <- exp(eta_cur - shift)
    S_cur <- rev(cumsum(rev(exp_cur)))
    
    loglik <- sum(delta * ((eta_cur - shift) - log(S_cur)))
    obj <- -loglik + lambda * sum(abs(beta))
    
    g_cur <- delta - exp_cur * cumsum(delta / S_cur)
    grad_cur <- as.vector(crossprod(X, g_cur))
    kkt_cur <- max(ifelse(beta != 0,
                          abs(grad_cur - lambda * sign(beta)),
                          pmax(abs(grad_cur) - lambda, 0)))
    
    step_diff <- max(abs(beta - beta_outer))
    history[m, ] <- list(m, obj, kkt_cur, step_diff, q)
    
    if (step_diff < eps_outer) break
  }
  
  # Trim unused rows and return history
  history <- history[seq_len(m), ]
  
  list(
    beta = beta,
    outer_iters = m,
    avg_inner_sweeps = total_inner_sweeps / m,
    kkt_max_error = history$kkt_err[m],
    history = history
  )
}

# ==============================================================================
# Simulation Example
# ==============================================================================
set.seed(42)

n <- 300
p <- 20
X <- matrix(rnorm(n * p), nrow = n, ncol = p)

# True sparse coefficients (only first 3 covariates affect survival)
beta_true <- c(0.8, -0.6, 0.5, rep(0, p - 3))

# Simulate Cox survival times (constant baseline hazard lambda_0 = 0.1)
lin_pred <- as.vector(X %*% beta_true)
T_event <- rexp(n, rate = 0.1 * exp(lin_pred))

# Independent right-censoring (~25-30% censored)
C_cens <- rexp(n, rate = 0.04)
time <- pmin(T_event, C_cens)
delta <- as.integer(T_event <= C_cens)

cat(sprintf("Censoring rate: %.1f%%\n", 100 * mean(delta == 0)))

# Fit Cox Lasso (note: since l(beta) is not divided by n, lambda scales with sqrt(n))
fit <- cox_lasso(X, time, delta, lambda = 25)

# Inspect convergence and parameter recovery
cat(sprintf("Outer IRLS iterations (M): %d\n", fit$outer_iters))
cat(sprintf("Avg inner CD sweeps (Q):   %.2f\n", fit$avg_inner_sweeps))
cat(sprintf("Max KKT optimality error:  %.2e\n\n", fit$kkt_max_error))

comparison <- data.frame(
  covariate = paste0("X", seq_len(p)),
  true_beta = beta_true,
  est_beta  = round(fit$beta, 4)
)
print(comparison, row.names = FALSE)

print(fit$history)

# Plot log10 KKT error per outer iteration
plot(fit$history$iter, log10(fit$history$kkt_err), type = "b",
     xlab = "Outer IRLS Iteration", ylab = "log10(Max KKT Error)",
     main = "Cox Lasso Convergence")
