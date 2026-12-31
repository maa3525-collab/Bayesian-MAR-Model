###############################################################################
## MAR(1) GROUP-WISE Gibbs + train/test + MSE/MSFE/F1 + MCSE 未收斂數
## 100 seeds，逐 seed 立即 append 匯出 CSV（可中斷續跑）
## 與你 component-wise simulation 使用相同 DGP，
## 但 fit 改成 group-wise block spike-and-slab
###############################################################################

suppressPackageStartupMessages({
  library(MASS)       # mvrnorm
  library(Matrix)     # bdiag, kronecker
  library(MCMCpack)   # riwish
  library(mcmcse)     # mcse(), ess()
})

if (!exists("riwish")) riwish <- MCMCpack::riwish

###############################################################################
## 0) 主要參數
###############################################################################
out_csv <- "mar_groupwise_100seeds_results.csv"

seeds_all <- 1:1

G <- 24
N <- 28
K_core_A <- 6
K_core_B <- 7

Tt      <- 300
T_train <- 160
burn    <- 200

K_outer      <- 10000
burnin_outer <- 5000
warm_iter    <- 20

## group-wise hyperparameters
tauA_diag <- 4
tauA_off  <- 4
tauB_diag <- 4
tauB_off  <- 4

rhoA   <- 0.5
thetaA <- 0.1
rhoB   <- 0.5
thetaB <- 0.1

thr_mcse    <- 0.05
mcse_method <- "bm"
verbose_every <- 1000

stopifnot(T_train >= 20, T_train < Tt)
T_test <- Tt - T_train

## group 結構（直接對應 DGP）
seg_idx_A <- list(
  core = 1:K_core_A,
  rest = (K_core_A + 1):G
)
seg_idx_A <- seg_idx_A[lengths(seg_idx_A) > 0]

seg_idx_B <- list(
  core = 1:K_core_B,
  rest = (K_core_B + 1):N
)
seg_idx_B <- seg_idx_B[lengths(seg_idx_B) > 0]

###############################################################################
## 1) 穩健 helper
###############################################################################
safe_chol <- function(S, jitter_seq = c(0, 1e-12, 1e-10, 1e-8, 1e-6, 1e-4, 1e-2)) {
  S <- 0.5 * (S + t(S))
  for (jj in jitter_seq) {
    out <- tryCatch(chol(S + jj * diag(nrow(S))), error = function(e) NULL)
    if (!is.null(out)) return(out)
  }
  stop("safe_chol failed: matrix not SPD even after jitter.")
}

cond_params <- function(Sigma, i, jitter = 1e-10) {
  p <- nrow(Sigma)
  idx <- setdiff(1:p, i)
  
  if (length(idx) == 0) {
    return(list(w = numeric(0), sig2 = as.numeric(Sigma[i, i]), idx = integer(0)))
  }
  
  S22 <- Sigma[idx, idx, drop = FALSE]
  S21 <- Sigma[idx, i,   drop = FALSE]
  S12 <- Sigma[i,   idx, drop = FALSE]
  
  w <- tryCatch(
    solve(S22, S21),
    error = function(e) solve(S22 + jitter * diag(nrow(S22)), S21)
  )
  
  sig2 <- as.numeric(Sigma[i, i] - S12 %*% w)
  sig2 <- max(sig2, 1e-12)
  
  list(w = w, sig2 = sig2, idx = idx)
}

logdet_spd <- function(S, jitter_seq = c(0, 1e-12, 1e-10, 1e-8, 1e-6)) {
  S <- 0.5 * (S + t(S))
  for (jj in jitter_seq) {
    R <- tryCatch(chol(S + jj * diag(nrow(S))), error = function(e) NULL)
    if (!is.null(R)) return(2 * sum(log(diag(R))))
  }
  stop("logdet_spd failed.")
}

solve_spd <- function(S, b, jitter_seq = c(0, 1e-12, 1e-10, 1e-8, 1e-6)) {
  S <- 0.5 * (S + t(S))
  for (jj in jitter_seq) {
    R <- tryCatch(chol(S + jj * diag(nrow(S))), error = function(e) NULL)
    if (!is.null(R)) {
      y <- forwardsolve(t(R), b)
      x <- backsolve(R, y)
      return(x)
    }
  }
  stop("solve_spd failed.")
}

quadform_inv_spd <- function(S, x) {
  sol <- solve_spd(S, x)
  as.numeric(crossprod(x, sol))
}

inv_spd <- function(S) chol2inv(safe_chol(S))

rescale_pair <- function(A, B) {
  normA <- sqrt(sum(A^2))
  normB <- sqrt(sum(B^2))
  if (!is.finite(normA) || !is.finite(normB) || normA < .Machine$double.eps || normB < .Machine$double.eps) {
    return(list(A = A, B = B))
  }
  f1 <- (normB / normA)^(1/2)
  f2 <- 1 / f1
  list(A = f1 * A, B = f2 * B)
}

rescale_cov <- function(Sr, Sc) {
  normA <- sqrt(sum(Sr^2))
  normB <- sqrt(sum(Sc^2))
  if (!is.finite(normA) || !is.finite(normB) || normA < .Machine$double.eps || normB < .Machine$double.eps) {
    return(list(Sr = Sr, Sc = Sc))
  }
  f1 <- (normB / normA)^(1/2)
  f2 <- 1 / f1
  list(Sr = f1 * Sr, Sc = f2 * Sc)
}

update_si <- function(Sig_r, Sig_c, G, N) {
  invSr <- inv_spd(Sig_r)
  invSc <- inv_spd(Sig_c)
  
  vv1 <- 0.5 * (G * (G + 2) + N * (N + 2)) + 1
  vv2 <- 0.5 * sum(diag(invSr)) / G +
    0.5 * sum(diag(invSc)) / N + 1
  
  rgamma(1, shape = vv1, rate = vv2)
}

###############################################################################
## 2) True matrices + covariance（固定，不隨 seed 變）
###############################################################################
make_ar1_cov <- function(p, rho, s = NULL) {
  if (is.null(s)) s <- rep(1, p)
  R <- toeplitz(rho^(0:(p-1)))
  D <- diag(s, p)
  D %*% R %*% D
}

make_group_cov_A0 <- function(G, core_idx,
                              rho_core = 0.75, rho_rest = 0.55,
                              s_core = NULL, s_rest = NULL,
                              eta_cross = 0.06,
                              jitter = 1e-10) {
  stopifnot(all(core_idx %in% 1:G))
  core_idx <- sort(core_idx)
  rest_idx <- setdiff(1:G, core_idx)
  K <- length(core_idx)
  R <- length(rest_idx)
  
  if (is.null(s_core)) s_core <- seq(1.35, 1.05, length.out = K)
  if (is.null(s_rest)) s_rest <- seq(0.95, 0.75, length.out = R)
  
  S_core <- make_ar1_cov(K, rho = rho_core, s = s_core)
  S_rest <- make_ar1_cov(R, rho = rho_rest, s = s_rest)
  
  S_blk <- as.matrix(Matrix::bdiag(S_core, S_rest))
  
  if (!all(core_idx == 1:K)) {
    ord <- c(core_idx, rest_idx)
    P <- diag(G)[, ord, drop = FALSE]
    S_blk <- t(P) %*% S_blk %*% P
  }
  
  if (eta_cross > 0) {
    v <- numeric(G)
    v[core_idx] <- 1.0
    v[rest_idx] <- 0.4
    v <- v / sqrt(sum(v^2))
    avg_var <- mean(diag(S_blk))
    S_blk <- S_blk + (eta_cross * avg_var) * (v %*% t(v))
  }
  
  S_blk <- 0.5 * (S_blk + t(S_blk))
  S_blk <- S_blk + jitter * diag(G)
  
  ev_min <- min(eigen(S_blk, only.values = TRUE)$values)
  if (ev_min <= 0) {
    S_blk <- S_blk + (abs(ev_min) + 1e-8) * diag(G)
  }
  S_blk
}

get_true_params <- function(G, N, K = 6, Kb = 7) {
  set.seed(1)  # 固定 true 參數
  
  core <- 1:K
  rest <- (K + 1):G
  
  A_true <- matrix(0, G, G)
  diag_core <- 0.42
  off_core  <- 0.12
  A_true[core, core] <- off_core
  diag(A_true[core, core]) <- diag_core
  
  diag_rest <- 0.30
  diag(A_true[rest, rest]) <- diag_rest
  for (g in rest[-1]) A_true[g, g - 1] <- 0.05
  
  a_core_base <- c(0.18, 0.15, 0.12, 0.10, 0.08, 0.06)
  for (g in rest) {
    A_true[g, core] <- a_core_base * (0.90 + 0.20 * runif(K))
  }
  A_true[core, rest] <- 0
  
  eig_max <- max(Mod(eigen(A_true, only.values = TRUE)$values))
  if (eig_max >= 0.98) A_true <- (0.98 / eig_max) * A_true
  
  coreB <- 1:Kb
  restB <- (Kb + 1):N
  
  B_true <- matrix(0, N, N)
  diag_coreB <- 0.45
  off_coreB  <- 0.10
  B_true[coreB, coreB] <- off_coreB
  diag(B_true[coreB, coreB]) <- diag_coreB
  
  diag_restB <- 0.28
  diag(B_true[restB, restB]) <- diag_restB
  for (n in restB[-1]) B_true[n, n - 1] <- 0.04
  
  b_core_base <- c(0.16, 0.14, 0.12, 0.10, 0.08, 0.06, 0.05)
  for (n in restB) {
    B_true[n, coreB] <- b_core_base * (0.90 + 0.20 * runif(Kb))
  }
  B_true[coreB, restB] <- 0
  
  eig_max_B <- max(Mod(eigen(B_true, only.values = TRUE)$values))
  if (eig_max_B >= 0.98) B_true <- (0.98 / eig_max_B) * B_true
  
  COV_A0 <- make_group_cov_A0(G = G, core_idx = core,
                              rho_core = 0.75, rho_rest = 0.55, eta_cross = 0.06)
  COV_B0 <- make_group_cov_A0(G = N, core_idx = coreB,
                              rho_core = 0.70, rho_rest = 0.55, eta_cross = 0.06)
  
  Phi_true <- kronecker(B_true, A_true)
  Sigma_e  <- kronecker(COV_B0, COV_A0)
  
  list(
    A_true = A_true,
    B_true = B_true,
    COV_A0 = COV_A0,
    COV_B0 = COV_B0,
    Phi_true = Phi_true,
    Sigma_e = Sigma_e
  )
}

true_par <- get_true_params(G, N, K = K_core_A, Kb = K_core_B)

###############################################################################
## 3) GROUP-WISE Gibbs
##    - diagonal: component-wise spike-slab
##    - off-diagonal: block-wise spike-slab (依 seg_idx_A / seg_idx_B)
###############################################################################
gibbs_A_groupwise <- function(Y1, X1, Sig_r, Phi, si,
                              seg_idx_A,
                              tau1_diag = 4, tau1_off = 4,
                              rho = 0.5, theta = 0.1,
                              n_iter = 6000, burnin = 2000,
                              nu0 = NULL,
                              save_PIP = TRUE) {
  G <- nrow(Y1)
  Qobs <- ncol(Y1)
  if (is.null(nu0)) nu0 <- G + 2
  
  S0 <- diag(G) / G
  XtX <- crossprod(t(X1))
  
  if (save_PIP) {
    stopifnot(n_iter > burnin)
    keep_d   <- array(0L, c(n_iter - burnin, G, G))
    Phi_keep <- array(0,  c(n_iter - burnin, G, G))
  }
  k_id <- 0
  
  for (it in 1:n_iter) {
    E_all <- Y1 - Phi %*% X1
    
    for (g in 1:G) {
      cp <- cond_params(Sig_r, g)
      w <- cp$w
      idx <- cp$idx
      sig2_star <- cp$sig2
      
      adj <- if (length(idx) > 0) {
        as.numeric(t(w) %*% E_all[idx, , drop = FALSE])
      } else {
        rep(0, Qobs)
      }
      
      yy <- as.numeric(Y1[g, ] - adj)
      
      ## (1) diagonal 單獨更新
      r  <- yy - as.numeric(Phi[g, ] %*% X1)
      j  <- g
      xj <- as.numeric(X1[j, ])
      d  <- r + Phi[g, j] * xj
      
      Sx  <- XtX[j, j]
      Sxd <- sum(xj * d)
      
      v_star <- tau1_diag^2 * sig2_star / (sig2_star + tau1_diag^2 * Sx)
      v_star <- max(v_star, 1e-12)
      m_star <- tau1_diag^2 * Sxd / (sig2_star + tau1_diag^2 * Sx)
      
      lo <- log((1 - rho) / rho) +
        0.5 * (log(v_star) - log(tau1_diag^2)) +
        (m_star^2) / (2 * v_star)
      
      p1 <- 1 / (1 + exp(-pmin(lo, 700)))
      gam <- rbinom(1, 1, p1)
      
      Phi[g, j] <- if (gam) rnorm(1, m_star, sqrt(v_star)) else 0
      
      ## (2) off-diagonal block-wise 更新
      for (blk in seg_idx_A) {
        group <- setdiff(blk, g)
        if (length(group) == 0) next
        
        r0 <- yy - as.numeric(Phi[g, ] %*% X1) +
          as.numeric(Phi[g, group, drop = FALSE] %*% X1[group, , drop = FALSE])
        
        XG  <- X1[group, , drop = FALSE]
        Gxx <- XG %*% t(XG)
        gz  <- XG %*% matrix(r0, ncol = 1)
        
        Tprior <- diag(tau1_off^2, length(group))
        Vinv   <- diag(1 / (tau1_off^2), length(group))
        
        Prec  <- (Gxx / sig2_star) + Vinv
        Vpost <- tryCatch(
          solve(Prec),
          error = function(e) solve(Prec + 1e-10 * diag(nrow(Prec)))
        )
        Vpost <- 0.5 * (Vpost + t(Vpost))
        mpost <- Vpost %*% (gz / sig2_star)
        
        lo_blk <- log((1 - theta) / theta) +
          0.5 * (logdet_spd(Vpost) - logdet_spd(Tprior)) +
          0.5 * quadform_inv_spd(Vpost, mpost)
        
        p_blk <- plogis(min(lo_blk, 700))
        gam_blk <- rbinom(1, 1, p_blk)
        
        if (gam_blk) {
          Phi[g, group] <- as.numeric(MASS::mvrnorm(
            1, mu = as.numeric(mpost), Sigma = Vpost
          ))
        } else {
          Phi[g, group] <- 0
        }
      }
      
      E_all[g, ] <- as.numeric(Y1[g, ] - Phi[g, ] %*% X1)
    }
    
    E1 <- Y1 - Phi %*% X1
    Sig_r <- riwish(nu0 + Qobs, si * S0 + E1 %*% t(E1))
    
    if (save_PIP && it > burnin) {
      k_id <- k_id + 1
      keep_d[k_id, , ]   <- ifelse(Phi != 0, 1L, 0L)
      Phi_keep[k_id, , ] <- Phi
    }
  }
  
  out <- list(A_last = Phi, Sig_r_last = Sig_r)
  
  if (save_PIP) {
    out$PIP       <- apply(keep_d, c(2, 3), mean)
    out$indicator <- ifelse(out$PIP > 0.5, 1, 0)
    
    A_med_on <- matrix(0, G, G)
    for (i in 1:G) for (j in 1:G) {
      on_idx <- keep_d[, i, j] > 0
      if (any(on_idx)) A_med_on[i, j] <- median(Phi_keep[on_idx, i, j])
    }
    out$A_median <- A_med_on
  } else {
    out$A_median  <- Phi
    out$indicator <- ifelse(Phi != 0, 1, 0)
  }
  
  out
}

gibbs_B_groupwise <- function(Y2, X2, Sig_c, Phi, si,
                              seg_idx_B,
                              tau1_diag = 4, tau1_off = 4,
                              rho = 0.5, theta = 0.1,
                              n_iter = 6000, burnin = 2000,
                              nu0 = NULL,
                              save_PIP = TRUE) {
  N <- nrow(Y2)
  Qobs <- ncol(Y2)
  if (is.null(nu0)) nu0 <- N + 2
  
  S0 <- diag(N) / N
  XtX <- crossprod(t(X2))
  
  if (save_PIP) {
    stopifnot(n_iter > burnin)
    keep_d   <- array(0L, c(n_iter - burnin, N, N))
    Phi_keep <- array(0,  c(n_iter - burnin, N, N))
  }
  k_id <- 0
  
  for (it in 1:n_iter) {
    E_all <- Y2 - Phi %*% X2
    
    for (n in 1:N) {
      cp <- cond_params(Sig_c, n)
      w <- cp$w
      idx <- cp$idx
      sig2_star <- cp$sig2
      
      adj <- if (length(idx) > 0) {
        as.numeric(t(w) %*% E_all[idx, , drop = FALSE])
      } else {
        rep(0, Qobs)
      }
      
      yy <- as.numeric(Y2[n, ] - adj)
      
      ## (1) diagonal 單獨更新
      r  <- yy - as.numeric(Phi[n, ] %*% X2)
      j  <- n
      xj <- as.numeric(X2[j, ])
      d  <- r + Phi[n, j] * xj
      
      Sx  <- XtX[j, j]
      Sxd <- sum(xj * d)
      
      v_star <- tau1_diag^2 * sig2_star / (sig2_star + tau1_diag^2 * Sx)
      v_star <- max(v_star, 1e-12)
      m_star <- tau1_diag^2 * Sxd / (sig2_star + tau1_diag^2 * Sx)
      
      lo <- log((1 - rho) / rho) +
        0.5 * (log(v_star) - log(tau1_diag^2)) +
        (m_star^2) / (2 * v_star)
      
      p1 <- 1 / (1 + exp(-pmin(lo, 700)))
      gam <- rbinom(1, 1, p1)
      
      Phi[n, j] <- if (gam) rnorm(1, m_star, sqrt(v_star)) else 0
      
      ## (2) off-diagonal block-wise 更新
      for (blk in seg_idx_B) {
        group <- setdiff(blk, n)
        if (length(group) == 0) next
        
        r0 <- yy - as.numeric(Phi[n, ] %*% X2) +
          as.numeric(Phi[n, group, drop = FALSE] %*% X2[group, , drop = FALSE])
        
        XG  <- X2[group, , drop = FALSE]
        Gxx <- XG %*% t(XG)
        gz  <- XG %*% matrix(r0, ncol = 1)
        
        Tprior <- diag(tau1_off^2, length(group))
        Vinv   <- diag(1 / (tau1_off^2), length(group))
        
        Prec  <- (Gxx / sig2_star) + Vinv
        Vpost <- tryCatch(
          solve(Prec),
          error = function(e) solve(Prec + 1e-10 * diag(nrow(Prec)))
        )
        Vpost <- 0.5 * (Vpost + t(Vpost))
        mpost <- Vpost %*% (gz / sig2_star)
        
        lo_blk <- log((1 - theta) / theta) +
          0.5 * (logdet_spd(Vpost) - logdet_spd(Tprior)) +
          0.5 * quadform_inv_spd(Vpost, mpost)
        
        p_blk <- plogis(min(lo_blk, 700))
        gam_blk <- rbinom(1, 1, p_blk)
        
        if (gam_blk) {
          Phi[n, group] <- as.numeric(MASS::mvrnorm(
            1, mu = as.numeric(mpost), Sigma = Vpost
          ))
        } else {
          Phi[n, group] <- 0
        }
      }
      
      E_all[n, ] <- as.numeric(Y2[n, ] - Phi[n, ] %*% X2)
    }
    
    E2 <- Y2 - Phi %*% X2
    Sig_c <- riwish(nu0 + Qobs, si * S0 + E2 %*% t(E2))
    
    if (save_PIP && it > burnin) {
      k_id <- k_id + 1
      keep_d[k_id, , ]   <- ifelse(Phi != 0, 1L, 0L)
      Phi_keep[k_id, , ] <- Phi
    }
  }
  
  out <- list(B_last = Phi, Sig_c_last = Sig_c)
  
  if (save_PIP) {
    out$PIP       <- apply(keep_d, c(2, 3), mean)
    out$indicator <- ifelse(out$PIP > 0.5, 1, 0)
    
    B_med_on <- matrix(0, N, N)
    for (i in 1:N) for (j in 1:N) {
      on_idx <- keep_d[, i, j] > 0
      if (any(on_idx)) B_med_on[i, j] <- median(Phi_keep[on_idx, i, j])
    }
    out$B_median <- B_med_on
  } else {
    out$B_median  <- Phi
    out$indicator <- ifelse(Phi != 0, 1, 0)
  }
  
  out
}

###############################################################################
## 4) 指標：MSE / F1 / MCSE 診斷工具
###############################################################################
mse_mat <- function(Est, True) mean((Est - True)^2)

to_support01 <- function(M, thr = 1e-12, exclude_diag = FALSE) {
  ind <- (abs(M) > thr)
  if (exclude_diag) diag(ind) <- FALSE
  storage.mode(ind) <- "integer"
  ind
}

pip_to_indicator <- function(PIP, thr = 0.5, exclude_diag = FALSE) {
  ind <- (PIP > thr)
  if (exclude_diag) diag(ind) <- FALSE
  storage.mode(ind) <- "integer"
  ind
}

prf <- function(truth01, est01) {
  tvec <- as.integer(truth01 != 0)
  evec <- as.integer(est01   != 0)
  
  TP <- sum(tvec == 1L & evec == 1L)
  FP <- sum(tvec == 0L & evec == 1L)
  FN <- sum(tvec == 1L & evec == 0L)
  
  Precision <- if ((TP + FP) == 0L) 0 else TP / (TP + FP)
  Recall    <- if ((TP + FN) == 0L) 0 else TP / (TP + FN)
  F1        <- if ((Precision + Recall) == 0) 0 else 2 * Precision * Recall / (Precision + Recall)
  
  c(TP = TP, FP = FP, FN = FN, Precision = Precision, Recall = Recall, F1 = F1)
}

mcse_one <- function(v, method = "bm") {
  v <- v[is.finite(v)]
  if (length(v) < 5) return(list(est = mean(v), se = NA_real_))
  if (sd(v) < .Machine$double.eps) return(list(est = mean(v), se = 0))
  mm <- mcmcse::mcse(v, method = method)
  if (is.list(mm)) {
    list(est = as.numeric(mm$est), se = as.numeric(mm$se))
  } else {
    list(est = mean(v), se = as.numeric(mm))
  }
}

mcse_ess_mat <- function(arr3, skip_mask, method = "bm") {
  stopifnot(length(dim(arr3)) == 3)
  R1 <- dim(arr3)[2]
  R2 <- dim(arr3)[3]
  
  mean_mat  <- matrix(NA_real_, R1, R2)
  se_mat    <- matrix(NA_real_, R1, R2)
  ess_mat   <- matrix(NA_real_, R1, R2)
  skipped   <- matrix(FALSE,    R1, R2)
  
  for (i in 1:R1) for (j in 1:R2) {
    if (skip_mask[i, j]) {
      skipped[i, j] <- TRUE
      next
    }
    v <- arr3[, i, j]
    mm <- mcse_one(v, method = method)
    mean_mat[i, j] <- mm$est
    se_mat[i, j]   <- mm$se
    ess_mat[i, j]  <- tryCatch(as.numeric(mcmcse::ess(v)), error = function(e) NA_real_)
  }
  
  list(mean = mean_mat, se = se_mat, ess = ess_mat, skipped = skipped)
}

###############################################################################
## 5) CSV append（逐 seed 立即寫入）
###############################################################################
append_row_csv <- function(df_row, path) {
  if (!file.exists(path)) {
    write.csv(df_row, path, row.names = FALSE)
  } else {
    write.table(df_row, path, sep = ",", row.names = FALSE, col.names = FALSE,
                append = TRUE, quote = TRUE)
  }
}

###############################################################################
## 6) 單一 seed：simulate + fit + metrics + diagnostics
###############################################################################
run_one_seed <- function(seed,
                         G, N, Tt, T_train, T_test, burn,
                         K_outer, burnin_outer, warm_iter,
                         tauA_diag, tauA_off, tauB_diag, tauB_off,
                         rhoA, thetaA, rhoB, thetaB,
                         seg_idx_A, seg_idx_B,
                         thr_mcse, mcse_method,
                         true_par,
                         verbose_every = 1000,
                         verbose = TRUE) {
  t_start <- Sys.time()
  
  A_true   <- true_par$A_true
  B_true   <- true_par$B_true
  Phi_true <- true_par$Phi_true
  Sigma_e  <- true_par$Sigma_e
  
  ## ---- seed: data generation
  set.seed(seed)
  
  ## 1) simulate MAR(1)
  m <- G * N
  Yvec <- matrix(0, burn + Tt, m)
  Yvec[1, ] <- MASS::mvrnorm(1, rep(0, m), Sigma_e)
  
  for (t in 2:(burn + Tt)) {
    Yvec[t, ] <- as.vector(Phi_true %*% Yvec[t - 1, ]) +
      MASS::mvrnorm(1, rep(0, m), Sigma_e)
  }
  
  Yvec <- Yvec[(burn + 1):(burn + Tt), , drop = FALSE]
  Y_arr <- array(t(Yvec), dim = c(G, N, Tt))
  
  ## 2) train data
  Q_train <- T_train - 1
  
  Y1_raw_tr <- matrix(aperm(Y_arr[, , 2:T_train],     c(1, 2, 3)), nrow = G)
  X1_raw_tr <- matrix(aperm(Y_arr[, , 1:(T_train-1)], c(1, 2, 3)), nrow = G)
  
  Y2_raw_tr <- matrix(aperm(Y_arr[, , 2:T_train],     c(2, 1, 3)), nrow = N)
  X2_raw_tr <- matrix(aperm(Y_arr[, , 1:(T_train-1)], c(2, 1, 3)), nrow = N)
  
  X1_arr <- array(X1_raw_tr, dim = c(G, N, Q_train))
  Y1_arr <- array(Y1_raw_tr, dim = c(G, N, Q_train))
  
  X2_arr <- array(X2_raw_tr, dim = c(N, G, Q_train))
  Y2_arr <- array(Y2_raw_tr, dim = c(N, G, Q_train))
  
  ## 3) init
  set.seed(seed + 100000)  # MCMC randomness 與 data seed 分開
  si <- (G + N) / 2
  
  A_cur     <- diag(G)
  B_cur     <- diag(N)
  Sig_r_cur <- diag(G)
  Sig_c_cur <- diag(N)
  
  make_whiten_train <- function(A_cur, B_cur, Sig_r, Sig_c) {
    Lc_inv <- solve(safe_chol(Sig_c))
    Lr_inv <- solve(safe_chol(Sig_r))
    
    Bt  <- t(B_cur)
    At  <- t(A_cur)
    LcT <- t(Lc_inv)
    LrT <- t(Lr_inv)
    
    ## row-mode
    X1w <- X1_arr
    Y1w <- Y1_arr
    for (tt in 1:Q_train) {
      Y1w[, , tt] <- Y1w[, , tt] %*% LcT
      X1w[, , tt] <- X1w[, , tt] %*% Bt
      X1w[, , tt] <- X1w[, , tt] %*% LcT
    }
    X1 <- matrix(aperm(X1w, c(1, 2, 3)), nrow = G)
    Y1 <- matrix(aperm(Y1w, c(1, 2, 3)), nrow = G)
    
    ## col-mode
    X2w <- X2_arr
    Y2w <- Y2_arr
    for (tt in 1:Q_train) {
      Y2w[, , tt] <- Y2w[, , tt] %*% LrT
      X2w[, , tt] <- X2w[, , tt] %*% At
      X2w[, , tt] <- X2w[, , tt] %*% LrT
    }
    X2 <- matrix(aperm(X2w, c(1, 2, 3)), nrow = N)
    Y2 <- matrix(aperm(Y2w, c(1, 2, 3)), nrow = N)
    
    list(X1 = X1, Y1 = Y1, X2 = X2, Y2 = Y2)
  }
  
  ## 4) warm start
  tmp <- make_whiten_train(A_cur, B_cur, Sig_r_cur, Sig_c_cur)
  fitA0 <- gibbs_A_groupwise(
    Y1 = tmp$Y1, X1 = tmp$X1,
    Sig_r = Sig_r_cur, Phi = A_cur, si = si,
    seg_idx_A = seg_idx_A,
    tau1_diag = tauA_diag, tau1_off = tauA_off,
    rho = rhoA, theta = thetaA,
    n_iter = warm_iter, burnin = 0,
    nu0 = G + 2,
    save_PIP = TRUE
  )
  A_cur     <- fitA0$A_median * fitA0$indicator
  Sig_r_cur <- fitA0$Sig_r_last
  
  tmp <- make_whiten_train(A_cur, B_cur, Sig_r_cur, Sig_c_cur)
  fitB0 <- gibbs_B_groupwise(
    Y2 = tmp$Y2, X2 = tmp$X2,
    Sig_c = Sig_c_cur, Phi = B_cur, si = si,
    seg_idx_B = seg_idx_B,
    tau1_diag = tauB_diag, tau1_off = tauB_off,
    rho = rhoB, theta = thetaB,
    n_iter = warm_iter, burnin = 0,
    nu0 = N + 2,
    save_PIP = TRUE
  )
  B_cur     <- fitB0$B_median * fitB0$indicator
  Sig_c_cur <- fitB0$Sig_c_last
  
  sc <- rescale_pair(A_cur, B_cur)
  A_cur <- sc$A
  B_cur <- sc$B
  
  sS <- rescale_cov(Sig_r_cur, Sig_c_cur)
  Sig_r_cur <- sS$Sr
  Sig_c_cur <- sS$Sc
  
  ## 5) outer Gibbs
  A_keep  <- array(NA_real_, c(K_outer, G, G))
  B_keep  <- array(NA_real_, c(K_outer, N, N))
  IA_keep <- array(FALSE,    c(K_outer, G, G))
  IB_keep <- array(FALSE,    c(K_outer, N, N))
  
  for (k in 1:K_outer) {
    ## A-step
    tmp <- make_whiten_train(A_cur, B_cur, Sig_r_cur, Sig_c_cur)
    fitA <- gibbs_A_groupwise(
      Y1 = tmp$Y1, X1 = tmp$X1,
      Sig_r = Sig_r_cur, Phi = A_cur, si = si,
      seg_idx_A = seg_idx_A,
      tau1_diag = tauA_diag, tau1_off = tauA_off,
      rho = rhoA, theta = thetaA,
      n_iter = 1, burnin = 0,
      nu0 = G + 2,
      save_PIP = FALSE
    )
    A_cur     <- fitA$A_last
    Sig_r_cur <- fitA$Sig_r_last
    
    ## B-step
    tmp <- make_whiten_train(A_cur, B_cur, Sig_r_cur, Sig_c_cur)
    fitB <- gibbs_B_groupwise(
      Y2 = tmp$Y2, X2 = tmp$X2,
      Sig_c = Sig_c_cur, Phi = B_cur, si = si,
      seg_idx_B = seg_idx_B,
      tau1_diag = tauB_diag, tau1_off = tauB_off,
      rho = rhoB, theta = thetaB,
      n_iter = 1, burnin = 0,
      nu0 = N + 2,
      save_PIP = FALSE
    )
    B_cur     <- fitB$B_last
    Sig_c_cur <- fitB$Sig_c_last
    
    ## update si
    si <- update_si(Sig_r_cur, Sig_c_cur, G = G, N = N)
    
    ## identifiability scaling
    sc <- rescale_pair(A_cur, B_cur)
    A_cur <- sc$A
    B_cur <- sc$B
    
    sS <- rescale_cov(Sig_r_cur, Sig_c_cur)
    Sig_r_cur <- sS$Sr
    Sig_c_cur <- sS$Sc
    
    ## save
    A_keep[k, , ]  <- A_cur
    B_keep[k, , ]  <- B_cur
    IA_keep[k, , ] <- (A_cur != 0)
    IB_keep[k, , ] <- (B_cur != 0)
    
    if (verbose && (k %% verbose_every == 0)) {
      cat("seed", seed, ">>> outer iter", k, "done\n")
    }
  }
  
  ## 6) 後處理：post burn-in
  idx_post <- (burnin_outer + 1):K_outer
  K_post   <- length(idx_post)
  
  A_hat <- matrix(0, G, G)
  for (i in 1:G) for (j in 1:G) {
    draw_ij <- A_keep[idx_post, i, j]
    on_idx  <- draw_ij != 0
    if (sum(on_idx, na.rm = TRUE) >= floor(0.5 * K_post)) {
      A_hat[i, j] <- mean(draw_ij[on_idx], na.rm = TRUE)
    }
  }
  
  B_hat <- matrix(0, N, N)
  for (i in 1:N) for (j in 1:N) {
    draw_ij <- B_keep[idx_post, i, j]
    on_idx  <- draw_ij != 0
    if (sum(on_idx, na.rm = TRUE) >= floor(0.5 * K_post)) {
      B_hat[i, j] <- mean(draw_ij[on_idx], na.rm = TRUE)
    }
  }
  
  ## 真正 element-wise PIP
  PIP_A <- apply(IA_keep[idx_post, , , drop = FALSE], c(2, 3), mean)
  PIP_B <- apply(IB_keep[idx_post, , , drop = FALSE], c(2, 3), mean)
  
  ## 7) metrics
  MSE_A <- min(mse_mat(A_hat,  A_true), mse_mat(-A_hat, A_true))
  MSE_B <- min(mse_mat(B_hat,  B_true), mse_mat(-B_hat, B_true))
  
  Phi_hat <- kronecker(B_hat, A_hat)
  MSE_Phi <- mean((Phi_hat - Phi_true)^2)
  
  vecM <- function(M) as.vector(M)
  SSE <- 0
  for (t in (T_train + 1):Tt) {
    y_prev <- vecM(Y_arr[, , t - 1])
    y_true <- vecM(Y_arr[, , t])
    y_pred <- as.vector(Phi_hat %*% y_prev)
    SSE <- SSE + sum((y_true - y_pred)^2)
  }
  MSFE_test <- SSE / (T_test * G * N)
  
  ## 8) F1（用 PIP > 0.5）
  A_true01 <- to_support01(A_true, 1e-12, exclude_diag = FALSE)
  B_true01 <- to_support01(B_true, 1e-12, exclude_diag = FALSE)
  A_est01  <- pip_to_indicator(PIP_A, 0.5, exclude_diag = FALSE)
  B_est01  <- pip_to_indicator(PIP_B, 0.5, exclude_diag = FALSE)
  
  resA <- prf(A_true01, A_est01)
  resB <- prf(B_true01, B_est01)
  
  TP_sum <- resA["TP"] + resB["TP"]
  FP_sum <- resA["FP"] + resB["FP"]
  FN_sum <- resA["FN"] + resB["FN"]
  
  prec_micro <- if ((TP_sum + FP_sum) == 0) 0 else TP_sum / (TP_sum + FP_sum)
  rec_micro  <- if ((TP_sum + FN_sum) == 0) 0 else TP_sum / (TP_sum + FN_sum)
  f1_micro   <- if ((prec_micro + rec_micro) == 0) 0 else 2 * prec_micro * rec_micro / (prec_micro + rec_micro)
  f1_macro   <- mean(c(resA["F1"], resB["F1"]))
  
  ## 9) MCSE / ESS diagnostics（只看 A_hat / B_hat 非零係數）
  A_chain <- A_keep[idx_post, , , drop = FALSE]
  B_chain <- B_keep[idx_post, , , drop = FALSE]
  
  skipA <- (abs(A_hat) <= 1e-12)
  skipB <- (abs(B_hat) <= 1e-12)
  
  diagA <- if (sum(!skipA) > 0) mcse_ess_mat(A_chain, skipA, method = mcse_method) else NULL
  diagB <- if (sum(!skipB) > 0) mcse_ess_mat(B_chain, skipB, method = mcse_method) else NULL
  
  n_bad_A <- 0L
  n_bad_B <- 0L
  
  if (!is.null(diagA)) {
    badA <- which(!diagA$skipped & is.finite(diagA$se) & (diagA$se > thr_mcse), arr.ind = TRUE)
    n_bad_A <- if (length(badA) > 0) nrow(badA) else 0L
  }
  if (!is.null(diagB)) {
    badB <- which(!diagB$skipped & is.finite(diagB$se) & (diagB$se > thr_mcse), arr.ind = TRUE)
    n_bad_B <- if (length(badB) > 0) nrow(badB) else 0L
  }
  
  n_bad_total <- n_bad_A + n_bad_B
  
  t_end <- Sys.time()
  runtime_sec <- as.numeric(difftime(t_end, t_start, units = "secs"))
  
  list(
    seed = seed,
    status = "ok",
    mse_A = MSE_A,
    mse_B = MSE_B,
    mse_Phi = MSE_Phi,
    msfe_test = MSFE_test,
    f1_A = as.numeric(resA["F1"]),
    f1_B = as.numeric(resB["F1"]),
    f1_micro = as.numeric(f1_micro),
    f1_macro = as.numeric(f1_macro),
    runtime_sec = runtime_sec,
    n_bad_A = n_bad_A,
    n_bad_B = n_bad_B,
    n_bad_total = n_bad_total,
    thr_mcse = thr_mcse,
    K_outer = K_outer,
    burnin_outer = burnin_outer,
    warm_iter = warm_iter,
    T_total = Tt,
    T_train = T_train,
    T_test = T_test,
    tauA_diag = tauA_diag,
    tauA_off  = tauA_off,
    tauB_diag = tauB_diag,
    tauB_off  = tauB_off,
    rhoA = rhoA,
    thetaA = thetaA,
    rhoB = rhoB,
    thetaB = thetaB,
    mcse_method = mcse_method,
    error_msg = ""
  )
}

###############################################################################
## 7) 主程式：可中斷續跑（已完成 seed 自動跳過）
###############################################################################
seeds_run <- seeds_all

if (file.exists(out_csv)) {
  old <- tryCatch(read.csv(out_csv), error = function(e) NULL)
  if (!is.null(old) && "seed" %in% names(old)) {
    done <- unique(old$seed)
    seeds_run <- setdiff(seeds_all, done)
    cat("偵測到既有結果檔：已完成 seeds =", length(done),
        "；待跑 =", length(seeds_run), "\n")
  }
}

if (length(seeds_run) == 0) {
  cat("全部 seeds 都已完成，無需再跑。\n")
} else {
  for (sd in seeds_run) {
    cat("\n==================== seed", sd, "====================\n")
    
    res <- tryCatch(
      run_one_seed(
        seed = sd,
        G = G, N = N, Tt = Tt, T_train = T_train, T_test = T_test, burn = burn,
        K_outer = K_outer, burnin_outer = burnin_outer, warm_iter = warm_iter,
        tauA_diag = tauA_diag, tauA_off = tauA_off,
        tauB_diag = tauB_diag, tauB_off = tauB_off,
        rhoA = rhoA, thetaA = thetaA,
        rhoB = rhoB, thetaB = thetaB,
        seg_idx_A = seg_idx_A,
        seg_idx_B = seg_idx_B,
        thr_mcse = thr_mcse,
        mcse_method = mcse_method,
        true_par = true_par,
        verbose_every = verbose_every,
        verbose = TRUE
      ),
      error = function(e) {
        list(
          seed = sd,
          status = "error",
          mse_A = NA_real_,
          mse_B = NA_real_,
          mse_Phi = NA_real_,
          msfe_test = NA_real_,
          f1_A = NA_real_,
          f1_B = NA_real_,
          f1_micro = NA_real_,
          f1_macro = NA_real_,
          runtime_sec = NA_real_,
          n_bad_A = NA_integer_,
          n_bad_B = NA_integer_,
          n_bad_total = NA_integer_,
          thr_mcse = thr_mcse,
          K_outer = K_outer,
          burnin_outer = burnin_outer,
          warm_iter = warm_iter,
          T_total = Tt,
          T_train = T_train,
          T_test = T_test,
          tauA_diag = tauA_diag,
          tauA_off  = tauA_off,
          tauB_diag = tauB_diag,
          tauB_off  = tauB_off,
          rhoA = rhoA,
          thetaA = thetaA,
          rhoB = rhoB,
          thetaB = thetaB,
          mcse_method = mcse_method,
          error_msg = conditionMessage(e)
        )
      }
    )
    
    df_row <- as.data.frame(res, stringsAsFactors = FALSE)
    append_row_csv(df_row, out_csv)
    cat("seed", sd, "已寫入 ->", out_csv, "\n")
    
    rm(res, df_row)
    gc()
  }
  
  cat("\n全部 seeds（或剩餘 seeds）已跑完。\n")
}

###############################################################################
## 8) 跑完後可選擇看 summary
###############################################################################
if (file.exists(out_csv)) {
  ans <- tryCatch(read.csv(out_csv, stringsAsFactors = FALSE), error = function(e) NULL)
  if (!is.null(ans)) {
    ok <- ans[ans$status == "ok", , drop = FALSE]
    cat("\n==================== summary ====================\n")
    cat("總列數 =", nrow(ans), "\n")
    cat("成功 seeds =", nrow(ok), "\n")
    cat("失敗 seeds =", sum(ans$status != "ok"), "\n")
    
    if (nrow(ok) > 0) {
      summ <- data.frame(
        metric = c("mse_A", "mse_B", "mse_Phi", "msfe_test",
                   "f1_A", "f1_B", "f1_micro", "f1_macro",
                   "runtime_sec", "n_bad_A", "n_bad_B", "n_bad_total"),
        mean = c(
          mean(ok$mse_A, na.rm = TRUE),
          mean(ok$mse_B, na.rm = TRUE),
          mean(ok$mse_Phi, na.rm = TRUE),
          mean(ok$msfe_test, na.rm = TRUE),
          mean(ok$f1_A, na.rm = TRUE),
          mean(ok$f1_B, na.rm = TRUE),
          mean(ok$f1_micro, na.rm = TRUE),
          mean(ok$f1_macro, na.rm = TRUE),
          mean(ok$runtime_sec, na.rm = TRUE),
          mean(ok$n_bad_A, na.rm = TRUE),
          mean(ok$n_bad_B, na.rm = TRUE),
          mean(ok$n_bad_total, na.rm = TRUE)
        ),
        sd = c(
          sd(ok$mse_A, na.rm = TRUE),
          sd(ok$mse_B, na.rm = TRUE),
          sd(ok$mse_Phi, na.rm = TRUE),
          sd(ok$msfe_test, na.rm = TRUE),
          sd(ok$f1_A, na.rm = TRUE),
          sd(ok$f1_B, na.rm = TRUE),
          sd(ok$f1_micro, na.rm = TRUE),
          sd(ok$f1_macro, na.rm = TRUE),
          sd(ok$runtime_sec, na.rm = TRUE),
          sd(ok$n_bad_A, na.rm = TRUE),
          sd(ok$n_bad_B, na.rm = TRUE),
          sd(ok$n_bad_total, na.rm = TRUE)
        )
      )
      print(summ, row.names = FALSE)
    }
  }
}
