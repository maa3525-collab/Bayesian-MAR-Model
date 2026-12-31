###############################################################################
## RUN 100 SEEDS : MAR(1) HYBRID EM SIMULATION
## SCENARIO:
## - TRUE A matrix has GROUP structure
## - TRUE B matrix has NO GROUP structure
## - Estimator:
##     A side: GROUP-WISE EM
##     B side: COMPONENT-WISE EM
## - A side: first 6 variables as one group, others singleton
## - B side: component-wise update, no grouped block decision
## - tau1 only, exact-zero spike
## - Metrics: MSE_A, MSE_B, MSE_Phi, MSFE, F1 scores, runtime
## - Resume: skip seeds already in CSV
###############################################################################

options(stringsAsFactors = FALSE)

###############################################################################
## USER SETTINGS
###############################################################################
seeds   <- 1:100
out_csv <- "mar_100seeds_results_HYBRID_Agroup_Bcomponent_EM_AtrueGroup_BtrueNoGroup.csv"

## Simulation setting
T_total <- 300
T_train <- 160

## EM settings
outer_maxit   <- 60
inner_maxit   <- 50
tol_outer     <- 1e-4
tol_inner     <- 1e-4
n_init        <- 5
verbose_every <- 10

## GROUP-WISE EM prior settings
## 你原本 simulation MCMC 是 tau1_diag = tau1_off = 4
## 這裡 groupwise EM 只有 tau1，所以用 4 對齊 simulation
tau1A <- 4
tau1B <- 4

alphaA <- 1
alphaB <- 1
pip_cut <- 0.5

###############################################################################
## PACKAGES
###############################################################################
suppressPackageStartupMessages({
  library(MASS)
  library(Matrix)
})

###############################################################################
## BASIC HELPERS
###############################################################################
safe_chol <- function(S, jitter_seq = c(0, 1e-10, 1e-8, 1e-6, 1e-4, 1e-2)) {
  p <- nrow(S)
  for (jj in jitter_seq) {
    out <- tryCatch(chol(S + jj * diag(p)), error = function(e) NULL)
    if (!is.null(out)) return(out)
  }
  stop("safe_chol() failed: matrix may not be SPD.")
}

cond_params <- function(S, i, jitter = 1e-10) {
  p <- nrow(S)
  idx <- setdiff(1:p, i)
  
  if (length(idx) == 0) {
    return(list(w = numeric(0), idx = integer(0), sig2 = as.numeric(S[i, i])))
  }
  
  S_oo <- S[idx, idx, drop = FALSE]
  s_oi <- S[idx, i, drop = FALSE]
  S_oo <- 0.5 * (S_oo + t(S_oo)) + jitter * diag(nrow(S_oo))
  
  w <- as.numeric(solve(S_oo, s_oi))
  sig2 <- as.numeric(S[i, i] - crossprod(s_oi, solve(S_oo, s_oi)))
  
  if (!is.finite(sig2) || sig2 <= 1e-12) sig2 <- 1e-12
  
  list(w = w, idx = idx, sig2 = sig2)
}

logdet_spd <- function(S, jitter_seq = c(0, 1e-12, 1e-10, 1e-8, 1e-6)) {
  for (jj in jitter_seq) {
    R <- tryCatch(chol(S + jj * diag(nrow(S))), error = function(e) NULL)
    if (!is.null(R)) return(2 * sum(log(diag(R))))
  }
  stop("logdet_spd: chol failed")
}

solve_spd <- function(S, b, jitter_seq = c(0, 1e-12, 1e-10, 1e-8, 1e-6)) {
  for (jj in jitter_seq) {
    R <- tryCatch(chol(S + jj * diag(nrow(S))), error = function(e) NULL)
    if (!is.null(R)) {
      y <- forwardsolve(t(R), b)
      x <- backsolve(R, y)
      return(x)
    }
  }
  stop("solve_spd: chol failed")
}

quadform_inv_spd <- function(S, x) {
  sol <- solve_spd(S, x)
  as.numeric(crossprod(x, sol))
}

inv_spd <- function(S) {
  chol2inv(safe_chol(S))
}

plogis_clip <- function(x) {
  plogis(pmax(pmin(x, 700), -700))
}

iw_mode <- function(S, df) {
  p <- nrow(S)
  out <- S / (df + p + 1)
  out <- 0.5 * (out + t(out))
  out + 1e-8 * diag(p)
}

###############################################################################
## GROUP HELPERS
###############################################################################
build_sim_groups <- function(G, N, A_core = 1:6, B_core = 1:7) {
  ## A: first 6 as one group, rest singleton
  seg_idx_A <- list(core_A = A_core)
  rest_A <- setdiff(seq_len(G), A_core)
  if (length(rest_A) > 0) {
    for (ii in rest_A) {
      seg_idx_A[[paste0("sg_A_", ii)]] <- ii
    }
  }
  
  ## B: first 7 as one group, rest singleton
  seg_idx_B <- list(core_B = B_core)
  rest_B <- setdiff(seq_len(N), B_core)
  if (length(rest_B) > 0) {
    for (ii in rest_B) {
      seg_idx_B[[paste0("sg_B_", ii)]] <- ii
    }
  }
  
  list(seg_idx_A = seg_idx_A, seg_idx_B = seg_idx_B)
}

count_total_decisions <- function(p_dim, seg_idx) {
  total <- 0L
  
  for (i in 1:p_dim) {
    ## diagonal decision
    total <- total + 1L
    
    ## each non-empty off-block is one decision
    total <- total + sum(vapply(seg_idx, function(blk) {
      length(setdiff(blk, i)) > 0
    }, logical(1)))
  }
  
  total
}

###############################################################################
## GROUP-WISE EM : A SIDE
###############################################################################
em_A_groupwise_tau1 <- function(Y1, X1, Sig_r, Phi_init, si,
                                seg_idx_A,
                                tau1 = 4,
                                alpha = 1, beta = NULL,
                                maxit = 50, tol = 1e-4,
                                nu0 = NULL,
                                pip_cut = 0.5,
                                verbose = FALSE) {
  G <- nrow(Y1)
  Qobs <- ncol(Y1)
  
  if (is.null(beta)) beta <- G - 1
  if (is.null(nu0))  nu0  <- G + 2
  
  XtX <- crossprod(t(X1))
  S0  <- diag(G) / G
  
  Phi <- Phi_init
  
  ## theta = inclusion probability
  theta <- alpha / (alpha + beta)
  theta <- min(max(theta, 1e-6), 1 - 1e-6)
  
  PIP_mat <- matrix(0, G, G)
  total_decisions <- count_total_decisions(G, seg_idx_A)
  
  for (it in 1:maxit) {
    Phi_old   <- Phi
    PIP_old   <- PIP_mat
    theta_old <- theta
    
    E_all <- Y1 - Phi %*% X1
    sum_p <- 0
    
    for (g in 1:G) {
      cp <- cond_params(Sig_r, g)
      w         <- cp$w
      idx       <- cp$idx
      sig2_star <- cp$sig2
      
      adj <- if (length(idx) > 0) {
        as.numeric(t(w) %*% E_all[idx, , drop = FALSE])
      } else {
        rep(0, Qobs)
      }
      
      yy <- as.numeric(Y1[g, ] - adj)
      
      #########################################################################
      ## diagonal update
      #########################################################################
      r_diag <- yy - as.numeric(Phi[g, ] %*% X1) +
        Phi[g, g] * as.numeric(X1[g, ])
      
      xj  <- as.numeric(X1[g, ])
      Sx  <- XtX[g, g]
      Sxd <- sum(xj * r_diag)
      
      v_star <- tau1^2 * sig2_star / (sig2_star + tau1^2 * Sx)
      v_star <- max(v_star, 1e-12)
      m_star <- tau1^2 * Sxd / (sig2_star + tau1^2 * Sx)
      
      logBF_diag <- 0.5 * (log(v_star) - log(tau1^2)) +
        m_star^2 / (2 * v_star)
      
      logit_diag <- log(theta / (1 - theta)) + logBF_diag
      p_diag <- plogis_clip(logit_diag)
      
      Phi[g, g] <- p_diag * m_star
      PIP_mat[g, g] <- p_diag
      sum_p <- sum_p + p_diag
      
      #########################################################################
      ## off-diagonal block update
      #########################################################################
      for (blk in seg_idx_A) {
        group <- setdiff(blk, g)
        if (length(group) == 0) next
        
        r0 <- yy - as.numeric(Phi[g, ] %*% X1) +
          as.numeric(Phi[g, group, drop = FALSE] %*% X1[group, , drop = FALSE])
        
        XG  <- X1[group, , drop = FALSE]
        Gxx <- XG %*% t(XG)
        gz  <- XG %*% matrix(r0, ncol = 1)
        
        Tprior <- diag(tau1^2, length(group))
        Vinv   <- diag(1 / tau1^2, length(group))
        
        Prec <- Gxx / sig2_star + Vinv
        Vpost <- tryCatch(
          solve(Prec),
          error = function(e) solve(Prec + 1e-10 * diag(nrow(Prec)))
        )
        Vpost <- 0.5 * (Vpost + t(Vpost))
        mpost <- Vpost %*% (gz / sig2_star)
        
        logBF_blk <- 0.5 * (logdet_spd(Vpost) - logdet_spd(Tprior)) +
          0.5 * quadform_inv_spd(Vpost, mpost)
        
        logit_blk <- log(theta / (1 - theta)) + logBF_blk
        p_blk <- plogis_clip(logit_blk)
        
        Phi[g, group] <- as.numeric(p_blk * mpost)
        PIP_mat[g, group] <- p_blk
        
        ## 注意：一整個 block 只算一個 decision
        sum_p <- sum_p + p_blk
      }
      
      E_all[g, ] <- as.numeric(Y1[g, ] - Phi[g, ] %*% X1)
    }
    
    ## covariance update
    E1 <- Y1 - Phi %*% X1
    Scale_post <- si * S0 + E1 %*% t(E1)
    Sig_r <- iw_mode(Scale_post, nu0 + Qobs)
    
    ## theta update
    theta <- (sum_p + alpha) / (total_decisions + alpha + beta)
    theta <- min(max(theta, 1e-6), 1 - 1e-6)
    
    diff_phi   <- max(abs(Phi - Phi_old))
    diff_pip   <- max(abs(PIP_mat - PIP_old))
    diff_theta <- abs(theta - theta_old)
    
    if (verbose) {
      cat(sprintf("[A-GW-EM] iter=%d diff_phi=%.6e diff_pip=%.6e theta=%.6f\n",
                  it, diff_phi, diff_pip, theta))
    }
    
    if (max(diff_phi, diff_pip, diff_theta) < tol) break
  }
  
  indicator <- 1L * (PIP_mat > pip_cut)
  A_hat <- Phi * indicator
  
  list(
    A_hat      = A_hat,
    A_raw      = Phi,
    A_median   = A_hat,
    PIP        = PIP_mat,
    indicator  = indicator,
    Sig_r_last = Sig_r,
    theta_last = theta,
    n_iter     = it
  )
}

###############################################################################
## GROUP-WISE EM : B SIDE
###############################################################################
em_B_groupwise_tau1 <- function(Y2, X2, Sig_c, Phi_init, si,
                                seg_idx_B,
                                tau1 = 4,
                                alpha = 1, beta = NULL,
                                maxit = 50, tol = 1e-4,
                                nu0 = NULL,
                                pip_cut = 0.5,
                                verbose = FALSE) {
  N <- nrow(Y2)
  Qobs <- ncol(Y2)
  
  if (is.null(beta)) beta <- N - 1
  if (is.null(nu0))  nu0  <- N + 2
  
  XtX <- crossprod(t(X2))
  S0  <- diag(N) / N
  
  Phi <- Phi_init
  
  ## theta = inclusion probability
  theta <- alpha / (alpha + beta)
  theta <- min(max(theta, 1e-6), 1 - 1e-6)
  
  PIP_mat <- matrix(0, N, N)
  total_decisions <- count_total_decisions(N, seg_idx_B)
  
  for (it in 1:maxit) {
    Phi_old   <- Phi
    PIP_old   <- PIP_mat
    theta_old <- theta
    
    E_all <- Y2 - Phi %*% X2
    sum_p <- 0
    
    for (n in 1:N) {
      cp <- cond_params(Sig_c, n)
      w         <- cp$w
      idx       <- cp$idx
      sig2_star <- cp$sig2
      
      adj <- if (length(idx) > 0) {
        as.numeric(t(w) %*% E_all[idx, , drop = FALSE])
      } else {
        rep(0, Qobs)
      }
      
      yy <- as.numeric(Y2[n, ] - adj)
      
      #########################################################################
      ## diagonal update
      #########################################################################
      r_diag <- yy - as.numeric(Phi[n, ] %*% X2) +
        Phi[n, n] * as.numeric(X2[n, ])
      
      xj  <- as.numeric(X2[n, ])
      Sx  <- XtX[n, n]
      Sxd <- sum(xj * r_diag)
      
      v_star <- tau1^2 * sig2_star / (sig2_star + tau1^2 * Sx)
      v_star <- max(v_star, 1e-12)
      m_star <- tau1^2 * Sxd / (sig2_star + tau1^2 * Sx)
      
      logBF_diag <- 0.5 * (log(v_star) - log(tau1^2)) +
        m_star^2 / (2 * v_star)
      
      logit_diag <- log(theta / (1 - theta)) + logBF_diag
      p_diag <- plogis_clip(logit_diag)
      
      Phi[n, n] <- p_diag * m_star
      PIP_mat[n, n] <- p_diag
      sum_p <- sum_p + p_diag
      
      #########################################################################
      ## off-diagonal block update
      #########################################################################
      for (blk in seg_idx_B) {
        group <- setdiff(blk, n)
        if (length(group) == 0) next
        
        r0 <- yy - as.numeric(Phi[n, ] %*% X2) +
          as.numeric(Phi[n, group, drop = FALSE] %*% X2[group, , drop = FALSE])
        
        XG  <- X2[group, , drop = FALSE]
        Gxx <- XG %*% t(XG)
        gz  <- XG %*% matrix(r0, ncol = 1)
        
        Tprior <- diag(tau1^2, length(group))
        Vinv   <- diag(1 / tau1^2, length(group))
        
        Prec <- Gxx / sig2_star + Vinv
        Vpost <- tryCatch(
          solve(Prec),
          error = function(e) solve(Prec + 1e-10 * diag(nrow(Prec)))
        )
        Vpost <- 0.5 * (Vpost + t(Vpost))
        mpost <- Vpost %*% (gz / sig2_star)
        
        logBF_blk <- 0.5 * (logdet_spd(Vpost) - logdet_spd(Tprior)) +
          0.5 * quadform_inv_spd(Vpost, mpost)
        
        logit_blk <- log(theta / (1 - theta)) + logBF_blk
        p_blk <- plogis_clip(logit_blk)
        
        Phi[n, group] <- as.numeric(p_blk * mpost)
        PIP_mat[n, group] <- p_blk
        
        ## 注意：一整個 block 只算一個 decision
        sum_p <- sum_p + p_blk
      }
      
      E_all[n, ] <- as.numeric(Y2[n, ] - Phi[n, ] %*% X2)
    }
    
    ## covariance update
    E2 <- Y2 - Phi %*% X2
    Scale_post <- si * S0 + E2 %*% t(E2)
    Sig_c <- iw_mode(Scale_post, nu0 + Qobs)
    
    ## theta update
    theta <- (sum_p + alpha) / (total_decisions + alpha + beta)
    theta <- min(max(theta, 1e-6), 1 - 1e-6)
    
    diff_phi   <- max(abs(Phi - Phi_old))
    diff_pip   <- max(abs(PIP_mat - PIP_old))
    diff_theta <- abs(theta - theta_old)
    
    if (verbose) {
      cat(sprintf("[B-GW-EM] iter=%d diff_phi=%.6e diff_pip=%.6e theta=%.6f\n",
                  it, diff_phi, diff_pip, theta))
    }
    
    if (max(diff_phi, diff_pip, diff_theta) < tol) break
  }
  
  indicator <- 1L * (PIP_mat > pip_cut)
  B_hat <- Phi * indicator
  
  list(
    B_hat      = B_hat,
    B_raw      = Phi,
    B_median   = B_hat,
    PIP        = PIP_mat,
    indicator  = indicator,
    Sig_c_last = Sig_c,
    theta_last = theta,
    n_iter     = it
  )
}

###############################################################################
## COMPONENT-WISE EM : B SIDE
## - Used in the hybrid estimator:
##     A side = group-wise EM
##     B side = component-wise EM
###############################################################################
em_B_componentwise_tau1 <- function(Y2, X2, Sig_c, Phi_init, si,
                                    tau1 = 4,
                                    alpha = 1, beta = NULL,
                                    maxit = 50, tol = 1e-4,
                                    nu0 = NULL,
                                    pip_cut = 0.5,
                                    verbose = FALSE) {
  N <- nrow(Y2)
  Qobs <- ncol(Y2)
  
  if (is.null(beta)) beta <- N - 1
  if (is.null(nu0))  nu0  <- N + 2
  
  XtX <- crossprod(t(X2))
  S0  <- diag(N) / N
  
  Phi <- Phi_init
  
  ## theta = inclusion probability
  theta <- alpha / (alpha + beta)
  theta <- min(max(theta, 1e-6), 1 - 1e-6)
  
  PIP_mat <- matrix(0, N, N)
  total_decisions <- N^2
  
  for (it in 1:maxit) {
    Phi_old   <- Phi
    PIP_old   <- PIP_mat
    theta_old <- theta
    
    E_all <- Y2 - Phi %*% X2
    sum_p <- 0
    
    for (n in 1:N) {
      cp <- cond_params(Sig_c, n)
      w         <- cp$w
      idx       <- cp$idx
      sig2_star <- cp$sig2
      
      adj <- if (length(idx) > 0) {
        as.numeric(t(w) %*% E_all[idx, , drop = FALSE])
      } else {
        rep(0, Qobs)
      }
      
      yy <- as.numeric(Y2[n, ] - adj)
      r  <- yy - as.numeric(Phi[n, ] %*% X2)
      
      for (j in 1:N) {
        xj <- as.numeric(X2[j, ])
        d  <- r + Phi[n, j] * xj
        
        Sx  <- XtX[j, j]
        Sxd <- sum(xj * d)
        
        v_star <- tau1^2 * sig2_star / (sig2_star + tau1^2 * Sx)
        v_star <- max(v_star, 1e-12)
        m_star <- tau1^2 * Sxd / (sig2_star + tau1^2 * Sx)
        
        logBF <- 0.5 * (log(v_star) - log(tau1^2)) +
          m_star^2 / (2 * v_star)
        
        logit_p <- log(theta / (1 - theta)) + logBF
        p1 <- plogis_clip(logit_p)
        
        ## soft EM update
        Phi[n, j] <- p1 * m_star
        PIP_mat[n, j] <- p1
        sum_p <- sum_p + p1
        
        r <- d - Phi[n, j] * xj
      }
      
      E_all[n, ] <- as.numeric(Y2[n, ] - Phi[n, ] %*% X2)
    }
    
    ## covariance update
    E2 <- Y2 - Phi %*% X2
    Scale_post <- si * S0 + E2 %*% t(E2)
    Sig_c <- iw_mode(Scale_post, nu0 + Qobs)
    
    ## theta update
    theta <- (sum_p + alpha) / (total_decisions + alpha + beta)
    theta <- min(max(theta, 1e-6), 1 - 1e-6)
    
    diff_phi   <- max(abs(Phi - Phi_old))
    diff_pip   <- max(abs(PIP_mat - PIP_old))
    diff_theta <- abs(theta - theta_old)
    
    if (verbose) {
      cat(sprintf("[B-CW-EM] iter=%d diff_phi=%.6e diff_pip=%.6e theta=%.6f\n",
                  it, diff_phi, diff_pip, theta))
    }
    
    if (max(diff_phi, diff_pip, diff_theta) < tol) break
  }
  
  indicator <- 1L * (PIP_mat > pip_cut)
  B_hat <- Phi * indicator
  
  list(
    B_hat      = B_hat,
    B_raw      = Phi,
    B_median   = B_hat,
    PIP        = PIP_mat,
    indicator  = indicator,
    Sig_c_last = Sig_c,
    theta_last = theta,
    n_iter     = it
  )
}


###############################################################################
## FIT : MAR(1) HYBRID EM FOR SIMULATION
###############################################################################
fit_mar1_groupwise_em_sim <- function(Y_train_arr,
                                      seg_idx_A,
                                      seg_idx_B = NULL,
                                      outer_maxit = 60,
                                      inner_maxit = 50,
                                      tol_outer = 1e-4,
                                      tol_inner = 1e-4,
                                      tau1A = 4,
                                      tau1B = 4,
                                      alphaA = 1,
                                      alphaB = 1,
                                      pip_cut = 0.5,
                                      n_init = 5,
                                      verbose_every = 10) {
  G <- dim(Y_train_arr)[1]
  N <- dim(Y_train_arr)[2]
  Tt <- dim(Y_train_arr)[3]
  
  stopifnot(Tt >= 2)
  
  Q_train <- Tt - 1
  si <- (G + N) / 2
  
  ## raw train matrices for MAR(1)
  Y1_raw <- matrix(aperm(Y_train_arr[, , 2:Tt],     c(1, 2, 3)), nrow = G)
  X1_raw <- matrix(aperm(Y_train_arr[, , 1:(Tt-1)], c(1, 2, 3)), nrow = G)
  
  Y2_raw <- matrix(aperm(Y_train_arr[, , 2:Tt],     c(2, 1, 3)), nrow = N)
  X2_raw <- matrix(aperm(Y_train_arr[, , 1:(Tt-1)], c(2, 1, 3)), nrow = N)
  
  A_cur <- diag(G)
  B_cur <- diag(N)
  Sig_r_cur <- diag(G)
  Sig_c_cur <- diag(N)
  
  PIP_A <- matrix(0, G, G)
  PIP_B <- matrix(0, N, N)
  
  rescale_pair <- function(A, B) {
    normA <- sqrt(sum(A^2))
    normB <- sqrt(sum(B^2))
    
    if (normA < .Machine$double.eps || normB < .Machine$double.eps) {
      return(list(A = A, B = B))
    }
    
    f1 <- (normB / normA)^(1/2)
    f2 <- 1 / f1
    
    list(A = f1 * A, B = f2 * B)
  }
  
  rescale_S <- function(Sr, Sc) {
    normA <- sqrt(sum(Sr^2))
    normB <- sqrt(sum(Sc^2))
    
    if (normA < .Machine$double.eps || normB < .Machine$double.eps) {
      return(list(Sr = Sr, Sc = Sc))
    }
    
    f1 <- (normB / normA)^(1/2)
    f2 <- 1 / f1
    
    list(Sr = f1 * Sr, Sc = f2 * Sc)
  }
  
  update_si <- function(Sig_r, Sig_c) {
    vv1 <- 0.5 * (G * (G + 2) + N * (N + 2)) + 1
    
    invSr <- inv_spd(Sig_r)
    invSc <- inv_spd(Sig_c)
    
    vv2 <- 0.5 * (sum(diag(invSr)) / G) +
      0.5 * (sum(diag(invSc)) / N) + 1
    
    rgamma(1, vv1, vv2)
  }
  
  make_train_mats <- function(A_cur, B_cur, Sig_r, Sig_c) {
    Q <- Q_train
    
    ###########################################################################
    ## A-step: whiten by Sig_c
    ###########################################################################
    Y1_arr <- array(Y1_raw, dim = c(G, N, Q))
    X1_arr <- array(X1_raw, dim = c(G, N, Q))
    
    Lc_inv <- solve(safe_chol(Sig_c))
    LcT    <- t(Lc_inv)
    Bt     <- t(B_cur)
    
    for (tt in 1:Q) {
      Y1_arr[, , tt] <- Y1_arr[, , tt] %*% LcT
      
      X1_arr[, , tt] <- X1_arr[, , tt] %*% Bt
      X1_arr[, , tt] <- X1_arr[, , tt] %*% LcT
    }
    
    X1 <- matrix(aperm(X1_arr, c(1, 2, 3)), nrow = G)
    Y1 <- matrix(aperm(Y1_arr, c(1, 2, 3)), nrow = G)
    
    ###########################################################################
    ## B-step: whiten by Sig_r
    ###########################################################################
    Y2_arr <- array(Y2_raw, dim = c(N, G, Q))
    X2_arr <- array(X2_raw, dim = c(N, G, Q))
    
    Lr_inv <- solve(safe_chol(Sig_r))
    LrT    <- t(Lr_inv)
    At     <- t(A_cur)
    
    for (tt in 1:Q) {
      Y2_arr[, , tt] <- Y2_arr[, , tt] %*% LrT
      
      X2_arr[, , tt] <- X2_arr[, , tt] %*% At
      X2_arr[, , tt] <- X2_arr[, , tt] %*% LrT
    }
    
    X2 <- matrix(aperm(X2_arr, c(1, 2, 3)), nrow = N)
    Y2 <- matrix(aperm(Y2_arr, c(1, 2, 3)), nrow = N)
    
    list(X1 = X1, Y1 = Y1, X2 = X2, Y2 = Y2)
  }
  
  ###########################################################################
  ## Warm start
  ###########################################################################
  for (kk in 1:n_init) {
    tmp <- make_train_mats(A_cur, B_cur, Sig_r_cur, Sig_c_cur)
    
    fitA <- em_A_groupwise_tau1(
      Y1 = tmp$Y1,
      X1 = tmp$X1,
      Sig_r = Sig_r_cur,
      Phi_init = A_cur,
      si = si,
      seg_idx_A = seg_idx_A,
      tau1 = tau1A,
      alpha = alphaA,
      maxit = 10,
      tol = tol_inner,
      pip_cut = pip_cut,
      verbose = FALSE
    )
    
    A_cur <- fitA$A_raw
    Sig_r_cur <- fitA$Sig_r_last
    PIP_A <- fitA$PIP
    
    tmp <- make_train_mats(A_cur, B_cur, Sig_r_cur, Sig_c_cur)
    
    fitB <- em_B_componentwise_tau1(
      Y2 = tmp$Y2,
      X2 = tmp$X2,
      Sig_c = Sig_c_cur,
      Phi_init = B_cur,
      si = si,
      tau1 = tau1B,
      alpha = alphaB,
      maxit = 10,
      tol = tol_inner,
      pip_cut = pip_cut,
      verbose = FALSE
    )
    
    B_cur <- fitB$B_raw
    Sig_c_cur <- fitB$Sig_c_last
    PIP_B <- fitB$PIP
    
    si <- update_si(Sig_r_cur, Sig_c_cur)
    
    sc <- rescale_pair(A_cur, B_cur)
    A_cur <- sc$A
    B_cur <- sc$B
    
    sS <- rescale_S(Sig_r_cur, Sig_c_cur)
    Sig_r_cur <- sS$Sr
    Sig_c_cur <- sS$Sc
  }
  
  ###########################################################################
  ## Outer alternating EM
  ###########################################################################
  t0 <- Sys.time()
  cpu0 <- proc.time()
  
  converged <- FALSE
  diff_outer_last <- NA_real_
  
  for (k in 1:outer_maxit) {
    A_old <- A_cur
    B_old <- B_cur
    
    tmp <- make_train_mats(A_cur, B_cur, Sig_r_cur, Sig_c_cur)
    
    fitA <- em_A_groupwise_tau1(
      Y1 = tmp$Y1,
      X1 = tmp$X1,
      Sig_r = Sig_r_cur,
      Phi_init = A_cur,
      si = si,
      seg_idx_A = seg_idx_A,
      tau1 = tau1A,
      alpha = alphaA,
      maxit = inner_maxit,
      tol = tol_inner,
      pip_cut = pip_cut,
      verbose = FALSE
    )
    
    A_cur <- fitA$A_raw
    Sig_r_cur <- fitA$Sig_r_last
    PIP_A <- fitA$PIP
    
    tmp <- make_train_mats(A_cur, B_cur, Sig_r_cur, Sig_c_cur)
    
    fitB <- em_B_componentwise_tau1(
      Y2 = tmp$Y2,
      X2 = tmp$X2,
      Sig_c = Sig_c_cur,
      Phi_init = B_cur,
      si = si,
      tau1 = tau1B,
      alpha = alphaB,
      maxit = inner_maxit,
      tol = tol_inner,
      pip_cut = pip_cut,
      verbose = FALSE
    )
    
    B_cur <- fitB$B_raw
    Sig_c_cur <- fitB$Sig_c_last
    PIP_B <- fitB$PIP
    
    si <- update_si(Sig_r_cur, Sig_c_cur)
    
    sc <- rescale_pair(A_cur, B_cur)
    A_cur <- sc$A
    B_cur <- sc$B
    
    sS <- rescale_S(Sig_r_cur, Sig_c_cur)
    Sig_r_cur <- sS$Sr
    Sig_c_cur <- sS$Sc
    
    diff_outer <- max(abs(A_cur - A_old), abs(B_cur - B_old))
    diff_outer_last <- diff_outer
    
    if (!is.null(verbose_every) && k %% verbose_every == 0) {
      cat(sprintf("outer HYBRID-EM iter = %d, diff_outer = %.6e\n", k, diff_outer))
    }
    
    if (diff_outer < tol_outer) {
      converged <- TRUE
      break
    }
  }
  
  t1 <- Sys.time()
  cpu1 <- proc.time()
  
  A_hat <- A_cur * ifelse(PIP_A > pip_cut, 1, 0)
  B_hat <- B_cur * ifelse(PIP_B > pip_cut, 1, 0)
  
  list(
    A_hat = A_hat,
    B_hat = B_hat,
    
    A_raw = A_cur,
    B_raw = B_cur,
    
    Sig_r_last = Sig_r_cur,
    Sig_c_last = Sig_c_cur,
    
    PIP_A_mean = PIP_A,
    PIP_B_mean = PIP_B,
    
    time_sec = as.numeric(difftime(t1, t0, units = "secs")),
    cpu_sec  = (cpu1 - cpu0)[["elapsed"]],
    
    n_outer_iter = k,
    converged = converged,
    diff_outer_last = diff_outer_last
  )
}

###############################################################################
## DATA GENERATION HELPERS
###############################################################################
make_ar1_cov <- function(p, rho, s = NULL) {
  if (is.null(s)) s <- rep(1, p)
  R <- toeplitz(rho^(0:(p - 1)))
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
  
  K  <- length(core_idx)
  Rn <- length(rest_idx)
  
  if (is.null(s_core)) s_core <- seq(1.35, 1.05, length.out = K)
  if (is.null(s_rest)) s_rest <- seq(0.95, 0.75, length.out = Rn)
  
  S_core <- make_ar1_cov(K, rho = rho_core, s = s_core)
  S_rest <- make_ar1_cov(Rn, rho = rho_rest, s = s_rest)
  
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

## B-side TRUE coefficient matrix with NO GROUP structure
## - diagonal self-lag effects are retained;
## - off-diagonal signals are randomly scattered over the full matrix;
## - no core/rest block, no rest-to-core grouped pattern.
make_sparse_B_nogroup <- function(N,
                                  diag_range = c(0.24, 0.40),
                                  off_density = 0.08,
                                  off_abs_range = c(0.04, 0.12),
                                  signed_offdiag = TRUE,
                                  target_radius = 0.85) {
  B <- matrix(0, N, N)
  diag(B) <- runif(N, diag_range[1], diag_range[2])
  
  off_idx <- which(row(B) != col(B), arr.ind = TRUE)
  n_off <- max(1L, round(off_density * nrow(off_idx)))
  sel <- off_idx[sample(seq_len(nrow(off_idx)), n_off, replace = FALSE), , drop = FALSE]
  
  vals <- runif(n_off, off_abs_range[1], off_abs_range[2])
  if (signed_offdiag) {
    vals <- vals * sample(c(-1, 1), n_off, replace = TRUE)
  }
  B[sel] <- vals
  
  eig_max <- max(Mod(eigen(B, only.values = TRUE)$values))
  if (is.finite(eig_max) && eig_max >= target_radius) {
    B <- (target_radius / eig_max) * B
  }
  
  B
}


###############################################################################
## METRIC HELPERS
###############################################################################
mse_mat <- function(Est, True) mean((Est - True)^2)

vecM <- function(M) as.vector(M)

unvec <- function(v, G, N) {
  matrix(v, nrow = G, ncol = N)
}

to_support01 <- function(M, thr = 1e-12, exclude_diag = FALSE) {
  ind <- abs(M) > thr
  if (exclude_diag) diag(ind) <- FALSE
  storage.mode(ind) <- "integer"
  ind
}

pip_to_indicator <- function(PIP, thr = 0.5, exclude_diag = FALSE) {
  ind <- PIP > thr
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
  F1        <- if ((Precision + Recall) == 0) 0 else {
    2 * Precision * Recall / (Precision + Recall)
  }
  
  c(
    TP = TP,
    FP = FP,
    FN = FN,
    Precision = Precision,
    Recall = Recall,
    F1 = F1
  )
}

###############################################################################
## ONE SEED RUN
###############################################################################
run_one_seed <- function(SEED) {
  set.seed(as.integer(SEED))
  
  ###########################################################################
  ## Dimensions
  ###########################################################################
  G <- 24
  N <- 28
  
  K  <- 6
  Kb <- NA_integer_
  
  ###########################################################################
  ## GROUP STRUCTURE FOR ESTIMATION
  ###########################################################################
  grp_obj <- build_sim_groups(
    G = G,
    N = N,
    A_core = 1:K,
    B_core = integer(0)
  )
  
  seg_idx_A <- grp_obj$seg_idx_A
  
  ## B side is estimated by component-wise EM, so no B group is used.
  seg_idx_B <- NULL
  
  ###########################################################################
  ## TRUE A
  ###########################################################################
  core <- 1:K
  rest <- (K + 1):G
  
  A_true <- matrix(0, G, G)
  
  diag_core <- 0.42
  off_core  <- 0.12
  
  A_true[core, core] <- off_core
  diag(A_true[core, core]) <- diag_core
  
  diag_rest <- 0.30
  A_true[rest, rest] <- 0
  diag(A_true[rest, rest]) <- diag_rest
  
  for (g in rest[-1]) {
    A_true[g, g - 1] <- 0.05
  }
  
  a_core_base <- c(0.18, 0.15, 0.12, 0.10, 0.08, 0.06)
  for (g in rest) {
    A_true[g, core] <- a_core_base * (0.90 + 0.20 * runif(K))
  }
  
  A_true[core, rest] <- 0
  
  eig_max <- max(Mod(eigen(A_true, only.values = TRUE)$values))
  if (eig_max >= 0.98) {
    A_true <- (0.98 / eig_max) * A_true
  }
  
  ###########################################################################
  ## TRUE B : NO GROUP STRUCTURE
  ###########################################################################
  B_true <- make_sparse_B_nogroup(
    N = N,
    diag_range     = c(0.24, 0.40),
    off_density    = 0.08,
    off_abs_range  = c(0.04, 0.12),
    signed_offdiag = TRUE,
    target_radius  = 0.85
  )
  
  ###########################################################################
  ## TRUE COVARIANCE
  ###########################################################################
  COV_A0 <- make_group_cov_A0(
    G = G,
    core_idx = core,
    rho_core = 0.75,
    rho_rest = 0.55,
    eta_cross = 0.06
  )
  
  ## B-side covariance: ordinary AR(1), not group covariance
  COV_B0 <- make_ar1_cov(
    p   = N,
    rho = 0.55,
    s   = seq(1.05, 0.80, length.out = N)
  )
  COV_B0 <- 0.5 * (COV_B0 + t(COV_B0)) + 1e-10 * diag(N)
  
  Phi_true <- kronecker(B_true, A_true)
  Sigma_e  <- kronecker(COV_B0, COV_A0)
  
  ###########################################################################
  ## SIMULATE MAR(1)
  ###########################################################################
  burn <- 200
  m <- G * N
  
  Yvec <- matrix(0, burn + T_total, m)
  Yvec[1, ] <- MASS::mvrnorm(1, rep(0, m), Sigma_e)
  
  for (t in 2:(burn + T_total)) {
    Yvec[t, ] <- Phi_true %*% Yvec[t - 1, ] +
      MASS::mvrnorm(1, rep(0, m), Sigma_e)
  }
  
  Yvec <- Yvec[(burn + 1):(burn + T_total), , drop = FALSE]
  Y_arr <- array(t(Yvec), dim = c(G, N, T_total))
  
  ###########################################################################
  ## ESTIMATION : MAR(1) HYBRID EM, A = GROUP-WISE, B = COMPONENT-WISE
  ###########################################################################
  fit <- fit_mar1_groupwise_em_sim(
    Y_train_arr = Y_arr[, , 1:T_train, drop = FALSE],
    seg_idx_A = seg_idx_A,
    outer_maxit = outer_maxit,
    inner_maxit = inner_maxit,
    tol_outer = tol_outer,
    tol_inner = tol_inner,
    tau1A = tau1A,
    tau1B = tau1B,
    alphaA = alphaA,
    alphaB = alphaB,
    pip_cut = pip_cut,
    n_init = n_init,
    verbose_every = verbose_every
  )
  
  A_hat <- fit$A_hat
  B_hat <- fit$B_hat
  
  PIP_A <- fit$PIP_A_mean
  PIP_B <- fit$PIP_B_mean
  
  ###########################################################################
  ## MSE / MSFE
  ###########################################################################
  MSE_A <- min(
    mse_mat(A_hat, A_true),
    mse_mat(-A_hat, A_true)
  )
  
  MSE_B <- min(
    mse_mat(B_hat, B_true),
    mse_mat(-B_hat, B_true)
  )
  
  Phi_hat <- kronecker(B_hat, A_hat)
  MSE_Phi <- mean((Phi_hat - Phi_true)^2)
  
  T_test <- T_total - T_train
  sq_err_sum <- 0
  
  for (t in (T_train + 1):T_total) {
    Y_prev <- Y_arr[, , t - 1]
    yhat_vec <- Phi_hat %*% vecM(Y_prev)
    Y_hat <- unvec(yhat_vec, G, N)
    
    err <- Y_arr[, , t] - Y_hat
    sq_err_sum <- sq_err_sum + sum(err^2)
  }
  
  MSFE <- sq_err_sum / (T_test * G * N)
  
  ###########################################################################
  ## F1 SCORE
  ###########################################################################
  A_true01 <- to_support01(A_true, thr = 1e-12, exclude_diag = FALSE)
  B_true01 <- to_support01(B_true, thr = 1e-12, exclude_diag = FALSE)
  
  A_est01 <- pip_to_indicator(PIP_A, thr = pip_cut, exclude_diag = FALSE)
  B_est01 <- pip_to_indicator(PIP_B, thr = pip_cut, exclude_diag = FALSE)
  
  resA <- prf(A_true01, A_est01)
  resB <- prf(B_true01, B_est01)
  
  TP_sum <- resA["TP"] + resB["TP"]
  FP_sum <- resA["FP"] + resB["FP"]
  FN_sum <- resA["FN"] + resB["FN"]
  
  prec_micro <- if ((TP_sum + FP_sum) == 0) 0 else TP_sum / (TP_sum + FP_sum)
  rec_micro  <- if ((TP_sum + FN_sum) == 0) 0 else TP_sum / (TP_sum + FN_sum)
  
  f1_micro <- if ((prec_micro + rec_micro) == 0) 0 else {
    2 * prec_micro * rec_micro / (prec_micro + rec_micro)
  }
  
  f1_macro <- mean(c(resA["F1"], resB["F1"]))
  
  ###########################################################################
  ## OUTPUT ROW
  ###########################################################################
  data.frame(
    seed = as.integer(SEED),
    scenario = "A_true_group_B_true_no_group__A_GW_B_CW_EM",
    A_true_structure = "core_rest_group",
    B_true_structure = "random_sparse_no_group",
    A_estimator = "groupwise_EM",
    B_estimator = "componentwise_EM",
    
    G = G,
    N = N,
    
    A_group = "1:6",
    B_group = "none_componentwise",
    
    T_total = T_total,
    T_train = T_train,
    T_test  = T_test,
    
    outer_maxit = outer_maxit,
    inner_maxit = inner_maxit,
    tol_outer = tol_outer,
    tol_inner = tol_inner,
    n_init = n_init,
    
    tau1A = tau1A,
    tau1B = tau1B,
    alphaA = alphaA,
    alphaB = alphaB,
    pip_cut = pip_cut,
    
    MSE_A = MSE_A,
    MSE_B = MSE_B,
    MSE_Phi = MSE_Phi,
    MSFE = MSFE,
    
    F1_A = as.numeric(resA["F1"]),
    F1_B = as.numeric(resB["F1"]),
    F1_micro = as.numeric(f1_micro),
    F1_macro = as.numeric(f1_macro),
    
    n_outer_iter = fit$n_outer_iter,
    converged = fit$converged,
    diff_outer_last = fit$diff_outer_last,
    runtime_sec = fit$time_sec,
    cpu_sec = fit$cpu_sec,
    
    status = "OK",
    error_msg = NA_character_,
    
    stringsAsFactors = FALSE
  )
}

###############################################################################
## CSV APPEND + RESUME
###############################################################################
append_row_csv <- function(df_row, path) {
  if (!file.exists(path)) {
    write.csv(df_row, path, row.names = FALSE)
  } else {
    write.table(
      df_row,
      path,
      sep = ",",
      append = TRUE,
      col.names = FALSE,
      row.names = FALSE
    )
  }
}

done <- integer(0)

if (file.exists(out_csv)) {
  old <- tryCatch(read.csv(out_csv), error = function(e) NULL)
  
  if (!is.null(old) && "seed" %in% names(old)) {
    done <- sort(unique(old$seed))
  }
}

cat("Already done:", length(done), "seeds\n")

###############################################################################
## MAIN LOOP
###############################################################################
for (s in seeds) {
  if (s %in% done) {
    cat(sprintf("[skip] seed=%d already in CSV\n", s))
    next
  }
  
  cat(sprintf("\n==================== seed %d ====================\n", s))
  flush.console()
  
  t0 <- Sys.time()
  
  row <- tryCatch({
    rr <- run_one_seed(SEED = s)
    rr$runtime_total_sec <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
    rr
  }, error = function(e) {
    data.frame(
      seed = as.integer(s),
      scenario = "A_true_group_B_true_no_group__A_GW_B_CW_EM",
      A_true_structure = "core_rest_group",
      B_true_structure = "random_sparse_no_group",
      A_estimator = "groupwise_EM",
      B_estimator = "componentwise_EM",
      
      G = NA_integer_,
      N = NA_integer_,
      
      A_group = "1:6",
      B_group = "none_componentwise",
      
      T_total = T_total,
      T_train = T_train,
      T_test  = T_total - T_train,
      
      outer_maxit = outer_maxit,
      inner_maxit = inner_maxit,
      tol_outer = tol_outer,
      tol_inner = tol_inner,
      n_init = n_init,
      
      tau1A = tau1A,
      tau1B = tau1B,
      alphaA = alphaA,
      alphaB = alphaB,
      pip_cut = pip_cut,
      
      MSE_A = NA_real_,
      MSE_B = NA_real_,
      MSE_Phi = NA_real_,
      MSFE = NA_real_,
      
      F1_A = NA_real_,
      F1_B = NA_real_,
      F1_micro = NA_real_,
      F1_macro = NA_real_,
      
      n_outer_iter = NA_integer_,
      converged = NA,
      diff_outer_last = NA_real_,
      runtime_sec = NA_real_,
      cpu_sec = NA_real_,
      
      status = "ERROR",
      error_msg = conditionMessage(e),
      
      runtime_total_sec = as.numeric(difftime(Sys.time(), t0, units = "secs")),
      
      stringsAsFactors = FALSE
    )
  })
  
  append_row_csv(row, out_csv)
  
  cat(sprintf("[write] seed=%d appended -> %s\n", s, out_csv))
  flush.console()
  
  gc()
}


###############################################################################
## SUMMARY
###############################################################################
cat("\nAll done. Results saved to:", out_csv, "\n")

summarise_results <- function(path, scenario_name) {
  if (!file.exists(path)) return(NULL)
  dd <- read.csv(path)
  dd_ok <- dd[dd$status == "OK", , drop = FALSE]
  if (nrow(dd_ok) == 0) return(NULL)
  
  data.frame(
    scenario = scenario_name,
    n_ok = nrow(dd_ok),
    MSE_A_mean = mean(dd_ok$MSE_A, na.rm = TRUE),
    MSE_A_sd   = sd(dd_ok$MSE_A, na.rm = TRUE),
    MSE_B_mean = mean(dd_ok$MSE_B, na.rm = TRUE),
    MSE_B_sd   = sd(dd_ok$MSE_B, na.rm = TRUE),
    MSE_Phi_mean = mean(dd_ok$MSE_Phi, na.rm = TRUE),
    MSE_Phi_sd   = sd(dd_ok$MSE_Phi, na.rm = TRUE),
    MSFE_mean = mean(dd_ok$MSFE, na.rm = TRUE),
    MSFE_sd   = sd(dd_ok$MSFE, na.rm = TRUE),
    F1_A_mean = mean(dd_ok$F1_A, na.rm = TRUE),
    F1_A_sd   = sd(dd_ok$F1_A, na.rm = TRUE),
    F1_B_mean = mean(dd_ok$F1_B, na.rm = TRUE),
    F1_B_sd   = sd(dd_ok$F1_B, na.rm = TRUE),
    F1_micro_mean = mean(dd_ok$F1_micro, na.rm = TRUE),
    F1_macro_mean = mean(dd_ok$F1_macro, na.rm = TRUE),
    runtime_sec_mean = mean(dd_ok$runtime_sec, na.rm = TRUE),
    stringsAsFactors = FALSE
  )
}

summary_new <- summarise_results(
  out_csv,
  "A_true_group_B_true_no_group__A_GW_B_CW_EM"
)

if (!is.null(summary_new)) {
  print(summary_new)
  summary_csv <- sub("\\.csv$", "_summary.csv", out_csv)
  write.csv(summary_new, summary_csv, row.names = FALSE)
  cat("Summary saved to:", summary_csv, "\n")
}

## Optional comparisons if older CSVs are in the same working directory
candidate_csv <- c(
  "mar_100seeds_results_GROUPWISE_EM.csv",
  "mar_100seeds_results_EM_Agroup_Bnogroup.csv",
  "mar_100seeds_results_EM.csv"
)

compare_list <- list(summary_new)

for (ff in candidate_csv) {
  ss <- summarise_results(ff, paste0("baseline_", sub("\\.csv$", "", ff)))
  if (!is.null(ss)) compare_list[[length(compare_list) + 1L]] <- ss
}

compare_list <- compare_list[!vapply(compare_list, is.null, logical(1))]

if (length(compare_list) >= 2L) {
  compare <- do.call(rbind, compare_list)
  compare_csv <- "compare_HYBRID_Agroup_Bcomponent_with_baselines_summary.csv"
  write.csv(compare, compare_csv, row.names = FALSE)
  cat("\nComparison summary:\n")
  print(compare)
  cat("Comparison saved to:", compare_csv, "\n")
}

