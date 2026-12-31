###############################################################################
## OECD 17 countries × 7 variables (drop AUT and PRT)
## MAR(2) GROUP-WISE BEST GROUP ONLY FINAL RUN
##
## Goal:
##   只保留並執行最佳 group 組合：
##   A = A_full_region_no_AUT_PRT
##   B = B_singleton
##
## Model setting:
##   tauA = tauB = 0.5
##   update_p_in = FALSE
##   prior_pA = prior_pB = 0.40
##   pip_cut = post_cut = 0.5
##
## 這份 code 已移除所有 candidate group search，只會跑一次最佳 group。
###############################################################################

###############################################################################
## 0) 套件 & 參數
###############################################################################
pkgs <- c(
  "data.table", "dplyr", "tidyr", "ggplot2", "tibble",
  "MASS", "Matrix", "MCMCpack", "patchwork"
)

for (p in pkgs) {
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
}

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(tibble)
  library(MASS)
  library(Matrix)
  library(MCMCpack)
  library(patchwork)
})

if (!exists("riwish")) riwish <- MCMCpack::riwish

set.seed(2)
options(scipen = 999)

###############################################################################
## 0.1 全域設定
###############################################################################
train_ratio <- 0.8

pip_cut  <- 0.5
post_cut <- 0.5

tauA <- 0.5
tauB <- 0.5

update_p_in <- FALSE

prior_pA <- 0.4
prior_pB <- 0.4


alphaA <- prior_pA 
alphaB <- prior_pB 

###############################################################################
## 0.2 Final run 設定
###############################################################################

## 只跑最佳 group 一次，不做 multi-group search
K_outer_final       <- 10000
burnin_outer_final  <- 5000
n_init_final        <- 20
verbose_every_final <- 500

## 用哪個 scale 的 held-out test MSFE 做 summary 排名欄位
rank_scale_for_best <- "standardized input scale"

## 是否輸出 final heatmap
SAVE_HEATMAP_FINAL <- TRUE

###############################################################################
## 0.3 檔案路徑：請改成你電腦上的位置
###############################################################################
wide_trans_fp <- "C:/Users/RBteam/Downloads/oecd_19country_7var_1996Q3_2019Q4_paper_transform_long/oecd_19country_7var_1996Q3_2019Q4_paper_transform_wide_trans.csv"

stopifnot(file.exists(wide_trans_fp))

out_base_dir <- file.path(
  dirname(wide_trans_fp),
  "MAR2_GW_best_tau05_no_AUT_PRT_final_outputs"
)

dir.create(out_base_dir, showWarnings = FALSE, recursive = TRUE)

###############################################################################
## 1) 基本工具函數
###############################################################################
safe_chol <- function(S, jitter_seq = c(0, 1e-10, 1e-8, 1e-6, 1e-4, 1e-2)) {
  p <- nrow(S)
  S <- 0.5 * (S + t(S))
  
  for (jj in jitter_seq) {
    out <- tryCatch(
      chol(S + jj * diag(p)),
      error = function(e) NULL
    )
    if (!is.null(out)) return(out)
  }
  
  stop("safe_chol() 失敗：矩陣可能不是 positive definite。")
}

cond_params <- function(S, i, jitter = 1e-10) {
  p <- nrow(S)
  idx <- setdiff(seq_len(p), i)
  
  if (length(idx) == 0) {
    return(list(
      w = numeric(0),
      idx = integer(0),
      sig2 = as.numeric(S[i, i])
    ))
  }
  
  S_oo <- S[idx, idx, drop = FALSE]
  s_oi <- S[idx, i, drop = FALSE]
  
  S_oo <- 0.5 * (S_oo + t(S_oo)) + jitter * diag(nrow(S_oo))
  
  w <- as.numeric(solve(S_oo, s_oi))
  sig2 <- as.numeric(S[i, i] - crossprod(s_oi, solve(S_oo, s_oi)))
  
  if (!is.finite(sig2) || sig2 <= 1e-12) sig2 <- 1e-12
  
  list(w = w, idx = idx, sig2 = sig2)
}

standardize_Y_arr <- function(Y_arr, T_train) {
  mu <- apply(Y_arr[, , 1:T_train, drop = FALSE], c(1, 2), mean, na.rm = TRUE)
  sd <- apply(Y_arr[, , 1:T_train, drop = FALSE], c(1, 2), sd, na.rm = TRUE)
  
  sd[!is.finite(sd) | sd < 1e-8] <- 1
  
  Y_std <- array(NA_real_, dim = dim(Y_arr), dimnames = dimnames(Y_arr))
  Tt <- dim(Y_arr)[3]
  
  for (tt in 1:Tt) {
    Y_std[, , tt] <- (Y_arr[, , tt] - mu) / sd
  }
  
  list(
    Y_std = Y_std,
    mean = mu,
    sd = sd
  )
}

inv_standardize <- function(Y_std, mu, sd) {
  Y_raw <- array(NA_real_, dim = dim(Y_std), dimnames = dimnames(Y_std))
  Tt <- dim(Y_std)[3]
  
  for (tt in 1:Tt) {
    Y_raw[, , tt] <- Y_std[, , tt] * sd + mu
  }
  
  Y_raw
}

save_matrix_csv <- function(mat, fp) {
  write.csv(mat, fp, row.names = TRUE)
}

safe_name <- function(x) {
  x <- as.character(x)
  x <- gsub("[[:space:]]+", "_", x)
  x <- gsub("[^A-Za-z0-9_\\-\\.]", "", x)
  x
}

###############################################################################
## 2) SPD / p_in helpers
###############################################################################
logdet_spd <- function(S, jitter_seq = c(0, 1e-12, 1e-10, 1e-8, 1e-6)) {
  for (jj in jitter_seq) {
    R <- tryCatch(
      chol(S + jj * diag(nrow(S))),
      error = function(e) NULL
    )
    if (!is.null(R)) return(2 * sum(log(diag(R))))
  }
  
  stop("logdet_spd: chol failed")
}

solve_spd <- function(S, b, jitter_seq = c(0, 1e-12, 1e-10, 1e-8, 1e-6)) {
  for (jj in jitter_seq) {
    R <- tryCatch(
      chol(S + jj * diag(nrow(S))),
      error = function(e) NULL
    )
    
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

beta_from_p0 <- function(alpha = 1, p0 = 0.10) {
  stopifnot(p0 > 0, p0 < 1)
  alpha * (1 - p0) / p0
}

logit_safe <- function(p, eps = 1e-8) {
  p <- pmin(pmax(p, eps), 1 - eps)
  log(p / (1 - p))
}

clamp_prob <- function(p, eps = 1e-8) {
  pmin(pmax(p, eps), 1 - eps)
}

###############################################################################
## 3) 讀取 TRUE DATA
###############################################################################
wide_df <- fread(wide_trans_fp, data.table = FALSE, check.names = FALSE)

stopifnot("qtr_label" %in% names(wide_df))

countries_all <- c(
  "USA", "GBR", "AUS", "DEU", "JPN",
  "CAN", "KOR", "FRA", "NOR", "NLD",
  "AUT", "DNK", "ESP", "FIN", "SWE",
  "LUX", "ITA", "PRT", "BEL"
)

## 這裡正式把 Austria(AUT) 與 Portugal(PRT) 從資料中移除
DROP_COUNTRIES <- c("AUT", "PRT")

countries_paper <- countries_all[!countries_all %in% DROP_COUNTRIES]

vars_final <- c(
  "real_gdp",
  "headline_cpi",
  "labor_unit_cost",
  "exports",
  "imports",
  "household_consumption",
  "energy_cpi"
)

## 另存一份已刪除 AUT / PRT 欄位的 wide data，方便檢查
drop_cols <- unlist(lapply(DROP_COUNTRIES, function(cc) {
  grep(paste0("_", cc, "$"), names(wide_df), value = TRUE)
}))

wide_df_no_AUT_PRT <- wide_df[, setdiff(names(wide_df), drop_cols), drop = FALSE]

write.csv(
  wide_df_no_AUT_PRT,
  file.path(out_base_dir, "DATA_no_AUT_PRT_wide.csv"),
  row.names = FALSE
)

need_cols <- as.vector(outer(vars_final, countries_paper, paste, sep = "_"))
missing_cols <- setdiff(need_cols, names(wide_df))

if (length(missing_cols) > 0) {
  cat("缺少以下欄位：\n")
  print(missing_cols)
  stop("目前資料欄位不完整，請先確認檔案。")
}

qtr_use <- wide_df$qtr_label
T_full <- nrow(wide_df)
G <- length(countries_paper)
N <- length(vars_final)

Y_trans <- array(
  NA_real_,
  dim = c(G, N, T_full),
  dimnames = list(countries_paper, vars_final, qtr_use)
)

for (cc in countries_paper) {
  for (vv in vars_final) {
    nm <- paste0(vv, "_", cc)
    Y_trans[cc, vv, ] <- as.numeric(wide_df[[nm]])
  }
}

stopifnot(!anyNA(Y_trans))

cat("\n================ DATA CHECK ================\n")
cat("Original countries = ", length(countries_all), "\n")
cat("Dropped countries  = ", paste(DROP_COUNTRIES, collapse = ", "), "\n")
cat("Used countries     = ", length(countries_paper), "\n")
cat("Y_trans dimension = ", paste(dim(Y_trans), collapse = " × "), "\n")
cat("Time range = ", qtr_use[1], " 到 ", qtr_use[length(qtr_use)], "\n")
cat("Countries = ", paste(countries_paper, collapse = ", "), "\n")
cat("Variables = ", paste(vars_final, collapse = ", "), "\n")
cat("NA in Y_trans = ", sum(is.na(Y_trans)), "\n")
cat("============================================\n\n")

###############################################################################
## 4) Train-period standardization
###############################################################################
T_train <- floor(train_ratio * T_full)
T_test  <- T_full - T_train

stopifnot(T_train >= 8)

std_obj <- standardize_Y_arr(Y_trans, T_train = T_train)

Y_std <- std_obj$Y_std
mu_train <- std_obj$mean
sd_train <- std_obj$sd

cat("T_full  =", T_full, "\n")
cat("T_train =", T_train, "\n")
cat("T_test  =", T_test, "\n")
cat("Train period:", qtr_use[1], "到", qtr_use[T_train], "\n")
cat("Test period :", qtr_use[T_train + 1], "到", qtr_use[T_full], "\n\n")

###############################################################################
## 5) Group helper
###############################################################################
build_groups_from_blocks <- function(blocks, labels) {
  labels <- as.character(labels)
  
  seg_idx <- list()
  used <- integer(0)
  
  if (length(blocks) > 0) {
    for (bb in seq_along(blocks)) {
      blk_name <- names(blocks)[bb]
      if (is.null(blk_name) || blk_name == "") blk_name <- paste0("grp_", bb)
      
      members <- unique(as.character(blocks[[bb]]))
      members <- intersect(members, labels)
      
      if (length(members) == 0) next
      
      idx <- match(members, labels)
      idx <- idx[!is.na(idx)]
      idx <- setdiff(idx, used)
      
      if (length(idx) == 0) next
      
      seg_idx[[blk_name]] <- idx
      used <- c(used, idx)
    }
  }
  
  rest <- setdiff(seq_along(labels), used)
  
  if (length(rest) > 0) {
    for (ii in rest) {
      seg_idx[[paste0("sg_", labels[ii])]] <- ii
    }
  }
  
  seg_idx
}

count_total_decisions <- function(p_dim, seg_idx) {
  total <- 0L
  
  for (i in 1:p_dim) {
    total <- total + 1L
    
    total <- total + sum(vapply(seg_idx, function(blk) {
      length(setdiff(blk, i)) > 0
    }, logical(1)))
  }
  
  total
}

group_to_string <- function(seg_idx, labels) {
  paste(
    vapply(names(seg_idx), function(nm) {
      paste0(nm, " = {", paste(labels[seg_idx[[nm]]], collapse = ", "), "}")
    }, character(1)),
    collapse = " | "
  )
}

###############################################################################
## 6) Best group specification only
###############################################################################

## 最佳組合來自 STAGE2_RANK_BY_TEST_MSFE：
##   A = A_full_region_no_AUT_PRT
##   B = B_singleton
##
## 注意：資料已刪除 AUT / PRT，因此 A-side group 只包含 17 國。

best_A_group_name <- "A_full_region_no_AUT_PRT"
best_B_group_name <- "B_singleton"

A_blocks_best <- list(
  NorthAmerica = c("USA", "CAN"),
  AsiaOceania  = c("AUS", "JPN", "KOR"),
  EuroCore     = c("DEU", "FRA", "GBR", "ITA", "ESP"),
  Nordic       = c("DNK", "FIN", "SWE", "NOR"),
  Benelux      = c("BEL", "NLD", "LUX")
)

## B_singleton：不指定任何 block，build_groups_from_blocks() 會自動把每個變數當 singleton。
B_blocks_best <- list()

###############################################################################
## 6.1 檢查最佳 group 成員
###############################################################################

cat("\n================ BEST GROUP SPECIFICATION ================\n")
cat("A group name:", best_A_group_name, "\n")
print(A_blocks_best)
cat("B group name:", best_B_group_name, "\n")
cat("B side = singleton for each variable:\n")
print(vars_final)
cat("==========================================================\n\n")

###############################################################################
## 7) Group-wise Gibbs
###############################################################################
gibbs_groupwise_p_in <- function(Y, X, Sig, Phi, si,
                                 seg_idx,
                                 tau1 = 0.5,
                                 alpha = 1,
                                 beta = NULL,
                                 prior_p_in = NULL,
                                 p_in_init = NULL,
                                 update_p_in = FALSE,
                                 n_iter = 1,
                                 burnin = 0,
                                 nu0 = NULL,
                                 save_PIP = TRUE) {
  
  P <- nrow(Y)
  Qobs <- ncol(Y)
  
  if (n_iter <= burnin) {
    stop("n_iter 必須大於 burnin。")
  }
  
  if (is.null(beta)) {
    if (!is.null(prior_p_in)) {
      beta <- beta_from_p0(alpha = alpha, p0 = prior_p_in)
    } else {
      beta <- P - 1
    }
  }
  
  if (is.null(nu0)) nu0 <- P + 2
  
  if (is.null(p_in_init)) {
    p_in <- alpha / (alpha + beta)
  } else {
    p_in <- clamp_prob(p_in_init)
  }
  
  S0 <- diag(P) / P
  total_decisions <- count_total_decisions(P, seg_idx)
  
  if (save_PIP) {
    keep_n <- n_iter - burnin
    keep_d   <- array(0L, c(keep_n, P, P))
    Phi_keep <- array(0,  c(keep_n, P, P))
    p_in_keep <- rep(NA_real_, keep_n)
  }
  
  k_id <- 0
  
  for (it in 1:n_iter) {
    
    count <- 0L
    E_all <- Y - Phi %*% X
    
    for (i in 1:P) {
      
      cp <- cond_params(Sig, i)
      
      w         <- cp$w
      idx       <- cp$idx
      sig2_star <- cp$sig2
      
      adj <- if (length(idx) > 0) {
        as.numeric(t(w) %*% E_all[idx, , drop = FALSE])
      } else {
        rep(0, Qobs)
      }
      
      yy <- as.numeric(Y[i, ] - adj)
      
      #########################################################################
      ## diagonal update
      #########################################################################
      r  <- yy - as.numeric(Phi[i, ] %*% X)
      j  <- i
      xj <- as.numeric(X[j, ])
      d  <- r + Phi[i, j] * xj
      
      Sx  <- sum(xj^2)
      Sxd <- sum(xj * d)
      
      v_star <- tau1^2 * sig2_star / (sig2_star + tau1^2 * Sx)
      v_star <- max(v_star, 1e-12)
      m_star <- tau1^2 * Sxd / (sig2_star + tau1^2 * Sx)
      
      lo <- logit_safe(p_in) +
        0.5 * (log(v_star) - log(tau1^2)) +
        m_star^2 / (2 * v_star)
      
      p1 <- plogis(pmin(lo, 700))
      gam <- rbinom(1, 1, p1)
      
      Phi[i, j] <- if (gam == 1) rnorm(1, m_star, sqrt(v_star)) else 0
      count <- count + gam
      
      #########################################################################
      ## off-diagonal group block update
      #########################################################################
      for (blk in seg_idx) {
        
        group <- setdiff(blk, i)
        if (length(group) == 0) next
        
        r0 <- yy - as.numeric(Phi[i, ] %*% X) +
          as.numeric(Phi[i, group, drop = FALSE] %*% X[group, , drop = FALSE])
        
        XG  <- X[group, , drop = FALSE]
        Gxx <- XG %*% t(XG)
        gz  <- XG %*% matrix(r0, ncol = 1)
        
        Tprior <- diag(tau1^2, length(group))
        Vinv   <- diag(1 / tau1^2, length(group))
        
        Prec <- (Gxx / sig2_star) + Vinv
        
        Vpost <- tryCatch(
          solve(Prec),
          error = function(e) solve(Prec + 1e-10 * diag(nrow(Prec)))
        )
        
        Vpost <- 0.5 * (Vpost + t(Vpost))
        mpost <- Vpost %*% (gz / sig2_star)
        
        lo_blk <- logit_safe(p_in) +
          0.5 * (logdet_spd(Vpost) - logdet_spd(Tprior)) +
          0.5 * quadform_inv_spd(Vpost, mpost)
        
        p_blk <- plogis(pmin(lo_blk, 700))
        gam_blk <- rbinom(1, 1, p_blk)
        
        if (gam_blk == 1) {
          if (length(group) == 1) {
            Phi[i, group] <- rnorm(
              1,
              mean = as.numeric(mpost),
              sd = sqrt(as.numeric(Vpost))
            )
          } else {
            Phi[i, group] <- as.numeric(
              MASS::mvrnorm(
                n = 1,
                mu = as.numeric(mpost),
                Sigma = Vpost + 1e-10 * diag(nrow(Vpost))
              )
            )
          }
        } else {
          Phi[i, group] <- 0
        }
        
        count <- count + gam_blk
      }
      
      E_all[i, ] <- as.numeric(Y[i, ] - Phi[i, ] %*% X)
    }
    
    E <- Y - Phi %*% X
    Sig <- riwish(nu0 + Qobs, si * S0 + E %*% t(E))
    
    if (update_p_in) {
      p_in <- rbeta(
        1,
        count + alpha,
        total_decisions - count + beta
      )
      p_in <- clamp_prob(p_in)
    } else {
      p_in <- clamp_prob(p_in)
    }
    
    if (it > burnin && save_PIP) {
      k_id <- k_id + 1
      keep_d[k_id, , ]   <- ifelse(Phi != 0, 1L, 0L)
      Phi_keep[k_id, , ] <- Phi
      p_in_keep[k_id] <- p_in
    }
  }
  
  out <- list(
    Phi_last = Phi,
    Sig_last = Sig,
    p_in_last = p_in,
    p_in_prior_mean = alpha / (alpha + beta),
    beta_used = beta,
    total_decisions = total_decisions
  )
  
  if (save_PIP) {
    
    Phi_med_on <- matrix(0, P, P)
    
    for (i in 1:P) {
      for (j in 1:P) {
        on_idx <- keep_d[, i, j] > 0
        if (any(on_idx)) {
          Phi_med_on[i, j] <- median(Phi_keep[on_idx, i, j])
        }
      }
    }
    
    out$Phi_median <- Phi_med_on
    out$PIP        <- apply(keep_d, c(2, 3), mean)
    out$indicator  <- ifelse(out$PIP > 0.5, 1L, 0L)
    out$p_in_keep  <- p_in_keep
  }
  
  out
}

###############################################################################
## 8) Fit MAR(2) group-wise
###############################################################################
fit_mar2_groupwise_p_in <- function(Y_train_arr,
                                    seg_idx_A,
                                    seg_idx_B,
                                    K_outer = 3000,
                                    burnin_outer = 1500,
                                    tauA = 0.5,
                                    tauB = 0.5,
                                    alphaA = 1,
                                    alphaB = 1,
                                    prior_pA = 0.40,
                                    prior_pB = 0.40,
                                    update_p_in = FALSE,
                                    post_cut = 0.5,
                                    n_init = 10,
                                    verbose_every = 500) {
  
  G <- dim(Y_train_arr)[1]
  N <- dim(Y_train_arr)[2]
  Tt <- dim(Y_train_arr)[3]
  
  stopifnot(Tt >= 3)
  
  Q_train <- Tt - 2
  si <- (G + N) / 2
  
  betaA <- beta_from_p0(alpha = alphaA, p0 = prior_pA)
  betaB <- beta_from_p0(alpha = alphaB, p0 = prior_pB)
  
  Y1_raw  <- matrix(aperm(Y_train_arr[, , 3:Tt],       c(1, 2, 3)), nrow = G)
  X1_raw1 <- matrix(aperm(Y_train_arr[, , 2:(Tt - 1)], c(1, 2, 3)), nrow = G)
  X1_raw2 <- matrix(aperm(Y_train_arr[, , 1:(Tt - 2)], c(1, 2, 3)), nrow = G)
  
  Y2_raw  <- matrix(aperm(Y_train_arr[, , 3:Tt],       c(2, 1, 3)), nrow = N)
  X2_raw1 <- matrix(aperm(Y_train_arr[, , 2:(Tt - 1)], c(2, 1, 3)), nrow = N)
  X2_raw2 <- matrix(aperm(Y_train_arr[, , 1:(Tt - 2)], c(2, 1, 3)), nrow = N)
  
  check_vec <- Y_train_arr[1, , 3]
  check_diff <- max(abs(Y2_raw[, 1] - check_vec))
  
  cat("\nB-side raw arrangement check:\n")
  cat("max abs diff between Y2_raw[,1] and Y_train_arr[1,,3] =", check_diff, "\n\n")
  
  if (!is.finite(check_diff) || check_diff > 1e-8) {
    warning("B-side raw matrix arrangement check failed. 請檢查 array 排列。")
  }
  
  A1_cur <- diag(G)
  A2_cur <- diag(G)
  B1_cur <- diag(N)
  B2_cur <- diag(N)
  
  Sig_r_cur <- diag(G)
  Sig_c_cur <- diag(N)
  
  pA1_cur <- prior_pA
  pA2_cur <- prior_pA
  pB1_cur <- prior_pB
  pB2_cur <- prior_pB
  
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
  
  make_train_mats_lag <- function(lag_id,
                                  A1, B1, A2, B2,
                                  Sig_r, Sig_c) {
    
    Q <- Q_train
    
    ###########################################################################
    ## row mode
    ###########################################################################
    Y1_arr <- array(Y1_raw,  dim = c(G, N, Q))
    X1a1   <- array(X1_raw1, dim = c(G, N, Q))
    X1a2   <- array(X1_raw2, dim = c(G, N, Q))
    
    Lc_inv <- solve(safe_chol(Sig_c))
    LcT <- t(Lc_inv)
    
    Bt1 <- t(B1)
    Bt2 <- t(B2)
    
    for (tt in 1:Q) {
      Y1_arr[, , tt] <- Y1_arr[, , tt] %*% LcT
      
      X1a1[, , tt] <- X1a1[, , tt] %*% Bt1
      X1a1[, , tt] <- X1a1[, , tt] %*% LcT
      
      X1a2[, , tt] <- X1a2[, , tt] %*% Bt2
      X1a2[, , tt] <- X1a2[, , tt] %*% LcT
      
      if (lag_id == 1) {
        Y1_arr[, , tt] <- Y1_arr[, , tt] -
          A2 %*% X1a2[, , tt]
      } else {
        Y1_arr[, , tt] <- Y1_arr[, , tt] -
          A1 %*% X1a1[, , tt]
      }
    }
    
    X1_target <- if (lag_id == 1) X1a1 else X1a2
    
    X1 <- matrix(aperm(X1_target, c(1, 2, 3)), nrow = G)
    Y1 <- matrix(aperm(Y1_arr,     c(1, 2, 3)), nrow = G)
    
    ###########################################################################
    ## column mode
    ###########################################################################
    Y2_arr <- array(Y2_raw,  dim = c(N, G, Q))
    X2a1   <- array(X2_raw1, dim = c(N, G, Q))
    X2a2   <- array(X2_raw2, dim = c(N, G, Q))
    
    Lr_inv <- solve(safe_chol(Sig_r))
    LrT <- t(Lr_inv)
    
    At1 <- t(A1)
    At2 <- t(A2)
    
    for (tt in 1:Q) {
      Y2_arr[, , tt] <- Y2_arr[, , tt] %*% LrT
      
      X2a1[, , tt] <- X2a1[, , tt] %*% At1
      X2a1[, , tt] <- X2a1[, , tt] %*% LrT
      
      X2a2[, , tt] <- X2a2[, , tt] %*% At2
      X2a2[, , tt] <- X2a2[, , tt] %*% LrT
      
      if (lag_id == 1) {
        Y2_arr[, , tt] <- Y2_arr[, , tt] -
          B2 %*% X2a2[, , tt]
      } else {
        Y2_arr[, , tt] <- Y2_arr[, , tt] -
          B1 %*% X2a1[, , tt]
      }
    }
    
    X2_target <- if (lag_id == 1) X2a1 else X2a2
    
    X2 <- matrix(aperm(X2_target, c(1, 2, 3)), nrow = N)
    Y2 <- matrix(aperm(Y2_arr,     c(1, 2, 3)), nrow = N)
    
    list(
      X1 = X1,
      Y1 = Y1,
      X2 = X2,
      Y2 = Y2
    )
  }
  
  cat("\nWarm start MAR(2) group-wise...\n")
  cat("tauA =", tauA, " tauB =", tauB, "\n")
  cat("update_p_in =", update_p_in, "\n")
  cat("prior_pA =", prior_pA, " betaA =", betaA, "\n")
  cat("prior_pB =", prior_pB, " betaB =", betaB, "\n")
  cat("A total decisions =", count_total_decisions(G, seg_idx_A), "\n")
  cat("B total decisions =", count_total_decisions(N, seg_idx_B), "\n")
  
  ###########################################################################
  ## Warm start
  ###########################################################################
  for (kk in 1:n_init) {
    
    if (kk %% 5 == 0) cat("warm start =", kk, "\n")
    
    tmp <- make_train_mats_lag(1, A1_cur, B1_cur, A2_cur, B2_cur, Sig_r_cur, Sig_c_cur)
    
    fitA1 <- gibbs_groupwise_p_in(
      Y = tmp$Y1,
      X = tmp$X1,
      Sig = Sig_r_cur,
      Phi = A1_cur,
      si = si,
      seg_idx = seg_idx_A,
      tau1 = tauA,
      alpha = alphaA,
      beta = betaA,
      prior_p_in = prior_pA,
      p_in_init = pA1_cur,
      update_p_in = update_p_in,
      n_iter = 1,
      burnin = 0,
      nu0 = G + 2,
      save_PIP = TRUE
    )
    
    A1_cur <- fitA1$Phi_median * fitA1$indicator
    Sig_r_cur <- fitA1$Sig_last
    pA1_cur <- fitA1$p_in_last
    
    tmp <- make_train_mats_lag(1, A1_cur, B1_cur, A2_cur, B2_cur, Sig_r_cur, Sig_c_cur)
    
    fitB1 <- gibbs_groupwise_p_in(
      Y = tmp$Y2,
      X = tmp$X2,
      Sig = Sig_c_cur,
      Phi = B1_cur,
      si = si,
      seg_idx = seg_idx_B,
      tau1 = tauB,
      alpha = alphaB,
      beta = betaB,
      prior_p_in = prior_pB,
      p_in_init = pB1_cur,
      update_p_in = update_p_in,
      n_iter = 1,
      burnin = 0,
      nu0 = N + 2,
      save_PIP = TRUE
    )
    
    B1_cur <- fitB1$Phi_median * fitB1$indicator
    Sig_c_cur <- fitB1$Sig_last
    pB1_cur <- fitB1$p_in_last
    
    si <- update_si(Sig_r_cur, Sig_c_cur)
    
    sc <- rescale_pair(A1_cur, B1_cur)
    A1_cur <- sc$A
    B1_cur <- sc$B
    
    sS <- rescale_S(Sig_r_cur, Sig_c_cur)
    Sig_r_cur <- sS$Sr
    Sig_c_cur <- sS$Sc
    
    tmp <- make_train_mats_lag(2, A1_cur, B1_cur, A2_cur, B2_cur, Sig_r_cur, Sig_c_cur)
    
    fitA2 <- gibbs_groupwise_p_in(
      Y = tmp$Y1,
      X = tmp$X1,
      Sig = Sig_r_cur,
      Phi = A2_cur,
      si = si,
      seg_idx = seg_idx_A,
      tau1 = tauA,
      alpha = alphaA,
      beta = betaA,
      prior_p_in = prior_pA,
      p_in_init = pA2_cur,
      update_p_in = update_p_in,
      n_iter = 1,
      burnin = 0,
      nu0 = G + 2,
      save_PIP = TRUE
    )
    
    A2_cur <- fitA2$Phi_median * fitA2$indicator
    Sig_r_cur <- fitA2$Sig_last
    pA2_cur <- fitA2$p_in_last
    
    tmp <- make_train_mats_lag(2, A1_cur, B1_cur, A2_cur, B2_cur, Sig_r_cur, Sig_c_cur)
    
    fitB2 <- gibbs_groupwise_p_in(
      Y = tmp$Y2,
      X = tmp$X2,
      Sig = Sig_c_cur,
      Phi = B2_cur,
      si = si,
      seg_idx = seg_idx_B,
      tau1 = tauB,
      alpha = alphaB,
      beta = betaB,
      prior_p_in = prior_pB,
      p_in_init = pB2_cur,
      update_p_in = update_p_in,
      n_iter = 1,
      burnin = 0,
      nu0 = N + 2,
      save_PIP = TRUE
    )
    
    B2_cur <- fitB2$Phi_median * fitB2$indicator
    Sig_c_cur <- fitB2$Sig_last
    pB2_cur <- fitB2$p_in_last
    
    si <- update_si(Sig_r_cur, Sig_c_cur)
    
    sc <- rescale_pair(A2_cur, B2_cur)
    A2_cur <- sc$A
    B2_cur <- sc$B
    
    sS <- rescale_S(Sig_r_cur, Sig_c_cur)
    Sig_r_cur <- sS$Sr
    Sig_c_cur <- sS$Sc
  }
  
  ###########################################################################
  ## Outer MCMC
  ###########################################################################
  A1_keep <- array(NA_real_, c(K_outer, G, G))
  A2_keep <- array(NA_real_, c(K_outer, G, G))
  
  B1_keep <- array(NA_real_, c(K_outer, N, N))
  B2_keep <- array(NA_real_, c(K_outer, N, N))
  
  PIP_A1k <- array(NA_real_, c(K_outer, G, G))
  PIP_A2k <- array(NA_real_, c(K_outer, G, G))
  
  PIP_B1k <- array(NA_real_, c(K_outer, N, N))
  PIP_B2k <- array(NA_real_, c(K_outer, N, N))
  
  pA1_keep <- rep(NA_real_, K_outer)
  pA2_keep <- rep(NA_real_, K_outer)
  pB1_keep <- rep(NA_real_, K_outer)
  pB2_keep <- rep(NA_real_, K_outer)
  
  t0 <- Sys.time()
  cpu0 <- proc.time()
  
  cat("\nStart outer MCMC MAR(2) group-wise...\n")
  
  for (k in 1:K_outer) {
    
    tmp <- make_train_mats_lag(1, A1_cur, B1_cur, A2_cur, B2_cur, Sig_r_cur, Sig_c_cur)
    
    fitA1 <- gibbs_groupwise_p_in(
      Y = tmp$Y1,
      X = tmp$X1,
      Sig = Sig_r_cur,
      Phi = A1_cur,
      si = si,
      seg_idx = seg_idx_A,
      tau1 = tauA,
      alpha = alphaA,
      beta = betaA,
      prior_p_in = prior_pA,
      p_in_init = pA1_cur,
      update_p_in = update_p_in,
      n_iter = 1,
      burnin = 0,
      nu0 = G + 2,
      save_PIP = TRUE
    )
    
    A1_cur <- fitA1$Phi_median * fitA1$indicator
    Sig_r_cur <- fitA1$Sig_last
    pA1_cur <- fitA1$p_in_last
    PIP_A1k[k, , ] <- fitA1$PIP
    
    tmp <- make_train_mats_lag(1, A1_cur, B1_cur, A2_cur, B2_cur, Sig_r_cur, Sig_c_cur)
    
    fitB1 <- gibbs_groupwise_p_in(
      Y = tmp$Y2,
      X = tmp$X2,
      Sig = Sig_c_cur,
      Phi = B1_cur,
      si = si,
      seg_idx = seg_idx_B,
      tau1 = tauB,
      alpha = alphaB,
      beta = betaB,
      prior_p_in = prior_pB,
      p_in_init = pB1_cur,
      update_p_in = update_p_in,
      n_iter = 1,
      burnin = 0,
      nu0 = N + 2,
      save_PIP = TRUE
    )
    
    B1_cur <- fitB1$Phi_median * fitB1$indicator
    Sig_c_cur <- fitB1$Sig_last
    pB1_cur <- fitB1$p_in_last
    PIP_B1k[k, , ] <- fitB1$PIP
    
    si <- update_si(Sig_r_cur, Sig_c_cur)
    
    sc <- rescale_pair(A1_cur, B1_cur)
    A1_cur <- sc$A
    B1_cur <- sc$B
    
    sS <- rescale_S(Sig_r_cur, Sig_c_cur)
    Sig_r_cur <- sS$Sr
    Sig_c_cur <- sS$Sc
    
    tmp <- make_train_mats_lag(2, A1_cur, B1_cur, A2_cur, B2_cur, Sig_r_cur, Sig_c_cur)
    
    fitA2 <- gibbs_groupwise_p_in(
      Y = tmp$Y1,
      X = tmp$X1,
      Sig = Sig_r_cur,
      Phi = A2_cur,
      si = si,
      seg_idx = seg_idx_A,
      tau1 = tauA,
      alpha = alphaA,
      beta = betaA,
      prior_p_in = prior_pA,
      p_in_init = pA2_cur,
      update_p_in = update_p_in,
      n_iter = 1,
      burnin = 0,
      nu0 = G + 2,
      save_PIP = TRUE
    )
    
    A2_cur <- fitA2$Phi_median * fitA2$indicator
    Sig_r_cur <- fitA2$Sig_last
    pA2_cur <- fitA2$p_in_last
    PIP_A2k[k, , ] <- fitA2$PIP
    
    tmp <- make_train_mats_lag(2, A1_cur, B1_cur, A2_cur, B2_cur, Sig_r_cur, Sig_c_cur)
    
    fitB2 <- gibbs_groupwise_p_in(
      Y = tmp$Y2,
      X = tmp$X2,
      Sig = Sig_c_cur,
      Phi = B2_cur,
      si = si,
      seg_idx = seg_idx_B,
      tau1 = tauB,
      alpha = alphaB,
      beta = betaB,
      prior_p_in = prior_pB,
      p_in_init = pB2_cur,
      update_p_in = update_p_in,
      n_iter = 1,
      burnin = 0,
      nu0 = N + 2,
      save_PIP = TRUE
    )
    
    B2_cur <- fitB2$Phi_median * fitB2$indicator
    Sig_c_cur <- fitB2$Sig_last
    pB2_cur <- fitB2$p_in_last
    PIP_B2k[k, , ] <- fitB2$PIP
    
    si <- update_si(Sig_r_cur, Sig_c_cur)
    
    sc <- rescale_pair(A2_cur, B2_cur)
    A2_cur <- sc$A
    B2_cur <- sc$B
    
    sS <- rescale_S(Sig_r_cur, Sig_c_cur)
    Sig_r_cur <- sS$Sr
    Sig_c_cur <- sS$Sc
    
    A1_keep[k, , ] <- A1_cur
    A2_keep[k, , ] <- A2_cur
    
    B1_keep[k, , ] <- B1_cur
    B2_keep[k, , ] <- B2_cur
    
    pA1_keep[k] <- pA1_cur
    pA2_keep[k] <- pA2_cur
    pB1_keep[k] <- pB1_cur
    pB2_keep[k] <- pB2_cur
    
    if (!is.null(verbose_every) && k %% verbose_every == 0) {
      cat(
        "outer k =", k,
        "| pA1 =", round(pA1_cur, 3),
        "pA2 =", round(pA2_cur, 3),
        "pB1 =", round(pB1_cur, 3),
        "pB2 =", round(pB2_cur, 3),
        "\n"
      )
    }
  }
  
  t1 <- Sys.time()
  cpu1 <- proc.time()
  
  idx_post <- (burnin_outer + 1):K_outer
  
  post_hat <- function(keep_arr, post_cut = 0.5) {
    p <- dim(keep_arr)[2]
    H <- matrix(0, p, p)
    
    for (i in 1:p) {
      for (j in 1:p) {
        draw <- keep_arr[idx_post, i, j]
        on <- draw != 0
        pip_ij <- mean(on, na.rm = TRUE)
        
        if (is.finite(pip_ij) && pip_ij > post_cut && any(on, na.rm = TRUE)) {
          H[i, j] <- mean(draw[on], na.rm = TRUE)
        }
      }
    }
    
    H
  }
  
  list(
    A1_hat = post_hat(A1_keep, post_cut = post_cut),
    A2_hat = post_hat(A2_keep, post_cut = post_cut),
    B1_hat = post_hat(B1_keep, post_cut = post_cut),
    B2_hat = post_hat(B2_keep, post_cut = post_cut),
    
    PIP_A1_mean = apply(PIP_A1k[idx_post, , , drop = FALSE], c(2, 3), mean, na.rm = TRUE),
    PIP_A2_mean = apply(PIP_A2k[idx_post, , , drop = FALSE], c(2, 3), mean, na.rm = TRUE),
    PIP_B1_mean = apply(PIP_B1k[idx_post, , , drop = FALSE], c(2, 3), mean, na.rm = TRUE),
    PIP_B2_mean = apply(PIP_B2k[idx_post, , , drop = FALSE], c(2, 3), mean, na.rm = TRUE),
    
    pA1_mean = mean(pA1_keep[idx_post], na.rm = TRUE),
    pA2_mean = mean(pA2_keep[idx_post], na.rm = TRUE),
    pB1_mean = mean(pB1_keep[idx_post], na.rm = TRUE),
    pB2_mean = mean(pB2_keep[idx_post], na.rm = TRUE),
    
    pA1_keep = pA1_keep,
    pA2_keep = pA2_keep,
    pB1_keep = pB1_keep,
    pB2_keep = pB2_keep,
    
    prior_pA = prior_pA,
    prior_pB = prior_pB,
    betaA = betaA,
    betaB = betaB,
    tauA = tauA,
    tauB = tauB,
    update_p_in = update_p_in,
    
    time_sec = as.numeric(difftime(t1, t0, units = "secs")),
    cpu_sec = (cpu1 - cpu0)[["elapsed"]]
  )
}

###############################################################################
## 9) Forecast / fitted / metrics
###############################################################################
forecast_mar2_1step <- function(Y_arr_full, T_train, A1, B1, A2, B2) {
  G  <- dim(Y_arr_full)[1]
  N  <- dim(Y_arr_full)[2]
  Tt <- dim(Y_arr_full)[3]
  
  Yhat <- array(
    NA_real_,
    dim = c(G, N, Tt),
    dimnames = dimnames(Y_arr_full)
  )
  
  t_start <- max(3, T_train + 1)
  if (t_start > Tt) return(Yhat)
  
  for (tt in t_start:Tt) {
    Yhat[, , tt] <-
      A1 %*% Y_arr_full[, , tt - 1] %*% t(B1) +
      A2 %*% Y_arr_full[, , tt - 2] %*% t(B2)
  }
  
  Yhat
}

fitted_mar2_all_1step <- function(Y_arr_full, A1, B1, A2, B2) {
  G  <- dim(Y_arr_full)[1]
  N  <- dim(Y_arr_full)[2]
  Tt <- dim(Y_arr_full)[3]
  
  Yfit <- array(
    NA_real_,
    dim = c(G, N, Tt),
    dimnames = dimnames(Y_arr_full)
  )
  
  if (Tt < 3) return(Yfit)
  
  for (tt in 3:Tt) {
    Yfit[, , tt] <-
      A1 %*% Y_arr_full[, , tt - 1] %*% t(B1) +
      A2 %*% Y_arr_full[, , tt - 2] %*% t(B2)
  }
  
  Yfit
}

eval_forecast <- function(Y_true, Y_hat, t_from) {
  e <- Y_true[, , t_from:dim(Y_true)[3], drop = FALSE] -
    Y_hat[, , t_from:dim(Y_hat)[3], drop = FALSE]
  
  msfe <- mean(e^2, na.rm = TRUE)
  rmse <- sqrt(msfe)
  mae  <- mean(abs(e), na.rm = TRUE)
  
  c(
    MSFE = msfe,
    RMSE = rmse,
    MAE = mae
  )
}

array_to_wide <- function(Y_arr, id_name = "qtr_label") {
  countries <- dimnames(Y_arr)[[1]]
  variables <- dimnames(Y_arr)[[2]]
  times <- dimnames(Y_arr)[[3]]
  
  out <- data.frame(tmp_id = times, stringsAsFactors = FALSE)
  names(out)[1] <- id_name
  
  for (cc in countries) {
    for (vv in variables) {
      nm <- paste0(vv, "_", cc)
      out[[nm]] <- as.numeric(Y_arr[cc, vv, ])
    }
  }
  
  out
}

###############################################################################
## 10) Active list helper
###############################################################################
matrix_to_active_list <- function(coef_mat, pip_mat, ind_mat,
                                  side = c("A", "B"),
                                  lag_id = 1,
                                  pip_cut = 0.5,
                                  combo_id = NA_character_,
                                  A_group_name = NA_character_,
                                  B_group_name = NA_character_) {
  
  side <- match.arg(side)
  
  df_coef <- as.data.frame(as.table(coef_mat), stringsAsFactors = FALSE)
  names(df_coef) <- c("response", "predictor", "coef")
  
  df_pip <- as.data.frame(as.table(pip_mat), stringsAsFactors = FALSE)
  names(df_pip) <- c("response", "predictor", "PIP")
  
  df_ind <- as.data.frame(as.table(ind_mat), stringsAsFactors = FALSE)
  names(df_ind) <- c("response", "predictor", "active")
  
  out <- df_coef %>%
    dplyr::left_join(df_pip, by = c("response", "predictor")) %>%
    dplyr::left_join(df_ind, by = c("response", "predictor")) %>%
    dplyr::mutate(
      combo_id = combo_id,
      A_group_name = A_group_name,
      B_group_name = B_group_name,
      side = side,
      lag = lag_id,
      pip_cut = pip_cut,
      active = as.integer(active),
      relation = paste0(response, " <- ", predictor)
    ) %>%
    dplyr::filter(active == 1) %>%
    dplyr::arrange(side, lag, dplyr::desc(PIP), response, predictor) %>%
    dplyr::select(
      combo_id, A_group_name, B_group_name,
      side, lag, response, predictor, relation,
      PIP, coef, active, pip_cut
    )
  
  out
}

###############################################################################
## 11) Heatmap function
###############################################################################
plot_heatmap_matrix <- function(mat, title_txt, out_fp,
                                fill_label = "value",
                                limit_01 = FALSE,
                                diverging = FALSE) {
  df <- as.data.frame(as.table(mat), stringsAsFactors = FALSE)
  names(df) <- c("row", "col", "value")
  
  p <- ggplot(df, aes(x = col, y = row, fill = value)) +
    geom_tile(color = "white", linewidth = 0.25) +
    theme_minimal(base_size = 11) +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1),
      panel.grid = element_blank()
    ) +
    labs(
      title = title_txt,
      x = NULL,
      y = NULL,
      fill = fill_label
    )
  
  if (limit_01) {
    p <- p + scale_fill_gradient(limits = c(0, 1))
  } else if (diverging) {
    m <- max(abs(df$value), na.rm = TRUE)
    if (!is.finite(m) || m == 0) m <- 1
    p <- p + scale_fill_gradient2(limits = c(-m, m))
  } else {
    p <- p + scale_fill_gradient()
  }
  
  ggsave(out_fp, p, width = 8, height = 7, dpi = 220)
  p
}

save_model_heatmaps <- function(out_dir, combo_id,
                                A1_hat, A2_hat, B1_hat, B2_hat,
                                pipA1, pipA2, pipB1, pipB2) {
  
  plot_heatmap_matrix(
    pipA1,
    paste0("PIP A lag 1 - ", combo_id),
    file.path(out_dir, "HEATMAP_PIP_A_lag1.png"),
    fill_label = "PIP",
    limit_01 = TRUE
  )
  
  plot_heatmap_matrix(
    pipA2,
    paste0("PIP A lag 2 - ", combo_id),
    file.path(out_dir, "HEATMAP_PIP_A_lag2.png"),
    fill_label = "PIP",
    limit_01 = TRUE
  )
  
  plot_heatmap_matrix(
    pipB1,
    paste0("PIP B lag 1 - ", combo_id),
    file.path(out_dir, "HEATMAP_PIP_B_lag1.png"),
    fill_label = "PIP",
    limit_01 = TRUE
  )
  
  plot_heatmap_matrix(
    pipB2,
    paste0("PIP B lag 2 - ", combo_id),
    file.path(out_dir, "HEATMAP_PIP_B_lag2.png"),
    fill_label = "PIP",
    limit_01 = TRUE
  )
  
  plot_heatmap_matrix(
    A1_hat,
    paste0("A hat lag 1 - ", combo_id),
    file.path(out_dir, "HEATMAP_A_hat_lag1.png"),
    fill_label = "coef",
    diverging = TRUE
  )
  
  plot_heatmap_matrix(
    A2_hat,
    paste0("A hat lag 2 - ", combo_id),
    file.path(out_dir, "HEATMAP_A_hat_lag2.png"),
    fill_label = "coef",
    diverging = TRUE
  )
  
  plot_heatmap_matrix(
    B1_hat,
    paste0("B hat lag 1 - ", combo_id),
    file.path(out_dir, "HEATMAP_B_hat_lag1.png"),
    fill_label = "coef",
    diverging = TRUE
  )
  
  plot_heatmap_matrix(
    B2_hat,
    paste0("B hat lag 2 - ", combo_id),
    file.path(out_dir, "HEATMAP_B_hat_lag2.png"),
    fill_label = "coef",
    diverging = TRUE
  )
}

###############################################################################
## 12) Run one group combo
###############################################################################
run_one_group_combo <- function(A_group_name,
                                B_group_name,
                                A_blocks,
                                B_blocks,
                                K_outer_use,
                                burnin_outer_use,
                                n_init_use,
                                verbose_every_use,
                                stage_label = "search",
                                save_heatmap = FALSE) {
  
  combo_id <- paste0(stage_label, "__", A_group_name, "__", B_group_name)
  combo_id_safe <- safe_name(combo_id)
  
  out_dir <- file.path(out_base_dir, combo_id_safe)
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  
  seg_idx_A <- build_groups_from_blocks(A_blocks, countries_paper)
  seg_idx_B <- build_groups_from_blocks(B_blocks, vars_final)
  
  cat("\n\n============================================================\n")
  cat("RUN COMBO:", combo_id, "\n")
  cat("A group:", A_group_name, "\n")
  cat("B group:", B_group_name, "\n")
  cat("K_outer =", K_outer_use, " burnin =", burnin_outer_use, "\n")
  cat("tauA =", tauA, " tauB =", tauB, "\n")
  cat("update_p_in =", update_p_in, "\n")
  cat("A decisions =", count_total_decisions(G, seg_idx_A), "\n")
  cat("B decisions =", count_total_decisions(N, seg_idx_B), "\n")
  cat("Output:", out_dir, "\n")
  cat("============================================================\n\n")
  
  fit <- fit_mar2_groupwise_p_in(
    Y_train_arr   = Y_std[, , 1:T_train, drop = FALSE],
    seg_idx_A     = seg_idx_A,
    seg_idx_B     = seg_idx_B,
    K_outer       = K_outer_use,
    burnin_outer  = burnin_outer_use,
    tauA          = tauA,
    tauB          = tauB,
    alphaA        = alphaA,
    alphaB        = alphaB,
    prior_pA      = prior_pA,
    prior_pB      = prior_pB,
    update_p_in   = update_p_in,
    post_cut      = post_cut,
    n_init        = n_init_use,
    verbose_every = verbose_every_use
  )
  
  ###########################################################################
  ## 整理係數與 PIP
  ###########################################################################
  A1_hat <- fit$A1_hat
  A2_hat <- fit$A2_hat
  B1_hat <- fit$B1_hat
  B2_hat <- fit$B2_hat
  
  dimnames(A1_hat) <- list(countries_paper, countries_paper)
  dimnames(A2_hat) <- list(countries_paper, countries_paper)
  dimnames(B1_hat) <- list(vars_final, vars_final)
  dimnames(B2_hat) <- list(vars_final, vars_final)
  
  pipA1 <- fit$PIP_A1_mean
  pipA2 <- fit$PIP_A2_mean
  pipB1 <- fit$PIP_B1_mean
  pipB2 <- fit$PIP_B2_mean
  
  dimnames(pipA1) <- list(countries_paper, countries_paper)
  dimnames(pipA2) <- list(countries_paper, countries_paper)
  dimnames(pipB1) <- list(vars_final, vars_final)
  dimnames(pipB2) <- list(vars_final, vars_final)
  
  indA1 <- (pipA1 > pip_cut) * 1L
  indA2 <- (pipA2 > pip_cut) * 1L
  indB1 <- (pipB1 > pip_cut) * 1L
  indB2 <- (pipB2 > pip_cut) * 1L
  
  ###########################################################################
  ## Active list
  ###########################################################################
  active_A1 <- matrix_to_active_list(
    A1_hat, pipA1, indA1,
    side = "A",
    lag_id = 1,
    pip_cut = pip_cut,
    combo_id = combo_id,
    A_group_name = A_group_name,
    B_group_name = B_group_name
  )
  
  active_A2 <- matrix_to_active_list(
    A2_hat, pipA2, indA2,
    side = "A",
    lag_id = 2,
    pip_cut = pip_cut,
    combo_id = combo_id,
    A_group_name = A_group_name,
    B_group_name = B_group_name
  )
  
  active_B1 <- matrix_to_active_list(
    B1_hat, pipB1, indB1,
    side = "B",
    lag_id = 1,
    pip_cut = pip_cut,
    combo_id = combo_id,
    A_group_name = A_group_name,
    B_group_name = B_group_name
  )
  
  active_B2 <- matrix_to_active_list(
    B2_hat, pipB2, indB2,
    side = "B",
    lag_id = 2,
    pip_cut = pip_cut,
    combo_id = combo_id,
    A_group_name = A_group_name,
    B_group_name = B_group_name
  )
  
  active_all <- dplyr::bind_rows(active_A1, active_A2, active_B1, active_B2)
  
  active_count <- active_all %>%
    dplyr::count(combo_id, A_group_name, B_group_name, side, lag, name = "active_n") %>%
    dplyr::arrange(side, lag)
  
  ###########################################################################
  ## Sparsity summary
  ###########################################################################
  sparsity_df <- data.frame(
    combo_id = combo_id,
    A_group_name = A_group_name,
    B_group_name = B_group_name,
    matrix = c("A1", "A2", "B1", "B2"),
    selected_by_PIP = c(
      sum(pipA1 > pip_cut, na.rm = TRUE),
      sum(pipA2 > pip_cut, na.rm = TRUE),
      sum(pipB1 > pip_cut, na.rm = TRUE),
      sum(pipB2 > pip_cut, na.rm = TRUE)
    ),
    nonzero_in_hat = c(
      sum(A1_hat != 0),
      sum(A2_hat != 0),
      sum(B1_hat != 0),
      sum(B2_hat != 0)
    ),
    total = c(
      length(A1_hat),
      length(A2_hat),
      length(B1_hat),
      length(B2_hat)
    ),
    mean_PIP = c(
      mean(pipA1, na.rm = TRUE),
      mean(pipA2, na.rm = TRUE),
      mean(pipB1, na.rm = TRUE),
      mean(pipB2, na.rm = TRUE)
    ),
    median_PIP = c(
      median(as.vector(pipA1), na.rm = TRUE),
      median(as.vector(pipA2), na.rm = TRUE),
      median(as.vector(pipB1), na.rm = TRUE),
      median(as.vector(pipB2), na.rm = TRUE)
    ),
    stringsAsFactors = FALSE
  ) %>%
    dplyr::mutate(
      sparsity = 1 - nonzero_in_hat / total
    )
  
  ###########################################################################
  ## Forecast / fitted metrics
  ###########################################################################
  Yhat_std_test <- forecast_mar2_1step(
    Y_arr_full = Y_std,
    T_train = T_train,
    A1 = A1_hat,
    B1 = B1_hat,
    A2 = A2_hat,
    B2 = B2_hat
  )
  
  Yhat_trans_test <- inv_standardize(Yhat_std_test, mu_train, sd_train)
  
  t_from_test <- max(3, T_train + 1)
  
  metrics_test_std <- eval_forecast(
    Y_true = Y_std,
    Y_hat = Yhat_std_test,
    t_from = t_from_test
  )
  
  metrics_test_trans <- eval_forecast(
    Y_true = Y_trans,
    Y_hat = Yhat_trans_test,
    t_from = t_from_test
  )
  
  test_metrics_df <- dplyr::bind_rows(
    data.frame(
      combo_id = combo_id,
      A_group_name = A_group_name,
      B_group_name = B_group_name,
      scale = "standardized input scale",
      MSFE = metrics_test_std["MSFE"],
      RMSE = metrics_test_std["RMSE"],
      MAE = metrics_test_std["MAE"]
    ),
    data.frame(
      combo_id = combo_id,
      A_group_name = A_group_name,
      B_group_name = B_group_name,
      scale = "paper transformed unstandardized scale",
      MSFE = metrics_test_trans["MSFE"],
      RMSE = metrics_test_trans["RMSE"],
      MAE = metrics_test_trans["MAE"]
    )
  )
  
  Yfit_std <- fitted_mar2_all_1step(
    Y_arr_full = Y_std,
    A1 = A1_hat,
    B1 = B1_hat,
    A2 = A2_hat,
    B2 = B2_hat
  )
  
  Yfit_trans <- inv_standardize(Yfit_std, mu_train, sd_train)
  
  metrics_fitted_std <- eval_forecast(
    Y_true = Y_std,
    Y_hat = Yfit_std,
    t_from = 3
  )
  
  metrics_fitted_trans <- eval_forecast(
    Y_true = Y_trans,
    Y_hat = Yfit_trans,
    t_from = 3
  )
  
  fitted_metrics_df <- dplyr::bind_rows(
    data.frame(
      combo_id = combo_id,
      A_group_name = A_group_name,
      B_group_name = B_group_name,
      scale = "standardized input scale",
      MSFE = metrics_fitted_std["MSFE"],
      RMSE = metrics_fitted_std["RMSE"],
      MAE = metrics_fitted_std["MAE"]
    ),
    data.frame(
      combo_id = combo_id,
      A_group_name = A_group_name,
      B_group_name = B_group_name,
      scale = "paper transformed unstandardized scale",
      MSFE = metrics_fitted_trans["MSFE"],
      RMSE = metrics_fitted_trans["RMSE"],
      MAE = metrics_fitted_trans["MAE"]
    )
  )
  
  p_in_summary <- data.frame(
    combo_id = combo_id,
    A_group_name = A_group_name,
    B_group_name = B_group_name,
    parameter = c("pA1", "pA2", "pB1", "pB2"),
    posterior_mean = c(
      fit$pA1_mean,
      fit$pA2_mean,
      fit$pB1_mean,
      fit$pB2_mean
    ),
    prior_mean = c(
      prior_pA,
      prior_pA,
      prior_pB,
      prior_pB
    ),
    update_p_in = update_p_in
  )
  
  group_info <- data.frame(
    combo_id = combo_id,
    A_group_name = A_group_name,
    B_group_name = B_group_name,
    A_group = group_to_string(seg_idx_A, countries_paper),
    B_group = group_to_string(seg_idx_B, vars_final),
    A_decisions = count_total_decisions(G, seg_idx_A),
    B_decisions = count_total_decisions(N, seg_idx_B),
    tauA = tauA,
    tauB = tauB,
    prior_pA = prior_pA,
    prior_pB = prior_pB,
    update_p_in = update_p_in,
    K_outer = K_outer_use,
    burnin_outer = burnin_outer_use,
    n_init = n_init_use,
    runtime_sec = fit$time_sec,
    out_dir = out_dir,
    stringsAsFactors = FALSE
  )
  
  ###########################################################################
  ## Save outputs
  ###########################################################################
  write.csv(group_info, file.path(out_dir, "GROUP_INFO.csv"), row.names = FALSE)
  write.csv(test_metrics_df, file.path(out_dir, "METRICS_TEST.csv"), row.names = FALSE)
  write.csv(fitted_metrics_df, file.path(out_dir, "METRICS_FITTED.csv"), row.names = FALSE)
  write.csv(sparsity_df, file.path(out_dir, "SPARSITY_SUMMARY.csv"), row.names = FALSE)
  write.csv(p_in_summary, file.path(out_dir, "P_IN_SUMMARY.csv"), row.names = FALSE)
  write.csv(active_all, file.path(out_dir, "ACTIVE_LIST_ALL.csv"), row.names = FALSE)
  write.csv(active_count, file.path(out_dir, "ACTIVE_COUNT_BY_SIDE_LAG.csv"), row.names = FALSE)
  
  save_matrix_csv(A1_hat, file.path(out_dir, "A_hat_lag1.csv"))
  save_matrix_csv(A2_hat, file.path(out_dir, "A_hat_lag2.csv"))
  save_matrix_csv(B1_hat, file.path(out_dir, "B_hat_lag1.csv"))
  save_matrix_csv(B2_hat, file.path(out_dir, "B_hat_lag2.csv"))
  
  save_matrix_csv(pipA1, file.path(out_dir, "PIP_A_lag1.csv"))
  save_matrix_csv(pipA2, file.path(out_dir, "PIP_A_lag2.csv"))
  save_matrix_csv(pipB1, file.path(out_dir, "PIP_B_lag1.csv"))
  save_matrix_csv(pipB2, file.path(out_dir, "PIP_B_lag2.csv"))
  
  save_matrix_csv(indA1, file.path(out_dir, "IND_A_lag1.csv"))
  save_matrix_csv(indA2, file.path(out_dir, "IND_A_lag2.csv"))
  save_matrix_csv(indB1, file.path(out_dir, "IND_B_lag1.csv"))
  save_matrix_csv(indB2, file.path(out_dir, "IND_B_lag2.csv"))
  
  write.csv(
    array_to_wide(Yhat_std_test, id_name = "qtr_label"),
    file.path(out_dir, "FORECAST_TEST_standardized.csv"),
    row.names = FALSE
  )
  
  write.csv(
    array_to_wide(Yhat_trans_test, id_name = "qtr_label"),
    file.path(out_dir, "FORECAST_TEST_paper_transformed.csv"),
    row.names = FALSE
  )
  
  write.csv(
    array_to_wide(Yfit_std, id_name = "qtr_label"),
    file.path(out_dir, "FITTED_standardized.csv"),
    row.names = FALSE
  )
  
  write.csv(
    array_to_wide(Yfit_trans, id_name = "qtr_label"),
    file.path(out_dir, "FITTED_paper_transformed.csv"),
    row.names = FALSE
  )
  
  if (save_heatmap) {
    save_model_heatmaps(
      out_dir = out_dir,
      combo_id = combo_id,
      A1_hat = A1_hat,
      A2_hat = A2_hat,
      B1_hat = B1_hat,
      B2_hat = B2_hat,
      pipA1 = pipA1,
      pipA2 = pipA2,
      pipB1 = pipB1,
      pipB2 = pipB2
    )
  }
  
  cat("\nCOMBO DONE:", combo_id, "\n")
  print(test_metrics_df)
  print(active_count)
  
  invisible(list(
    combo_id = combo_id,
    A_group_name = A_group_name,
    B_group_name = B_group_name,
    out_dir = out_dir,
    group_info = group_info,
    test_metrics_df = test_metrics_df,
    fitted_metrics_df = fitted_metrics_df,
    sparsity_df = sparsity_df,
    p_in_summary = p_in_summary,
    active_count = active_count,
    active_all = active_all
  ))
}


###############################################################################
## 13) Run best group only
###############################################################################

cat("\n================ BEST GROUP FINAL FIT ================\n")
cat("Model: MAR(2) group-wise\n")
cat("Best A group:", best_A_group_name, "\n")
cat("Best B group:", best_B_group_name, "\n")
cat("tauA =", tauA, " tauB =", tauB, "\n")
cat("Dropped countries:", paste(DROP_COUNTRIES, collapse = ", "), "\n")
cat("Train:", qtr_use[1], "到", qtr_use[T_train], "\n")
cat("Test :", qtr_use[T_train + 1], "到", qtr_use[T_full], "\n")
cat("Output base:", out_base_dir, "\n")
cat("======================================================\n\n")

set.seed(5000 + 1)

res_best <- run_one_group_combo(
  A_group_name = best_A_group_name,
  B_group_name = best_B_group_name,
  A_blocks = A_blocks_best,
  B_blocks = B_blocks_best,
  K_outer_use = K_outer_final,
  burnin_outer_use = burnin_outer_final,
  n_init_use = n_init_final,
  verbose_every_use = verbose_every_final,
  stage_label = "best_group_final",
  save_heatmap = SAVE_HEATMAP_FINAL
)

best_dir <- res_best$out_dir

###############################################################################
## 14) Extra summary outputs
###############################################################################

## 補存 actual data，方便後面直接和 forecast/fitted 合併比較
write.csv(
  array_to_wide(Y_trans, id_name = "qtr_label"),
  file.path(best_dir, "ACTUAL_paper_transformed.csv"),
  row.names = FALSE
)

write.csv(
  array_to_wide(Y_std, id_name = "qtr_label"),
  file.path(best_dir, "ACTUAL_standardized_by_train.csv"),
  row.names = FALSE
)

best_rank <- res_best$test_metrics_df %>%
  dplyr::filter(scale == rank_scale_for_best) %>%
  dplyr::arrange(MSFE) %>%
  dplyr::mutate(rank = dplyr::row_number()) %>%
  dplyr::select(
    rank, combo_id, A_group_name, B_group_name,
    scale, MSFE, RMSE, MAE
  ) %>%
  dplyr::left_join(
    res_best$group_info %>%
      dplyr::select(
        combo_id, A_group, B_group,
        A_decisions, B_decisions,
        runtime_sec, out_dir
      ),
    by = "combo_id"
  )

write.csv(best_rank, file.path(out_base_dir, "BEST_GROUP_RANK_BY_TEST_MSFE.csv"), row.names = FALSE)
write.csv(res_best$group_info, file.path(out_base_dir, "BEST_GROUP_INFO.csv"), row.names = FALSE)
write.csv(res_best$test_metrics_df, file.path(out_base_dir, "BEST_GROUP_TEST_METRICS.csv"), row.names = FALSE)
write.csv(res_best$fitted_metrics_df, file.path(out_base_dir, "BEST_GROUP_FITTED_METRICS.csv"), row.names = FALSE)
write.csv(res_best$sparsity_df, file.path(out_base_dir, "BEST_GROUP_SPARSITY_SUMMARY.csv"), row.names = FALSE)
write.csv(res_best$active_count, file.path(out_base_dir, "BEST_GROUP_ACTIVE_COUNT_BY_SIDE_LAG.csv"), row.names = FALSE)
write.csv(res_best$active_all, file.path(out_base_dir, "BEST_GROUP_ACTIVE_LIST_ALL.csv"), row.names = FALSE)
write.csv(res_best$p_in_summary, file.path(out_base_dir, "BEST_GROUP_P_IN_SUMMARY.csv"), row.names = FALSE)

cat("\n================ BEST GROUP DONE ================\n")
cat("Best group output folder:\n")
cat(best_dir, "\n\n")
cat("Base summary folder:\n")
cat(out_base_dir, "\n\n")
cat("Held-out test metrics:\n")
print(res_best$test_metrics_df)
cat("\nSparsity:\n")
print(res_best$sparsity_df)
cat("\nActive count:\n")
print(res_best$active_count)
cat("=================================================\n")

