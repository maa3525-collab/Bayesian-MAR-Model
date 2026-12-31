###############################################################################
## MAR(3) ORACLE GROUP-WISE simulation：strong-signal + zero-lag recovery
##
## 模型：
##   Y_t = A1 Y_{t-1} B1' + A2 Y_{t-2} B2' +
##         A3 Y_{t-3} B3' + E_t
##
## 真實參數：
##   - A1、A3：15 x 15，第 1:6 個 predictor columns 為一個 group。
##   - B1、B3：10 x 10，第 1:5 個 predictor columns 為一個 group。
##   - A2、B2：完全為 0 矩陣。
##   - A/B 其餘 predictor columns 全部視為 singleton groups。
##
## 重要：
##   - fitting 時不會告訴估計器 lag 2 為零，也不會固定 A2/B2 = 0。
##   - 六個矩陣都從非零 diagonal matrices 開始，讓 lag 2 必須由資料與
##     spike-and-slab posterior 自己縮成零。
##   - 使用正/負兩種 lag 3 warm starts，由 training residual 自動選擇。
##   - coefficient PIP cutoff 維持 0.5；另對所有 lag 使用相同的
##     group-aware lag gate，排除只有少數孤立假陽性的 lag。
##   - 重複執行 100 個 simulation seeds（1:100）。
##   - 每完成一個 seed 立即寫入 results CSV，可中斷後續跑。
##   - diagonal inclusion prior = 0.4；off-diagonal inclusion prior = 0.2。
##
## lag 2 的主要判斷欄位：
##   A2_hat_all_zero、B2_hat_all_zero、Phi2_hat_all_zero、
##   lag2_both_factors_zero_recovered、IEIR_A2、IEIR_B2、
##   IEIR_Phi2、n_selected_A2、n_selected_B2、n_selected_Phi2、
##   max_PIP_A2、max_PIP_B2。
###############################################################################

###############################################################################
## 0) 套件
###############################################################################
required_pkgs <- c("MASS", "Matrix", "MCMCpack", "mcmcse")
missing_pkgs <- required_pkgs[
  !vapply(required_pkgs, requireNamespace, quietly = TRUE, FUN.VALUE = logical(1))
]

if (length(missing_pkgs) > 0L) {
  install.packages(missing_pkgs, repos = "https://cloud.r-project.org")
}

suppressPackageStartupMessages({
  library(MASS)
  library(Matrix)
  library(MCMCpack)
  library(mcmcse)
})

if (!exists("riwish")) riwish <- MCMCpack::riwish

options(scipen = 999)

###############################################################################
## 1) 主要設定
###############################################################################
G <- 15L
N <- 10L
L <- 3L
K_group_A <- 6L
K_group_B <- 5L

## 增加 training observations 以改善 lag 3 與零 lag 的辨識；
## test 仍保留 140 期，方便與前一版比較。
T_total <- 440L
T_train <- 300L
T_test <- T_total - T_train
simulation_burn <- 400L

## 重複模擬 seeds；每個 simulation seed 使用獨立且可重現的 MCMC seed。
simulation_seeds <- 1:100
mcmc_seed_base <- 100000L

## Active-lag signal scales；lag 3 相較舊版 0.32 明顯加強。
signal_scale_lag1 <- 0.70
signal_scale_lag3 <- 0.95
target_companion_rho <- 0.90

## 正式 MCMC 設定。
K_outer <- 10000L
burnin_outer <- 5000L
warm_sweeps <- 50L
post_cut <- 0.5
verbose_every <- 1000L

## 對每個 lag 一視同仁的 group-aware lag gate。
## 一個 active lag 必須在 A、B 兩側都至少呈現一個 group 大小的 signal；
## 且至少達到同側最強 lag 選入數的 40%。不使用真實 lag 編號，
## 因此沒有把 lag 2 的答案直接告訴估計器。
use_lag_gate <- TRUE
min_lag_selected_A <- K_group_A
min_lag_selected_B <- K_group_B
lag_gate_relative_fraction <- 0.40

## 改善多 lag Gibbs mixing。
random_lag_scan <- TRUE
use_two_start_warmup <- TRUE

## 沿用正確 group-wise 程式的 slab standard deviation。
tau_A_diag <- 0.5
tau_A_off <- 0.5
tau_B_diag <- 0.5
tau_B_off <- 0.5

## 固定 inclusion prior probability，不在 MCMC 中更新。
prior_diag_A <- 0.4
prior_off_A <- 0.2
prior_diag_B <- 0.4
prior_off_B <- 0.2

## MCSE / ESS 診斷；只對最後被選入的係數計算。
do_mcse_diagnostics <- TRUE
mcse_threshold <- 0.05
mcse_method <- "bm"

## 是否另存每個 seed 的 estimates / 完整 posterior chains。
## 正式跑 100 seeds 時預設皆為 FALSE，可大幅節省磁碟空間。
save_seed_estimates <- FALSE
save_full_chain <- FALSE

## 輸出檔名。
output_prefix <- "MAR3_G15_N10_oracle_groupwise_strong_signal_zero_lag2_100seeds"
result_csv <- paste0(output_prefix, "_results.csv")
summary_csv <- paste0(output_prefix, "_summary.csv")
seed_output_dir <- paste0(output_prefix, "_seed_outputs")

stopifnot(
  G == 15L,
  N == 10L,
  L == 3L,
  K_group_A == 6L,
  K_group_B == 5L,
  length(simulation_seeds) == 100L,
  !anyDuplicated(simulation_seeds),
  T_train > L,
  T_train < T_total,
  K_outer > burnin_outer,
  signal_scale_lag1 > 0,
  signal_scale_lag3 > 0,
  target_companion_rho > 0,
  target_companion_rho < 1,
  min_lag_selected_A >= 1L,
  min_lag_selected_B >= 1L,
  lag_gate_relative_fraction > 0,
  lag_gate_relative_fraction <= 1,
  all(c(prior_diag_A, prior_off_A, prior_diag_B, prior_off_B) > 0),
  all(c(prior_diag_A, prior_off_A, prior_diag_B, prior_off_B) < 1)
)

###############################################################################
## 2) 數值穩定 helper
###############################################################################
safe_chol <- function(S,
                      jitter_seq = c(0, 1e-12, 1e-10, 1e-8,
                                     1e-6, 1e-4, 1e-2)) {
  S <- 0.5 * (S + t(S))
  p <- nrow(S)

  for (jj in jitter_seq) {
    R <- tryCatch(
      chol(S + jj * diag(p)),
      error = function(e) NULL
    )
    if (!is.null(R)) return(R)
  }

  stop("safe_chol() failed: matrix is not SPD after jitter.")
}

inv_spd <- function(S) {
  chol2inv(safe_chol(S))
}

solve_spd <- function(S, b,
                      jitter_seq = c(0, 1e-12, 1e-10, 1e-8, 1e-6)) {
  S <- 0.5 * (S + t(S))
  p <- nrow(S)

  for (jj in jitter_seq) {
    R <- tryCatch(
      chol(S + jj * diag(p)),
      error = function(e) NULL
    )

    if (!is.null(R)) {
      y <- forwardsolve(t(R), b)
      return(backsolve(R, y))
    }
  }

  stop("solve_spd() failed.")
}

logdet_spd <- function(S,
                       jitter_seq = c(0, 1e-12, 1e-10, 1e-8, 1e-6)) {
  S <- 0.5 * (S + t(S))
  p <- nrow(S)

  for (jj in jitter_seq) {
    R <- tryCatch(
      chol(S + jj * diag(p)),
      error = function(e) NULL
    )
    if (!is.null(R)) return(2 * sum(log(diag(R))))
  }

  stop("logdet_spd() failed.")
}

quadform_inv_spd <- function(S, x) {
  as.numeric(crossprod(x, solve_spd(S, x)))
}

cond_params <- function(Sigma, i, jitter = 1e-10) {
  p <- nrow(Sigma)
  idx <- setdiff(seq_len(p), i)

  if (length(idx) == 0L) {
    return(list(
      w = numeric(0),
      idx = integer(0),
      sig2 = max(as.numeric(Sigma[i, i]), 1e-12)
    ))
  }

  S_oo <- Sigma[idx, idx, drop = FALSE]
  s_oi <- Sigma[idx, i, drop = FALSE]
  S_oo <- 0.5 * (S_oo + t(S_oo)) + jitter * diag(length(idx))

  w <- as.numeric(solve(S_oo, s_oi))
  sig2 <- as.numeric(
    Sigma[i, i] - crossprod(s_oi, solve(S_oo, s_oi))
  )

  if (!is.finite(sig2) || sig2 <= 1e-12) sig2 <- 1e-12

  list(w = w, idx = idx, sig2 = sig2)
}

logit_safe <- function(p, eps = 1e-10) {
  p <- pmin(pmax(p, eps), 1 - eps)
  log(p / (1 - p))
}

rescale_pair <- function(A, B) {
  norm_A <- sqrt(sum(A^2))
  norm_B <- sqrt(sum(B^2))

  if (!is.finite(norm_A) || !is.finite(norm_B) ||
      norm_A < .Machine$double.eps || norm_B < .Machine$double.eps) {
    return(list(A = A, B = B))
  }

  f_A <- sqrt(norm_B / norm_A)
  list(A = f_A * A, B = B / f_A)
}

rescale_cov <- function(Sigma_A, Sigma_B) {
  norm_A <- sqrt(sum(Sigma_A^2))
  norm_B <- sqrt(sum(Sigma_B^2))

  if (!is.finite(norm_A) || !is.finite(norm_B) ||
      norm_A < .Machine$double.eps || norm_B < .Machine$double.eps) {
    return(list(Sigma_A = Sigma_A, Sigma_B = Sigma_B))
  }

  f_A <- sqrt(norm_B / norm_A)
  list(Sigma_A = f_A * Sigma_A, Sigma_B = Sigma_B / f_A)
}

update_si <- function(Sigma_A, Sigma_B, G, N) {
  inv_A <- inv_spd(Sigma_A)
  inv_B <- inv_spd(Sigma_B)

  shape <- 0.5 * (G * (G + 2) + N * (N + 2)) + 1
  rate <- 0.5 * sum(diag(inv_A)) / G +
    0.5 * sum(diag(inv_B)) / N + 1

  rgamma(1, shape = shape, rate = rate)
}

mse_matrix <- function(estimate, truth) {
  mean((estimate - truth)^2)
}

frobenius_norm <- function(M) {
  sqrt(sum(M^2))
}

###############################################################################
## 3) Oracle group specification
###############################################################################
build_groups_from_blocks <- function(blocks, labels) {
  labels <- as.character(labels)
  seg_idx <- list()
  used <- integer(0)

  if (length(blocks) > 0L) {
    for (bb in seq_along(blocks)) {
      block_name <- names(blocks)[bb]
      if (is.null(block_name) || is.na(block_name) || block_name == "") {
        block_name <- paste0("group_", bb)
      }

      members <- unique(as.character(blocks[[bb]]))
      members <- intersect(members, labels)
      idx <- match(members, labels)
      idx <- idx[!is.na(idx)]
      idx <- setdiff(idx, used)

      if (length(idx) > 0L) {
        seg_idx[[block_name]] <- idx
        used <- c(used, idx)
      }
    }
  }

  rest <- setdiff(seq_along(labels), used)
  if (length(rest) > 0L) {
    for (ii in rest) {
      seg_idx[[paste0("singleton_", labels[ii])]] <- ii
    }
  }

  seg_idx
}

validate_group_partition <- function(seg_idx, p, label = "group") {
  members <- unlist(seg_idx, use.names = FALSE)

  if (!identical(sort(as.integer(members)), seq_len(p))) {
    stop(label, " does not form a disjoint complete partition of 1:", p, ".")
  }

  if (anyDuplicated(members)) {
    stop(label, " contains duplicated members.")
  }

  invisible(TRUE)
}

group_to_string <- function(seg_idx) {
  paste(
    vapply(names(seg_idx), function(nm) {
      paste0(nm, "={", paste(seg_idx[[nm]], collapse = ","), "}")
    }, character(1)),
    collapse = " | "
  )
}

labels_A <- paste0("A", seq_len(G))
labels_B <- paste0("B", seq_len(N))

oracle_seg_A <- build_groups_from_blocks(
  blocks = list(core_A_1_to_6 = labels_A[1:K_group_A]),
  labels = labels_A
)

oracle_seg_B <- build_groups_from_blocks(
  blocks = list(core_B_1_to_5 = labels_B[1:K_group_B]),
  labels = labels_B
)

validate_group_partition(oracle_seg_A, G, "oracle_seg_A")
validate_group_partition(oracle_seg_B, N, "oracle_seg_B")

cat("\n================ ORACLE GROUPS ================\n")
cat("All A lags:", group_to_string(oracle_seg_A), "\n")
cat("All B lags:", group_to_string(oracle_seg_B), "\n")
cat("Estimator is NOT told that lag 2 is zero.\n")
cat("===============================================\n\n")

###############################################################################
## 4) 建立 MAR(3) 真實參數
###############################################################################
make_ar1_cov <- function(p, rho, scale = NULL) {
  if (p <= 0L) return(matrix(numeric(0), 0, 0))
  if (is.null(scale)) scale <- rep(1, p)

  R <- toeplitz(rho^(0:(p - 1L)))
  D <- diag(scale, p)
  D %*% R %*% D
}

make_group_cov <- function(p, core_idx,
                           rho_core = 0.70,
                           rho_rest = 0.45,
                           cross_strength = 0.04,
                           jitter = 1e-10) {
  core_idx <- sort(unique(core_idx))
  rest_idx <- setdiff(seq_len(p), core_idx)

  stopifnot(length(core_idx) > 0L, all(core_idx %in% seq_len(p)))

  core_scale <- seq(1.15, 0.95, length.out = length(core_idx))
  rest_scale <- if (length(rest_idx) > 0L) {
    seq(0.90, 0.75, length.out = length(rest_idx))
  } else {
    numeric(0)
  }

  S_core <- make_ar1_cov(length(core_idx), rho_core, core_scale)
  S_rest <- make_ar1_cov(length(rest_idx), rho_rest, rest_scale)
  S_block <- as.matrix(Matrix::bdiag(S_core, S_rest))

  ordered_idx <- c(core_idx, rest_idx)
  if (!identical(ordered_idx, seq_len(p))) {
    P <- diag(p)[, ordered_idx, drop = FALSE]
    S_block <- P %*% S_block %*% t(P)
  }

  if (cross_strength > 0 && length(rest_idx) > 0L) {
    v <- numeric(p)
    v[core_idx] <- 1
    v[rest_idx] <- 0.35
    v <- v / sqrt(sum(v^2))
    S_block <- S_block +
      cross_strength * mean(diag(S_block)) * tcrossprod(v)
  }

  S_block <- 0.5 * (S_block + t(S_block)) + jitter * diag(p)
  min_eig <- min(eigen(S_block, symmetric = TRUE, only.values = TRUE)$values)

  if (!is.finite(min_eig) || min_eig <= 0) {
    S_block <- S_block + (abs(min_eig) + 1e-8) * diag(p)
  }

  S_block
}

make_true_matrix <- function(p, K,
                             diag_core,
                             off_core,
                             diag_rest,
                             core_effect,
                             lower_effect) {
  stopifnot(K >= 2L, K < p, length(core_effect) == K)

  core <- seq_len(K)
  rest <- (K + 1L):p
  M <- matrix(0, p, p)

  ## 核心 predictor columns 對每個 response row 共同開啟或關閉。
  M[core, core] <- off_core
  diag(M)[core] <- diag_core

  for (ii in rest) {
    M[ii, core] <- core_effect * (0.90 + 0.20 * runif(K))
  }

  ## 其餘 predictor columns 為 singleton groups。
  diag(M)[rest] <- diag_rest

  if (length(rest) >= 2L) {
    for (rr in 2:length(rest)) {
      row_id <- rest[rr]
      col_id <- rest[seq_len(rr - 1L)]
      M[row_id, col_id] <- lower_effect *
        (0.85 + 0.30 * runif(length(col_id)))
    }
  }

  M[core, rest] <- 0
  M
}

check_truth_group_consistency <- function(M, seg_idx, tol = 1e-12) {
  violations <- list()
  vv <- 0L

  for (i in seq_len(nrow(M))) {
    for (nm in names(seg_idx)) {
      group <- setdiff(seg_idx[[nm]], i)
      if (length(group) <= 1L) next

      active <- abs(M[i, group]) > tol
      if (any(active) && !all(active)) {
        vv <- vv + 1L
        violations[[vv]] <- data.frame(
          response_row = i,
          group = nm,
          group_columns = paste(group, collapse = ","),
          active_pattern = paste(as.integer(active), collapse = ""),
          stringsAsFactors = FALSE
        )
      }
    }
  }

  if (length(violations) == 0L) return(data.frame())
  do.call(rbind, violations)
}

companion_matrix <- function(Phi_list) {
  L_here <- length(Phi_list)
  m <- nrow(Phi_list[[1]])

  stopifnot(
    L_here >= 1L,
    all(vapply(Phi_list, nrow, integer(1)) == m),
    all(vapply(Phi_list, ncol, integer(1)) == m)
  )

  C <- matrix(0, nrow = m * L_here, ncol = m * L_here)
  C[seq_len(m), ] <- do.call(cbind, Phi_list)

  if (L_here > 1L) {
    C[(m + 1L):(m * L_here), seq_len(m * (L_here - 1L))] <-
      diag(m * (L_here - 1L))
  }

  C
}

companion_rho <- function(Phi_list) {
  max(Mod(eigen(companion_matrix(Phi_list), only.values = TRUE)$values))
}

get_true_parameters <- function() {
  set.seed(1)

  ## Lag 1：較強的正向動態，A1/B1 都有 group pattern。
  A1 <- make_true_matrix(
    p = G,
    K = K_group_A,
    diag_core = 0.42,
    off_core = 0.10,
    diag_rest = 0.30,
    core_effect = c(0.18, 0.15, 0.12, 0.10, 0.08, 0.06),
    lower_effect = 0.035
  )

  B1 <- make_true_matrix(
    p = N,
    K = K_group_B,
    diag_core = 0.45,
    off_core = 0.09,
    diag_rest = 0.28,
    core_effect = c(0.16, 0.13, 0.11, 0.09, 0.07),
    lower_effect = 0.030
  )

  ## Lag 2：真實影響完全為零。
  A2 <- matrix(0, G, G)
  B2 <- matrix(0, N, N)

  ## Lag 3：符號與 lag 1 不同，但保留相同的 true group pattern。
  A3 <- make_true_matrix(
    p = G,
    K = K_group_A,
    diag_core = -0.36,
    off_core = -0.080,
    diag_rest = -0.24,
    core_effect = -c(0.15, 0.13, 0.11, 0.09, 0.07, 0.055),
    lower_effect = -0.028
  )

  B3 <- make_true_matrix(
    p = N,
    K = K_group_B,
    diag_core = 0.38,
    off_core = 0.080,
    diag_rest = 0.24,
    core_effect = c(0.14, 0.12, 0.10, 0.08, 0.065),
    lower_effect = 0.026
  )

  ## 每個 lag pair 分別處理 scale non-identifiability。
  pair1 <- rescale_pair(A1, B1)
  pair3 <- rescale_pair(A3, B3)

  ## Strong-signal design：乘 sqrt(s) 會讓 kron(B, A) 整體乘上 s。
  ## 舊版 lag 3 scale = 0.32，signal 明顯太弱；本版提高到 0.95，
  ## lag 1 同時由 0.58 提高到 0.70。lag 3 保留負向動態，讓兩個
  ## active lags 可被區分，並以 companion matrix 再檢查穩定性。
  A1 <- sqrt(signal_scale_lag1) * pair1$A
  B1 <- sqrt(signal_scale_lag1) * pair1$B
  A3 <- sqrt(signal_scale_lag3) * pair3$A
  B3 <- sqrt(signal_scale_lag3) * pair3$B

  A_list <- list(A1 = A1, A2 = A2, A3 = A3)
  B_list <- list(B1 = B1, B2 = B2, B3 = B3)
  Phi_list <- Map(function(A, B) kronecker(B, A), A_list, B_list)

  ## 使用 3m x 3m companion matrix 檢查 MAR(3) stability。
  ## 若必要，僅共同縮小 active lags；support pattern 不會改變。
  rho_now <- companion_rho(Phi_list)
  stability_multiplier <- 1
  shrink_step <- 0.95
  shrink_count <- 0L

  while (rho_now >= target_companion_rho && shrink_count < 200L) {
    A_list$A1 <- sqrt(shrink_step) * A_list$A1
    B_list$B1 <- sqrt(shrink_step) * B_list$B1
    A_list$A3 <- sqrt(shrink_step) * A_list$A3
    B_list$B3 <- sqrt(shrink_step) * B_list$B3
    stability_multiplier <- stability_multiplier * shrink_step
    shrink_count <- shrink_count + 1L
    Phi_list <- Map(function(A, B) kronecker(B, A), A_list, B_list)
    rho_now <- companion_rho(Phi_list)
  }

  if (!is.finite(rho_now) || rho_now >= 1) {
    stop("Unable to construct a stable MAR(3) DGP.")
  }

  Sigma_A_true <- make_group_cov(
    p = G,
    core_idx = seq_len(K_group_A),
    rho_core = 0.70,
    rho_rest = 0.45,
    cross_strength = 0.04
  )

  Sigma_B_true <- make_group_cov(
    p = N,
    core_idx = seq_len(K_group_B),
    rho_core = 0.65,
    rho_rest = 0.40,
    cross_strength = 0.04
  )

  list(
    A = A_list,
    B = B_list,
    Phi = Phi_list,
    Sigma_A_true = Sigma_A_true,
    Sigma_B_true = Sigma_B_true,
    Sigma_e = kronecker(Sigma_B_true, Sigma_A_true),
    companion_rho = rho_now,
    stability_multiplier = stability_multiplier
  )
}

true_par <- get_true_parameters()

## 驗證六個矩陣都和 oracle group partition 相容。
for (ll in seq_len(L)) {
  viol_A <- check_truth_group_consistency(true_par$A[[ll]], oracle_seg_A)
  viol_B <- check_truth_group_consistency(true_par$B[[ll]], oracle_seg_B)

  if (nrow(viol_A) > 0L || nrow(viol_B) > 0L) {
    print(viol_A)
    print(viol_B)
    stop("True support is incompatible with the oracle groups at lag ", ll, ".")
  }
}

stopifnot(
  all(true_par$A$A2 == 0),
  all(true_par$B$B2 == 0),
  all(true_par$Phi[[2]] == 0),
  true_par$companion_rho < 1
)

for (ll in seq_len(L)) {
  write.csv(
    true_par$A[[ll]],
    paste0(output_prefix, "_A", ll, "_true.csv"),
    row.names = TRUE
  )
  write.csv(
    true_par$B[[ll]],
    paste0(output_prefix, "_B", ll, "_true.csv"),
    row.names = TRUE
  )
}

cat("================ TRUE PARAMETER CHECK ================\n")
cat("A dimensions: 15 x 15 for lags 1, 2, 3\n")
cat("B dimensions: 10 x 10 for lags 1, 2, 3\n")
cat("A2 exactly zero:", all(true_par$A$A2 == 0), "\n")
cat("B2 exactly zero:", all(true_par$B$B2 == 0), "\n")
cat("Phi2 exactly zero:", all(true_par$Phi[[2]] == 0), "\n")
cat("MAR(3) companion spectral radius =",
    round(true_par$companion_rho, 4), "(< 1, stable)\n")
cat("A1/A3 and B1/B3 group consistency: PASS\n")
cat("======================================================\n\n")

###############################################################################
## 5) 正確的通用 group-wise Gibbs update
##
## 和 MAR(1) true-data group-wise code 一致：
##   - diagonal 單獨 Kuo-Mallick spike-and-slab；
##   - off-diagonal 依 seg_idx 做 block spike-and-slab；
##   - 使用 Schur conditional covariance 修正 response residual；
##   - 使用正確 prior log-odds log(p / (1-p))。
###############################################################################
gibbs_groupwise <- function(Y, X, Sigma, Phi, si,
                            seg_idx,
                            tau_diag = 0.5,
                            tau_off = 0.5,
                            prior_diag = 0.4,
                            prior_off = 0.2,
                            n_iter = 1L,
                            burnin = 0L,
                            nu0 = NULL,
                            save_draws = FALSE) {
  P <- nrow(Y)
  Qobs <- ncol(Y)

  stopifnot(
    nrow(X) == P,
    nrow(Phi) == P,
    ncol(Phi) == P,
    nrow(Sigma) == P,
    ncol(Sigma) == P,
    n_iter > burnin,
    prior_diag > 0,
    prior_diag < 1,
    prior_off > 0,
    prior_off < 1
  )

  validate_group_partition(seg_idx, P, "seg_idx")

  if (is.null(nu0)) nu0 <- P + 2L
  S0 <- diag(P) / P

  if (save_draws) {
    keep_n <- n_iter - burnin
    indicator_keep <- array(FALSE, dim = c(keep_n, P, P))
    Phi_keep <- array(0, dim = c(keep_n, P, P))
    keep_id <- 0L
  }

  for (it in seq_len(n_iter)) {
    E_all <- Y - Phi %*% X

    for (i in seq_len(P)) {
      cp <- cond_params(Sigma, i)

      adjustment <- if (length(cp$idx) > 0L) {
        as.numeric(t(cp$w) %*% E_all[cp$idx, , drop = FALSE])
      } else {
        rep(0, Qobs)
      }

      y_cond <- as.numeric(Y[i, ] - adjustment)

      #########################################################################
      ## (a) diagonal：prior inclusion probability = 0.4
      #########################################################################
      j <- i
      xj <- as.numeric(X[j, ])
      residual_without_j <- y_cond - as.numeric(Phi[i, ] %*% X) +
        Phi[i, j] * xj

      Sx <- sum(xj^2)
      Sxd <- sum(xj * residual_without_j)

      v_post <- tau_diag^2 * cp$sig2 /
        (cp$sig2 + tau_diag^2 * Sx)
      v_post <- max(v_post, 1e-12)
      m_post <- tau_diag^2 * Sxd /
        (cp$sig2 + tau_diag^2 * Sx)

      log_odds_diag <- logit_safe(prior_diag) +
        0.5 * (log(v_post) - log(tau_diag^2)) +
        m_post^2 / (2 * v_post)

      pip_diag <- plogis(pmin(log_odds_diag, 700))
      gamma_diag <- rbinom(1, size = 1, prob = pip_diag)

      Phi[i, j] <- if (gamma_diag == 1L) {
        rnorm(1, mean = m_post, sd = sqrt(v_post))
      } else {
        0
      }

      #########################################################################
      ## (b) off-diagonal group/singleton：prior probability = 0.2
      #########################################################################
      for (block in seg_idx) {
        group <- setdiff(block, i)
        if (length(group) == 0L) next

        residual_without_group <- y_cond - as.numeric(Phi[i, ] %*% X) +
          as.numeric(
            Phi[i, group, drop = FALSE] %*% X[group, , drop = FALSE]
          )

        X_group <- X[group, , drop = FALSE]
        gram_group <- X_group %*% t(X_group)
        score_group <- X_group %*% matrix(residual_without_group, ncol = 1)

        prior_cov <- diag(tau_off^2, length(group))
        prior_precision <- diag(1 / tau_off^2, length(group))
        post_precision <- gram_group / cp$sig2 + prior_precision

        post_cov <- tryCatch(
          solve(post_precision),
          error = function(e) {
            solve(post_precision + 1e-10 * diag(nrow(post_precision)))
          }
        )
        post_cov <- 0.5 * (post_cov + t(post_cov))
        post_mean <- post_cov %*% (score_group / cp$sig2)

        log_odds_group <- logit_safe(prior_off) +
          0.5 * (logdet_spd(post_cov) - logdet_spd(prior_cov)) +
          0.5 * quadform_inv_spd(post_cov, post_mean)

        pip_group <- plogis(pmin(log_odds_group, 700))
        gamma_group <- rbinom(1, size = 1, prob = pip_group)

        if (gamma_group == 1L) {
          if (length(group) == 1L) {
            Phi[i, group] <- rnorm(
              1,
              mean = as.numeric(post_mean),
              sd = sqrt(as.numeric(post_cov))
            )
          } else {
            Phi[i, group] <- as.numeric(
              MASS::mvrnorm(
                n = 1,
                mu = as.numeric(post_mean),
                Sigma = post_cov + 1e-10 * diag(length(group))
              )
            )
          }
        } else {
          Phi[i, group] <- 0
        }
      }

      E_all[i, ] <- as.numeric(Y[i, ] - Phi[i, ] %*% X)
    }

    residual <- Y - Phi %*% X
    Sigma <- riwish(
      nu0 + Qobs,
      si * S0 + residual %*% t(residual)
    )

    if (save_draws && it > burnin) {
      keep_id <- keep_id + 1L
      Phi_keep[keep_id, , ] <- Phi
      indicator_keep[keep_id, , ] <- Phi != 0
    }
  }

  out <- list(Phi_last = Phi, Sigma_last = Sigma)

  if (save_draws) {
    out$Phi_keep <- Phi_keep
    out$indicator_keep <- indicator_keep
    out$PIP <- apply(indicator_keep, c(2, 3), mean)
  }

  out
}

###############################################################################
## 6) 模擬 MAR(3)
###############################################################################
simulate_mar3 <- function(seed, true_par, T_total, burn) {
  set.seed(seed)

  G_here <- nrow(true_par$A[[1]])
  N_here <- nrow(true_par$B[[1]])
  L_here <- length(true_par$Phi)
  m <- G_here * N_here
  total_needed <- burn + T_total

  stopifnot(total_needed > L_here)

  R_e <- safe_chol(true_par$Sigma_e)
  innovations <- matrix(
    rnorm(total_needed * m),
    nrow = total_needed,
    ncol = m
  ) %*% R_e

  Yvec <- matrix(0, nrow = total_needed, ncol = m)
  Yvec[seq_len(L_here), ] <- innovations[seq_len(L_here), ]

  for (tt in (L_here + 1L):total_needed) {
    conditional_mean <- numeric(m)

    for (ll in seq_len(L_here)) {
      conditional_mean <- conditional_mean +
        as.numeric(true_par$Phi[[ll]] %*% Yvec[tt - ll, ])
    }

    Yvec[tt, ] <- conditional_mean + innovations[tt, ]
  }

  Yvec <- Yvec[(burn + 1L):(burn + T_total), , drop = FALSE]
  array(t(Yvec), dim = c(G_here, N_here, T_total))
}

###############################################################################
## 7) MAR(3) oracle group-wise fitting
###############################################################################
fit_mar3_groupwise <- function(Y_arr,
                               T_train,
                               seg_idx_A,
                               seg_idx_B,
                               mcmc_seed,
                               K_outer,
                               burnin_outer,
                               warm_sweeps,
                               post_cut,
                               use_lag_gate = TRUE,
                               min_lag_selected_A = 1L,
                               min_lag_selected_B = 1L,
                               lag_gate_relative_fraction = 0.40,
                               random_lag_scan = TRUE,
                               use_two_start_warmup = TRUE,
                               verbose_every = 1000L,
                               verbose = TRUE) {
  G_here <- dim(Y_arr)[1]
  N_here <- dim(Y_arr)[2]
  L_here <- 3L
  target_times <- (L_here + 1L):T_train
  Q_train <- length(target_times)

  stopifnot(
    length(dim(Y_arr)) == 3L,
    T_train <= dim(Y_arr)[3],
    K_outer > burnin_outer,
    Q_train >= 1L,
    min_lag_selected_A >= 1L,
    min_lag_selected_B >= 1L,
    lag_gate_relative_fraction > 0,
    lag_gate_relative_fraction <= 1
  )

  Y_target <- Y_arr[, , target_times, drop = FALSE]
  X_lag <- lapply(seq_len(L_here), function(ll) {
    Y_arr[, , target_times - ll, drop = FALSE]
  })

  ## 防止 lag/time 或 row/column arrangement 錯位。
  stopifnot(
    max(abs(Y_target[, , 1] - Y_arr[, , L_here + 1L])) < 1e-12,
    max(abs(X_lag[[1]][, , 1] - Y_arr[, , L_here])) < 1e-12,
    max(abs(X_lag[[2]][, , 1] - Y_arr[, , L_here - 1L])) < 1e-12,
    max(abs(X_lag[[3]][, , 1] - Y_arr[, , 1L])) < 1e-12
  )

  lag_contribution <- function(A, B, X_arr) {
    out <- array(0, dim = c(G_here, N_here, Q_train))
    for (qq in seq_len(Q_train)) {
      out[, , qq] <- A %*% X_arr[, , qq] %*% t(B)
    }
    out
  }

  partial_response <- function(A_list, B_list, target_lag) {
    out <- Y_target

    for (hh in setdiff(seq_len(L_here), target_lag)) {
      out <- out - lag_contribution(A_list[[hh]], B_list[[hh]], X_lag[[hh]])
    }

    out
  }

  full_training_residual <- function(A_list, B_list) {
    out <- Y_target

    for (hh in seq_len(L_here)) {
      out <- out - lag_contribution(A_list[[hh]], B_list[[hh]], X_lag[[hh]])
    }

    out
  }

  training_residual_score <- function(A_list, B_list) {
    sum(full_training_residual(A_list, B_list)^2)
  }

  make_row_work <- function(A_list, B_list, Sigma_B, target_lag) {
    residual_excluding_lag <- partial_response(
      A_list, B_list, target_lag
    )
    chol_B_inv_T <- t(solve(safe_chol(Sigma_B)))

    Y_work <- residual_excluding_lag
    X_work <- X_lag[[target_lag]]

    for (qq in seq_len(Q_train)) {
      Y_work[, , qq] <- residual_excluding_lag[, , qq] %*% chol_B_inv_T
      X_work[, , qq] <- X_lag[[target_lag]][, , qq] %*%
        t(B_list[[target_lag]]) %*% chol_B_inv_T
    }

    list(
      Y = matrix(Y_work, nrow = G_here),
      X = matrix(X_work, nrow = G_here)
    )
  }

  make_column_work <- function(A_list, B_list, Sigma_A, target_lag) {
    residual_excluding_lag <- partial_response(
      A_list, B_list, target_lag
    )
    chol_A_inv_T <- t(solve(safe_chol(Sigma_A)))

    Y_work <- array(0, dim = c(N_here, G_here, Q_train))
    X_work <- array(0, dim = c(N_here, G_here, Q_train))

    for (qq in seq_len(Q_train)) {
      Y_work[, , qq] <- t(residual_excluding_lag[, , qq]) %*%
        chol_A_inv_T
      X_work[, , qq] <- t(X_lag[[target_lag]][, , qq]) %*%
        t(A_list[[target_lag]]) %*% chol_A_inv_T
    }

    list(
      Y = matrix(Y_work, nrow = N_here),
      X = matrix(X_work, nrow = N_here)
    )
  }

  one_sweep <- function(A_list, B_list, Sigma_A, Sigma_B, si) {
    lag_order_A <- if (random_lag_scan) {
      sample(seq_len(L_here))
    } else {
      seq_len(L_here)
    }

    ## 固定全部 B lags，依序更新 A1、A2、A3。
    for (ll in lag_order_A) {
      work_A <- make_row_work(A_list, B_list, Sigma_B, ll)

      fit_A <- gibbs_groupwise(
        Y = work_A$Y,
        X = work_A$X,
        Sigma = Sigma_A,
        Phi = A_list[[ll]],
        si = si,
        seg_idx = seg_idx_A,
        tau_diag = tau_A_diag,
        tau_off = tau_A_off,
        prior_diag = prior_diag_A,
        prior_off = prior_off_A,
        n_iter = 1L,
        burnin = 0L,
        nu0 = G_here + 2L,
        save_draws = FALSE
      )

      A_list[[ll]] <- fit_A$Phi_last
      Sigma_A <- fit_A$Sigma_last
    }

    lag_order_B <- if (random_lag_scan) {
      sample(seq_len(L_here))
    } else {
      seq_len(L_here)
    }

    ## 固定更新後的全部 A lags，依序更新 B1、B2、B3。
    for (ll in lag_order_B) {
      work_B <- make_column_work(A_list, B_list, Sigma_A, ll)

      fit_B <- gibbs_groupwise(
        Y = work_B$Y,
        X = work_B$X,
        Sigma = Sigma_B,
        Phi = B_list[[ll]],
        si = si,
        seg_idx = seg_idx_B,
        tau_diag = tau_B_diag,
        tau_off = tau_B_off,
        prior_diag = prior_diag_B,
        prior_off = prior_off_B,
        n_iter = 1L,
        burnin = 0L,
        nu0 = N_here + 2L,
        save_draws = FALSE
      )

      B_list[[ll]] <- fit_B$Phi_last
      Sigma_B <- fit_B$Sigma_last
    }

    si <- update_si(Sigma_A, Sigma_B, G_here, N_here)

    ## 每個 lag pair 有自己的 scale non-identifiability。
    for (ll in seq_len(L_here)) {
      scaled <- rescale_pair(A_list[[ll]], B_list[[ll]])
      A_list[[ll]] <- scaled$A
      B_list[[ll]] <- scaled$B
    }

    scaled_cov <- rescale_cov(Sigma_A, Sigma_B)

    list(
      A = A_list,
      B = B_list,
      Sigma_A = scaled_cov$Sigma_A,
      Sigma_B = scaled_cov$Sigma_B,
      si = si
    )
  }

  make_initial_state <- function(lag3_effect_sign = 1) {
    ## 六個矩陣都從非零狀態開始；lag 2 並未被固定成零。
    A_init <- lapply(seq_len(L_here), function(ll) 0.30 * diag(G_here))
    B_init <- lapply(seq_len(L_here), function(ll) 0.30 * diag(N_here))

    ## 只改變 A3 的初始符號，因此兩個 candidates 對應正/負 lag 3 effect。
    A_init[[3]] <- lag3_effect_sign * A_init[[3]]
    names(A_init) <- paste0("A", seq_len(L_here))
    names(B_init) <- paste0("B", seq_len(L_here))

    list(
      A = A_init,
      B = B_init,
      Sigma_A = diag(G_here),
      Sigma_B = diag(N_here),
      si = (G_here + N_here) / 2,
      lag3_effect_sign = lag3_effect_sign
    )
  }

  run_warm_candidate <- function(lag3_effect_sign) {
    state <- make_initial_state(lag3_effect_sign)

    ## 兩個 candidates 使用同一個 RNG seed，降低純亂數造成的比較差異。
    set.seed(mcmc_seed + 17L)

    if (warm_sweeps > 0L) {
      for (ww in seq_len(warm_sweeps)) {
        state_fit <- one_sweep(
          state$A, state$B,
          state$Sigma_A, state$Sigma_B, state$si
        )
        state$A <- state_fit$A
        state$B <- state_fit$B
        state$Sigma_A <- state_fit$Sigma_A
        state$Sigma_B <- state_fit$Sigma_B
        state$si <- state_fit$si
      }
    }

    state$training_residual_score <- training_residual_score(
      state$A, state$B
    )
    state
  }

  warm_positive <- run_warm_candidate(1)
  warm_negative <- NULL

  if (use_two_start_warmup) {
    warm_negative <- run_warm_candidate(-1)
    chosen_warm <- if (
      warm_negative$training_residual_score <
        warm_positive$training_residual_score
    ) {
      warm_negative
    } else {
      warm_positive
    }
  } else {
    chosen_warm <- warm_positive
  }

  A_current <- chosen_warm$A
  B_current <- chosen_warm$B
  Sigma_A_current <- chosen_warm$Sigma_A
  Sigma_B_current <- chosen_warm$Sigma_B
  si <- chosen_warm$si
  warm_start_lag3_sign <- chosen_warm$lag3_effect_sign
  warm_score_positive <- warm_positive$training_residual_score
  warm_score_negative <- if (is.null(warm_negative)) {
    NA_real_
  } else {
    warm_negative$training_residual_score
  }

  if (verbose) {
    cat(
      "warm-start scores: positive lag3 =",
      round(warm_score_positive, 3),
      "; negative lag3 =",
      ifelse(is.finite(warm_score_negative), round(warm_score_negative, 3), NA),
      "; selected sign =", warm_start_lag3_sign, "\n"
    )
  }

  ## 正式 chain 使用獨立且可重現的 random stream。
  set.seed(mcmc_seed + 1000L)

  A_keep <- array(
    NA_real_,
    dim = c(K_outer, L_here, G_here, G_here)
  )
  B_keep <- array(
    NA_real_,
    dim = c(K_outer, L_here, N_here, N_here)
  )

  time_start <- Sys.time()

  for (kk in seq_len(K_outer)) {
    sweep_fit <- one_sweep(
      A_current, B_current,
      Sigma_A_current, Sigma_B_current, si
    )

    A_current <- sweep_fit$A
    B_current <- sweep_fit$B
    Sigma_A_current <- sweep_fit$Sigma_A
    Sigma_B_current <- sweep_fit$Sigma_B
    si <- sweep_fit$si

    for (ll in seq_len(L_here)) {
      A_keep[kk, ll, , ] <- A_current[[ll]]
      B_keep[kk, ll, , ] <- B_current[[ll]]
    }

    if (verbose && !is.null(verbose_every) && verbose_every > 0L &&
        kk %% verbose_every == 0L) {
      cat("outer iteration", kk, "of", K_outer, "completed\n")
    }
  }

  runtime_sec <- as.numeric(
    difftime(Sys.time(), time_start, units = "secs")
  )
  post_idx <- (burnin_outer + 1L):K_outer

  posterior_summary <- function(draw_array, p, cutoff, side_label) {
    estimate_list <- vector("list", L_here)
    PIP_list <- vector("list", L_here)

    for (ll in seq_len(L_here)) {
      post_draws <- array(
        draw_array[post_idx, ll, , , drop = FALSE],
        dim = c(length(post_idx), p, p)
      )
      PIP <- apply(post_draws != 0, c(2, 3), mean)
      estimate <- matrix(0, p, p)

      for (i in seq_len(p)) {
        for (j in seq_len(p)) {
          draws_ij <- post_draws[, i, j]
          active <- draws_ij != 0

          if (is.finite(PIP[i, j]) && PIP[i, j] > cutoff && any(active)) {
            estimate[i, j] <- mean(draws_ij[active], na.rm = TRUE)
          }
        }
      }

      estimate_list[[ll]] <- estimate
      PIP_list[[ll]] <- PIP
    }

    names(estimate_list) <- paste0(side_label, seq_len(L_here))
    names(PIP_list) <- paste0(side_label, seq_len(L_here))

    list(estimate = estimate_list, PIP = PIP_list)
  }

  post_A <- posterior_summary(A_keep, G_here, post_cut, "A")
  post_B <- posterior_summary(B_keep, N_here, post_cut, "B")

  ## Group-aware lag gate：先做原本的 element/group PIP selection，再檢查
  ## 每個 lag 是否在 A、B 兩側都呈現至少一個 group 大小的整體 signal。
  ## 此規則對 lag 1、2、3 完全相同，沒有使用真實的 zero-lag label。
  raw_n_selected_A <- vapply(
    post_A$PIP,
    function(PIP) sum(PIP > post_cut),
    integer(1)
  )
  raw_n_selected_B <- vapply(
    post_B$PIP,
    function(PIP) sum(PIP > post_cut),
    integer(1)
  )

  lag_gate_threshold_A <- max(
    min_lag_selected_A,
    ceiling(lag_gate_relative_fraction * max(raw_n_selected_A))
  )
  lag_gate_threshold_B <- max(
    min_lag_selected_B,
    ceiling(lag_gate_relative_fraction * max(raw_n_selected_B))
  )

  lag_active <- if (use_lag_gate) {
    raw_n_selected_A >= lag_gate_threshold_A &
      raw_n_selected_B >= lag_gate_threshold_B
  } else {
    rep(TRUE, L_here)
  }
  names(lag_active) <- paste0("lag", seq_len(L_here))

  A_hat_final <- post_A$estimate
  B_hat_final <- post_B$estimate

  for (ll in seq_len(L_here)) {
    if (!lag_active[ll]) {
      A_hat_final[[ll]] <- matrix(0, G_here, G_here)
      B_hat_final[[ll]] <- matrix(0, N_here, N_here)
    }
  }

  list(
    A_hat = A_hat_final,
    B_hat = B_hat_final,
    A_hat_raw = post_A$estimate,
    B_hat_raw = post_B$estimate,
    PIP_A = post_A$PIP,
    PIP_B = post_B$PIP,
    raw_n_selected_A = raw_n_selected_A,
    raw_n_selected_B = raw_n_selected_B,
    lag_gate_threshold_A = lag_gate_threshold_A,
    lag_gate_threshold_B = lag_gate_threshold_B,
    lag_active = lag_active,
    warm_start_lag3_sign = warm_start_lag3_sign,
    warm_score_positive = warm_score_positive,
    warm_score_negative = warm_score_negative,
    A_chain = A_keep[post_idx, , , , drop = FALSE],
    B_chain = B_keep[post_idx, , , , drop = FALSE],
    Sigma_A_last = Sigma_A_current,
    Sigma_B_last = Sigma_B_current,
    runtime_sec = runtime_sec
  )
}

###############################################################################
## 8) 評估函數
###############################################################################
support01 <- function(M, threshold = 1e-12) {
  out <- abs(M) > threshold
  storage.mode(out) <- "integer"
  out
}

classification_metrics <- function(truth01, estimate01) {
  truth <- as.integer(truth01 != 0)
  estimate <- as.integer(estimate01 != 0)

  TP <- sum(truth == 1L & estimate == 1L)
  FP <- sum(truth == 0L & estimate == 1L)
  FN <- sum(truth == 1L & estimate == 0L)
  TN <- sum(truth == 0L & estimate == 0L)

  precision <- if (TP + FP == 0L) 0 else TP / (TP + FP)
  recall <- if (TP + FN == 0L) 0 else TP / (TP + FN)
  F1 <- if (precision + recall == 0) 0 else {
    2 * precision * recall / (precision + recall)
  }
  AEIR <- if (TP + FN == 0L) NA_real_ else TP / (TP + FN)
  IEIR <- if (TN + FP == 0L) NA_real_ else TN / (TN + FP)

  c(
    TP = TP,
    FP = FP,
    FN = FN,
    TN = TN,
    precision = precision,
    recall = recall,
    F1 = F1,
    AEIR = AEIR,
    IEIR = IEIR
  )
}

aggregate_classification <- function(metric_list) {
  TP <- sum(vapply(metric_list, function(x) x["TP"], numeric(1)))
  FP <- sum(vapply(metric_list, function(x) x["FP"], numeric(1)))
  FN <- sum(vapply(metric_list, function(x) x["FN"], numeric(1)))
  TN <- sum(vapply(metric_list, function(x) x["TN"], numeric(1)))

  precision <- if (TP + FP == 0) 0 else TP / (TP + FP)
  recall <- if (TP + FN == 0) 0 else TP / (TP + FN)
  F1 <- if (precision + recall == 0) 0 else {
    2 * precision * recall / (precision + recall)
  }
  AEIR <- if (TP + FN == 0) NA_real_ else TP / (TP + FN)
  IEIR <- if (TN + FP == 0) NA_real_ else TN / (TN + FP)

  c(
    TP = TP, FP = FP, FN = FN, TN = TN,
    precision = precision, recall = recall,
    F1 = F1, AEIR = AEIR, IEIR = IEIR
  )
}

forecast_metrics_mar3 <- function(Y_arr, T_train, A_list, B_list) {
  T_all <- dim(Y_arr)[3]
  L_here <- length(A_list)
  squared_error <- 0
  absolute_error <- 0
  count <- 0L

  for (tt in (T_train + 1L):T_all) {
    prediction <- matrix(0, nrow = nrow(A_list[[1]]), ncol = nrow(B_list[[1]]))

    for (ll in seq_len(L_here)) {
      prediction <- prediction +
        A_list[[ll]] %*% Y_arr[, , tt - ll] %*% t(B_list[[ll]])
    }

    error <- Y_arr[, , tt] - prediction
    squared_error <- squared_error + sum(error^2)
    absolute_error <- absolute_error + sum(abs(error))
    count <- count + length(error)
  }

  MSFE <- squared_error / count
  c(MSFE = MSFE, RMSE = sqrt(MSFE), MAE = absolute_error / count)
}

align_pair_to_truth <- function(A_hat, B_hat, A_true, B_true) {
  error_positive <- mse_matrix(A_hat, A_true) + mse_matrix(B_hat, B_true)
  error_negative <- mse_matrix(-A_hat, A_true) + mse_matrix(-B_hat, B_true)
  sign_use <- if (error_negative < error_positive) -1 else 1

  list(A = sign_use * A_hat, B = sign_use * B_hat, sign = sign_use)
}

mcse_one <- function(x, method = "bm") {
  x <- x[is.finite(x)]

  if (length(x) < 5L) return(c(mcse = NA_real_, ess = NA_real_))
  if (sd(x) < .Machine$double.eps) {
    return(c(mcse = 0, ess = length(x)))
  }

  mcse_fit <- tryCatch(
    mcmcse::mcse(x, method = method),
    error = function(e) NULL
  )

  mcse_value <- if (is.null(mcse_fit)) {
    NA_real_
  } else if (is.list(mcse_fit)) {
    as.numeric(mcse_fit$se)
  } else {
    as.numeric(mcse_fit)
  }

  ess_value <- tryCatch(
    as.numeric(mcmcse::ess(x)),
    error = function(e) NA_real_
  )

  c(mcse = mcse_value, ess = ess_value)
}

selected_chain_diagnostics <- function(chain, estimate,
                                       method = "bm",
                                       threshold = 0.05) {
  selected <- which(abs(estimate) > 1e-12, arr.ind = TRUE)

  if (nrow(selected) == 0L) {
    return(c(n_selected = 0, n_mcse_bad = 0, min_ess = NA_real_))
  }

  mcse_values <- rep(NA_real_, nrow(selected))
  ess_values <- rep(NA_real_, nrow(selected))

  for (kk in seq_len(nrow(selected))) {
    i <- selected[kk, 1]
    j <- selected[kk, 2]
    diag_ij <- mcse_one(chain[, i, j], method = method)
    mcse_values[kk] <- diag_ij["mcse"]
    ess_values[kk] <- diag_ij["ess"]
  }

  c(
    n_selected = nrow(selected),
    n_mcse_bad = sum(is.finite(mcse_values) & mcse_values > threshold),
    min_ess = if (any(is.finite(ess_values))) {
      min(ess_values, na.rm = TRUE)
    } else {
      NA_real_
    }
  )
}

###############################################################################
## 9) 執行單一 simulation seed
###############################################################################
run_one_seed <- function(simulation_seed, mcmc_seed, verbose = TRUE) {
Y_arr <- simulate_mar3(
  seed = simulation_seed,
  true_par = true_par,
  T_total = T_total,
  burn = simulation_burn
)

fit <- fit_mar3_groupwise(
  Y_arr = Y_arr,
  T_train = T_train,
  seg_idx_A = oracle_seg_A,
  seg_idx_B = oracle_seg_B,
  mcmc_seed = mcmc_seed,
  K_outer = K_outer,
  burnin_outer = burnin_outer,
  warm_sweeps = warm_sweeps,
  post_cut = post_cut,
  use_lag_gate = use_lag_gate,
  min_lag_selected_A = min_lag_selected_A,
  min_lag_selected_B = min_lag_selected_B,
  lag_gate_relative_fraction = lag_gate_relative_fraction,
  random_lag_scan = random_lag_scan,
  use_two_start_warmup = use_two_start_warmup,
  verbose_every = verbose_every,
  verbose = verbose
)

Phi_hat <- Map(
  function(A, B) kronecker(B, A),
  fit$A_hat,
  fit$B_hat
)

aligned <- lapply(seq_len(L), function(ll) {
  align_pair_to_truth(
    fit$A_hat[[ll]], fit$B_hat[[ll]],
    true_par$A[[ll]], true_par$B[[ll]]
  )
})

truth_support <- c(
  lapply(true_par$A, support01),
  lapply(true_par$B, support01)
)
estimate_support <- c(
  lapply(fit$A_hat, support01),
  lapply(fit$B_hat, support01)
)

matrix_names <- c("A1", "A2", "A3", "B1", "B2", "B3")
names(truth_support) <- matrix_names
names(estimate_support) <- matrix_names

class_metrics <- Map(
  classification_metrics,
  truth_support,
  estimate_support
)
names(class_metrics) <- matrix_names
class_micro <- aggregate_classification(class_metrics)

## Phi_l = B_l (kronecker) A_l 是每一個 lag 的實際向量化動態效果。
## 對 lag 2 而言，IEIR_Phi2 是檢查「整個 lag 2 effect 為零」最直接的指標。
class_Phi <- lapply(seq_len(L), function(ll) {
  classification_metrics(
    support01(true_par$Phi[[ll]]),
    support01(Phi_hat[[ll]])
  )
})
names(class_Phi) <- paste0("Phi", seq_len(L))

class_macro_AEIR <- mean(
  vapply(class_metrics, function(x) x["AEIR"], numeric(1)),
  na.rm = TRUE
)
class_macro_IEIR <- mean(
  vapply(class_metrics, function(x) x["IEIR"], numeric(1)),
  na.rm = TRUE
)
class_macro_F1 <- mean(
  vapply(class_metrics, function(x) x["F1"], numeric(1)),
  na.rm = TRUE
)

forecast <- forecast_metrics_mar3(
  Y_arr, T_train, fit$A_hat, fit$B_hat
)
oracle_forecast <- forecast_metrics_mar3(
  Y_arr, T_train, true_par$A, true_par$B
)

naive_A <- list(diag(G), matrix(0, G, G), matrix(0, G, G))
naive_B <- list(diag(N), matrix(0, N, N), matrix(0, N, N))
naive_forecast <- forecast_metrics_mar3(
  Y_arr, T_train, naive_A, naive_B
)

diagnostics <- setNames(vector("list", length(matrix_names)), matrix_names)

for (ll in seq_len(L)) {
  if (do_mcse_diagnostics) {
    A_chain_l <- array(
      fit$A_chain[, ll, , , drop = FALSE],
      dim = c(dim(fit$A_chain)[1], G, G)
    )
    B_chain_l <- array(
      fit$B_chain[, ll, , , drop = FALSE],
      dim = c(dim(fit$B_chain)[1], N, N)
    )

    diagnostics[[paste0("A", ll)]] <- selected_chain_diagnostics(
      A_chain_l,
      fit$A_hat[[ll]],
      method = mcse_method,
      threshold = mcse_threshold
    )
    diagnostics[[paste0("B", ll)]] <- selected_chain_diagnostics(
      B_chain_l,
      fit$B_hat[[ll]],
      method = mcse_method,
      threshold = mcse_threshold
    )
  } else {
    diagnostics[[paste0("A", ll)]] <- c(
      n_selected = sum(estimate_support[[paste0("A", ll)]]),
      n_mcse_bad = NA_real_,
      min_ess = NA_real_
    )
    diagnostics[[paste0("B", ll)]] <- c(
      n_selected = sum(estimate_support[[paste0("B", ll)]]),
      n_mcse_bad = NA_real_,
      min_ess = NA_real_
    )
  }
}

result <- data.frame(
  simulation_seed = simulation_seed,
  mcmc_seed = mcmc_seed,
  method = "MAR3_oracle_groupwise_strong_signal_lag_gate",
  status = "ok",
  G = G,
  N = N,
  L = L,
  K_group_A = K_group_A,
  K_group_B = K_group_B,
  T_total = T_total,
  T_train = T_train,
  T_test = T_test,
  K_outer = K_outer,
  burnin_outer = burnin_outer,
  warm_sweeps = warm_sweeps,
  signal_scale_lag1 = signal_scale_lag1,
  signal_scale_lag3 = signal_scale_lag3,
  prior_diag_A = prior_diag_A,
  prior_off_A = prior_off_A,
  prior_diag_B = prior_diag_B,
  prior_off_B = prior_off_B,
  post_cut = post_cut,
  use_lag_gate = use_lag_gate,
  min_lag_selected_A = min_lag_selected_A,
  min_lag_selected_B = min_lag_selected_B,
  lag_gate_relative_fraction = lag_gate_relative_fraction,
  lag_gate_threshold_A = fit$lag_gate_threshold_A,
  lag_gate_threshold_B = fit$lag_gate_threshold_B,
  random_lag_scan = random_lag_scan,
  use_two_start_warmup = use_two_start_warmup,
  warm_start_lag3_sign = fit$warm_start_lag3_sign,
  warm_score_positive = fit$warm_score_positive,
  warm_score_negative = fit$warm_score_negative,
  lag1_active_after_gate = unname(fit$lag_active["lag1"]),
  lag2_active_after_gate = unname(fit$lag_active["lag2"]),
  lag3_active_after_gate = unname(fit$lag_active["lag3"]),
  raw_n_selected_A1 = unname(fit$raw_n_selected_A["A1"]),
  raw_n_selected_A2 = unname(fit$raw_n_selected_A["A2"]),
  raw_n_selected_A3 = unname(fit$raw_n_selected_A["A3"]),
  raw_n_selected_B1 = unname(fit$raw_n_selected_B["B1"]),
  raw_n_selected_B2 = unname(fit$raw_n_selected_B["B2"]),
  raw_n_selected_B3 = unname(fit$raw_n_selected_B["B3"]),
  companion_rho_true = true_par$companion_rho,
  runtime_sec = fit$runtime_sec,
  msfe_test = unname(forecast["MSFE"]),
  rmse_test = unname(forecast["RMSE"]),
  mae_test = unname(forecast["MAE"]),
  oracle_msfe_test = unname(oracle_forecast["MSFE"]),
  naive_msfe_test = unname(naive_forecast["MSFE"]),
  msfe_over_oracle = unname(forecast["MSFE"] / oracle_forecast["MSFE"]),
  mse_A1 = mse_matrix(aligned[[1]]$A, true_par$A$A1),
  mse_A2 = mse_matrix(aligned[[2]]$A, true_par$A$A2),
  mse_A3 = mse_matrix(aligned[[3]]$A, true_par$A$A3),
  mse_B1 = mse_matrix(aligned[[1]]$B, true_par$B$B1),
  mse_B2 = mse_matrix(aligned[[2]]$B, true_par$B$B2),
  mse_B3 = mse_matrix(aligned[[3]]$B, true_par$B$B3),
  mse_Phi1 = mse_matrix(Phi_hat[[1]], true_par$Phi[[1]]),
  mse_Phi2 = mse_matrix(Phi_hat[[2]], true_par$Phi[[2]]),
  mse_Phi3 = mse_matrix(Phi_hat[[3]], true_par$Phi[[3]]),
  f1_micro = unname(class_micro["F1"]),
  AEIR_micro = unname(class_micro["AEIR"]),
  IEIR_micro = unname(class_micro["IEIR"]),
  f1_macro = class_macro_F1,
  AEIR_macro = class_macro_AEIR,
  IEIR_macro = class_macro_IEIR,
  A2_hat_all_zero = all(fit$A_hat$A2 == 0),
  B2_hat_all_zero = all(fit$B_hat$B2 == 0),
  Phi2_hat_all_zero = all(Phi_hat[[2]] == 0),
  lag2_effect_zero_recovered = all(Phi_hat[[2]] == 0),
  lag2_both_factors_zero_recovered =
    all(fit$A_hat$A2 == 0) && all(fit$B_hat$B2 == 0),
  n_selected_A2 = sum(estimate_support$A2),
  n_selected_B2 = sum(estimate_support$B2),
  n_selected_Phi2 = sum(support01(Phi_hat[[2]])),
  IEIR_Phi2 = unname(class_Phi$Phi2["IEIR"]),
  max_PIP_A2 = max(fit$PIP_A$A2),
  max_PIP_B2 = max(fit$PIP_B$B2),
  frobenius_A2_hat = frobenius_norm(fit$A_hat$A2),
  frobenius_B2_hat = frobenius_norm(fit$B_hat$B2),
  frobenius_Phi2_hat = frobenius_norm(Phi_hat[[2]]),
  group_A = group_to_string(oracle_seg_A),
  group_B = group_to_string(oracle_seg_B),
  error_msg = "",
  stringsAsFactors = FALSE
)

## 加入每一個矩陣的 selection metrics 與 MCMC diagnostics。
for (nm in matrix_names) {
  result[[paste0("f1_", nm)]] <- unname(class_metrics[[nm]]["F1"])
  result[[paste0("AEIR_", nm)]] <- unname(class_metrics[[nm]]["AEIR"])
  result[[paste0("IEIR_", nm)]] <- unname(class_metrics[[nm]]["IEIR"])
  result[[paste0("TP_", nm)]] <- unname(class_metrics[[nm]]["TP"])
  result[[paste0("FP_", nm)]] <- unname(class_metrics[[nm]]["FP"])
  result[[paste0("FN_", nm)]] <- unname(class_metrics[[nm]]["FN"])
  result[[paste0("TN_", nm)]] <- unname(class_metrics[[nm]]["TN"])
  result[[paste0("n_mcse_bad_", nm)]] <-
    unname(diagnostics[[nm]]["n_mcse_bad"])
  result[[paste0("min_ess_", nm)]] <-
    unname(diagnostics[[nm]]["min_ess"])
}

## 預設只保留每個 seed 的一列評估結果；如需個別估計再開啟此選項。
if (save_seed_estimates) {
  dir.create(seed_output_dir, showWarnings = FALSE, recursive = TRUE)
  seed_prefix <- file.path(
    seed_output_dir,
    sprintf("seed_%03d", simulation_seed)
  )

  saveRDS(
    list(
      settings = list(
        G = G, N = N, L = L,
        T_total = T_total, T_train = T_train,
        simulation_seed = simulation_seed,
        mcmc_seed = mcmc_seed,
        K_outer = K_outer,
        burnin_outer = burnin_outer,
        post_cut = post_cut,
        signal_scale_lag1 = signal_scale_lag1,
        signal_scale_lag3 = signal_scale_lag3,
        use_lag_gate = use_lag_gate,
        min_lag_selected_A = min_lag_selected_A,
        min_lag_selected_B = min_lag_selected_B,
        lag_gate_relative_fraction = lag_gate_relative_fraction,
        random_lag_scan = random_lag_scan,
        use_two_start_warmup = use_two_start_warmup
      ),
      true_A = true_par$A,
      true_B = true_par$B,
      A_hat = fit$A_hat,
      B_hat = fit$B_hat,
      A_hat_before_lag_gate = fit$A_hat_raw,
      B_hat_before_lag_gate = fit$B_hat_raw,
      PIP_A = fit$PIP_A,
      PIP_B = fit$PIP_B,
      lag_active = fit$lag_active,
      lag_gate_threshold_A = fit$lag_gate_threshold_A,
      lag_gate_threshold_B = fit$lag_gate_threshold_B,
      raw_n_selected_A = fit$raw_n_selected_A,
      raw_n_selected_B = fit$raw_n_selected_B,
      result = result
    ),
    paste0(seed_prefix, "_estimates.rds")
  )
}

if (save_full_chain) {
  dir.create(seed_output_dir, showWarnings = FALSE, recursive = TRUE)
  chain_path <- file.path(
    seed_output_dir,
    sprintf("seed_%03d_full_chain.rds", simulation_seed)
  )
  saveRDS(
    list(A_chain = fit$A_chain, B_chain = fit$B_chain),
    chain_path
  )
}

if (verbose) {
cat("\n================ LAG 2 ZERO RECOVERY ================\n")
cat("A2 true is all zero:", all(true_par$A$A2 == 0), "\n")
cat("B2 true is all zero:", all(true_par$B$B2 == 0), "\n")
cat("A2 estimate is all zero:", result$A2_hat_all_zero, "\n")
cat("B2 estimate is all zero:", result$B2_hat_all_zero, "\n")
cat("Phi2 estimate is all zero:", result$Phi2_hat_all_zero, "\n")
cat("Lag 2 active after group-aware gate:", result$lag2_active_after_gate, "\n")
cat("Raw selected A2/B2 before gate:",
    result$raw_n_selected_A2, "/", result$raw_n_selected_B2, "\n")
cat("Selected A2 elements:", result$n_selected_A2, "of", G * G, "\n")
cat("Selected B2 elements:", result$n_selected_B2, "of", N * N, "\n")
cat("Selected Phi2 elements:", result$n_selected_Phi2, "of", (G * N)^2, "\n")
cat("IEIR A2:", round(result$IEIR_A2, 4), "\n")
cat("IEIR B2:", round(result$IEIR_B2, 4), "\n")
cat("IEIR Phi2:", round(result$IEIR_Phi2, 4), "\n")
cat("Maximum PIP A2:", round(result$max_PIP_A2, 4), "\n")
cat("Maximum PIP B2:", round(result$max_PIP_B2, 4), "\n")
cat("=====================================================\n")

cat("\n================ ACTIVE LAG CHECK ====================\n")
cat("Lag 1 active after gate:", result$lag1_active_after_gate, "\n")
cat("Lag 2 active after gate:", result$lag2_active_after_gate, "\n")
cat("Lag 3 active after gate:", result$lag3_active_after_gate, "\n")
cat("Lag-gate thresholds (A/B):",
    result$lag_gate_threshold_A, "/", result$lag_gate_threshold_B, "\n")
cat("Raw A selections (lag 1/2/3):",
    result$raw_n_selected_A1, result$raw_n_selected_A2,
    result$raw_n_selected_A3, "\n")
cat("Raw B selections (lag 1/2/3):",
    result$raw_n_selected_B1, result$raw_n_selected_B2,
    result$raw_n_selected_B3, "\n")
cat("Lag 3 F1 / AEIR / IEIR (A-side):",
    round(result$f1_A3, 4), round(result$AEIR_A3, 4),
    round(result$IEIR_A3, 4), "\n")
cat("Lag 3 F1 / AEIR / IEIR (B-side):",
    round(result$f1_B3, 4), round(result$AEIR_B3, 4),
    round(result$IEIR_B3, 4), "\n")
cat("=====================================================\n")

cat("\n================ FINAL RESULT ========================\n")
cat("Simulation seed:", simulation_seed, "\n")
if (save_seed_estimates) {
  cat("Estimate RDS:", paste0(seed_prefix, "_estimates.rds"), "\n")
}
cat("Test MSFE:", round(result$msfe_test, 6), "\n")
cat("F1 micro:", round(result$f1_micro, 4), "\n")
cat("AEIR micro:", round(result$AEIR_micro, 4), "\n")
cat("IEIR micro:", round(result$IEIR_micro, 4), "\n")
cat("Runtime (seconds):", round(result$runtime_sec, 2), "\n")
cat("=====================================================\n")
}

result
}

###############################################################################
## 10) 100-seed 結果保存與 summary helper
###############################################################################
bind_rows_fill <- function(x, y) {
  all_names <- union(names(x), names(y))

  for (nm in setdiff(all_names, names(x))) x[[nm]] <- rep(NA, nrow(x))
  for (nm in setdiff(all_names, names(y))) y[[nm]] <- rep(NA, nrow(y))

  x <- x[, all_names, drop = FALSE]
  y <- y[, all_names, drop = FALSE]
  rbind(x, y)
}

save_result_row <- function(row, path) {
  if (file.exists(path)) {
    old <- tryCatch(
      read.csv(path, stringsAsFactors = FALSE, check.names = FALSE),
      error = function(e) NULL
    )

    if (!is.null(old) && "simulation_seed" %in% names(old)) {
      ## 同一 seed 若先前失敗或重跑，以最新結果取代，避免重複列。
      old <- old[old$simulation_seed != row$simulation_seed, , drop = FALSE]
      combined <- bind_rows_fill(old, row)
    } else {
      combined <- row
    }
  } else {
    combined <- row
  }

  if ("simulation_seed" %in% names(combined)) {
    combined <- combined[
      order(combined$simulation_seed), , drop = FALSE
    ]
  }

  write.csv(combined, path, row.names = FALSE)
  invisible(combined)
}

make_error_row <- function(simulation_seed, mcmc_seed, message_text) {
  data.frame(
    simulation_seed = simulation_seed,
    mcmc_seed = mcmc_seed,
    method = "MAR3_oracle_groupwise_strong_signal_lag_gate",
    status = "error",
    G = G,
    N = N,
    L = L,
    K_group_A = K_group_A,
    K_group_B = K_group_B,
    T_total = T_total,
    T_train = T_train,
    T_test = T_test,
    K_outer = K_outer,
    burnin_outer = burnin_outer,
    warm_sweeps = warm_sweeps,
    signal_scale_lag1 = signal_scale_lag1,
    signal_scale_lag3 = signal_scale_lag3,
    prior_diag_A = prior_diag_A,
    prior_off_A = prior_off_A,
    prior_diag_B = prior_diag_B,
    prior_off_B = prior_off_B,
    post_cut = post_cut,
    error_msg = as.character(message_text),
    stringsAsFactors = FALSE
  )
}

build_summary <- function(result_path, summary_path) {
  if (!file.exists(result_path)) return(invisible(NULL))

  results <- read.csv(
    result_path,
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
  ok <- results[results$status == "ok", , drop = FALSE]
  if (nrow(ok) == 0L) return(invisible(NULL))

  fixed_columns <- c(
    "simulation_seed", "mcmc_seed", "G", "N", "L",
    "K_group_A", "K_group_B", "T_total", "T_train", "T_test",
    "K_outer", "burnin_outer", "warm_sweeps",
    "signal_scale_lag1", "signal_scale_lag3",
    "prior_diag_A", "prior_off_A", "prior_diag_B", "prior_off_B",
    "post_cut", "use_lag_gate", "min_lag_selected_A",
    "min_lag_selected_B", "lag_gate_relative_fraction",
    "random_lag_scan", "use_two_start_warmup"
  )

  numeric_or_logical <- names(ok)[vapply(
    ok,
    function(x) is.numeric(x) || is.integer(x) || is.logical(x),
    logical(1)
  )]
  metric_columns <- setdiff(numeric_or_logical, fixed_columns)

  summary_rows <- lapply(metric_columns, function(metric) {
    x <- as.numeric(ok[[metric]])
    finite_x <- x[is.finite(x)]

    data.frame(
      method = "MAR3_oracle_groupwise_strong_signal_lag_gate",
      metric = metric,
      n = length(finite_x),
      mean = if (length(finite_x) > 0L) mean(finite_x) else NA_real_,
      sd = if (length(finite_x) >= 2L) sd(finite_x) else NA_real_,
      median = if (length(finite_x) > 0L) median(finite_x) else NA_real_,
      min = if (length(finite_x) > 0L) min(finite_x) else NA_real_,
      max = if (length(finite_x) > 0L) max(finite_x) else NA_real_,
      stringsAsFactors = FALSE
    )
  })

  summary_table <- do.call(rbind, summary_rows)
  write.csv(summary_table, summary_path, row.names = FALSE)
  invisible(summary_table)
}

###############################################################################
## 11) 主程式：100 seeds，可中斷續跑
###############################################################################
completed_seeds <- integer(0)

if (file.exists(result_csv)) {
  previous_results <- tryCatch(
    read.csv(result_csv, stringsAsFactors = FALSE),
    error = function(e) NULL
  )

  if (!is.null(previous_results) &&
      all(c("simulation_seed", "status") %in% names(previous_results))) {
    ## 成功的 seed 一律跳過；error seed 在下次執行時會自動重試。
    completed_seeds <- previous_results$simulation_seed[
      previous_results$status == "ok"
    ]
    cat("Detected", length(completed_seeds), "successful completed seeds.\n")
  }
}

for (simulation_seed in simulation_seeds) {
  if (simulation_seed %in% completed_seeds) next

  mcmc_seed <- mcmc_seed_base + simulation_seed

  cat(
    "\n================ SIMULATION SEED",
    simulation_seed, "OF", length(simulation_seeds),
    "================\n"
  )

  result_row <- tryCatch(
    run_one_seed(
      simulation_seed = simulation_seed,
      mcmc_seed = mcmc_seed,
      verbose = TRUE
    ),
    error = function(e) {
      message("Seed ", simulation_seed, " failed: ", conditionMessage(e))
      make_error_row(
        simulation_seed = simulation_seed,
        mcmc_seed = mcmc_seed,
        message_text = conditionMessage(e)
      )
    }
  )

  save_result_row(result_row, result_csv)
  build_summary(result_csv, summary_csv)

  cat(
    "saved seed", simulation_seed,
    "| status =", result_row$status,
    "| result rows are in", result_csv, "\n"
  )

  rm(result_row)
  gc()
}

###############################################################################
## 12) 最終 100-seed summary
###############################################################################
summary_table <- build_summary(result_csv, summary_csv)
final_results <- read.csv(result_csv, stringsAsFactors = FALSE)
final_ok <- final_results[final_results$status == "ok", , drop = FALSE]

cat("\n================ 100-SEED FINAL SUMMARY ==============\n")
cat("Successful seeds:", nrow(final_ok), "of", length(simulation_seeds), "\n")
cat("Detailed results:", result_csv, "\n")
cat("Summary:", summary_csv, "\n")

if (nrow(final_ok) > 0L) {
  cat(
    "Lag 2 both factors zero recovery rate:",
    round(mean(final_ok$lag2_both_factors_zero_recovered), 4), "\n"
  )
  cat(
    "Lag 1 / lag 2 / lag 3 active rates:",
    round(mean(final_ok$lag1_active_after_gate), 4),
    round(mean(final_ok$lag2_active_after_gate), 4),
    round(mean(final_ok$lag3_active_after_gate), 4), "\n"
  )
  cat("Mean test MSFE:", round(mean(final_ok$msfe_test), 6), "\n")
  cat("Mean F1 micro:", round(mean(final_ok$f1_micro), 4), "\n")
  cat("Mean AEIR micro:", round(mean(final_ok$AEIR_micro), 4), "\n")
  cat("Mean IEIR micro:", round(mean(final_ok$IEIR_micro), 4), "\n")
  cat("Mean runtime (seconds):", round(mean(final_ok$runtime_sec), 2), "\n")
}
cat("=====================================================\n")
