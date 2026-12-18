#' Sensitivity analysis for unmeasured mediator-outcome confounding
#'
#' `hdmvm_sens()` computes robustness values for every reported estimand of a
#' [hdmvmed()] fit, robustness values for the selected set of mediators, and
#' benchmarks implied by the measured confounders.
#'
#' @param fit An object returned by [hdmvmed()].
#' @param Q_method How to estimate the full design scalar
#'   \eqn{Q=\alpha\Sigma_M^{-1}\alpha^\top} used for the DE: `"both"`
#'   (default; the larger of the two estimates), `"plugin"`, or `"crossfit"`.
#'   See Details.
#' @param de_Q Design scalar for the DE: `"full"` (default) or
#'   `"selected"` (\eqn{Q_{\hat T_k}}, the same as for the TIDE). See Details.
#' @param ci_type Which intervals to use: `"wald"` (default), or, if the fit
#'   was bootstrapped, `"percentile"`, `"basic"` or `"bca"`.
#' @param signal_const The constant \eqn{c_\theta} in the reference threshold
#'   \eqn{\theta_{jk}=c_\theta\,\mathrm{se}_{jk}\sqrt{2L_n}} of the selection
#'   robustness values; defaults to 1. Vary it with
#'   [hdmvm_sens_signal_sensitivity()].
#' @param sel_quantile Lower quantile reported alongside the minima of the
#'   selection robustness values.
#' @param report_only Logical. If `FALSE` (the default), the erosion
#'   robustness value is the minimum over all selected pairs, as defined in
#'   the paper. If `TRUE`, it is computed only over reported findings:
#'   selected pairs whose PIDE interval excludes zero.
#' @param crossfit_folds Number of folds for the cross-fitted \eqn{Q}.
#' @param seed Seed for the cross-fitting split (the global random number
#'   stream is restored afterwards).
#'
#' @returns An object of class `"hdmvm_sens"` with components
#' * `tide`, `de`: data frames, one row per outcome, with the estimate,
#'   interval, design scalar `Q`, bias scale `vartheta`, robustness value `RV`
#'   and its `reading`;
#' * `pide`: the same for the selected mediator-outcome pairs;
#' * `coef`: robustness values of the debiased coefficients
#'   \eqn{\check\phi^d_{jk}} for the selected pairs;
#' * `selection`: the erosion and spurious-selection robustness values;
#' * `benchmark`: the sensitivity parameters implied by each measured
#'   confounder;
#' * `Q`: the design scalars; `meta`: settings and quantities used by the
#'   other functions.
#'
#' @details
#' **Sensitivity parameters.** A scalar unmeasured confounder \eqn{U} enters
#' the mediator and outcome errors. \eqn{R^2_M} is the \eqn{R^2} of \eqn{U} on
#' the mediator errors (shared across outcomes); \eqn{R^2_Y(k)} is the share of
#' the outcome-\eqn{k} error variance due to \eqn{U}; and
#' \eqn{\rho_k=\sqrt{R^2_MR^2_Y(k)}}. With \eqn{p=q=1}, \eqn{\rho} is the
#' residual correlation of Imai and Yamamoto (2013).
#'
#' **Worst-case bias.** For a linear combination \eqn{c\,\phi_{\cdot k}} of the
#' mediator coefficients, the bias is at most \eqn{\vartheta\,g(\rho_k)} with
#' \eqn{g(\rho)=\rho/\sqrt{1-\rho^2}} and
#' \eqn{\vartheta=\tilde\sigma_k\sqrt{c\Sigma_M^{-1}c^\top}}, where \eqn{\tilde\sigma_k}
#'  is the observed residual standard deviation. The bound is attained by a confounder
#'  whose mediator loadings are proportional to \eqn{c}. The total effect (`"TE"` rows
#'  of the fit) is invariant to this kind of confounding and therefore has no
#'  robustness value; a mediator-outcome confounder of the postulated form
#'  shifts the TIDE and the DE by equal and opposite amounts.
#'
#' **Robustness values.** For an interval \eqn{[l,u]} and
#' \eqn{d=\min(|l|,|u|)}, \eqn{\mathrm{RV}=g^{-1}(d/\vartheta)} with
#' \eqn{g^{-1}(x)=x/\sqrt{1+x^2}}. If the interval excludes zero, RV is the
#' smallest \eqn{\rho} at which the bias-adjusted interval reaches zero
#' (robustness of significance); if it covers zero, RV is the smallest
#' \eqn{\rho} at which a confounder of the appropriate sign could move it to
#' exclude zero (robustness of non-significance). On the symmetric scale
#' \eqn{R^2_M=R^2_Y(k)=R^2}, RV is the common \eqn{R^2}. RV is always below 1.
#' For a coefficient with \eqn{t}-statistic \eqn{t_{jk}},
#' \eqn{\mathrm{RV}_{jk}=g^{-1}(||t_{jk}|-z_{1-a/2}|/\sqrt n)}.
#'
#' **Design scalars.** For the TIDE, the estimator sums over the mediators in
#' its TIDE set \eqn{\hat T_k} (`fit$tide_set`; the selected set
#' \eqn{\hat S_k} when the fit used `tide_set = "selected"`), so
#' \eqn{\vartheta=\tilde\sigma_k\sqrt{\hat Q_{\hat T_k}}} with
#' \eqn{\hat Q_T=\hat\alpha_T\hat\Theta_{TT}\hat\alpha_T^\top}.
#' For the DE, the bound is with the full \eqn{Q=\alpha\Sigma_M^{-1}\alpha^\top},
#' because the pseudo-true exposure coefficient is \eqn{\tau_k-\alpha h_k}, which
#' involves every mediator. The plug-in \eqn{\hat\alpha\hat\Theta_{MM}\hat\alpha^\top}
#' is biased upward  (by about \eqn{p/(n\hat\sigma^2_{A|Z})}, because every
#' \eqn{\hat\alpha_j} is noisy), and so conservative; the cross-fitted
#' \eqn{R^2_{A\sim M}/[\sigma^2_{A|Z}(1-R^2_{A\sim M})]}, with \eqn{R^2_{A\sim M}}
#' the cross-fitted lasso \eqn{R^2} of the exposure on the mediators given
#' the confounders, is biased downward by shrinkage. `Q_method = "both"`
#' takes the larger.
#'
#' **Using \eqn{Q_{\hat T_k}} for the DE** (`de_Q = "selected"`) changes what
#' the bound covers. The DE bias is
#' \eqn{-\alpha h_k=-\alpha_{T_k}h_{T_k,k}-\alpha_{T_k^c}h_{T_k^c,k}},
#' and \eqn{Q_{T_k}} accounts only for the first term. The second term is
#' negligible only under a local-confounding condition, that is, when the
#' confounder's effect on the mediators outside the set is small. Otherwise the
#' bound can be too small or too large: \eqn{Q_T} may be larger or smaller than
#' \eqn{Q}. With the selected scalar the TIDE and DE bounds are equal and opposite,
#' but the estimated total effect \eqn{\hat\delta_k+\hat\zeta_k} is then not
#' invariant to confounding: under confounding it is biased by
#' \eqn{-\alpha_{T_k^c}h_{T_k^c,k}}. The full scalar keeps the DE bound valid
#' without that condition, at the price of a noisier estimate of \eqn{Q}.
#'
#' **Selection.** With the reference threshold
#' \eqn{\theta_{jk}=c_\theta\,\mathrm{se}_{jk}\sqrt{2L_n}},
#' \eqn{L_n=\log(p_nq)} and \eqn{p_n=p+1+\ell}, \eqn{\mathrm{RV}_{\rm erode}}
#' is the smallest RV over the selected pairs of a confounder that pushes
#' \eqn{|\check\phi^d_{jk}|} below \eqn{\theta_{jk}}, and
#' \eqn{\mathrm{RV}_{\rm spur}} the smallest over the unselected pairs of one
#' that pushes it above. The threshold is a reporting device only: selection
#' is by the adaptive fit. Both values are therefore descriptive: the
#' adaptive fit's decision for a pair depends on the whole fit, so they
#' neither bound nor are bounded by the confounding needed to change the
#' selected set, and \eqn{\mathrm{RV}_{\rm spur}=0} whenever an unselected
#' pair already exceeds the threshold. Vary \eqn{c_\theta} with
#' [hdmvm_sens_signal_sensitivity()].
#'
#' **Benchmarks.** For each measured confounder \eqn{Z_r}, the part of \eqn{Z_r}
#' not explained by the exposure and the other confounders, with variance
#' \eqn{\sigma_r^2=\mathrm{Var}_L(Z_r\mid A,Z_{-r})}, implies
#' \eqn{R^{2,(r)}_M} and \eqn{R^{2,(r)}_Y(k)}.
#'
#' @references
#' Cinelli, C. and Hazlett, C. (2020). Making sense of sensitivity: extending
#' omitted variable bias. \emph{JRSS-B}, \bold{82}(1), 39--67.
#'
#' Imai, K. and Yamamoto, T. (2013). Identification and sensitivity analysis
#' for multiple causal mechanisms: revisiting evidence from framing
#' experiments. \emph{Political Analysis}, \bold{21}, 141--171.
#'
#' @examples
#' \donttest{
#' data(hdmvmed_test_data)
#' fit <- hdmvmed(mediators = hdmvmed_test_data[, 7:106],
#'                confounders = hdmvmed_test_data[, 107:111],
#'                trt = hdmvmed_test_data[, 1],
#'                outcomes = hdmvmed_test_data[, 2:6], verbose = FALSE)
#' s <- hdmvm_sens(fit)
#' s
#' plot(s, outcome = 1)
#' }
#'
#' @seealso [hdmvm_sens_bias()], [hdmvm_sens_feasible()],
#'   [hdmvm_sens_signal_sensitivity()], [hdmvm_sens_r2_convert()]
#' @export
hdmvm_sens <- function(fit, Q_method = c("both", "plugin", "crossfit"), de_Q = c("full", "selected"),
                       ci_type = c("wald", "percentile", "basic", "bca"), signal_const = 1,
                       sel_quantile = 0.1, report_only = FALSE, crossfit_folds = 5, seed = 823543){
  if(!inherits(fit, "hdmvmed")) stop("`fit` must be an object returned by hdmvmed().")
  Q_method <- match.arg(Q_method); de_Q <- match.arg(de_Q); ci_type <- match.arg(ci_type)
  int <- fit$internals; e <- fit$effects
  n <- int$n; p <- int$p; q <- int$q; l <- int$l
  z <- stats::qnorm(1 - (1 - int$level) / 2)
  cols <- switch(ci_type, wald = c("lower", "upper"), percentile = c("perc_lower", "perc_upper"),
                 basic = c("basic_lower", "basic_upper"), bca = c("bca_lower", "bca_upper"))
  if(!all(cols %in% names(e))) stop("The fit has no ", ci_type, " intervals; refit with bootstrap = TRUE",
                                    if(ci_type == "bca") " and bca = TRUE", ".")
  S <- fit$selected
  St <- if(!is.null(fit$tide_set)) fit$tide_set else S    # mediators in each TIDE sum
  sig <- int$sigma_hat
  alpha <- int$alpha_s
  ThMM <- .theta_mm(int$Theta, p)

  ##### Design scalars #####
  Q_sel <- vapply(seq_len(q), function(k){
    Sk <- which(St[, k]); if(!length(Sk)) return(0)
    max(0, as.numeric(crossprod(alpha[Sk], ThMM[Sk, Sk, drop = FALSE] %*% alpha[Sk])))
  }, numeric(1))
  Qf <- .hdmvm_Q_full(int, ThMM, Q_method, crossfit_folds, seed)
  Q_de <- if(de_Q == "full") rep(Qf$Q, q) else Q_sel

  ##### TIDE and DE #####
  tide <- .hdmvm_rv_rows(e[e$estimand == "TIDE", ], cols, sig * sqrt(Q_sel), Q_sel, "TIDE")
  de <- .hdmvm_rv_rows(e[e$estimand == "DE", ], cols, sig * sqrt(Q_de), Q_de, "DE")

  ##### Coefficients and PIDEs (selected pairs) #####
  se <- int$se_phi_s
  tstat <- int$phi_d_s / se
  RV_coef <- .ginv(abs(abs(tstat) - z) / sqrt(n))
  pe <- e[e$estimand == "PIDE", ]
  sel <- which(as.numeric(S) == 1)
  if(length(sel)){
    ij <- arrayInd(sel, dim(S))
    vth <- abs(alpha[ij[, 1]]) * se[sel] * sqrt(n)
    pide <- .hdmvm_rv_rows(pe[sel, ], cols, vth, NULL, "PIDE")
    pide$mediator <- int$mnames[ij[, 1]]
    coef_tab <- data.frame(mediator = int$mnames[ij[, 1]], outcome = int$onames[ij[, 2]],
                           phi = int$phi_d_s[sel] / int$sd[ij[, 1]], t = tstat[sel],
                           RV = RV_coef[sel],
                           reading = ifelse(abs(tstat[sel]) > z, "significance", "non-significance"),
                           stringsAsFactors = FALSE)
  } else {
    pide <- NULL; coef_tab <- NULL
  }

  ##### Selection #####
  selrv <- .hdmvm_selection_rv(fit, tstat, S, n, p, q, l, signal_const, sel_quantile, report_only, pe, cols)

  ##### Benchmarks #####
  bench <- .hdmvm_benchmark(int, ThMM, sig)

  out <- list(tide = tide, de = de, pide = pide, coef = coef_tab, selection = selrv,
              benchmark = bench,
              Q = list(selected = setNames(Q_sel, int$onames), full = Qf$Q, full_detail = Qf,
                       de = setNames(Q_de, int$onames), de_Q = de_Q),
              meta = list(n = n, p = p, q = q, l = l, z = z, level = int$level, ci_type = ci_type,
                          sigma = sig, alpha = alpha, se_phi = se, selected = S, tide_set = St,
                          vartheta_tide = sig * sqrt(Q_sel), vartheta_de = sig * sqrt(Q_de),
                          Sigma_res = int$Sigma_res, signal_const = signal_const,
                          mnames = int$mnames, onames = int$onames))
  class(out) <- "hdmvm_sens"
  out
}


##### internal helper functions #####
## g^{-1}(x) = x / sqrt(1 + x^2) and g(rho) = rho / sqrt(1 - rho^2)
.ginv <- function(x) x / sqrt(1 + x^2)
.gfun <- function(rho) rho / sqrt(1 - rho^2)

## Mediator block of Theta-hat, symmetrized (only its quadratic forms are used).
.theta_mm <- function(Theta, p){
  Tm <- as.matrix(Theta[seq_len(p), seq_len(p), drop = FALSE])
  (Tm + t(Tm)) / 2
}

.hdmvm_rv_rows <- function(rows, cols, vartheta, Q, label){
  lo <- pmin(rows[[cols[1]]], rows[[cols[2]]]); hi <- pmax(rows[[cols[1]]], rows[[cols[2]]])
  excl <- !(lo <= 0 & hi >= 0)
  d <- pmin(abs(lo), abs(hi))
  RV <- ifelse(vartheta > 0, .ginv(d / vartheta), NA_real_)
  data.frame(outcome = rows$outcome, estimand = label, mediator = rows$mediator,
             est = rows$estimate, lower = lo, upper = hi, excl0 = excl,
             Q = if(is.null(Q)) NA_real_ else Q, vartheta = vartheta, RV = RV,
             reading = ifelse(excl, "significance", "non-significance"),
             row.names = NULL, stringsAsFactors = FALSE)
}

## Full Q = alpha Sigma_M^{-1} alpha': plug-in and cross-fitted.
.hdmvm_Q_full <- function(int, ThMM, method, folds, seed){
  Q_plug <- max(0, as.numeric(crossprod(int$alpha_s, ThMM %*% int$alpha_s)))
  Q_cf <- NA_real_; R2 <- NA_real_
  if(method %in% c("both", "crossfit")){
    cf <- try(.with_seed(seed, .hdmvm_crossfit_R2(int$mediators, int$confounders, int$trt, folds)),
              silent = TRUE)
    if(!inherits(cf, "try-error")){
      R2 <- cf$R2
      if(R2 < 1 - 1e-8) Q_cf <- R2 / (cf$sigma2_A * (1 - R2))
    } else if(method == "crossfit"){
      warning("Cross-fitting failed; using the plug-in Q.", call. = FALSE)
    }
  }
  Q <- switch(method, plugin = Q_plug, crossfit = if(is.finite(Q_cf)) Q_cf else Q_plug,
              both = max(c(Q_plug, Q_cf), na.rm = TRUE))
  list(Q = Q, Q_plugin = Q_plug, Q_crossfit = Q_cf, R2_AM = R2, method = method)
}

## Cross-fitted linear-projection R^2 of A on M given Z.
.hdmvm_crossfit_R2 <- function(M, Z, A, folds = 5){
  n <- length(A)
  D <- if(ncol(Z) > 0) cbind(1, Z) else matrix(1, n, 1)
  qrD <- qr(D)
  A_r <- qr.resid(qrD, A); M_r <- qr.resid(qrD, M)
  sigma2_A <- mean(A_r^2)
  fold <- sample(rep(seq_len(folds), length.out = n))
  sse <- 0
  for(v in seq_len(folds)){
    tr <- fold != v; te <- !tr
    cvf <- cv_msglasso(M_r[tr, , drop = FALSE], matrix(A_r[tr]), gamma = 0, nfolds = 5,
                       seed = v)
    b <- cvf$fit$beta[, 1, 1]; a0 <- cvf$fit$a0[1, 1]
    pr <- a0 + as.numeric(M_r[te, , drop = FALSE] %*% b)
    sse <- sse + sum((A_r[te] - pr)^2)
  }
  list(R2 = max(0, 1 - sse / (n * sigma2_A)), sigma2_A = sigma2_A)
}

.hdmvm_selection_rv <- function(fit, tstat, S, n, p, q, l, signal_const, sel_quantile,
                                report_only, pe, cols){
  Ln <- log((p + 1 + l) * q)
  thr <- signal_const * sqrt(2 * Ln)            # threshold on the |t| scale
  Rep <- S
  if(report_only){
    lo <- matrix(pmin(pe[[cols[1]]], pe[[cols[2]]]), p, q)
    hi <- matrix(pmax(pe[[cols[1]]], pe[[cols[2]]]), p, q)
    Rep <- S & !(lo <= 0 & hi >= 0)
    Rep[is.na(Rep)] <- FALSE
    if(!any(Rep)) Rep <- S
  }
  erode <- ifelse(Rep, .ginv(pmax(abs(tstat) - thr, 0) / sqrt(n)), NA_real_)
  spur <- ifelse(!S, .ginv(pmax(thr - abs(tstat), 0) / sqrt(n)), NA_real_)
  wm <- function(m){
    if(all(is.na(m))) return(list(rv = NA_real_, which = c(mediator = NA, outcome = NA)))
    i <- which(m == min(m, na.rm = TRUE), arr.ind = TRUE)[1, ]
    list(rv = min(m, na.rm = TRUE),
         which = c(mediator = fit$internals$mnames[i[1]], outcome = fit$internals$onames[i[2]]))
  }
  qtl <- function(m){ v <- m[!is.na(m)]; if(!length(v)) NA_real_ else
    as.numeric(stats::quantile(v, sel_quantile, names = FALSE)) }
  e <- wm(erode); s <- wm(spur)
  list(RV_erode = e$rv, which_erode = e$which, RV_spurious = s$rv, which_spurious = s$which,
       RV_erode_q = qtl(erode), RV_spurious_q = qtl(spur), sel_quantile = sel_quantile,
       report_only = report_only, n_selected = sum(S), n_used = sum(Rep),
       threshold_t = thr, signal_const = signal_const, L_n = Ln)
}

## Prop. 2 benchmarks
.hdmvm_benchmark <- function(int, ThMM, sig){
  l <- int$l
  if(l == 0 || is.null(int$xi_s) || is.null(int$eta)) return(NULL)
  Z <- int$confounders; A <- int$trt; n <- length(A)
  out <- vector("list", l * length(sig)); i <- 0
  for(r in seq_len(l)){
    Dr <- cbind(1, A, Z[, -r, drop = FALSE])
    s2r <- mean(qr.resid(qr(Dr), Z[, r])^2)       # Var_L(Z_r | A, Z_{-r})
    xr <- int$xi_s[r, ]
    w <- as.numeric(crossprod(xr, ThMM %*% xr))
    R2M <- s2r * w / (1 + s2r * w)
    for(k in seq_along(sig)){
      i <- i + 1
      R2Y <- s2r * int$eta[r, k]^2 / (sig[k]^2 + s2r * int$eta[r, k]^2)
      out[[i]] <- data.frame(confounder = colnames(Z)[r], outcome = int$onames[k],
                             sigma2_r = s2r, R2_M = R2M, R2_Y = R2Y, rho = sqrt(R2M * R2Y),
                             stringsAsFactors = FALSE)
    }
  }
  do.call(rbind, out)
}


#' Worst-case bias at given sensitivity parameters
#'
#' `hdmvm_sens_bias()` returns the largest absolute bias that a confounder
#' with the stated associations could induce in each estimand:
#' \eqn{\vartheta\,g(\rho_k)}, with \eqn{\rho_k=\sqrt{R^2_MR^2_Y(k)}} and
#' \eqn{g(\rho)=\rho/\sqrt{1-\rho^2}}.
#'
#' @param s An `hdmvm_sens` object.
#' @param R2_M A number in \eqn{[0,1]}.
#' @param R2_Y A number in \eqn{[0,1]} or a vector of length \eqn{q}.
#'
#' @returns A list with `tide` and `de` (length \eqn{q}; the DE bound is
#'   reported with the opposite sign) and `pide` (\eqn{p\times q}).
#'
#' @details The TIDE bound uses \eqn{Q_{\hat T_k}}, over the mediators in the
#'   TIDE sum, and the DE bound the design scalar chosen in [hdmvm_sens()].
#'   The bounds are attained by a confounder whose mediator loadings are
#'   proportional to \eqn{\hat\alpha^{(\hat T_k)}} (TIDE), \eqn{\hat\alpha}
#'   (DE) or \eqn{e_j} (PIDE \eqn{j}). The total effect is unaffected.
#' @export
hdmvm_sens_bias <- function(s, R2_M, R2_Y){
  stopifnot(inherits(s, "hdmvm_sens"))
  q <- s$meta$q
  if(length(R2_Y) == 1) R2_Y <- rep(R2_Y, q)
  if(length(R2_Y) != q) stop("`R2_Y` must have length 1 or q.")
  if(length(R2_M) != 1 || any(c(R2_M, R2_Y) < 0 | c(R2_M, R2_Y) > 1))
    stop("`R2_M` must be a single number and all values must lie in [0, 1].")
  rho <- sqrt(R2_M * R2_Y)
  if(any(rho >= 1)) stop("R2_M * R2_Y must be below 1.")
  g <- .gfun(rho)
  tide <- setNames(s$meta$vartheta_tide * g, s$meta$onames)
  de <- setNames(-s$meta$vartheta_de * g, s$meta$onames)
  pide <- sweep(abs(s$meta$alpha) * s$meta$se_phi * sqrt(s$meta$n), 2, g, `*`)
  dimnames(pide) <- list(s$meta$mnames, s$meta$onames)
  list(tide = tide, de = de, pide = pide)
}


#' Vary the constant of the reference threshold
#'
#' The reference threshold \eqn{\theta_{jk}=c_\theta\,\mathrm{se}_{jk}\sqrt{2L_n}}
#' of the selection robustness values fixes an order of magnitude, not a
#' constant. `hdmvm_sens_signal_sensitivity()` recomputes the selection
#' robustness values over a grid of \eqn{c_\theta}.
#'
#' @param fit An object returned by [hdmvmed()].
#' @param c_grid Values of the constant.
#' @param ... Passed to [hdmvm_sens()].
#'
#' @returns A data frame with columns `c`, `threshold_t` (the threshold on
#'   the \eqn{|t|} scale), `RV_erode` and `RV_spurious`.
#' @export
hdmvm_sens_signal_sensitivity <- function(fit, c_grid = c(0.25, 0.5, 1, 2, 4), ...){
  do.call(rbind, lapply(c_grid, function(cc){
    s <- hdmvm_sens(fit, signal_const = cc, Q_method = "plugin", ...)
    data.frame(c = cc, threshold_t = s$selection$threshold_t, RV_erode = s$selection$RV_erode,
               RV_spurious = s$selection$RV_spurious, row.names = NULL)
  }))
}

#' Print method for sensitivity analysis
#'
#' A print method for the sensitivity analysis.
#'
#' @param x An object of class `hdmvm_sens`
#' @param ... Misc. arguments
#'
#' @returns A pretty-print summary of the sensitivity results.
#' @export
print.hdmvm_sens <- function(x, ...){
  m <- x$meta
  cat("Sensitivity analysis for unmeasured mediator-outcome confounding\n")
  cat(sprintf("  n = %d, p = %d, q = %d, l = %d; intervals: %s (%.0f%%)\n",
              m$n, m$p, m$q, m$l, m$ci_type, 100 * m$level))
  cat(sprintf("  Q over the mediators in each TIDE sum: %s\n",
              paste(sprintf("%s %.4g", m$onames, x$Q$selected), collapse = ", ")))
  fd <- x$Q$full_detail
  cat(sprintf("  Full Q (DE%s): %.4g  [plug-in %.4g%s]\n",
              if(x$Q$de_Q == "full") "" else ", not used",
              x$Q$full, fd$Q_plugin,
              if(is.finite(fd$Q_crossfit)) sprintf(", cross-fitted %.4g, R2_A~M = %.3f",
                                                    fd$Q_crossfit, fd$R2_AM) else ""))
  cat("\nRobustness values (common R2_M = R2_Y needed to change the conclusion):\n")
  tb <- rbind(x$tide, x$de)
  print(data.frame(Outcome = tb$outcome, Estimand = tb$estimand, Est = signif(tb$est, 3),
                   CI = paste0("(", signif(tb$lower, 3), ", ", signif(tb$upper, 3), ")"),
                   RV = round(tb$RV, 4), Reading = tb$reading), row.names = FALSE)
  cat("  (The total effect is invariant to mediator-outcome confounding)\n")
  sl <- x$selection
  cat(sprintf("\nSelection (threshold |t| > %.2f, c = %g; %d selected pairs%s):\n",
              sl$threshold_t, sl$signal_const, sl$n_selected,
              if(sl$report_only) sprintf(", erosion over %d reported", sl$n_used) else ""))
  cat(sprintf("  RV_erode    = %.4f  (%s)\n", sl$RV_erode, paste(sl$which_erode, collapse = " / ")))
  cat(sprintf("  RV_spurious = %.4f  (%s)\n", sl$RV_spurious, paste(sl$which_spurious, collapse = " / ")))
  cat(sprintf("  %g quantiles: erode %.4f, spurious %.4f\n", sl$sel_quantile, sl$RV_erode_q,
              sl$RV_spurious_q))
  if(!is.null(x$benchmark)){
    g <- max(x$benchmark$rho, na.rm = TRUE)
    cat(sprintf("\nStrongest measured confounder: rho = sqrt(R2_M R2_Y) = %.4f\n", g))
    if(g > 0) cat(sprintf("  An RV of r corresponds to a confounder %.1f r times as strong.\n", 1 / g))
  }
  invisible(x)
}


#' @export
plot.hdmvm_sens <- function(x, outcome = 1, estimand = c("TIDE", "DE"), ...){
  estimand <- match.arg(estimand)
  tb <- if(estimand == "TIDE") x$tide else x$de
  k <- if(is.character(outcome)) match(outcome, tb$outcome) else outcome
  rv <- tb$RV[k]
  if(!is.finite(rv)) stop("No finite robustness value for that outcome.")
  gr <- seq(0.005, 1, length.out = 300)
  plot(gr, pmin(rv^2 / gr, 1), type = "l", lwd = 2, xlim = c(0, 1), ylim = c(0, 1),
       xlab = expression(R[M]^2), ylab = expression(R[Y]^2),
       main = sprintf("%s, %s: confounding needed to change the conclusion", tb$outcome[k], estimand),
       ...)
  graphics::abline(a = 0, b = 1, lty = 3, col = "grey60")
  graphics::points(rv, rv, pch = 19)
  graphics::text(rv, rv, labels = sprintf("RV = %.3f", rv), pos = 4, cex = 0.8)
  if(!is.null(x$benchmark)){
    b <- x$benchmark[x$benchmark$outcome == tb$outcome[k], , drop = FALSE]
    graphics::points(b$R2_M, b$R2_Y, pch = 17, col = "cornflowerblue")
    graphics::text(b$R2_M, b$R2_Y, labels = b$confounder, pos = 4, cex = 0.7, col = "cornflowerblue")
  }
  graphics::legend("topright", bty = "n",
                   legend = c("tipping contour", "RV (symmetric)", "measured confounders"),
                   lty = c(1, NA, NA), pch = c(NA, 19, 17),
                   col = c("black", "black", "cornflowerblue"))
  invisible(NULL)
}


#' Check whether outcome-side sensitivity parameters are jointly attainable
#'
#' Each \eqn{R^2_Y(k)} may lie anywhere in \eqn{[0,1]} on its own, but a
#' vector of them, together with \eqn{R^2_M}, may not be produced by any
#' single confounder consistent with the observed data. `hdmvm_sens_feasible()`
#' checks the exact condition.
#'
#' @param s An `hdmvm_sens` object.
#' @param R2_Y A vector of length \eqn{q} (or a number, recycled).
#' @param R2_M The mediator-side parameter, in \eqn{[0,1)}. Defaults to 0.
#' @param signs Optional \eqn{\pm1} vector of signs of the outcome loadings.
#'   If `NULL`, the sign pattern that makes the configuration hardest to
#'   attain is used (searched exactly for \eqn{q\le20}).
#'
#' @returns A list with `statistic`, `feasible` (statistic at most 1),
#'   `max_scaling` (the largest factor by which `R2_Y` can be multiplied and
#'   remain attainable), `max_common_R2` (the largest common \eqn{R^2_Y}
#'   attainable at every outcome), and `signs`.
#'
#' @details A single confounder with outcome loadings \eqn{\mu_Y} reproduces
#' the observed residual covariance \eqn{\Sigma^\circ} of the outcomes if and
#' only if \eqn{\Sigma_{e_Y}=\Sigma^\circ-(1-R^2_M)\mu_Y^\top\mu_Y\succeq0}.
#' With \eqn{C^\circ} the correlation matrix of \eqn{\Sigma^\circ} and
#' \eqn{w_k=\pm\sqrt{R^2_Y(k)/(1-R^2_MR^2_Y(k))}}, this is
#' \deqn{(1-R^2_M)\,w^\top C^{\circ-1}w\le1.}
#' For uncorrelated outcomes and \eqn{R^2_M=0} it reads
#' \eqn{\sum_kR^2_Y(k)\le1}. The check concerns the existence of one
#' confounder model with these parameters; whether the worst-case bounds for
#' several outcomes can be attained by one confounder simultaneously is not
#' characterized.
#' @export
hdmvm_sens_feasible <- function(s, R2_Y, R2_M = 0, signs = NULL){
  stopifnot(inherits(s, "hdmvm_sens"))
  q <- s$meta$q
  if(length(R2_Y) == 1) R2_Y <- rep(R2_Y, q)
  if(length(R2_Y) != q) stop("`R2_Y` must have length 1 or q.")
  if(any(R2_Y < 0 | R2_Y > 1, na.rm = TRUE)) stop("`R2_Y` entries must lie in [0, 1].")
  if(R2_M < 0 || R2_M >= 1) stop("`R2_M` must lie in [0, 1).")
  R2_Y[is.na(R2_Y)] <- 0
  SY <- s$meta$Sigma_res; d <- sqrt(diag(SY))
  Ci <- solve(SY / outer(d, d))
  stat <- function(r2, sg){
    w <- sg * sqrt(r2 / (1 - R2_M * r2))
    (1 - R2_M) * as.numeric(crossprod(w, Ci %*% w))
  }
  pats <- if(!is.null(signs)) matrix(sign(signs), 1) else if(q <= 20)
    as.matrix(expand.grid(rep(list(c(-1, 1)), q))) else {
      warning("q > 20: using the all-positive sign pattern rather than searching.", call. = FALSE)
      matrix(1, 1, q)
    }
  worst <- function(r2){ v <- apply(pats, 1, function(sg) stat(r2, sg)); list(v = max(v), i = which.max(v)) }
  w0 <- worst(R2_Y)
  ## largest c with c * R2_Y attainable (statistic increasing in c)
  cmax <- if(max(R2_Y) > 0) 1 / max(R2_Y) else Inf
  max_scaling <- if(!is.finite(cmax)) Inf else if(worst(cmax * R2_Y)$v <= 1) cmax else
    stats::uniroot(function(cc) worst(cc * R2_Y)$v - 1, c(0, cmax), tol = 1e-10)$root
  s_max <- max(apply(pats, 1, function(sg) as.numeric(crossprod(sg, Ci %*% sg))))
  list(statistic = w0$v, feasible = w0$v <= 1 + 1e-9, max_scaling = max_scaling,
       max_common_R2 = min(1, 1 / ((1 - R2_M) * s_max + R2_M)), signs = as.numeric(pats[w0$i, ]))
}


#' Convert between marginal and partial outcome-side sensitivity parameters
#'
#' The outcome-side parameter here, \eqn{R^2_Y(k)}, is the *marginal* share of
#' the outcome error variance due to the confounder, as in Imai, Keele and
#' Yamamoto (2010). Cinelli and Hazlett (2020) use the *partial* association
#' given the included regressors, here the mediators. `hdmvm_sens_r2_convert()`
#' maps between the two.
#'
#' @param R2 Numeric in \eqn{[0,1]}: the value to convert.
#' @param R2_M Numeric in \eqn{[0,1)}: the mediator-side parameter.
#' @param to `"partial"` (default; `R2` is marginal) or `"marginal"` (`R2` is
#'   partial).
#'
#' @returns A numeric vector of the same length as `R2`.
#'
#' @details
#' \deqn{R^{2,\mathrm{par}}_Y(k)=\frac{R^2_Y(k)\,(1-R^2_M)}{1-R^2_Y(k)\,R^2_M},}
#' which is increasing in \eqn{R^2_Y(k)}, never exceeds it, and equals it iff
#' \eqn{R^2_M=0}.
#'
#' @examples
#' hdmvm_sens_r2_convert(0.20, R2_M = 0.30)                  # marginal -> partial
#' hdmvm_sens_r2_convert(0.20, R2_M = 0.30, to = "marginal") # and back
#' @export
hdmvm_sens_r2_convert <- function(R2, R2_M, to = c("partial", "marginal")){
  to <- match.arg(to)
  if(any(R2 < 0 | R2 > 1)) stop("`R2` must lie in [0,1].")
  if(R2_M < 0 || R2_M >= 1) stop("`R2_M` must lie in [0,1).")
  if(to == "partial") R2 * (1 - R2_M) / (1 - R2 * R2_M) else R2 / (1 - R2_M + R2 * R2_M)
}
