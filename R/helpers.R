#' Nodewise lasso for the debiasing matrix
#'
#' `nodewise_lasso()` computes selected rows of the nodewise-lasso estimate
#' \eqn{\hat\Theta} of the precision matrix of the columns of `X` (van de Geer
#' et al., 2014), as used to debias the pilot estimator in [hdmvmed()].
#'
#' @param X A numeric \eqn{n\times P} matrix. Its columns should be centered;
#'   [hdmvmed()] passes columns scaled to \eqn{\|X_j\|_2^2=n}.
#' @param rows Integer vector of the rows of \eqn{\hat\Theta} to compute.
#'   Defaults to all.
#' @param theory_const The constant \eqn{c} of the penalty
#'   \eqn{\lambda_j=c\sqrt{\log(P)/n}}, the rate of condition (C9), used for
#'   every row; default 0.1. Smaller penalties reduce the remainder bias of
#'   the debiased estimator at some cost in variance.
#' @param cores Number of cores (forked processes on Unix-alikes, a socket
#'   cluster elsewhere).
#' @param unpenalized Optional integer vector of columns of `X` that are left
#'   unpenalized in every nodewise regression (a column is never used to
#'   regress on itself). [hdmvmed()] passes the exposure and confounder
#'   columns. See Details.
#'
#' @returns A list with
#' * `Theta`: a sparse `length(rows)` \eqn{\times P} matrix whose rows are
#'   \eqn{\hat\Theta_j=\hat C_j/\hat\tau_j^2};
#' * `tau2`: the \eqn{\hat\tau_j^2};
#' * `resid`: the \eqn{n\times}`length(rows)` matrix of nodewise residuals
#'   \eqn{\hat r_j=X_j-X_{-j}\hat\gamma_j};
#' * `Omega_diag`: \eqn{\hat\Omega_{jj}=\hat\Theta_j\hat\Sigma\hat\Theta_j^\top=
#'   \|\hat r_j\|_2^2/(n\hat\tau_j^4)};
#' * `lambda`: the penalty used for each row; `rows`; 
#' * `unpenalized`: the unpenalized columns.
#'
#' @details Each nodewise lasso minimizes
#'   \eqn{n^{-1}\|X_j-X_{-j}\gamma\|_2^2+2\lambda_j\sum_{l\in\mathcal P_j}|\gamma_l|},
#'   where \eqn{\mathcal P_j} is the set of penalized columns other than
#'   \eqn{j} (the `glmnet` objective with `intercept = FALSE`,
#'   `standardize = FALSE` and penalty factors 0 for the unpenalized columns),
#'   computed with the package's own solver, and
#'   \eqn{\hat\tau_j^2=n^{-1}\|\hat r_j\|_2^2+\lambda_j\sum_{l\in\mathcal P_j}|\hat\gamma_{j,l}|}.
#'   Because the penalty that is fitted is the one that enters
#'   \eqn{\hat\tau_j^2}, the identities \eqn{(\hat\Sigma\hat\Theta_j^\top)_j=1}
#'   and \eqn{\hat\Omega_{jj}\le1/\hat\tau_j^2} hold (Lemma S.2.2 of the
#'   Supplementary Materials), and the KKT conditions give
#'   \eqn{|(\hat\Sigma\hat\Theta_j^\top)_l|\le\lambda_j/\hat\tau_j^2} for
#'   penalized \eqn{l\ne j} and \eqn{(\hat\Sigma\hat\Theta_j^\top)_l=0} for
#'   unpenalized \eqn{l}. Each fit follows a decreasing path ending at
#'   \eqn{\lambda_j}, with warm starts.
#'
#' **Leaving the exposure and confounders unpenalized.** The remainder of the debiased estimator in 
#' row \eqn{j} is \eqn{-(\hat\Sigma\hat\Theta_j^\top-e_j)^\top(\check B-B)}. In [hdmvmed()] the pilot 
#' leaves the exposure and confounders unpenalized, so their pilot coefficients absorb part of the 
#' shrinkage of the mediator coefficients and carry the largest pilot errors. Leaving the same columns 
#' unpenalized in the nodewise regressions makes the corresponding entries of \eqn{\hat\Sigma\hat\Theta_j^\top-e_j} 
#' exactly zero, so those errors drop out of the remainder. These columns are comparatively low-dimensional 
#' (\eqn{1+\ell}), so the rates of the nodewise lasso are unchanged.
#'
#' @references
#' van de Geer, S., Bühlmann, P., Ritov, Y., and Dezeure, R. (2014). On
#' asymptotically optimal confidence regions and tests for high-dimensional
#' models. \emph{The Annals of Statistics}, \bold{42}(3), 1166--1202.
#'
#' @examples
#' set.seed(1)
#' X <- scale(matrix(rnorm(100 * 30), 100, 30))
#' nw <- nodewise_lasso(X, rows = 1:3, unpenalized = 29:30)
#' nw$Omega_diag
#'
#' @export
nodewise_lasso <- function(X, rows = seq_len(ncol(X)), theory_const = 0.1, cores = 1L,
                           unpenalized = NULL){
  X <- as.matrix(X); n <- nrow(X); P <- ncol(X)
  if(!is.numeric(theory_const) || length(theory_const) != 1 || theory_const <= 0)
    stop("`theory_const` must be a positive number.")
  lam <- theory_const * sqrt(log(P) / n)
  unpen <- sort(unique(as.integer(unpenalized)))
  if(length(unpen) && (min(unpen) < 1 || max(unpen) > P)) stop("`unpenalized` is out of range.")
  # Solver set-ups depend on the unpenalized regressors of a row 
  # (all of `unpenalized` except the row itself), which are passed to 
  # the solver as unpenalized columns (updated jointly by least squares).
  Ukey <- function(j) setdiff(unpen, j)
  Usets <- unique(lapply(rows, Ukey))
  key <- function(U) paste0("U", paste(U, collapse = ","))
  sts <- setNames(lapply(Usets, function(U) .msg_structure(P, 1L, NULL, NULL, U)),
                  vapply(Usets, key, ""))
  setups <- lapply(sts, function(s) .msg_setup(X, s))
  one_row <- function(j){
    y <- X[, j, drop = FALSE]
    U <- Ukey(j) # unpenalized regressors of this row
    pen <- setdiff(seq_len(P), c(U, j)) # penalized regressors
    setup <- setups[[key(U)]]; vb <- sts[[key(U)]]$size_weight
    W <- matrix(1, P, 1); W[U] <- 0; W[j] <- Inf   # column j excluded: X_j on X_{-j}
    y0 <- if(length(U)) qr.resid(qr(X[, U, drop = FALSE]), y) else y
    lmax <- if(length(pen)) max(abs(crossprod(X[, pen, drop = FALSE], y0))) / n else 0
    path <- .path_to(lmax, lam)
    g <- if(lam >= lmax && !length(U)) numeric(P) else
      as.numeric(.msg_path(setup, X, y, W, vb, path, 0 * path, tol = 1e-10,
                           return_coef = FALSE)$B)
    g[j] <- 0
    r <- as.numeric(y) - as.numeric(X %*% g)
    tau2 <- mean(r^2) + lam * sum(abs(g[pen]))
    nz <- which(g != 0)
    list(idx = c(j, nz), val = c(1, -g[nz]) / tau2, tau2 = tau2, r = r)
  }
  ## Rows in contiguous chunks, one per core.
  nc <- max(1L, min(as.integer(cores), length(rows)))
  chunks <- if(nc == 1L) list(rows) else split(rows, cut(seq_along(rows), nc, labels = FALSE))
  res <- unlist(.par_lapply(chunks, function(ch) lapply(ch, one_row), cores), recursive = FALSE)
  tau2 <- vapply(res, `[[`, numeric(1), "tau2")
  Theta <- Matrix::sparseMatrix(i = rep(seq_along(rows), vapply(res, function(z) length(z$idx), integer(1))),
                                j = unlist(lapply(res, `[[`, "idx")),
                                x = unlist(lapply(res, `[[`, "val")),
                                dims = c(length(rows), P))
  resid <- do.call(cbind, lapply(res, `[[`, "r"))
  list(Theta = Theta, tau2 = tau2, resid = resid,
       Omega_diag = colMeans(resid^2) / tau2^2,
       lambda = rep(lam, length(rows)), rows = rows, unpenalized = unpen)
}



## lapply in parallel: forked processes on Unix-alikes, a socket cluster
## elsewhere, serial when cores <= 1.
.par_lapply <- function(X, FUN, cores = 1L){
  cores <- max(1L, as.integer(cores))
  if(cores == 1L || length(X) <= 1L) return(lapply(X, FUN))
  cores <- min(cores, length(X))
  if(.Platform$OS.type == "unix") return(parallel::mclapply(X, FUN, mc.cores = cores))
  cl <- parallel::makeCluster(cores)
  on.exit(parallel::stopCluster(cl), add = TRUE)
  parallel::parLapply(cl, X, FUN)
}
