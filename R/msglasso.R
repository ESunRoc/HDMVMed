#' Multivariate sparse group lasso
#'
#' `msglasso()` fits the multivariate sparse group lasso (MSGLasso) of Li, Nan
#' and Zhu (2015) along a path of penalty levels. It replaces the archived
#' `MSGLasso` package and is (somewhat) optimized for speed.
#'
#' @param X An \eqn{n\times P} numeric matrix of predictors.
#' @param Y An \eqn{n\times q} numeric matrix of responses.
#' @param lambda Optional decreasing sequence of penalty levels. If `NULL`,
#'   a sequence of `nlambda` values from \eqn{\lambda_{\max}} down to
#'   `lambda_min_ratio` times \eqn{\lambda_{\max}} is used (stopping early,
#'   as `glmnet` does, once the fit saturates), where
#'   \eqn{\lambda_{\max}} is the smallest value at which every penalized
#'   coefficient is zero.
#' @param gamma Ratio of the group penalty to the entrywise penalty; the group
#'   penalty of block \eqn{b} is `gamma * lambda * group_factor[b]`.
#' @param nlambda Length of the automatic `lambda` sequence.
#' @param lambda_min_ratio Smallest `lambda` as a fraction of
#'   \eqn{\lambda_{\max}}; defaults to 0.01 if \eqn{n<P} and 1e-3 otherwise.
#' @param predictor_groups Optional vector of length \eqn{P} of group labels for
#'   the columns of `X`. Defaults to each column in its own group. Entries for
#'   unpenalized columns are ignored.
#' @param response_groups Optional vector of length \eqn{q} of group labels for
#'   the columns of `Y`. Defaults to a single group containing every
#'   response, so that by default each predictor forms one group across all
#'   responses. Use `response_groups = seq_len(q)` for groups of single
#'   coefficients.
#' @param unpenalized Optional integer vector of columns of `X` that are not
#'   penalized and belong to no group.
#' @param penalty_factor Optional \eqn{P\times q} matrix of nonnegative
#'   entrywise penalty factors (`Inf` excludes a coefficient). Defaults to 1 for
#'   penalized and 0 for unpenalized columns.
#' @param group_factor Optional vector of nonnegative block penalty factors,
#'   one per block, in the order given by the returned `blocks`. Defaults to
#'   \eqn{\sqrt{|b|}/\max_b\sqrt{|b|}}, where \eqn{|b|} is the number of
#'   coefficients in block \eqn{b}, so every block penalty is at most
#'   `gamma * lambda`.
#' @param standardize Logical; standardize the columns of `X` to
#'   \eqn{\|X_j\|_2^2=n} before fitting (coefficients are returned on the
#'   original scale). Defaults to `TRUE`.
#' @param intercept Logical; include unpenalized intercepts (by centering). Defaults to `TRUE`.
#' @param tol Convergence tolerance, relative to the mean squared response; defaults to 1e-10.
#' @param maxit Maximum number of passes over the blocks for each `lambda`; defaults to 1e5.
#'
#' @returns An object of class `"msglasso"`: a list with `beta` (a
#'   \eqn{P\times q\times L} array of coefficients on the original scale),
#'   `a0` (a \eqn{q\times L} matrix of intercepts), `lambda`, `gamma`,
#'   `blocks`, `converged` and `iters`.
#'
#' @details
#' The objective is
#' \deqn{\frac{1}{2n}\|Y-XB\|_F^2+\lambda\sum_{jk}w_{jk}|\beta_{jk}|
#'   +\gamma\lambda\sum_b v_b\|B_b\|_F,}
#' where the blocks \eqn{b} are the products of a predictor group and a
#' response group, so they do not overlap. The solver uses block coordinate
#' descent with exact block updates (in closed form for single-predictor
#' blocks; by accelerated proximal gradient for larger blocks), an active set,
#' and warm starts along the path. It converges to the minimizer because the
#' non-smooth part of the objective is separable across blocks. 
#' Overlapping or nested group structures are not (presently) supported.
#'
#' @references
#' Li, Y., Nan, B., and Zhu, J. (2015). Multivariate sparse group lasso for the
#' multivariate multiple linear regression with an arbitrary group structure.
#' \emph{Biometrics}, \bold{71}, 354--363.
#'
#' @examples
#' set.seed(1)
#' X <- matrix(rnorm(100 * 20), 100, 20)
#' B <- matrix(0, 20, 3); B[1:3, ] <- 1
#' Y <- X %*% B + matrix(rnorm(300), 100, 3)
#' fit <- msglasso(X, Y, gamma = 0.25)
#' dim(fit$beta)
#'
#' @seealso [cv_msglasso()]
#' @export
msglasso <- function(X, Y, lambda = NULL, gamma = 0.25, nlambda = 50, lambda_min_ratio = NULL,
                     predictor_groups = NULL, response_groups = NULL, unpenalized = NULL,
                     penalty_factor = NULL, group_factor = NULL, standardize = TRUE,
                     intercept = TRUE, tol = 1e-10, maxit = 1e5){
  X <- as.matrix(X); Y <- as.matrix(Y)
  n <- nrow(X); P <- ncol(X); q <- ncol(Y)
  if(nrow(Y) != n) stop("`X` and `Y` must have the same number of rows.")
  if(gamma < 0) stop("`gamma` must be nonnegative.")
  pre <- .msg_prepare(X, Y, standardize, intercept)
  st <- .msg_structure(P, q, predictor_groups, response_groups, unpenalized)
  W <- .msg_default_W(P, q, st$ucols, penalty_factor)
  v <- if(is.null(group_factor)) st$size_weight else as.numeric(group_factor)
  if(length(v) != st$nb) stop("`group_factor` must have one entry per block (", st$nb, ").")
  setup <- .msg_setup(pre$X, st)
  auto <- is.null(lambda)
  if(auto){
    lmax <- .msg_lambda_max(setup, pre$X, pre$Y, W, v, gamma)
    if(is.null(lambda_min_ratio)) lambda_min_ratio <- if(n < P) 0.01 else 1e-3
    lambda <- lmax * exp(seq(0, log(lambda_min_ratio), length.out = nlambda))
  } else {
    lambda <- sort(as.numeric(lambda), decreasing = TRUE)
  }
  out <- .msg_path(setup, pre$X, pre$Y, W, v, lambda, gamma * lambda, tol = tol, maxit = maxit,
                   return_coef = TRUE, early_stop = auto)
  L <- out$nfit
  lambda <- lambda[seq_len(L)]
  out$coef <- out$coef[, , seq_len(L), drop = FALSE]
  out$converged <- out$converged[seq_len(L)]; out$iters <- out$iters[seq_len(L)]
  beta <- out$coef / array(pre$sx, c(P, q, L))
  a0 <- matrix(pre$my, q, L) - apply(beta, 3, function(b) as.numeric(crossprod(b, pre$mx)))
  a0 <- matrix(a0, q, L)
  dimnames(beta) <- list(colnames(X), colnames(Y), NULL)
  structure(list(beta = beta, a0 = a0, lambda = lambda, gamma = gamma, blocks = st$blocks,
                 converged = out$converged, iters = out$iters),
            class = "msglasso")
}


#' Cross-validated multivariate sparse group lasso
#'
#' `cv_msglasso()` chooses `lambda` and `gamma` for [msglasso()] by
#' \eqn{K}-fold cross-validation of the mean squared prediction error summed
#' over responses, and refits on the full data.
#'
#' @inheritParams msglasso
#' @param gamma Vector of candidate group-to-entrywise penalty ratios.
#' @param nfolds Number of folds.
#' @param foldid Optional vector of fold labels.
#' @param rule `"min"` (default) or `"1se"`.
#' @param seed Seed for the fold assignment (the global random number stream is
#'   restored afterwards).
#' @param cv_tol Convergence tolerance for the cross-validation fits, which
#'   only rank penalty levels and so need less precision than the final fit
#'   (defaults to 1e-7, as in `glmnet`).
#' @param cores Number of cores over which to run the folds (forked processes
#'   on Unix-alikes, a socket cluster elsewhere).
#'
#' @returns An object of class `"cv_msglasso"` with `lambda`, `gamma` (the
#'   selected values), `cvm` and `cvsd` (matrices over the `lambda` index and
#'   `gamma`), `lambda_grid` and `fit` (the [msglasso()] fit at the selected
#'   values).
#'
#' @details Within each fold the training data are centered and the held-out
#'   data are centered with the training means. The columns of `X` are scaled
#'   once on the full data, so the penalty levels mean the same in every fold.
#' @export
cv_msglasso <- function(X, Y, gamma = c(0, 0.125, 0.25, 0.375), nlambda = 50, lambda_min_ratio = NULL,
                        predictor_groups = NULL, response_groups = NULL, unpenalized = NULL,
                        penalty_factor = NULL, group_factor = NULL, standardize = TRUE,
                        nfolds = 5, foldid = NULL, rule = c("min", "1se"), seed = 1,
                        tol = 1e-10, cv_tol = 1e-7, maxit = 1e5, cores = 1L){
  rule <- match.arg(rule)
  X <- as.matrix(X); Y <- as.matrix(Y)
  n <- nrow(X); P <- ncol(X); q <- ncol(Y)
  pre <- .msg_prepare(X, Y, standardize, TRUE)
  st <- .msg_structure(P, q, predictor_groups, response_groups, unpenalized)
  W <- .msg_default_W(P, q, st$ucols, penalty_factor)
  v <- if(is.null(group_factor)) st$size_weight else as.numeric(group_factor)
  if(is.null(foldid)) foldid <- .with_seed(seed, sample(rep(seq_len(nfolds), length.out = n)))
  if(is.null(lambda_min_ratio)) lambda_min_ratio <- if(n < P) 0.01 else 1e-3
  setup <- .msg_setup(pre$X, st)
  cvres <- .msg_tune(setup, st, pre$X, pre$Y, W, v, gamma, nlambda, lambda_min_ratio, foldid,
                     rule, cv_tol, maxit, cores)
  fit <- msglasso(X, Y, lambda = cvres$lambda_grid[seq_len(cvres$ilambda), cvres$igamma],
                  gamma = cvres$gamma, predictor_groups = predictor_groups,
                  response_groups = response_groups, unpenalized = unpenalized,
                  penalty_factor = penalty_factor, group_factor = group_factor,
                  standardize = standardize, tol = tol, maxit = maxit)
  L <- length(fit$lambda)
  fit$beta <- fit$beta[, , L, drop = FALSE]; fit$a0 <- fit$a0[, L, drop = FALSE]
  fit$lambda <- fit$lambda[L]
  structure(list(lambda = cvres$lambda, gamma = cvres$gamma, cvm = cvres$cvm, cvsd = cvres$cvsd,
                 lambda_grid = cvres$lambda_grid, foldid = foldid, fit = fit),
            class = "cv_msglasso")
}


#' @export
coef.msglasso <- function(object, ...) object$beta

#' @export
coef.cv_msglasso <- function(object, ...) object$fit$beta[, , 1]


##### Internal functions #####
## Evaluate `expr` with a fixed seed, restoring the caller's random number stream.
.with_seed <- function(seed, expr){
  if(exists(".Random.seed", envir = globalenv(), inherits = FALSE)){
    old <- get(".Random.seed", envir = globalenv())
    on.exit(assign(".Random.seed", old, envir = globalenv()), add = TRUE)
  } else {
    on.exit(if(exists(".Random.seed", envir = globalenv(), inherits = FALSE))
      rm(".Random.seed", envir = globalenv()), add = TRUE)
  }
  set.seed(seed)
  expr
}

## Center (and scale) X, center Y. Scaling uses the 1/n standard deviation, so ||X_j||^2 = n.
.msg_prepare <- function(X, Y, standardize = TRUE, intercept = TRUE){
  n <- nrow(X)
  mx <- if(intercept) colMeans(X) else rep(0, ncol(X))
  my <- if(intercept) colMeans(Y) else rep(0, ncol(Y))
  Xc <- sweep(X, 2, mx)
  sx <- if(standardize) sqrt(colSums(Xc^2) / n) else rep(1, ncol(X))
  if(any(sx <= 0)) stop("`X` has constant column(s): ", paste(which(sx <= 0), collapse = ", "))
  list(X = sweep(Xc, 2, sx, "/"), Y = sweep(Y, 2, my), mx = mx, my = my, sx = sx)
}

## Block structure: products of predictor groups and response groups.
.msg_structure <- function(P, q, predictor_groups = NULL, response_groups = NULL, unpenalized = NULL){
  ucols <- sort(unique(as.integer(unpenalized)))
  if(length(ucols) && (min(ucols) < 1 || max(ucols) > P)) stop("`unpenalized` is out of range.")
  pcols <- setdiff(seq_len(P), ucols)
  if(is.null(predictor_groups)) predictor_groups <- seq_len(P)
  if(length(predictor_groups) != P) stop("`predictor_groups` must have length ncol(X).")
  if(is.null(response_groups)) response_groups <- rep(1L, q)
  if(length(response_groups) != q) stop("`response_groups` must have length ncol(Y).")
  pg <- split(pcols, factor(predictor_groups[pcols], levels = unique(predictor_groups[pcols])))
  rg <- split(seq_len(q), factor(response_groups, levels = unique(response_groups)))
  blocks <- vector("list", length(pg) * length(rg)); b <- 0
  for(g in seq_along(pg)) for(r in seq_along(rg)){
    b <- b + 1; blocks[[b]] <- list(cols = pg[[g]], outs = rg[[r]])
  }
  sizes <- vapply(blocks, function(x) length(x$cols) * length(x$outs), numeric(1))
  list(blocks = blocks, ucols = ucols, pcols = pcols, nb = length(blocks), P = P, q = q,
       size_weight = sqrt(sizes) / max(sqrt(sizes)))
}

.msg_default_W <- function(P, q, ucols, penalty_factor = NULL){
  if(is.null(penalty_factor)){
    W <- matrix(1, P, q)
  } else {
    W <- as.matrix(penalty_factor)
    if(!all(dim(W) == c(P, q))) stop("`penalty_factor` must be a ncol(X) x ncol(Y) matrix.")
    if(any(is.na(W) | W < 0)) stop("`penalty_factor` must be nonnegative.")
  }
  if(length(ucols)) W[ucols, ] <- 0
  storage.mode(W) <- "double"
  W
}

## Precompute everything the C++ solver needs for a given (standardized) X.
.msg_setup <- function(X, st){
  n <- nrow(X)
  h <- colSums(X^2) / n
  bc <- unlist(lapply(st$blocks, `[[`, "cols")) - 1L
  bo <- unlist(lapply(st$blocks, `[[`, "outs")) - 1L
  bcs <- c(0L, cumsum(vapply(st$blocks, function(b) length(b$cols), integer(1))))
  bos <- c(0L, cumsum(vapply(st$blocks, function(b) length(b$outs), integer(1))))
  Hcat <- numeric(0); Hoff <- integer(st$nb); Lb <- numeric(st$nb)
  for(b in seq_len(st$nb)){
    J <- st$blocks[[b]]$cols
    if(length(J) == 1){
      Hoff[b] <- -1L; Lb[b] <- h[J]
    } else {
      H <- crossprod(X[, J, drop = FALSE]) / n
      Hoff[b] <- length(Hcat); Hcat <- c(Hcat, as.numeric(H))
      Lb[b] <- max(eigen(H, symmetric = TRUE, only.values = TRUE)$values)
    }
  }
  if(length(st$ucols)){
    XU <- X[, st$ucols, drop = FALSE]
    Uinv <- solve(crossprod(XU))
  } else {
    Uinv <- matrix(0, 0, 0)
  }
  list(ucols = as.integer(st$ucols - 1L), Uinv = Uinv, bc = as.integer(bc), bcs = as.integer(bcs),
       bo = as.integer(bo), bos = as.integer(bos), h = h, Hcat = Hcat, Hoff = as.integer(Hoff),
       Lb = Lb, ucols1 = st$ucols)
}

.msg_path <- function(setup, X, Y, W, v, lam1, lamG, B0 = NULL, tol = 1e-10, maxit = 1e5,
                      maxinner = 1000L, return_coef = TRUE, Xtest = NULL, Ytest = NULL,
                      early_stop = FALSE, dfmax = NULL){
  if(is.null(dfmax)) dfmax <- nrow(X)
  P <- ncol(X); q <- ncol(Y)
  if(is.null(B0)) B0 <- matrix(0, P, q)
  if(is.null(Xtest)){ Xtest <- matrix(0, 0, P); Ytest <- matrix(0, 0, q) }
  .msg_path_cpp(X, Y, setup$ucols, setup$Uinv, setup$bc, setup$bcs, setup$bo, setup$bos,
                setup$h, setup$Hcat, setup$Hoff, setup$Lb, W, as.numeric(v),
                as.numeric(lam1), as.numeric(lamG), B0, tol, as.integer(maxit),
                as.integer(maxinner), return_coef, Xtest, Ytest, early_stop,
                as.integer(min(dfmax, .Machine$integer.max)))
}

.msg_lambda_max <- function(setup, X, Y, W, v, rho){
  if(length(setup$ucols1)){
    XU <- X[, setup$ucols1, drop = FALSE]
    R0 <- Y - XU %*% (setup$Uinv %*% crossprod(XU, Y))
  } else R0 <- Y
  .msg_lambda_max_cpp(X, R0, setup$bc, setup$bcs, setup$bo, setup$bos, W, as.numeric(v), rho)
}

## Cross-validated test MSE along a path (lam1, lamG paired), folds by `foldid`.
## Paths stop early (glmnet's deviance rule); penalty levels not reached in every
## fold get cvm = Inf.
.msg_cv_path <- function(st, X, Y, W, v, lam1, lamG, foldid, tol, maxit, cores = 1L){
  folds <- sort(unique(foldid)); L <- length(lam1)
  one_fold <- function(f){
    te <- foldid == f; tr <- !te
    mx <- colMeans(X[tr, , drop = FALSE]); my <- colMeans(Y[tr, , drop = FALSE])
    Xtr <- sweep(X[tr, , drop = FALSE], 2, mx); Ytr <- sweep(Y[tr, , drop = FALSE], 2, my)
    Xte <- sweep(X[te, , drop = FALSE], 2, mx); Yte <- sweep(Y[te, , drop = FALSE], 2, my)
    setup <- .msg_setup(Xtr, st)
    out <- .msg_path(setup, Xtr, Ytr, W, v, lam1, lamG, tol = tol, maxit = maxit,
                     return_coef = FALSE, Xtest = Xte, Ytest = Yte, early_stop = TRUE)
    list(mse = out$test_rss / sum(te), dfmax_stop = out$stop_reason == 1)
  }
  res <- .par_lapply(folds, one_fold, cores)
  rss <- do.call(rbind, lapply(res, `[[`, "mse"))
  dfmax_stop <- any(vapply(res, `[[`, logical(1), "dfmax_stop"))
  ok <- colSums(is.na(rss)) == 0
  cvm <- ifelse(ok, colMeans(rss), Inf)
  cvsd <- ifelse(ok, apply(rss, 2, stats::sd) / sqrt(length(folds)), NA_real_)
  list(cvm = cvm, cvsd = cvsd, dfmax_stop = dfmax_stop)
}

## Tune (lambda, gamma): one path per gamma, cross-validated.
.msg_tune <- function(setup, st, X, Y, W, v, gamma, nlambda, lambda_min_ratio, foldid, rule,
                      tol, maxit, cores = 1L){
  G <- length(gamma)
  lam_grid <- matrix(NA_real_, nlambda, G)
  cvm <- cvsd <- matrix(NA_real_, nlambda, G)
  dfstop <- logical(G)
  for(g in seq_len(G)){
    lmax <- .msg_lambda_max(setup, X, Y, W, v, gamma[g])
    lam <- lmax * exp(seq(0, log(lambda_min_ratio), length.out = nlambda))
    lam_grid[, g] <- lam
    cv <- .msg_cv_path(st, X, Y, W, v, lam, gamma[g] * lam, foldid, tol, maxit, cores)
    cvm[, g] <- cv$cvm; cvsd[, g] <- cv$cvsd; dfstop[g] <- cv$dfmax_stop
  }
  best <- which(cvm == min(cvm), arr.ind = TRUE)[1, ]
  ## Warn if the minimum sits at the end of a path that stopped early.
  last_ok <- max(which(is.finite(cvm[, best[2]])))
  if(best[1] == last_ok && last_ok < nlambda && dfstop[best[2]])
    warning("The cross-validation minimum is at the smallest penalty reached before the path ",
            "stopped (more active predictors than observations); the selected penalty may be ",
            "too large.", call. = FALSE)
  if(rule == "1se"){
    thr <- cvm[best[1], best[2]] + cvsd[best[1], best[2]]
    ok <- which(cvm <= thr, arr.ind = TRUE)
    ## most regularized: largest lambda among admissible points
    lamv <- lam_grid[ok]
    best <- ok[which.max(lamv), ]
  }
  list(lambda = lam_grid[best[1], best[2]], gamma = gamma[best[2]], ilambda = best[1],
       igamma = best[2], lambda_grid = lam_grid, cvm = cvm, cvsd = cvsd)
}
