#' High-dimensional multivariate causal mediation analysis
#'
#' `hdmvmed()` estimates the partial indirect effects (PIDEs), total indirect
#' effects (TIDEs) and direct effects (DEs) of an exposure on a set of outcomes
#' through a set of high-dimensional candidate mediators, following Sun, Xiao
#' and Wu. Inference uses Wald intervals and joint-significance (MaxP) tests;
#' a nonparametric bootstrap is available as a secondary option.
#'
#' @param mediators An \eqn{n\times p} numeric matrix of candidate mediators.
#' @param confounders An \eqn{n\times\ell} numeric matrix of measured
#'   confounders, or `NULL`.
#' @param trt A numeric vector of length \eqn{n}: the exposure.
#' @param outcomes An \eqn{n\times q} numeric matrix of outcomes (\eqn{q\ge1}).
#' @param mediator_groups Optional vector of length \eqn{p} of group labels
#'   for the mediators. Defaults to each mediator in its own group.
#' @param outcome_groups Optional vector of length \eqn{q} of group labels for
#'   the outcomes. **Defaults to a single group containing all outcomes.**
#'   See *Group structure* below.
#' @param nu Exponent \eqn{\nu\ge1} of the adaptive weights. Default 2. The
#'   theory allows any \eqn{\nu\ge1}; a larger \eqn{\nu} separates the
#'   weights of true and null coefficients more sharply (their ratio is of
#'   order \eqn{(\varrho_n/b_n)^\nu}), which reduces false selections.
#' @param gamma Candidate ratios \eqn{\gamma} of the group to the entrywise
#'   penalty in the pilot fit; every value must be below \eqn{1/2}, as
#'   condition (C8) requires. Chosen with the pilot penalty (see
#'   `pilot_selection`).
#' @param nlambda Number of penalty levels on each path (pilot, for each
#'   value of `gamma`, and adaptive).
#' @param lambda_min_ratio Smallest penalty on each path as a fraction of the
#'   largest; defaults to 0.01 if \eqn{n<p} and 0.001 otherwise.
#' @param folds Number of cross-validation folds, used only when
#'   `pilot_selection = "cv"` or `selection = "cv"`.
#' @param pilot_selection How the pilot penalties \eqn{(\lambda,\gamma)}
#'   are chosen: `"ebic"` (default) minimizes the same EBIC as the adaptive
#'   step over one full-data path for each value of `gamma`; `"cv"` uses
#'   cross-validation with `cv_rule`. See *Selection* in Details.
#' @param cv_rule Rule for the pilot penalties when `pilot_selection = "cv"`:
#'   `"min"` (default; the cross-validation minimum) or `"1se"`.
#' @param selection How the adaptive penalty \eqn{\lambda_n} is chosen:
#'   `"ebic"` (default) minimizes the extended BIC of Chen and Chen (2008)
#'   along one full-data path; `"cv"` uses cross-validation with
#'   `adaptive_cv_rule`. Cross-validation targets prediction and is known to
#'   over-select (see *Selection* in Details).
#' @param ebic_gamma The EBIC parameter: `"auto"` (default) or a number in
#'   \eqn{[0,1]}. `"auto"` follows the rule of Chen and Chen (2008): with
#'   \eqn{pq=n^\kappa} candidate mediator coefficients, selection consistency
#'   in linear regression requires \eqn{\gamma>1-1/(2\kappa)}, and `"auto"`
#'   uses \eqn{\gamma=\min\{1,\max(0,1-1/(2\kappa))+0.05\}} (for example 0.68
#'   at \eqn{n=100}, \eqn{p=100}, \eqn{q=5}). The rule does not by itself
#'   cover the adaptive MSGLasso (see *Selection* in Details).
#' @param adaptive_cv_rule Rule for \eqn{\lambda_n} when `selection = "cv"`:
#'   `"1se"` (default) or `"min"`.
#' @param theta_const The constant \eqn{c} of the nodewise penalty
#'   \eqn{\lambda_j=c\sqrt{\log(p_n)/n}} (condition C9) used to build the
#'   debiasing matrix; default 0.1. See [nodewise_lasso()] and *Debiasing*
#'   in Details.
#' @param refine Logical; apply the second debiasing step from the updated
#'   initial estimator (see *Debiasing* in Details). Default `TRUE`.
#' @param sigma_method How the outcome error standard deviations
#'   \eqn{\hat\sigma_k}, which enter every standard error and the
#'   sensitivity analysis, are estimated: `"refit"` (default) from the
#'   least-squares fit of each outcome on its selected mediators, the exposure
#'   and the confounders, with a degrees-of-freedom correction; `"pilot"` from
#'   the pilot residuals, \eqn{n^{-1}\|Y_k-X\check\beta_k\|_2^2}, which is
#'   biased downward in finite samples. See *Inference*.
#' @param tide_set Which mediators each TIDE sums over: `"union"` (default)
#'   every mediator selected for at least one outcome; `"selected"` the
#'   selected set \eqn{\hat S_k} of the outcome. See *Inference*.
#' @param se_method Standard errors of the debiased coefficients, the DE, the
#'   TIDE and the PIDEs: `"twostep"` (default) accounts for the second
#'   debiasing step; `"onestep"` uses the one-step formula
#'   \eqn{\hat\sigma_k(\hat\Omega_{jj}/n)^{1/2}}. The two coincide when
#'   `refine = FALSE`. See *Debiasing*.
#' @param level Confidence level of the reported intervals. Default 0.95.
#' @param bootstrap Logical; also compute bootstrap standard errors and
#'   intervals. Default `FALSE`.
#' @param nB Number of bootstrap replicates.
#' @param bca Logical; also compute BCa intervals (requires \eqn{n} extra
#'   jackknife fits). Default `FALSE`.
#' @param cores Number of cores for the cross-validation folds (if any), the
#'   nodewise regressions and the bootstrap.
#' @param seed Seed for fold assignments (if any) and bootstrap resampling.
#'   With the default EBIC tuning the fit itself does not depend on it. The
#'   global random number stream is restored afterwards.
#' @param tol,cv_tol Convergence tolerances of the solver for the final fits
#'   and for the tuning paths.
#' @param maxit Maximum number of solver passes per penalty level.
#' @param verbose Logical; report progress.
#'
#' @returns An object of class `"hdmvmed"`, a list with
#' * `effects`: a data frame with one row per estimand (PIDEs for every
#'   mediator-outcome pair, then TIDEs, DEs and total effects, `"TE"`) and
#'   columns `estimand`, `mediator`, `outcome`, `estimate`, `se`, `lower`,
#'   `upper`, `pval`, `p_alpha`, `p_phi`, `selected`, `n_selected` (for a
#'   TIDE, the number of mediators in its sum), plus bootstrap columns when
#'   `bootstrap = TRUE`;
#' * `coefficients`: the first-stage effects `alpha` (with `alpha_se`,
#'   `alpha_pval`), the debiased second-stage mediator coefficients
#'   `phi_debiased` (with `phi_se`), the pilot and adaptive estimates
#'   `phi_pilot` and `phi_adaptive`, the debiased exposure coefficients
#'   `tau_debiased` (with `tau_se`), the one-step debiased values
#'   `phi_debiased_onestep` and `tau_debiased_onestep` (equal to the
#'   debiased values when `refine = FALSE`), and the total effects
#'   `total_effect` (with `total_effect_se`), all on the original scales;
#' * `selected`: the \eqn{p\times q} logical matrix \eqn{\hat S} of selected
#'   mediator-outcome pairs, the support of the adaptive fit;
#' * `tide_set`: the \eqn{p\times q} logical matrix of the mediators in each
#'   TIDE sum (see `tide_set`);
#' * `tuning`: the chosen penalties and the tuning criteria along each path
#'   (`pilot_path`: EBIC values `crit`, or cross-validation `cvm` and `cvsd`);
#' * `internals`: quantities used by [hdmvm_sens()].
#'
#' @details
#' **Model.** With \eqn{X=(M,A,Z)}, the second stage is the multivariate
#' linear model \eqn{Y=XB+E}, whose mediator rows are \eqn{\phi} and whose
#' exposure row is \eqn{\tau}; the first stage is
#' \eqn{M=A\alpha+Z\xi+\epsilon_M}. The PIDE of mediator \eqn{j} on outcome
#' \eqn{k} is \eqn{\alpha_j\phi_{jk}}, the TIDE is
#' \eqn{\delta_k=\sum_j\alpha_j\phi_{jk}}, the DE is \eqn{\tau_k}, and the
#' total effect (TE) is \eqn{\delta_k+\tau_k}.
#'
#' **Estimation** (Section S.1.2 of the Supplementary Materials).
#' 1. The columns of \eqn{X} are centered and scaled to
#'    \eqn{\|X_j\|_2^2=n}; the outcomes are centered.
#' 2. \eqn{\hat\alpha} is estimated by least squares of each mediator on
#'    \eqn{(1,A,Z)}.
#' 3. *Pilot.* A multivariate sparse group lasso ([msglasso()]) with penalty
#'    \eqn{\lambda} on every mediator coefficient and \eqn{\gamma\lambda v_b}
#'    on every group, \eqn{v_b\le1}, with \eqn{(\lambda,\gamma)} chosen by
#'    EBIC (`pilot_selection = "ebic"`) or cross-validation (`"cv"`). The
#'    exposure and confounders are unpenalized and belong to no group
#'    (Remark S.1.1).
#' 4. *Debiasing.* The pilot is debiased with the nodewise lasso
#'    ([nodewise_lasso()]) for the mediator and exposure rows, with the
#'    exposure and confounders unpenalized in the nodewise regressions.
#' 5. *Adaptive selection.* The sparse group lasso is refitted with weights
#'    \eqn{\lambda_n|\tilde\beta_{jk}|^{-\nu}} and
#'    \eqn{\lambda_n\|\tilde B_g\|^{-\nu}} from the debiased pilot
#'    \eqn{\tilde B}, with \eqn{\lambda_n} chosen by EBIC (or
#'    cross-validation); its nonzero mediator coefficients form the selected
#'    sets \eqn{\hat S_k}.
#' 6. *Second debiasing step* (`refine = TRUE`; see *Debiasing*) and
#'    \eqn{\hat\sigma_k} from the least-squares refit on \eqn{\hat S_k}
#'    (`sigma_method = "refit"`; see *Inference*).
#' 7. *Effects.* \eqn{\hat\delta_k=\sum_{j\in\hat T_k}\hat\alpha_j\check\phi^d_{jk}}
#'    over the TIDE set \eqn{\hat T_k} (`tide_set`; see *Inference*),
#'    \eqn{\hat\zeta_k=\check\tau^d_k} and PIDEs \eqn{\hat\alpha_j\check\phi^d_{jk}},
#'    where \eqn{\check\phi^d} and \eqn{\check\tau^d} are the debiased
#'    coefficients; and the total effect, the coefficient of \eqn{A} in the
#'    least-squares regression of \eqn{Y_k} on \eqn{(1,A,Z)}.
#'
#' **Debiasing.** The debiased row \eqn{j} equals
#' \eqn{\beta_j+n^{-1}\hat\Theta_jX^\top E-D_j^\top(\check B-B)}, with
#' \eqn{D_j=\hat\Sigma\hat\Theta_j^\top-e_j}. The last term, the remainder, is
#' \eqn{o_P(n^{-1/2})} under the conditions of the theory but can be
#' noticeable in finite samples, because the pilot shrinks the mediator
#' coefficients and, through the unpenalized exposure, shifts the exposure
#' coefficient by about \eqn{\alpha} times that shrinkage. Three features
#' reduce the remainder and keep the theory unchanged:
#' * the exposure and confounders are unpenalized in the nodewise
#'   regressions, so \eqn{D_j} is exactly zero on those coordinates and their
#'   large pilot errors drop out (Lemma S.2.2);
#' * the nodewise penalty constant is 0.1 (`theta_const`);
#' * a second debiasing step (`refine`): the initial estimator is updated by
#'   replacing the pilot's coefficients in the rows
#'   \eqn{\hat R=\cup_l\hat S_l} (every coefficient of a mediator selected
#'   for at least one outcome) with their debiased values, giving
#'   \eqn{\bar B}, and the mediator and exposure rows are debiased again from
#'   \eqn{\bar B}: \eqn{\bar B_j+n^{-1}\hat\Theta_jX^\top(Y-X\bar B)}. When
#'   \eqn{|\hat R|=O_P(s_n)}, \eqn{\bar B} has the \eqn{\ell_1} rate of the
#'   pilot, so the asymptotic results apply unchanged (Proposition S.3.2),
#'   while the systematic shrinkage in the rows \eqn{\hat R} is replaced by
#'   mean-zero errors. Whole rows are used so that a weak true pair that is
#'   not selected for its outcome, but whose mediator is selected for
#'   another, does not keep its shrunken pilot value, which the exposure row
#'   would turn into a bias of the DE towards the indirect effect.
#'   Coefficients outside \eqn{\hat R} keep their pilot values; replacing
#'   those as well would not work, because the one-step debiased values of
#'   null coefficients carry correlated remainders.
#'
#' *Standard errors after the second step* (`se_method = "twostep"`). The
#' one-step standard error \eqn{\hat\sigma_k(\hat\Omega_{jj}/n)^{1/2}} treats
#' the initial estimator as fixed, but in the rows \eqn{\hat R} the initial
#' estimator is the one-step debiased value and carries its noise. The
#' linear term of the second-step estimator of row \eqn{j} is
#' \eqn{n^{-1}u_j^\top E_k}, with
#' \deqn{u_j=X\Big(\hat\Theta_j^\top-\sum_{l\in\hat R}D_{jl}\hat\Theta_l^\top\Big),}
#' where \eqn{D_{jl}} is the entry of \eqn{D_j} at mediator \eqn{l}. The
#' default standard errors use \eqn{\|u_j\|_2^2/n} in place of
#' \eqn{\hat\Omega_{jj}} for the debiased coefficients, the DE, the TIDE and
#' the PIDEs. The two choices are asymptotically equivalent (Proposition
#' S.3.2).
#'
#' **Inference.** Every standard error uses \eqn{\hat\sigma_k}. By default
#' (`sigma_method = "refit"`)
#' \eqn{\hat\sigma_k^2=\mathrm{RSS}_k/(n-|\hat S_k|-\ell-2)}, where
#' \eqn{\mathrm{RSS}_k} is the residual sum of squares of the least-squares
#' fit of \eqn{Y_k} on \eqn{(1, M_{\hat S_k}, A, Z)}; if
#' \eqn{n-|\hat S_k|-\ell-2<1} the pilot value is used. Both estimators are
#' consistent (Proposition S.3.2); the pilot residual variance is biased
#' downward in finite samples, because the pilot fits many coefficients.
#'
#' TIDE: Wald interval with the Sobel-type variance of Theorem 3, computed
#' over the TIDE set \eqn{\hat T_k}. Theorem 3 holds for both choices of
#' `tide_set`. The union (default) protects the TIDE against a weak true
#' pair that the selection misses for one outcome but finds for another;
#' with `tide_set = "selected"` such a miss biases the TIDE of that outcome.
#' The union pays with variance, because mediators selected only for other
#' outcomes add their second-stage noise, and an outcome with no active
#' mediator gets a TIDE estimate that is not exactly zero (its interval is
#' still valid; Remark S.4.5). When the set is empty, \eqn{\hat\delta_k=0}
#' is reported with standard error 0 and \eqn{p}-value 1.
#'
#' TE: substituting the mediator model into the outcome model gives the
#' reduced form \eqn{Y_k=A(\delta_k+\tau_k)+Z\eta_k+(\epsilon_M\phi_{\cdot k}+E_k)},
#' so the coefficient of \eqn{A} in the least-squares regression of
#' \eqn{Y_k} on \eqn{(1,A,Z)} estimates the total effect, with the usual
#' \eqn{t}-interval (Proposition S.4.6). It needs no selection or
#' debiasing, and it is unaffected by mediator-outcome confounding
#' (Theorem 5). It is estimated separately from the TIDE and the DE, so it
#' does not equal \eqn{\hat\delta_k+\hat\zeta_k} exactly.
#'
#' DE: Wald interval from the debiased exposure coefficient; this needs the
#' exposure-mediator effects to be sparse on the precision scale
#' (\eqn{\alpha\Sigma_M^{-1}} sparse; Remark S.1.1). The finite-sample
#' remainder (see *Debiasing*) is largest for the DE, whose nodewise row
#' involves every mediator with \eqn{\alpha_j\ne0}.
#'
#' PIDE: for selected pairs, a Wald interval centred at
#' \eqn{\hat\alpha_j\check\phi^d_{jk}}; for every pair, the joint-significance
#' (MaxP) \eqn{p}-value \eqn{\max(p^\alpha_j,p^\phi_{jk})} (Proposition
#' S.4.3), which needs no selection step. The intervals are pointwise, not
#' simultaneous, and the TIDE and PIDE intervals are valid pointwise rather
#' than uniformly near the minimum-signal boundary.
#'
#' **Selection.** Theorem 4 makes the adaptive MSGLasso selection consistent
#' for any \eqn{\lambda_n} satisfying the rate condition (C3); it does not
#' say how to choose \eqn{\lambda_n} in a sample, and Lemma S.2.1 likewise
#' requires a pilot penalty of order \eqn{\varrho_n} (Remark S.1.3). By
#' default every penalty is chosen by EBIC, and no step uses
#' cross-validation:
#' * the pilot \eqn{(\lambda,\gamma)} minimizes the EBIC over one full-data
#'   path for each value of `gamma` (`pilot_selection = "ebic"`);
#' * \eqn{\lambda_n} minimizes the EBIC along the adaptive path
#'   (`selection = "ebic"`), a criterion with its own selection-consistency
#'   theory for penalized regression in high dimensions (Chen and Chen,
#'   2008; Wang, Li and Leng, 2009; Fan and Tang, 2013), with \eqn{\gamma}
#'   by Chen and Chen's rule (`ebic_gamma = "auto"`);
#' * \eqn{\nu=2}, which (C3) allows.
#'
#' For each support on a path the EBIC is
#' \eqn{n\sum_k\log(\mathrm{RSS}_k/n)+\mathrm{df}\log n+2\gamma\log\binom{pq}{\mathrm{df}}},
#' where \eqn{\mathrm{RSS}_k} comes from the least-squares fit of outcome
#' \eqn{k} on its selected mediators, the exposure and the confounders, as
#' in Chen and Chen's definition. Supports with more than \eqn{n/2-\ell-2}
#' mediators for some outcome are not candidates: as a refit approaches
#' saturation its residual sum of squares tends to zero and the EBIC is
#' unbounded below, and Chen and Chen's theory concerns models of bounded
#' size. Like cross-validation, EBIC is not known to choose penalties within
#' the ranges the theory requires (Remark S.1.3), so the default tuning
#' rests on simulation evidence rather than on Theorem 4. Cross-validation
#' (`pilot_selection = "cv"`, `selection = "cv"`) minimizes prediction error
#' and is known to over-select (Meinshausen and Bühlmann, 2006; Leng, Lin
#' and Wahba, 2006).
#'
#' Pairs whose \eqn{|t_{jk}|} is near \eqn{\sqrt{2L_n}}, with
#' \eqn{L_n=\log((p+1+\ell)q)}, the largest \eqn{|t|} expected among the
#' null pairs, cannot be separated from the null pairs at that sample size
#' and are sometimes missed. A smaller `ebic_gamma` trades fewer misses for
#' more false selections; cross-validation rarely misses a pair but selects
#' many null pairs.
#'
#' **Group structure.** The penalized coefficients are partitioned into
#' blocks, each the product of a mediator group and an outcome group. **By
#' default each mediator forms one group across all outcomes**, so a
#' mediator is either dropped for every outcome or kept, with individual
#' coefficients still selected within the group. To penalize each
#' mediator-outcome coefficient on its own (no group structure), use
#' `outcome_groups = seq_len(q)`; the group penalty then only adds to the
#' entrywise penalty. Overlapping groups are not supported.
#'
#' **Bootstrap.** When `bootstrap = TRUE`, each replicate re-runs the first
#' stage, the pilot fit, the debiasing (with \eqn{\hat\Theta} held fixed),
#' the adaptive weights, the adaptive fit and the second debiasing step. The
#' pilot penalties (however chosen) are held at their full-sample values;
#' with `selection = "ebic"` each replicate re-selects \eqn{\lambda_n} by
#' EBIC, with `"cv"` it uses the full-sample \eqn{\lambda_n}. Its
#' first-order validity has not been established (Remark S.4.4).
#'
#' @references
#' Sun, E., Xiao, J., and Wu, T. T. Causal mediation analysis for grouped
#' outcomes and high-dimensional mediators: identification, inference, and
#' application. \emph{Submitted}.
#'
#' Li, Y., Nan, B., and Zhu, J. (2015). Multivariate sparse group lasso for the
#' multivariate multiple linear regression with an arbitrary group structure.
#' \emph{Biometrics}, \bold{71}, 354--363.
#'
#' Chen, J. and Chen, Z. (2008). Extended Bayesian information criteria for
#' model selection with large model spaces. \emph{Biometrika}, \bold{95},
#' 759--771.
#'
#' Fan, Y. and Tang, C. Y. (2013). Tuning parameter selection in high
#' dimensional penalized likelihood. \emph{JRSS-B}, \bold{75}, 531--552.
#'
#' Leng, C., Lin, Y., and Wahba, G. (2006). A note on the lasso and related
#' procedures in model selection. \emph{Statistica Sinica}, \bold{16},
#' 1273--1284.
#'
#' Meinshausen, N. and Bühlmann, P. (2006). High-dimensional graphs and
#' variable selection with the lasso. \emph{The Annals of Statistics},
#' \bold{34}, 1436--1462.
#'
#' Wang, H., Li, B., and Leng, C. (2009). Shrinkage tuning parameter
#' selection with a diverging number of parameters. \emph{JRSS-B},
#' \bold{71}, 671--683.
#'
#' van de Geer, S., Bühlmann, P., Ritov, Y., and Dezeure, R. (2014). On
#' asymptotically optimal confidence regions and tests for high-dimensional
#' models. \emph{The Annals of Statistics}, \bold{42}(3), 1166--1202.
#'
#' @examples
#' \donttest{
#' data(hdmvmed_test_data)
#' fit <- hdmvmed(mediators = hdmvmed_test_data[, 7:106],
#'                confounders = hdmvmed_test_data[, 107:111],
#'                trt = hdmvmed_test_data[, 1],
#'                outcomes = hdmvmed_test_data[, 2:6])
#' fit
#' head(fit$effects)
#' }
#'
#' @seealso [hdmvm_sens()], [hdmvm_table()], [msglasso()], [nodewise_lasso()]
#' @export
hdmvmed <- function(mediators, confounders, trt, outcomes,
                    mediator_groups = NULL, outcome_groups = NULL,
                    nu = 2, gamma = c(0, 0.1, 0.2, 0.3, 0.4), nlambda = 50,
                    lambda_min_ratio = NULL, folds = 5, pilot_selection = c("ebic", "cv"),
                    cv_rule = c("min", "1se"), selection = c("ebic", "cv"), ebic_gamma = "auto",
                    adaptive_cv_rule = c("1se", "min"), theta_const = 0.1, refine = TRUE,
                    sigma_method = c("refit", "pilot"), tide_set = c("union", "selected"),
                    se_method = c("twostep", "onestep"),
                    level = 0.95, bootstrap = FALSE, nB = 1000, bca = FALSE,
                    cores = 1L, seed = 823543, tol = 1e-10, cv_tol = 1e-7, maxit = 1e5,
                    verbose = TRUE){
  cl <- match.call()
  cv_rule <- match.arg(cv_rule); adaptive_cv_rule <- match.arg(adaptive_cv_rule)
  pilot_selection <- match.arg(pilot_selection); selection <- match.arg(selection)
  sigma_method <- match.arg(sigma_method); tide_set <- match.arg(tide_set)
  se_method <- match.arg(se_method)
  if(!identical(ebic_gamma, "auto") && (!is.numeric(ebic_gamma) || length(ebic_gamma) != 1 ||
                                       ebic_gamma < 0 || ebic_gamma > 1))
    stop("`ebic_gamma` must be \"auto\" or a number in [0, 1].")
  if(nu < 1) stop("`nu` must be at least 1.")
  if(any(gamma < 0 | gamma >= 0.5)) stop("Every `gamma` must lie in [0, 1/2) (condition C8).")
  if(!is.numeric(theta_const) || length(theta_const) != 1 || theta_const <= 0)
    stop("`theta_const` must be a positive number.")
  if(folds < 2) stop("At least 2 cross-validation folds are needed.")
  if(level <= 0 || level >= 1) stop("`level` must lie in (0, 1).")

  ##### Inputs #####
  M <- as.matrix(mediators); Y <- as.matrix(outcomes); A <- as.numeric(trt)
  Z <- if(is.null(confounders)) matrix(0, length(A), 0) else as.matrix(confounders)
  n <- length(A); p <- ncol(M); q <- ncol(Y); l <- ncol(Z)
  if(nrow(M) != n || nrow(Y) != n || nrow(Z) != n) stop("All inputs must have the same number of rows.")
  if(anyNA(M) || anyNA(Y) || anyNA(Z) || anyNA(A)) stop("Missing values are not allowed.")
  if(is.null(colnames(M))) colnames(M) <- paste0("M", seq_len(p))
  if(is.null(colnames(Y))) colnames(Y) <- paste0("Y", seq_len(q))
  if(l > 0 && is.null(colnames(Z))) colnames(Z) <- paste0("C", seq_len(l))
  mnames <- colnames(M); onames <- colnames(Y)
  if(is.null(mediator_groups)) mediator_groups <- seq_len(p)
  if(length(mediator_groups) != p) stop("`mediator_groups` must have length ncol(mediators).")
  if(is.null(outcome_groups)) outcome_groups <- rep(1L, q)
  if(length(outcome_groups) != q) stop("`outcome_groups` must have length ncol(outcomes).")
  D1 <- cbind(1, A, Z)
  if(qr(D1)$rank < ncol(D1)) stop("The exposure and confounders (with an intercept) are collinear.")

  say <- function(...) if(verbose) message(...)
  ctrl <- list(nu = nu, tol = tol, cv_tol = cv_tol, maxit = maxit, level = level)

  ##### 1. Standardize #####
  pr <- .hd_prepare(M, Z, A, Y)
  X <- pr$X; Yc <- pr$Y; P <- ncol(X)
  med <- seq_len(p); ucols <- (p + 1):P
  st <- .msg_structure(P, q, c(mediator_groups, rep(NA, l + 1)), outcome_groups, ucols)
  if(is.null(lambda_min_ratio)) lambda_min_ratio <- if(n < p) 0.01 else 1e-3
  foldid <- .with_seed(seed, sample(rep(seq_len(folds), length.out = n)))

  ##### 2. First stage #####
  fs <- .hd_first_stage(pr$Ms, Z, A)

  ##### 3. Pilot MSGLasso: (lambda, gamma) by EBIC or cross-validation #####
  if(identical(ebic_gamma, "auto")) ebic_gamma <- .hd_ebic_gamma(n, p, q)
  say("Pilot MSGLasso: choosing (lambda, gamma) by ",
      if(pilot_selection == "ebic") "EBIC" else "cross-validation", " ...")
  W1 <- .msg_default_W(P, q, ucols); v1 <- st$size_weight
  setup <- .msg_setup(X, st)
  tune1 <- if(pilot_selection == "ebic")
    .msg_tune_ebic(setup, X, Yc, W1, v1, med, gamma, nlambda, lambda_min_ratio, ebic_gamma,
                   cv_tol, maxit) else
    .msg_tune(setup, st, X, Yc, W1, v1, gamma, nlambda, lambda_min_ratio, foldid,
              cv_rule, cv_tol, maxit, cores)
  path1 <- tune1$lambda_grid[seq_len(tune1$ilambda), tune1$igamma]
  Bp <- .msg_path(setup, X, Yc, W1, v1, path1, tune1$gamma * path1, tol = tol, maxit = maxit,
                  return_coef = FALSE)$B
  Ep <- Yc - X %*% Bp
  sigma2 <- colMeans(Ep^2)

  ##### 4. Debiasing #####
  say("Nodewise lasso for ", p + 1, " rows of the debiasing matrix ...")
  nw <- nodewise_lasso(X, rows = c(med, P), theory_const = theta_const, cores = cores,
                       unpenalized = ucols)
  rows_d <- c(med, P)
  correct <- function(E) crossprod(nw$resid, E) / (n * nw$tau2)   # n^{-1} Theta_rows X' E
  Bd <- Bp
  Bd[rows_d, ] <- Bp[rows_d, , drop = FALSE] + correct(Ep)

  ##### 5. Adaptive MSGLasso and selection #####
  say("Adaptive MSGLasso: choosing lambda_n by ", if(selection == "ebic") "EBIC" else "cross-validation", " ...")
  aw <- .hd_adaptive_weights(Bd, st, med, nu)
  sel <- .hd_select(setup, st, X, Yc, aw, med, selection, ebic_gamma, nlambda, lambda_min_ratio,
                    foldid, adaptive_cv_rule, tol, cv_tol, maxit, cores)
  Ba <- sel$B
  S <- Ba[med, , drop = FALSE] != 0
  dimnames(S) <- list(mnames, onames)

  ##### 6. Second debiasing step from the updated initial estimator #####
  Rrows <- .hd_refine_set(S)
  Bdd <- if(refine) .hd_refine(Bp, Bd, Rrows, X, Yc, med, rows_d, correct) else Bd

  ##### 7. Error standard deviations #####
  sg <- .hd_sigma(X, Yc, S, med, ucols, Ep, sigma_method)

  ##### 8. Mediators in each TIDE sum; score vectors for the standard errors #####
  Tset <- .hd_tide_set(S, tide_set)
  U <- .hd_scores(nw, X, Rrows, n, p, twostep = refine && se_method == "twostep")

  ##### 9. Effects and Wald / MaxP inference; total effects #####
  te <- .hd_total_effect(Y, A, Z, level)
  inf <- .hd_inference(fs, Bdd, S, nw, sg$sigma2, pr, n, p, q, level, Tset = Tset, U = U, te = te)
  effects <- .hd_effects_table(inf, mnames, onames, S, Tset)

  ##### Optional bootstrap #####
  boot <- NULL
  if(bootstrap){
    say("Bootstrap: ", nB, " replicates ...")
    fixed <- list(path1 = path1, gamma1 = tune1$gamma, lam2 = sel$lambda, nlambda = nlambda,
                  Theta = nw$Theta, rows_d = rows_d, st = st, sd = pr$sd, ucols = ucols,
                  selection = selection, ebic_gamma = ebic_gamma, lmr = lambda_min_ratio,
                  refine = refine, tide_set = tide_set, level = level)
    boot <- .hd_bootstrap(M, Z, A, Y, fixed, ctrl, nB, bca, cores, seed, inf$est_vec)
    effects <- cbind(effects, boot$table)
  }

  ##### Assemble #####
  sM <- pr$sd[med]; sA <- pr$sd[P]
  coefficients <- list(
    alpha = setNames(fs$alpha * sM, mnames), alpha_se = setNames(fs$alpha_se * sM, mnames),
    alpha_pval = setNames(fs$alpha_p, mnames),
    phi_debiased = .dn(Bdd[med, , drop = FALSE] / sM, mnames, onames),
    phi_se = .dn(inf$se_phi / sM, mnames, onames),
    phi_pilot = .dn(Bp[med, , drop = FALSE] / sM, mnames, onames),
    phi_adaptive = .dn(Ba[med, , drop = FALSE] / sM, mnames, onames),
    tau_debiased = setNames(Bdd[P, ] / sA, onames),
    tau_se = setNames(inf$se_tau / sA, onames),
    phi_debiased_onestep = .dn(Bd[med, , drop = FALSE] / sM, mnames, onames),
    tau_debiased_onestep = setNames(Bd[P, ] / sA, onames),
    total_effect = setNames(te$te, onames), total_effect_se = setNames(te$se_te, onames))
  tuning <- list(pilot_lambda = tune1$lambda, pilot_gamma = tune1$gamma,
                 adaptive_lambda = sel$lambda, nodewise_lambda = setNames(nw$lambda, c(mnames, "trt")),
                 pilot_selection = pilot_selection,
                 pilot_path = tune1[intersect(c("lambda_grid", "cvm", "cvsd", "crit"), names(tune1))],
                 adaptive_path = sel$path_info, selection = selection, ebic_gamma = ebic_gamma,
                 tide_set = tide_set, se_method = se_method, theta_const = theta_const,
                 refine = refine, sigma_method = sigma_method, gamma_grid = gamma, nu = nu,
                 foldid = foldid)
  internals <- list(n = n, p = p, l = l, q = q, mnames = mnames, onames = onames,
                    alpha_s = fs$alpha, phi_d_s = Bdd[med, , drop = FALSE], se_phi_s = inf$se_phi,
                    tau_d_s = Bdd[P, ], sigma_hat = setNames(sqrt(sg$sigma2), onames),
                    sigma_pilot = setNames(sqrt(sigma2), onames), Omega_diag = nw$Omega_diag,
                    Theta = nw$Theta, sigma2_AZ = fs$sigma2_AZ, xi_s = fs$xi,
                    eta = if(l > 0) Bp[p + seq_len(l), , drop = FALSE] / pr$sd[p + seq_len(l)] else NULL,
                    Sigma_res = .dn(sg$Sigma_res, onames, onames),
                    sd = pr$sd, mediators = M, confounders = Z, trt = A, outcomes = Y,
                    tide_set = Tset, level = level, bootstrap = bootstrap)
  structure(list(effects = effects, coefficients = coefficients, selected = S, tide_set = Tset,
                 tuning = tuning, internals = internals,
                 boot_failures = if(bootstrap) boot$failures else NULL, call = cl),
            class = "hdmvmed")
}


#' Print method for main analysis
#'
#' A print method for the primary analysis.
#'
#' @param x An object of class `hdmvmed`
#'
#' @returns A pretty-print summary of the primary fit results.
#' @export
print.hdmvmed <- function(x, digits = 3, ...){
  int <- x$internals
  cat("High-dimensional multivariate mediation analysis (HDMVMed)\n")
  cat(sprintf("  n = %d, p = %d mediators, q = %d outcomes, l = %d confounders\n",
              int$n, int$p, int$q, int$l))
  cat(sprintf("  pilot: lambda = %.4g, gamma = %.3g; adaptive: lambda_n = %.4g, nu = %g\n",
              x$tuning$pilot_lambda, x$tuning$pilot_gamma, x$tuning$adaptive_lambda,
              x$tuning$nu))
  cat(sprintf("  selected mediators per outcome: %s\n",
              paste(sprintf("%s %d", int$onames, colSums(x$selected)), collapse = ", ")))
  if(!is.null(x$tide_set))
    cat(sprintf("  mediators in each TIDE sum (%s): %s\n", x$tuning$tide_set,
                paste(sprintf("%s %d", int$onames, colSums(x$tide_set)), collapse = ", ")))
  cat("\n")
  e <- x$effects[x$effects$estimand != "PIDE", ]
  out <- data.frame(Outcome = e$outcome, Effect = e$estimand,
                    Estimate = signif(e$estimate, digits), SE = signif(e$se, digits),
                    CI = sprintf("(%s, %s)", signif(e$lower, digits), signif(e$upper, digits)),
                    p = signif(e$pval, digits))
  names(out)[5] <- sprintf("%g%% CI", 100 * int$level)
  print(out, row.names = FALSE)
  np <- sum(x$effects$estimand == "PIDE" & x$effects$selected, na.rm = TRUE)
  cat(sprintf("\n%d selected mediator-outcome pairs; see $effects for the PIDEs.\n", np))
  invisible(x)
}


##### Internal pieces (shared by the fit and the bootstrap) #####

.dn <- function(m, r, c){ dimnames(m) <- list(r, c); m }

## Center and scale X = (M, Z, A) to ||X_j||^2 = n (or with fixed scales `sd`); center Y.
.hd_prepare <- function(M, Z, A, Y, sd = NULL){
  n <- nrow(M)
  X0 <- cbind(M, Z, A)
  Xc <- sweep(X0, 2, colMeans(X0))
  if(is.null(sd)){
    sd <- sqrt(colSums(Xc^2) / n)
    if(any(sd <= 0)) stop("Constant column(s) among the mediators, confounders or exposure: ",
                          paste(colnames(X0)[sd <= 0], collapse = ", "))
  }
  X <- sweep(Xc, 2, sd, "/")
  p <- ncol(M)
  list(X = X, Y = sweep(Y, 2, colMeans(Y)), Ms = X[, seq_len(p), drop = FALSE], sd = sd)
}

## First stage: standardized mediators on (1, A, Z).
.hd_first_stage <- function(Ms, Z, A){
  n <- nrow(Ms); D <- cbind(1, A, Z)
  qrD <- qr(D)
  Bf <- qr.coef(qrD, Ms)
  E <- qr.resid(qrD, Ms)
  df <- n - ncol(D)
  XtXi <- chol2inv(qr.R(qrD))
  s2 <- colSums(E^2) / df
  alpha <- Bf[2, ]
  se <- sqrt(s2 * XtXi[2, 2])
  At <- if(ncol(Z) > 0) qr.resid(qr(cbind(1, Z)), A) else A - mean(A)
  list(alpha = alpha, alpha_se = se, alpha_p = 2 * stats::pt(-abs(alpha / se), df),
       resid = E, SigmaM_diag = colMeans(E^2), sigma2_AZ = mean(At^2),
       xi = if(ncol(Z) > 0) Bf[-(1:2), , drop = FALSE] else NULL)
}

## Adaptive weights from the debiased pilot (mediator rows only).
.hd_adaptive_weights <- function(Bd, st, med, nu){
  P <- nrow(Bd); q <- ncol(Bd)
  W <- matrix(0, P, q)
  W[med, ] <- pmax(abs(Bd[med, , drop = FALSE]), .Machine$double.eps)^(-nu)
  v <- vapply(st$blocks, function(b) max(sqrt(sum(Bd[b$cols, b$outs]^2)), .Machine$double.eps)^(-nu),
              numeric(1))
  list(W = W, v = v)
}

## Coefficients replaced in the second debiasing step: every coefficient of a mediator selected
## for at least one outcome (the rows R-hat).
.hd_refine_set <- function(S) matrix(rowSums(S) > 0, nrow(S), ncol(S))

## Error variances: least-squares refit of each outcome on its selected
## mediators and the unpenalized columns, with a degrees-of-freedom correction
## (X and Y are centered, so the intercept costs one degree of freedom); the
## pilot residual variance when that leaves fewer than one degree of freedom
## or when method = "pilot". Sigma_res keeps the residual correlations and
## has the chosen variances on its diagonal.
.hd_sigma <- function(X, Yc, S, med, ucols, Ep, method = "refit"){
  n <- nrow(X); q <- ncol(Yc)
  s2p <- colMeans(Ep^2)
  if(method == "pilot")
    return(list(sigma2 = s2p, Sigma_res = crossprod(Ep) / n, refit = rep(FALSE, q)))
  R <- Ep; s2 <- s2p; ok <- logical(q)
  for(k in seq_len(q)){
    Tk <- c(med[S[, k]], ucols)
    df <- n - length(Tk) - 1
    if(df < 1) next
    r <- if(length(Tk)) stats::lm.fit(X[, Tk, drop = FALSE], Yc[, k])$residuals else Yc[, k]
    R[, k] <- r; s2[k] <- sum(r^2) / df; ok[k] <- TRUE
  }
  C <- stats::cov2cor(crossprod(R))
  list(sigma2 = s2, Sigma_res = sqrt(s2) * t(sqrt(s2) * C), refit = ok)
}

## Second debiasing step: the initial estimator B-bar is the pilot with the
## coefficients in T (see .hd_refine_set) replaced by their (one-step)
## debiased values; the debiased rows are recomputed from B-bar. `correct(E)`
## returns n^{-1} Theta_rows X' E for an n x q residual matrix E.
.hd_refine <- function(Bp, Bd, S, X, Yc, med, rows_d, correct){
  if(!any(S)) return(Bd)
  Bt <- Bp
  Bm <- Bt[med, , drop = FALSE]
  Bm[S] <- Bd[med, , drop = FALSE][S]
  Bt[med, ] <- Bm
  out <- Bd
  out[rows_d, ] <- Bt[rows_d, , drop = FALSE] + correct(Yc - X %*% Bt)
  out
}

## Point estimates, Wald variances and MaxP p-values.
.hd_inference <- function(fs, Bd, S, nw, sigma2, pr, n, p, q, level, Tset = S, U = NULL, te = NULL){
  med <- seq_len(p); P <- nrow(Bd); z <- stats::qnorm(1 - (1 - level) / 2)
  alpha <- fs$alpha; phi <- Bd[med, , drop = FALSE]
  ## U: score vectors u_j (columns, rows c(mediators, exposure)), one matrix for all outcomes or
  ## one per outcome; the debiased row j has linear term u_j' E_k / n (see .hd_scores()).
  if(is.null(U)) U <- list(sweep(nw$resid, 2, nw$tau2, "/"))
  Uk <- function(k) U[[if(length(U) == 1) 1 else k]]
  Om <- vapply(seq_len(q), function(k) colSums(Uk(k)^2) / n, numeric(p + 1))     # (p + 1) x q
  Om <- matrix(Om, p + 1, q)
  s2m <- matrix(sigma2, p, q, byrow = TRUE)
  se_phi <- sqrt(Om[med, , drop = FALSE] * s2m / n)
  p_phi <- 2 * stats::pnorm(-abs(phi) / se_phi)
  pide <- alpha * phi
  ## PIDE Wald (selected pairs)
  V_pide <- phi^2 * fs$SigmaM_diag / fs$sigma2_AZ + alpha^2 * Om[med, , drop = FALSE] * s2m
  se_pide <- ifelse(S, sqrt(V_pide / n), NA_real_)
  p_pide_wald <- 2 * stats::pnorm(-abs(pide) / se_pide)
  p_maxp <- pmax(matrix(fs$alpha_p, p, q), p_phi)
  ## TIDE over the mediators in Tset[, k]
  tide <- se_tide <- numeric(q)
  for(k in seq_len(q)){
    Sk <- which(Tset[, k])
    if(!length(Sk)){ tide[k] <- 0; se_tide[k] <- 0; next }
    tide[k] <- sum(pide[Sk, k])
    t1 <- sum((fs$resid[, Sk, drop = FALSE] %*% phi[Sk, k])^2) / n / fs$sigma2_AZ
    t2 <- sigma2[k] * sum((Uk(k)[, Sk, drop = FALSE] %*% alpha[Sk])^2) / n
    se_tide[k] <- sqrt((t1 + t2) / n)
  }
  p_tide <- ifelse(se_tide > 0, 2 * stats::pnorm(-abs(tide) / se_tide), 1)
  ## DE (standardized exposure scale; converted below)
  sA <- pr$sd[P]
  tau <- Bd[P, ]; se_tau <- sqrt(sigma2 * Om[p + 1, ] / n)
  de <- tau / sA; se_de <- se_tau / sA
  p_de <- 2 * stats::pnorm(-abs(de) / se_de)
  list(pide = pide, se_pide = se_pide, p_pide_wald = p_pide_wald, p_maxp = p_maxp,
       p_alpha = fs$alpha_p, p_phi = p_phi, se_phi = se_phi,
       tide = tide, se_tide = se_tide, p_tide = p_tide,
       de = de, se_de = se_de, p_de = p_de, se_tau = se_tau, z = z, te = te,
       est_vec = c(as.numeric(pide), tide, de, if(!is.null(te)) te$te))
}

## EBIC parameter by the rule of Chen and Chen (2008, Theorem 1): with p q = n^kappa candidate
## coefficients, selection consistency needs gamma > 1 - 1 / (2 kappa); the margin 0.05 keeps
## gamma strictly above that boundary.
.hd_ebic_gamma <- function(n, p, q, margin = 0.05){
  kappa <- log(max(p * q, 2)) / log(max(n, 2))
  min(1, max(0, 1 - 1 / (2 * kappa)) + margin)
}

## Mediators entering each TIDE sum (p x q logical).
##  "union":    every mediator selected for at least one outcome (the default);
##  "selected": the selected set S_k of each outcome.
## A mediator with phi_jk = 0 or alpha_j = 0 adds no bias, only variance, so the union protects
## the TIDE against true pairs that the selection misses for one outcome (Remark S.4.5).
.hd_tide_set <- function(S, type = "union"){
  if(type == "selected") return(S)
  matrix(rowSums(S) > 0, nrow(S), ncol(S), dimnames = dimnames(S))
}

## Score vectors of the debiased rows (mediators, then exposure): columns u_j of an n x (p + 1)
## matrix such that the debiased row j has linear term u_j' E_k / n. After the second debiasing
## step from an initial estimator updated on T (mediator coordinates),
##   u_j = r_j / tau_j^2 - sum_{l in T} D_{j,l} r_l / tau_l^2,  D_{j,l} = X_l' r_j / (n tau_j^2) - 1{l = j},
## which accounts for the noise carried by the debiased values in B-bar (Proposition S.3.2).
## Without the second step (or with twostep = FALSE), u_j = r_j / tau_j^2. Returns one matrix,
## or one per outcome when T differs across outcomes.
.hd_scores <- function(nw, X, Tref, n, p, twostep = TRUE){
  Rw <- sweep(nw$resid, 2, nw$tau2, "/")
  if(!twostep || !any(Tref)) return(list(Rw))
  one <- function(Tl){
    if(!length(Tl)) return(Rw)
    D <- crossprod(X[, Tl, drop = FALSE], Rw) / n
    D[cbind(seq_along(Tl), Tl)] <- D[cbind(seq_along(Tl), Tl)] - 1
    Rw - Rw[, Tl, drop = FALSE] %*% D
  }
  Ts <- lapply(seq_len(ncol(Tref)), function(k) which(Tref[, k]))
  if(length(unique(Ts)) == 1) return(list(one(Ts[[1]])))
  lapply(Ts, one)
}

## Total effect of the exposure on each outcome: coefficient of A in the least-squares regression
## of Y_k on (1, A, Z), i.e. the reduced form of the two-stage model, with t-based inference.
.hd_total_effect <- function(Y, A, Z, level = 0.95){
  Y <- as.matrix(Y); D <- cbind(1, A, Z); qrD <- qr(D)
  B <- qr.coef(qrD, Y); E <- qr.resid(qrD, Y)
  df <- nrow(D) - ncol(D)
  s2 <- colSums(as.matrix(E)^2) / df
  v <- chol2inv(qr.R(qrD))[2, 2]
  est <- as.numeric(B[2, ]); se <- sqrt(s2 * v)
  tq <- stats::qt(1 - (1 - level) / 2, df)
  list(te = est, se_te = se, p_te = 2 * stats::pt(-abs(est / se), df),
       lower = est - tq * se, upper = est + tq * se, df = df)
}

.hd_effects_table <- function(inf, mnames, onames, S, Tset = S){
  p <- length(mnames); q <- length(onames); z <- inf$z
  pide <- data.frame(estimand = "PIDE", mediator = rep(mnames, q), outcome = rep(onames, each = p),
                     estimate = as.numeric(inf$pide), se = as.numeric(inf$se_pide),
                     pval = as.numeric(inf$p_maxp), p_alpha = rep(inf$p_alpha, q),
                     p_phi = as.numeric(inf$p_phi), selected = as.numeric(S) == 1,
                     n_selected = NA_integer_, stringsAsFactors = FALSE)
  tide <- data.frame(estimand = "TIDE", mediator = NA_character_, outcome = onames,
                     estimate = inf$tide, se = inf$se_tide, pval = inf$p_tide, p_alpha = NA_real_,
                     p_phi = NA_real_, selected = NA, n_selected = as.integer(colSums(Tset)),
                     stringsAsFactors = FALSE)
  de <- data.frame(estimand = "DE", mediator = NA_character_, outcome = onames,
                   estimate = inf$de, se = inf$se_de, pval = inf$p_de, p_alpha = NA_real_,
                   p_phi = NA_real_, selected = NA, n_selected = NA_integer_,
                   stringsAsFactors = FALSE)
  te <- if(!is.null(inf$te)) data.frame(estimand = "TE", mediator = NA_character_, outcome = onames,
                   estimate = inf$te$te, se = inf$te$se_te, pval = inf$te$p_te, p_alpha = NA_real_,
                   p_phi = NA_real_, selected = NA, n_selected = NA_integer_,
                   stringsAsFactors = FALSE)
  out <- rbind(pide, tide, de, te)
  out$lower <- out$estimate - z * out$se
  out$upper <- out$estimate + z * out$se
  if(!is.null(te)){                                   # t-based interval for the total effect
    it <- out$estimand == "TE"; out$lower[it] <- inf$te$lower; out$upper[it] <- inf$te$upper
  }
  out <- out[, c("estimand", "mediator", "outcome", "estimate", "se", "lower", "upper", "pval",
                 "p_alpha", "p_phi", "selected", "n_selected")]
  rownames(out) <- c(paste0(rep(mnames, q), "_ide_resp", rep(seq_len(q), each = p)),
                     paste0("TIDE_resp", seq_len(q)), paste0("DE_resp", seq_len(q)),
                     if(!is.null(te)) paste0("TE_resp", seq_len(q)))
  out
}

## Log-spaced path from lmax down to target (for warm starts at a fixed penalty).
.path_to <- function(lmax, target, len = 20){
  if(!is.finite(lmax) || lmax <= target) return(target)
  exp(seq(log(lmax), log(target), length.out = len))
}

## Choice of lambda_n for the adaptive MSGLasso: EBIC on one full-data path, or CV.
.hd_select <- function(setup, st, X, Yc, aw, med, selection, ebic_gamma, nlambda, lmr, foldid,
                       rule, tol, cv_tol, maxit, cores){
  if(selection == "ebic"){
    e <- .hd_ebic(setup, X, Yc, aw$W, aw$v, med, nlambda, lmr, ebic_gamma, tol, maxit)
    return(list(B = e$B, lambda = e$lambda,
                path_info = list(lambda_grid = e$lambda_grid, ebic = e$crit, df = e$df)))
  }
  t2 <- .msg_tune(setup, st, X, Yc, aw$W, aw$v, 1, nlambda, lmr, foldid, rule, cv_tol, maxit, cores)
  path2 <- t2$lambda_grid[seq_len(t2$ilambda), 1]
  B <- .msg_path(setup, X, Yc, aw$W, aw$v, path2, path2, tol = tol, maxit = maxit,
                 return_coef = FALSE)$B
  list(B = B, lambda = t2$lambda, path_info = t2[c("lambda_grid", "cvm", "cvsd")])
}

## Extended BIC (Chen and Chen, 2008) along a penalty path:
## EBIC = n sum_k log(RSS_k / n) + df log(n) + 2 gamma log choose(p q, df),
## with df the number of nonzero mediator coefficients and RSS_k from the
## least-squares fit of outcome k on its selected mediators and the
## unpenalized columns (the model's maximum-likelihood fit). lam and lamG are
## the entrywise and group penalty levels along the path. Supports with more
## than n/2 - (columns of A and Z) - 1 mediators for some outcome are not
## candidates: near saturation the refit residual sum of squares tends to zero
## and the EBIC is unbounded below, and Chen and Chen's theory covers models of
## bounded size.
.hd_ebic_path <- function(setup, X, Yc, W, v, med, lam, lamG, gamma, tol, maxit){
  n <- nrow(X); q <- ncol(Yc); p <- length(med)
  ucols <- setdiff(seq_len(ncol(X)), med)
  smax <- floor(n / 2) - length(ucols) - 1
  o <- .msg_path(setup, X, Yc, W, v, lam, lamG, tol = tol, maxit = maxit, return_coef = TRUE,
                 early_stop = TRUE)
  slice <- function(l){ B <- o$coef[, , l, drop = FALSE]; dim(B) <- dim(B)[1:2]; B }
  L <- o$nfit; crit <- df <- numeric(L)
  for(l in seq_len(L)){
    B <- slice(l)
    df[l] <- sum(B[med, ] != 0)
    if(max(colSums(B[med, , drop = FALSE] != 0)) > smax){ crit[l] <- Inf; next }
    rss <- vapply(seq_len(q), function(k){
      Tk <- c(med[B[med, k] != 0], ucols)
      if(length(Tk) >= n - 1) return(NA_real_)
      if(!length(Tk)) return(sum(Yc[, k]^2))
      sum(stats::lm.fit(X[, Tk, drop = FALSE], Yc[, k])$residuals^2)
    }, numeric(1))
    crit[l] <- if(anyNA(rss) || any(rss <= 0)) Inf else
      n * sum(log(rss / n)) + df[l] * log(n) + 2 * gamma * lchoose(p * q, df[l])
  }
  i <- which.min(crit)
  list(B = slice(i), i = i, lambda = lam[i], lambda_grid = lam[seq_len(L)], crit = crit, df = df)
}

## EBIC along the adaptive path (group and entrywise weights carry the adaptive factors).
.hd_ebic <- function(setup, X, Yc, W, v, med, nlambda, lmr, gamma, tol, maxit){
  lmax <- .msg_lambda_max(setup, X, Yc, W, v, 1)
  lam <- lmax * exp(seq(0, log(lmr), length.out = nlambda))
  .hd_ebic_path(setup, X, Yc, W, v, med, lam, lam, gamma, tol, maxit)
}

## Pilot penalties (lambda, gamma) by EBIC: one full-data path per value of the group ratio,
## and the (lambda, gamma) pair with the smallest EBIC. Returns the layout of .msg_tune()
## (crit in place of cvm), so the rest of the pipeline is unchanged.
.msg_tune_ebic <- function(setup, X, Yc, W, v, med, gamma, nlambda, lmr, ebic_gamma, tol, maxit){
  G <- length(gamma)
  lam_grid <- crit <- matrix(NA_real_, nlambda, G)
  for(g in seq_len(G)){
    lmax <- .msg_lambda_max(setup, X, Yc, W, v, gamma[g])
    lam <- lmax * exp(seq(0, log(lmr), length.out = nlambda))
    lam_grid[, g] <- lam
    e <- .hd_ebic_path(setup, X, Yc, W, v, med, lam, gamma[g] * lam, ebic_gamma, tol, maxit)
    crit[seq_along(e$crit), g] <- e$crit
  }
  crit[is.na(crit)] <- Inf
  best <- which(crit == min(crit), arr.ind = TRUE)[1, ]
  list(lambda = lam_grid[best[1], best[2]], gamma = gamma[best[2]], ilambda = best[1],
       igamma = best[2], lambda_grid = lam_grid, crit = crit)
}

## One refit at fixed tuning, for the bootstrap and the jackknife.
.hd_refit <- function(idx, M, Z, A, Y, fixed, ctrl){
  Mb <- M[idx, , drop = FALSE]; Zb <- Z[idx, , drop = FALSE]; Ab <- A[idx]; Yb <- Y[idx, , drop = FALSE]
  n <- length(idx); p <- ncol(M); q <- ncol(Y)
  pr <- .hd_prepare(Mb, Zb, Ab, Yb, sd = fixed$sd)
  X <- pr$X; Yc <- pr$Y; P <- ncol(X); med <- seq_len(p); st <- fixed$st
  fs <- .hd_first_stage(pr$Ms, Zb, Ab)
  setup <- .msg_setup(X, st)
  W1 <- .msg_default_W(P, q, fixed$ucols); v1 <- st$size_weight
  lam1 <- fixed$path1
  Bp <- .msg_path(setup, X, Yc, W1, v1, lam1, fixed$gamma1 * lam1, tol = ctrl$tol,
                  maxit = ctrl$maxit, return_coef = FALSE)$B
  Ep <- Yc - X %*% Bp
  correct <- function(E) as.matrix(fixed$Theta %*% crossprod(X, E)) / n
  Bd <- Bp
  Bd[fixed$rows_d, ] <- Bp[fixed$rows_d, , drop = FALSE] + correct(Ep)
  aw <- .hd_adaptive_weights(Bd, st, med, ctrl$nu)
  if(fixed$selection == "ebic"){
    Ba <- .hd_ebic(setup, X, Yc, aw$W, aw$v, med, fixed$nlambda, fixed$lmr, fixed$ebic_gamma,
                   ctrl$tol, ctrl$maxit)$B
  } else {
    lmax2 <- .msg_lambda_max(setup, X, Yc, aw$W, aw$v, 1)
    lam2 <- .path_to(lmax2, fixed$lam2)
    Ba <- .msg_path(setup, X, Yc, aw$W, aw$v, lam2, lam2, tol = ctrl$tol, maxit = ctrl$maxit,
                    return_coef = FALSE)$B
  }
  S <- Ba[med, , drop = FALSE] != 0
  if(isTRUE(fixed$refine))
    Bd <- .hd_refine(Bp, Bd, .hd_refine_set(S), X, Yc, med, fixed$rows_d, correct)
  pide <- fs$alpha * Bd[med, , drop = FALSE]
  tide <- colSums(pide * .hd_tide_set(S, fixed$tide_set))
  de <- Bd[P, ] / fixed$sd[P]
  te <- .hd_total_effect(Yb, Ab, Zb, fixed$level)$te
  c(as.numeric(pide), tide, de, te)
}

.hd_bootstrap <- function(M, Z, A, Y, fixed, ctrl, nB, bca, cores, seed, est){
  n <- nrow(M); level <- ctrl$level; al <- (1 - level) / 2
  draws <- .with_seed(seed + 2, replicate(nB, sample.int(n, n, replace = TRUE), simplify = FALSE))
  safe <- function(idx) tryCatch(.hd_refit(idx, M, Z, A, Y, fixed, ctrl),
                                 error = function(e) rep(NA_real_, length(est)))
  bt <- do.call(cbind, .par_lapply(draws, safe, cores))
  failed <- colSums(is.na(bt)) > 0
  if(any(failed)) warning(sum(failed), " of ", nB, " bootstrap replicates failed and were dropped.",
                          call. = FALSE)
  bt <- bt[, !failed, drop = FALSE]
  qs <- t(apply(bt, 1, stats::quantile, probs = c(al, 1 - al), names = FALSE))
  tab <- data.frame(boot_se = apply(bt, 1, stats::sd),
                    boot_pval = pmin(1, 2 * pmin(rowMeans(bt <= 0), rowMeans(bt >= 0))),
                    perc_lower = qs[, 1], perc_upper = qs[, 2],
                    basic_lower = 2 * est - qs[, 2], basic_upper = 2 * est - qs[, 1])
  if(bca){
    jk <- do.call(cbind, .par_lapply(seq_len(n), function(i) safe(seq_len(n)[-i]), cores))
    d <- rowMeans(jk, na.rm = TRUE) - jk
    a <- rowSums(d^3, na.rm = TRUE) / (6 * rowSums(d^2, na.rm = TRUE)^1.5)
    z0 <- stats::qnorm((rowSums(bt < est) + 0.5 * rowSums(bt == est)) / ncol(bt))
    adj <- function(zz) stats::pnorm(z0 + (z0 + zz) / (1 - a * (z0 + zz)))
    lo <- adj(stats::qnorm(al)); hi <- adj(stats::qnorm(1 - al))
    tab$bca_lower <- tab$bca_upper <- NA_real_
    for(r in seq_len(nrow(bt))){
      if(!is.finite(lo[r]) || !is.finite(hi[r])) next
      tab$bca_lower[r] <- stats::quantile(bt[r, ], lo[r], names = FALSE)
      tab$bca_upper[r] <- stats::quantile(bt[r, ], hi[r], names = FALSE)
    }
  }
  list(table = tab, failures = sum(failed), draws = bt)
}
