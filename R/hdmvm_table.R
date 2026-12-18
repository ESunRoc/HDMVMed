#' Summary table for a HDMVMed fit
#'
#' `hdmvm_table()` turns the `effects` of a [hdmvmed()] fit into a
#' searchable html table (via `DT`) or a data frame.
#'
#' @param fit An object returned by [hdmvmed()].
#' @param p.adj.method Method for adjusting \eqn{p}-values; see
#'   [stats::p.adjust()]. Defaults to `"none"`. Adjustment is done separately
#'   within each family of estimands (all PIDEs; all TIDEs; all DEs; all TEs).
#' @param selected_only Logical; show only the PIDEs of selected
#'   mediator-outcome pairs (TIDEs, DEs and TEs are always shown). Default
#'   `FALSE`.
#' @param digits Number of decimal places shown.
#' @param DT_table Logical; return a `DT` html widget (default) or the
#'   underlying data frame. Defaults to `TRUE`
#'
#' @returns A `datatables` widget or a data frame with columns `Outcome`,
#'   `Effect` (`"PIDE"`, `"TIDE"`, `"DE"` or `"TE"`), `Mediator`, `Estimate`,
#'   `SE`, `CI`, `pval`, `pval_adj`, `Selected`, and bootstrap columns when
#'   the fit was bootstrapped. For PIDEs, `pval` is the joint-significance
#'   (MaxP) \eqn{p}-value, available for every pair; `SE` and `CI` (Wald) are
#'   given for selected pairs only. For TIDEs and DEs, `pval` is the Wald
#'   \eqn{p}-value; for TEs, the \eqn{t}-test \eqn{p}-value of the
#'   reduced-form least-squares fit. The data frame (`DT_table = FALSE`) is
#'   the input to [hdmvm_plot_dag()] and [hdmvm_tex_dag()].
#'
#' @examples
#' \donttest{
#' data(hdmvmed_test_data)
#' fit <- hdmvmed(mediators = hdmvmed_test_data[, 7:106],
#'                confounders = hdmvmed_test_data[, 107:111],
#'                trt = hdmvmed_test_data[, 1],
#'                outcomes = hdmvmed_test_data[, 2:6], verbose = FALSE)
#' hdmvm_table(fit, selected_only = TRUE)
#' }
#' @export
hdmvm_table <- function(fit, p.adj.method = "none", selected_only = FALSE, digits = 4, DT_table = TRUE){
  if(!inherits(fit, "hdmvmed")) stop("`fit` must be an object returned by hdmvmed().")
  p.adj.method <- match.arg(p.adj.method, stats::p.adjust.methods)
  e <- fit$effects
  padj <- rep(NA_real_, nrow(e))
  for(fam in unique(e$estimand)){
    i <- e$estimand == fam
    padj[i] <- stats::p.adjust(e$pval[i], method = p.adj.method)
  }
  fmt_ci <- function(lo, hi) ifelse(is.na(lo), "",
                                    paste0("(", round(lo, digits), ", ", round(hi, digits), ")"))
  out <- data.frame(Outcome = e$outcome, Effect = e$estimand,
                    Mediator = ifelse(is.na(e$mediator), "-", e$mediator),
                    Estimate = round(e$estimate, digits), SE = round(e$se, digits),
                    CI = fmt_ci(e$lower, e$upper), pval = signif(e$pval, 4),
                    pval_adj = signif(padj, 4),
                    Selected = ifelse(e$estimand == "PIDE", ifelse(e$selected, "yes", "no"), "-"),
                    stringsAsFactors = FALSE, check.names = FALSE)
  if("boot_se" %in% names(e)){
    out$boot_SE <- round(e$boot_se, digits)
    out$boot_pval <- signif(e$boot_pval, 4)
    out$perc_CI <- fmt_ci(e$perc_lower, e$perc_upper)
    if("bca_lower" %in% names(e)) out$BCa_CI <- fmt_ci(e$bca_lower, e$bca_upper)
  }
  if(selected_only) out <- out[out$Effect != "PIDE" | out$Selected == "yes", , drop = FALSE]
  rownames(out) <- NULL
  if(!DT_table) return(out)
  ci_lab <- sprintf("%g%% CI", 100 * fit$internals$level)
  labs <- c("Outcome", "Effect", "Mediator", "Estimate", "SE", ci_lab, "p-value",
            paste0("adj. p (", p.adj.method, ")"), "Selected")
  if(ncol(out) > length(labs)){
    extra <- c(boot_SE = "boot SE", boot_pval = "boot p", perc_CI = "percentile CI", BCa_CI = "BCa CI")
    labs <- c(labs, extra[names(out)[(length(labs) + 1):ncol(out)]])
  }
  DT::datatable(out, rownames = FALSE, colnames = unname(labs))
}
