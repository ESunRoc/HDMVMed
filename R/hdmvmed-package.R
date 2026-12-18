#' HDMVMed: high-dimensional multivariate causal mediation analysis
#'
#' The main function is [hdmvmed()]. [hdmvm_sens()] performs the sensitivity
#' analysis, and [hdmvm_table()], [hdmvm_plot_dag()] and [hdmvm_tex_dag()]
#' summarize a fit. [msglasso()] and [cv_msglasso()] are optimized version of the multivariate
#' sparse group lasso solver proposed by Li et al. (2015; 10.1111/biom.12292).
#'
#' @keywords internal
#' @useDynLib HDMVMed, .registration = TRUE
#' @importFrom Rcpp sourceCpp
#' @importFrom stats coef lm median p.adjust pnorm pt qnorm quantile residuals sd setNames var
#' @importFrom graphics abline legend points text
#' @importFrom utils capture.output
#'
"_PACKAGE"
