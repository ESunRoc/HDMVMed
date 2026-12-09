#' Generate a tikz-cd DAG of the significant mediation pathways
#'
#' `hdmvm_tex_dag()` writes `tikz-cd` code for the graph drawn by
#' [hdmvm_plot_dag()]: the exposure, the mediators with a significant PIDE,
#' the outcomes they affect and, optionally, significant direct effects.
#'
#' @inheritParams hdmvm_plot_dag
#' @param include_de Logical; add dashed exposure-to-outcome arrows for
#'   significant direct effects. Default `TRUE`.
#'
#' @returns A character string; print it with `cat()`.
#'
#' @examples
#' \donttest{
#' data(hdmvmed_test_data)
#' fit <- hdmvmed(mediators = hdmvmed_test_data[, 7:106],
#'                confounders = hdmvmed_test_data[, 107:111],
#'                trt = hdmvmed_test_data[, 1],
#'                outcomes = hdmvmed_test_data[, 2:6], verbose = FALSE)
#' cat(hdmvm_tex_dag(hdmvm_table(fit, DT_table = FALSE)))
#' }
#' @export
hdmvm_tex_dag <- function(tab, trt_name = "trt", alpha = 0.1, use_adj = TRUE, selected_only = TRUE, include_de = TRUE){
  .check_tab(tab)
  sig <- .sig_paths(tab, alpha, use_adj, selected_only)
  med_nodes <- sort(unique(sig$pide$Mediator))
  out_nodes <- sort(unique(c(sig$pide$Outcome, if(include_de) sig$de$Outcome)))
  nr <- max(1L, length(med_nodes), length(out_nodes))
  mid <- ceiling(nr / 2)
  cell <- function(lab) sprintf("|[alias=%s]| %s", lab, lab)
  code <- c("\\begin{tikzcd}[column sep=large]")
  for(i in seq_len(nr)){
    c1 <- if(i == mid) cell(trt_name) else ""
    c2 <- if(i <= length(med_nodes)) cell(med_nodes[i]) else ""
    c3 <- if(i <= length(out_nodes)) cell(out_nodes[i]) else ""
    code <- c(code, paste0("  ", c1, " & ", c2, " & ", c3, if(i < nr) " \\\\" else ""))
  }
  for(m in med_nodes) code <- c(code, sprintf("  \\arrow[from=%s, to=%s]", trt_name, m))
  pairs <- unique(sig$pide[, c("Mediator", "Outcome")])
  for(r in seq_len(nrow(pairs)))
    code <- c(code, sprintf("  \\arrow[from=%s, to=%s]", pairs$Mediator[r], pairs$Outcome[r]))
  if(include_de) for(o in unique(sig$de$Outcome))
    code <- c(code, sprintf("  \\arrow[from=%s, to=%s, dashed, bend left]", trt_name, o))
  paste(c(code, "\\end{tikzcd}"), collapse = "\n")
}
