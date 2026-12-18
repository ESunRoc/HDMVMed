#' Draw a DAG of the significant mediation pathways
#'
#' `hdmvm_plot_dag()` uses `igraph` to draw a directed graph of the exposure,
#' the mediators with a significant PIDE, the outcomes they affect, and the
#' significant direct effects, read from the output of [hdmvm_table()].
#'
#' @param tab A data frame; the output of [hdmvm_table()] with `DT_table = FALSE`.
#' @param trt_name Label for the exposure node. Default `"trt"`.
#' @param alpha Significance threshold for including a pathway. Default 0.1.
#' @param use_adj Logical; use the adjusted \eqn{p}-values (default `TRUE`).
#' @param selected_only Logical; draw a mediator-outcome edge only if the pair
#'   was also selected by the adaptive MSGLasso. Default `TRUE`.
#' @param include_estimates Logical; label edges with the estimates.
#' @param color_arrows Logical; colour edges by the sign of the estimate.
#' @param est_sign_colors Colours for positive and negative estimates.
#' @param vertex.size,vertex.label.cex Passed to [igraph::plot.igraph()].
#' @param edge_alpha Edge opacity in \eqn{[0,1]}.
#' @param ... Further arguments passed to [igraph::plot.igraph()].
#'
#' @details A mediator is drawn if it has at least one significant PIDE (the
#' joint-significance test), and an outcome if it has at least one such
#' mediator or a significant DE. Exposure-to-mediator edges are drawn in grey
#' and never labelled: the table reports PIDEs, not the separate path
#' coefficients, and one mediator's edge from the exposure is shared by
#' several outcomes. Direct effects are dashed.
#'
#' @returns Invisibly, the `igraph` graph (vertex attribute `type`; edge
#'   attributes `lty`, `color`, `label`), drawn as a side effect.
#'
#' @examples
#' \donttest{
#' data(hdmvmed_test_data)
#' fit <- hdmvmed(mediators = hdmvmed_test_data[, 7:106],
#'                confounders = hdmvmed_test_data[, 107:111],
#'                trt = hdmvmed_test_data[, 1],
#'                outcomes = hdmvmed_test_data[, 2:6], verbose = FALSE)
#' tab <- hdmvm_table(fit, DT_table = FALSE)
#' hdmvm_plot_dag(tab, include_estimates = TRUE, color_arrows = TRUE)
#' }
#' @export
hdmvm_plot_dag <- function(tab, trt_name = "trt", alpha = 0.1, use_adj = TRUE, selected_only = TRUE,
                           include_estimates = FALSE, color_arrows = FALSE,
                           est_sign_colors = c("blue", "red"), vertex.size = 10,
                           vertex.label.cex = 0.75, edge_alpha = 1, ...){
  if(!requireNamespace("igraph", quietly = TRUE)) stop("The `igraph` package is required.")
  .check_tab(tab)
  if(color_arrows && length(est_sign_colors) != 2) stop("`est_sign_colors` must have length 2.")
  if(!is.numeric(edge_alpha) || length(edge_alpha) != 1 || edge_alpha < 0 || edge_alpha > 1)
    stop("`edge_alpha` must be a single number in [0, 1].")
  sig <- .sig_paths(tab, alpha, use_adj, selected_only)
  med_nodes <- sort(unique(sig$pide$Mediator))
  out_nodes <- sort(unique(c(sig$pide$Outcome, sig$de$Outcome)))
  if(!length(med_nodes)) warning("No mediator has a significant PIDE at the chosen alpha.", call. = FALSE)

  fmt <- function(x) formatC(round(as.numeric(x), 3), format = "f", digits = 3)
  colr <- function(x) if(color_arrows) ifelse(as.numeric(x) >= 0, est_sign_colors[1], est_sign_colors[2]) else "gray20"
  vertices <- data.frame(name = c(trt_name, med_nodes, out_nodes),
                         type = c("trt", rep("mediator", length(med_nodes)), rep("outcome", length(out_nodes))),
                         stringsAsFactors = FALSE)
  edges <- data.frame(from = character(0), to = character(0), lty = character(0),
                      color = character(0), label = character(0), stringsAsFactors = FALSE)
  if(length(med_nodes))
    edges <- rbind(edges, data.frame(from = trt_name, to = med_nodes, lty = "solid", color = "gray40",
                                     label = "", stringsAsFactors = FALSE))
  if(nrow(sig$pide))
    edges <- rbind(edges, data.frame(from = sig$pide$Mediator, to = sig$pide$Outcome, lty = "solid",
                                     color = colr(sig$pide$Estimate),
                                     label = if(include_estimates) fmt(sig$pide$Estimate) else "",
                                     stringsAsFactors = FALSE))
  if(nrow(sig$de))
    edges <- rbind(edges, data.frame(from = trt_name, to = sig$de$Outcome, lty = "dashed",
                                     color = colr(sig$de$Estimate),
                                     label = if(include_estimates) fmt(sig$de$Estimate) else "",
                                     stringsAsFactors = FALSE))
  g <- igraph::graph_from_data_frame(edges, directed = TRUE, vertices = vertices)

  col_x <- c(trt = 0, mediator = 1, outcome = 2)
  center_y <- function(k) if(k <= 1) 0 else seq((k - 1) / 2, -(k - 1) / 2, length.out = k)
  y_lookup <- c(setNames(0, trt_name), setNames(center_y(length(med_nodes)), med_nodes),
                setNames(center_y(length(out_nodes)), out_nodes))
  layout_mat <- cbind(col_x[igraph::V(g)$type], y_lookup[igraph::V(g)$name])
  vshape <- c(trt = "square", mediator = "circle", outcome = "circle")
  vcolor <- c(trt = "gray70", mediator = "lightblue", outcome = "lightgreen")
  op <- graphics::par(no.readonly = TRUE); on.exit(graphics::par(op), add = TRUE)
  igraph::plot.igraph(g, layout = layout_mat, vertex.shape = vshape[igraph::V(g)$type],
                      vertex.color = vcolor[igraph::V(g)$type], vertex.label = igraph::V(g)$name,
                      vertex.label.color = "#000000", vertex.size = vertex.size,
                      vertex.label.cex = vertex.label.cex, edge.lty = igraph::E(g)$lty,
                      edge.color = grDevices::adjustcolor(igraph::E(g)$color, alpha.f = edge_alpha),
                      edge.label = igraph::E(g)$label, edge.label.cex = 0.75,
                      edge.arrow.size = 0.6, edge.curved = 0.15, ...)
  graphics::legend("topleft", bty = "n", cex = 0.7,
                   legend = c("mediated (M -> Y)", "direct effect (trt -> Y)"),
                   lty = c("solid", "dashed"), col = "gray30", seg.len = 2)
  invisible(g)
}

.check_tab <- function(tab){
  need <- c("Outcome", "Effect", "Mediator", "Estimate", "pval", "pval_adj", "Selected")
  if(!is.data.frame(tab) || !all(need %in% names(tab)))
    stop("`tab` must be the output of hdmvm_table(fit, DT_table = FALSE).")
}

.sig_paths <- function(tab, alpha, use_adj, selected_only){
  pc <- if(use_adj) "pval_adj" else "pval"
  sig <- !is.na(tab[[pc]]) & tab[[pc]] <= alpha
  pide <- tab[sig & tab$Effect == "PIDE" & (!selected_only | tab$Selected == "yes"), , drop = FALSE]
  de <- tab[sig & tab$Effect == "DE", , drop = FALSE]
  list(pide = pide, de = de)
}
