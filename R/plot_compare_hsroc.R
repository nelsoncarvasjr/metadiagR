#' HSROC plot for two or more tests
#'
#' Each test comes from its own [meta_diag()] model, so the plot is descriptive.
#' Use [compare_ma_DTA()] for the formal comparison.
#'
#' @param meta_list A list of objects returned by [meta_diag()] or
#'   [meta_diag_brms()].
#' @param test_names Names of the tests. By default, the names of `meta_list`.
#' @param colors One colour per test.
#' @param show_curve,show_summary,show_conf,show_predict Draw the HSROC curve, the
#'   summary point, and the 95% confidence and prediction regions?
#'
#' @return `NULL`, invisibly. Called for the plot.
#' @examples
#' models <- lapply(split(endometriosis, endometriosis$Test), meta_diag,
#'                  TP = "TP", FP = "FP", FN = "FN", TN = "TN")
#' plot_compare_hsroc(models)
#' @export
plot_compare_hsroc <- function(meta_list, test_names = NULL, colors = NULL,
                               show_curve = TRUE, show_summary = TRUE,
                               show_conf = TRUE, show_predict = TRUE) {
  k <- length(meta_list)
  if (is.null(test_names))
    test_names <- if (!is.null(names(meta_list))) names(meta_list) else paste("Model", seq_len(k))
  # enough colours for more than four tests
  if (is.null(colors)) {
    colors <- c("#1B9E77", "#D95F02", "#7570B3", "#E7298A")
    if (k > 4) colors <- hcl.colors(k, "Dark 3")
  }
  if (length(colors) < k || length(test_names) != k)
    stop("Give one name and one colour for each model.")

  par(pty = "s", mar = c(5, 5, 2, 2))
  plot(NULL, xlim = c(1, 0), ylim = c(0, 1), xlab = "", ylab = "", xaxs = "i", yaxs = "i")
  grid(lwd = 1, lty = 3)
  mtext("Specificity", side = 1, line = 3, cex = 1.2)
  mtext("Sensitivity", side = 2, line = 3, cex = 1.2)

  for (i in seq_len(k)) {
    mod <- meta_list[[i]]$model
    b <- .fix(mod)
    if (show_curve) {
      f <- .hsroc_fun(mod)
      if (is.null(f)) {
        warning("HSROC curve of '", test_names[i],
                "' not drawn: a between-study variance is zero.", call. = FALSE)
      } else {
        x <- seq(-6, 6, length.out = 400)
        lines(plogis(x), f(x), col = colors[i], lwd = 1.5)
      }
    }
    if (show_summary) points(plogis(b[2]), plogis(b[1]), pch = 15, col = colors[i], cex = 1.5)
    if (show_conf || show_predict) {
      reg <- .regions(mod, nrow(meta_list[[i]]$data))
      if (!is.null(reg)) {
        if (show_conf)    lines(reg$conf$spec, reg$conf$sens, col = colors[i], lty = 2, lwd = 1.2)
        if (show_predict) lines(reg$pred$spec, reg$pred$sens, col = colors[i], lty = 3, lwd = 1.5)
      }
    }
  }

  # the legend shows only what was drawn
  leg_lty <- if (show_curve) 1 else if (show_conf) 2 else if (show_predict) 3 else 0
  .legend_fit("bottomright", legend = test_names, col = colors[seq_len(k)],
         lty = leg_lty, lwd = 1.5, pch = if (show_summary) 15 else NA,
         bty = "n", cex = 0.85, inset = c(0.02, 0.02))
  invisible(NULL)
}


# -------------------------------------------------------------------------
# DEEKS' FUNNEL PLOT ASYMMETRY TEST
# -------------------------------------------------------------------------
