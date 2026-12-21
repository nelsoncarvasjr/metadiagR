#' HSROC plot
#'
#' Draws the studies, the summary point, the HSROC curve and the 95% confidence
#' and prediction regions. The curve is limited to the observed specificities.
#'
#' @param meta_obj An object returned by [meta_diag()].
#' @param conf,predict Draw the 95% confidence and prediction regions?
#' @param plot_curve Draw the HSROC curve?
#' @param fill_95_region Fill the 95% prediction region?
#' @param fill_col Fill colour.
#'
#' @return `NULL`, invisibly. Called for the plot.
#' @references
#' Harbord RM, Deeks JJ, Egger M, Whiting P, Sterne JAC (2007). A unification of
#' models for meta-analysis of diagnostic accuracy studies.
#' \emph{Biostatistics}. \doi{10.1093/biostatistics/kxl004}
#'
#' Rutter CM, Gatsonis CA (2001). A hierarchical regression approach to
#' meta-analysis of diagnostic test accuracy evaluations.
#' \emph{Statistics in Medicine}. \doi{10.1002/sim.942}
#'
#' @examples
#' m <- meta_diag(gca_halo, "TP", "FP", "FN", "TN")
#' plot_hsroc(m)
#' plot_hsroc(m, fill_95_region = TRUE)
#' @export
plot_hsroc <- function(meta_obj, conf = TRUE, predict = TRUE, plot_curve = TRUE,
                       fill_95_region = FALSE, fill_col = "grey80") {
  data  <- meta_obj$data
  model <- meta_obj$model
  sens <- data$tp / (data$tp + data$fn)
  spec <- data$tn / (data$tn + data$fp)
  b <- unname(lme4::fixef(model))

  par(pty = "s", mar = c(5, 5, 2, 2))
  plot(spec, sens, type = "n", xlim = c(1, 0), ylim = c(0, 1),
       xlab = "", ylab = "", xaxs = "i", yaxs = "i", cex.axis = 1)

  # The filled region is drawn first, so it never hides points or lines
  reg <- if (conf || predict || fill_95_region) .regions(model, nrow(data))
  if (fill_95_region && !is.null(reg))
    polygon(reg$pred$spec, reg$pred$sens, col = fill_col, border = NA)
  points(spec, sens, pch = 1)
  mtext("Specificity", side = 1, line = 3, cex = 1.2)
  mtext("Sensitivity", side = 2, line = 3, cex = 1.2)

  # Summary point
  points(plogis(b[2]), plogis(b[1]), pch = 15, col = "blue", cex = 1.5)

  # HSROC curve, limited to the observed range of specificity
  if (plot_curve) {
    f <- .hsroc_fun(model)
    if (is.null(f)) {
      # the curve no longer disappears silently
      warning("HSROC curve not drawn: a between-study variance is zero.", call. = FALSE)
    } else {
      s <- spec[is.finite(spec) & spec > 0 & spec < 1]
      lim <- if (length(unique(s)) >= 2) qlogis(range(s)) else c(-6, 6)
      x <- seq(lim[1], lim[2], length.out = 200)
      lines(plogis(x), f(x), col = "black", lwd = 1.2)
    }
  }

  if (!is.null(reg)) {
    if (conf)    lines(reg$conf$spec, reg$conf$sens, col = "blue", lty = 2, lwd = 1.2)
    if (predict) lines(reg$pred$spec, reg$pred$sens, col = "blue", lty = 3, lwd = 1.5)
  }
  invisible(NULL)
}
