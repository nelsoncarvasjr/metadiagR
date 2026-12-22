#' HSROC plot
#'
#' Draws the studies, the summary point, the HSROC curve and the 95% confidence
#' and prediction regions. The curve is limited to the observed specificities.
#'
#' @param meta_obj An object returned by [meta_diag()] or [meta_diag_brms()]. For the
#'   latter, the regions are ellipses on the logit scale that contain 95% of the
#'   posterior draws of the average accuracy (credible region) and of the accuracy of a
#'   new study (prediction region).
#' @param conf,predict Draw the 95% confidence and prediction regions?
#' @param plot_curve Draw the HSROC curve?
#' @param fill_95_region Fill the 95% prediction region? By default, only for
#'   [meta_diag_brms()] objects.
#' @param fill_col Fill colour.
#' @param draws Only for [meta_diag_brms()] objects: number of posterior draws shown in
#'   the plot. By default 1000 for these objects; use 0 to show none.
#' @param draws_type `"points"` for the simulated pairs of sensitivity and specificity,
#'   `"curves"` for the simulated HSROC curves, or `"both"`.
#' @param draws_from Which points to show: `"both"`, `"summary"` for draws of the average
#'   accuracy (about 95% of them are inside the credible region), or `"new"` for draws of
#'   the accuracy of a new study (about 95% are inside the prediction region).
#' @param draws_alpha Opacity of the draws, between 0 (invisible) and 1.
#' @param draws_col,new_col Colours of the draws of the average accuracy and of a new study.
#' @param curve_ci Only for [meta_diag_brms()] objects: draw the 95% credible band of the
#'   HSROC curve?
#'
#' @param legend Show a legend? By default, only for [meta_diag_brms()] objects.
#'
#' @details
#' For [meta_diag_brms()] objects the HSROC curve is Bayesian: one curve is computed for
#' each posterior draw, and the plot shows the median (and, with `curve_ci = TRUE`, the
#' 2.5% and 97.5% quantiles) of sensitivity at each specificity.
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
#'
#' \dontrun{
#' b <- meta_diag_brms(gca_halo, "TP", "FP", "FN", "TN", seed = 2026)
#' plot_hsroc(b)
#' plot_hsroc(b, draws_alpha = 0.1, curve_ci = TRUE)
#' plot_hsroc(b, draws = 200, draws_type = "curves", conf = FALSE, predict = FALSE)
#' }
#' @export
plot_hsroc <- function(meta_obj, conf = TRUE, predict = TRUE, plot_curve = TRUE,
                       fill_95_region = NULL, fill_col = "grey80",
                       draws = NULL, draws_type = c("points", "curves", "both"),
                       draws_from = c("both", "summary", "new"), draws_alpha = 0.2,
                       draws_col = "#D9822B", new_col = "#4C78A8", curve_ci = FALSE,
                       legend = NULL) {
  draws_type <- match.arg(draws_type)
  draws_from <- match.arg(draws_from)
  data  <- meta_obj$data
  model <- meta_obj$model
  sens <- data$tp / (data$tp + data$fn)
  spec <- data$tn / (data$tn + data$fp)
  b <- .fix(model)
  if (is.null(fill_95_region)) fill_95_region <- .is_brms(model)
  if (is.null(draws)) draws <- if (.is_brms(model)) 1000 else 0

  par(pty = "s", mar = c(5, 5, 2, 2))
  plot(spec, sens, type = "n", xlim = c(1, 0), ylim = c(0, 1),
       xlab = "", ylab = "", xaxs = "i", yaxs = "i", cex.axis = 1)

  # The filled region is drawn first, so it never hides points or lines
  reg <- if (conf || predict || fill_95_region) .regions(model, nrow(data))
  if (fill_95_region && !is.null(reg))
    polygon(reg$pred$spec, reg$pred$sens, col = fill_col, border = NA)
  if (draws > 0) {
    if (.is_brms(model)) {
      p <- .brms_draws(model)
      # evenly spaced draws: representative of all chains, and always the same
      i <- unique(round(seq(1, nrow(p), length.out = min(draws, nrow(p)))))
      cl <- grDevices::adjustcolor(draws_col, draws_alpha)
      if (draws_type != "points") {
        s <- spec[is.finite(spec) & spec > 0 & spec < 1]
        x <- seq(qlogis(min(s)), qlogis(max(s)), length.out = 100)
        for (r in i)
          lines(plogis(x), plogis(p$sens[r] + p$sd_sens[r] / p$sd_spec[r] * (p$spec[r] - x)),
                col = cl, lwd = 0.7)
      }
      if (draws_type != "curves") {
        if (draws_from != "summary")
          points(meta_obj$draws_new$spec[i], meta_obj$draws_new$sens[i], pch = 16,
                 cex = 0.5, col = grDevices::adjustcolor(new_col, draws_alpha))
        if (draws_from != "new")
          points(meta_obj$draws$spec[i], meta_obj$draws$sens[i], pch = 16, cex = 0.5,
                 col = cl)
      }
    } else {
      warning("'draws' needs an object from meta_diag_brms().", call. = FALSE)
    }
  }
  points(spec, sens, pch = 1)
  mtext("Specificity", side = 1, line = 3, cex = 1.2)
  mtext("Sensitivity", side = 2, line = 3, cex = 1.2)

  # Summary point
  points(plogis(b[2]), plogis(b[1]), pch = 15, col = "blue", cex = 1.5)

  # HSROC curve, limited to the observed range of specificity
  if (plot_curve) {
    f <- .hsroc_fun(model)
    if (is.null(f)) {
      warning("HSROC curve not drawn: a between-study variance is zero.", call. = FALSE)
    } else {
      s <- spec[is.finite(spec) & spec > 0 & spec < 1]
      lim <- if (length(unique(s)) >= 2) qlogis(range(s)) else c(-6, 6)
      x <- seq(lim[1], lim[2], length.out = 200)
      if (.is_brms(model)) {
        # sensitivity at each specificity, for every posterior draw
        p <- .brms_draws(model)
        q <- vapply(x, function(v) stats::quantile(
          p$sens + p$sd_sens / p$sd_spec * (p$spec - v), c(0.5, 0.025, 0.975)), numeric(3))
        q <- plogis(q)
        if (curve_ci) {
          lines(plogis(x), q[2, ], lty = 5, col = "grey35")
          lines(plogis(x), q[3, ], lty = 5, col = "grey35")
        }
        lines(plogis(x), q[1, ], col = "black", lwd = 1.5)
      } else {
        lines(plogis(x), f(x), col = "black", lwd = 1.2)
      }
    }
  }

  if (!is.null(reg)) {
    if (conf)    lines(reg$conf$spec, reg$conf$sens, col = "blue", lty = 2, lwd = 1.2)
    if (predict) lines(reg$pred$spec, reg$pred$sens, col = "blue", lty = 3, lwd = 1.5)
  }
  if (is.null(legend)) legend <- .is_brms(model)
  if (legend) {
    bayes <- .is_brms(model)
    pts <- bayes && draws > 0 && draws_type != "curves"
    use <- c(TRUE, pts && draws_from != "new", pts && draws_from != "summary", TRUE, plot_curve,
             bayes && plot_curve && curve_ci, conf, predict || fill_95_region)
    lab <- c("Studies", "Draws: average accuracy", "Draws: a new study", "Summary estimate", "HSROC curve",
             "95% credible band", if (bayes) "95% credible region" else "95% confidence region",
             "95% prediction region")
    .legend_fit("bottomright", legend = lab[use], cex = 0.8, inset = 0.01, bty = "n",
                     pch = c(1, 16, 16, 15, NA, NA, NA, NA)[use],
                     lty = c(NA, NA, NA, NA, 1, 5, 2, 3)[use],
                     lwd = c(NA, NA, NA, NA, 1.5, 1, 1.2, 1.5)[use],
                     col = c("black", draws_col, new_col, "blue", "black", "grey35", "blue", "blue")[use])
  }
  invisible(NULL)
}
