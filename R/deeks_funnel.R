#' Deeks' funnel plot asymmetry test
#'
#' Regresses the log diagnostic odds ratio on the inverse square root of the
#' effective sample size, and draws the funnel plot. Needs the package \pkg{meta}.
#'
#' @param data A data frame with one row per study (at least 7).
#' @param TP,FP,FN,TN Names of the columns with the counts, with or without quotes.
#'
#' @return Invisibly, a list with the `metabin` (`meta`) and `metabias` (`deeks`)
#'   objects.
#' @references
#' Deeks JJ, Macaskill P, Irwig L (2005). The performance of tests of publication
#' bias and other sample size effects in systematic reviews of diagnostic test
#' accuracy was assessed. \emph{Journal of Clinical Epidemiology}.
#' \doi{10.1016/j.jclinepi.2005.01.016}
#'
#' @examplesIf requireNamespace("meta", quietly = TRUE)
#' deeks_funnel(gca_halo, TP, FP, FN, TN)
#' @export
deeks_funnel <- function(data, TP, FP, FN, TN) {
  .need("meta")         # no automatic installation
  TP <- rlang::as_name(rlang::enquo(TP))
  FP <- rlang::as_name(rlang::enquo(FP))
  FN <- rlang::as_name(rlang::enquo(FN))
  TN <- rlang::as_name(rlang::enquo(TN))
  cnt <- .get_counts(data, TP, FP, FN, TN)
  if (nrow(cnt) < 7) stop("Deeks' test needs at least 7 studies here (k.min = 7).")
  if (nrow(cnt) < 10)
    warning("Fewer than 10 studies: the test has low power.", call. = FALSE)

  # 1. Meta-analysis of the DOR
  # groups are diseased (TP + FN) and non-diseased (FP + TN). The DOR is the
  # same as before, but the effective sample size now follows Deeks et al. (2005).
  m <- meta::metabin(
    event.e = cnt$tp, n.e = cnt$tp + cnt$fn,
    event.c = cnt$fp, n.c = cnt$fp + cnt$tn,
    sm = "DOR", method = "Inverse"
  )

  # 2. Deeks' asymmetry test
  mb <- meta::metabias(m, method.bias = "Deeks", k.min = 7)
  print(mb)

  # 3. Funnel plot (DOR scale)
  meta::funnel(m, yaxis = "ess", backtransf = TRUE, common = FALSE, random = FALSE)

  # 4. Regression line
  y_vals <- seq(par("usr")[3], par("usr")[4], length.out = 100)
  lines(exp(mb$intercept + mb$estimate["bias"] * y_vals), y_vals, col = "blue", lwd = 1)

  # 5. Title with the p-value
  p <- mb$p.value
  title(main = paste0("Deeks' Funnel Plot Asymmetry (p ",
                      if (p < 0.001) "< 0.001" else paste("=", sprintf("%.3f", p)), ")"))
  invisible(list(meta = m, deeks = mb))
}
