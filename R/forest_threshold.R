#' Forest plot with a decision threshold
#'
#' Forest plot of false positives (by default), as a rate or as a number of patients in
#' 1000 tested, with a threshold chosen by the
#' user and the unfavourable zone shaded, to support the judgement of inconsistency and
#' imprecision in GRADE. Other measures, or two measures side by side, are possible.
#'
#' @param object An object returned by [meta_diag()] or [meta_diag_brms()].
#' @param threshold One threshold for each measure: a rate between 0 and 1 or, when
#'   `prevalence` is given, a number of patients in `n` tested. Use `NA` for a measure
#'   without threshold.
#' @param prevalence Prevalence of the condition, between 0 and 1. If given, the plot is
#'   in numbers of patients (for example, false positives per 1000), the scale used in
#'   GRADE summary of findings tables.
#' @param n Number of people tested, used with `prevalence`.
#' @param measures One or two of `"fpr"` (false positive rate, 1 - specificity),
#'   `"fnr"` (false negative rate, 1 - sensitivity), `"sens"` and `"spec"`. If omitted,
#'   `"fpr"` for one threshold and `c("sens", "fpr")` for two.
#' @param band Style of the unfavourable zone: `"grey"`, `"hatch"` (diagonal lines) or
#'   `"none"`. The zone goes from the threshold to 1 for the error rates, and from 0 to
#'   the threshold for sensitivity and specificity.
#' @param study Study names. By default, the column `Study` of the data, if any.
#' @param level Confidence level of the study intervals.
#' @param digits,study.cex,save_plot,res See [forest_DTA()].
#'
#' @details
#' With `prevalence`, the rate of each study is applied to the same hypothetical cohort:
#' false positives = `n` x (1 - prevalence) x false positive rate, and false negatives =
#' `n` x prevalence x false negative rate. They are not the numbers observed in the
#' studies, which depend on their sizes. The axis goes up to the number of people without
#' (or with) the condition. The prevalence changes the numbers, but not the position of
#' the studies relative to an equivalent threshold.
#'
#' For the error rates, values at or below the threshold are favourable; for
#' sensitivity and specificity, values at or above it. The plot shows:
#' \itemize{
#'   \item \strong{Inconsistency:} on which side of the threshold each study is
#'     (blue: favourable, orange: unfavourable), and the 95% prediction interval.
#'   \item \strong{Imprecision:} whether the 95% interval of the summary estimate
#'     enters the shaded zone.
#' }
#' The function does not rate the certainty of the evidence: that is a judgement of
#' the review team. Thresholds must be chosen before seeing the results, from the
#' consequences of false negatives and false positives for patients. The GRADE
#' guidance for test accuracy uses such limits for imprecision; counting the
#' studies on each side is an additional aid to judge inconsistency.
#'
#' @return A data frame with one row per measure: the threshold, the number of studies
#'   on each side, the summary estimate with its interval and position, and the
#'   prediction interval with its position.
#'
#' @references
#' Schuenemann HJ, Mustafa RA, Brozek J, et al. (2020). GRADE guidelines: 21 part 2.
#' Test accuracy: inconsistency, imprecision, publication bias, and other domains for
#' rating the certainty of evidence and presenting it in evidence profiles and summary
#' of findings tables. \emph{Journal of Clinical Epidemiology}, 122, 142-152.
#' \doi{10.1016/j.jclinepi.2019.12.021}
#'
#' @examples
#' m <- meta_diag(gca_halo, "TP", "FP", "FN", "TN")
#' # At most 60 false positives in 1000 people tested, with a prevalence of 40%
#' forest_threshold(m, threshold = 60, prevalence = 0.40)
#'
#' # As a rate
#' forest_threshold(m, threshold = 0.10)
#' forest_threshold(m, threshold = 0.10, band = "hatch")
#'
#' # Sensitivity and false positive rate side by side
#' forest_threshold(m, threshold = c(0.70, 0.10))
#' forest_threshold(m, threshold = c(NA, 0.10))      # threshold only for the second
#' @export
forest_threshold <- function(object, threshold, measures = NULL,
                             prevalence = NULL, n = 1000,
                             band = c("grey", "hatch", "none"), study = NULL, level = 0.95, digits = 2, study.cex = 1,
                             save_plot = NULL, res = 90) {
  band <- match.arg(band)
  if (is.null(measures))
    measures <- if (length(threshold) == 1) "fpr" else c("sens", "fpr")
  if (is.null(object$prob_sesp) || is.null(object$data$tp))
    stop("'object' must come from meta_diag() or meta_diag_brms().", call. = FALSE)
  titles <- c(sens = "Sensitivity", spec = "Specificity",
              fpr = "False positive rate", fnr = "False negative rate")
  if (!length(measures) %in% 1:2 || anyDuplicated(measures) || !all(measures %in% names(titles)))
    stop("'measures' must be one or two of: ", paste(names(titles), collapse = ", "), call. = FALSE)
  # Numbers of patients: people without the condition for fpr and spec, with it otherwise
  K <- NULL
  if (!is.null(prevalence)) {
    if (!is.numeric(prevalence) || length(prevalence) != 1 || is.na(prevalence) ||
        prevalence <= 0 || prevalence >= 1)
      stop("'prevalence' must be one value between 0 and 1.", call. = FALSE)
    K <- n * ifelse(measures %in% c("fpr", "spec"), 1 - prevalence, prevalence)
    N <- format(n, scientific = FALSE)
    count_titles <- c(sens = paste("True positives per", N), spec = paste("True negatives per", N),
                      fpr = paste("False positives per", N), fnr = paste("False negatives per", N))
    if (is.numeric(threshold) && length(threshold) == length(measures)) {
      if (any(threshold <= 0 | threshold >= K, na.rm = TRUE))
        stop("With 'prevalence', 'threshold' must be a number of patients between 0 and ",
             paste(format(K), collapse = " and "), ".", call. = FALSE)
      threshold <- threshold / K
    }
    digits <- 0
  }
  if (all(is.na(threshold)) || !is.numeric(threshold) ||
      length(threshold) != length(measures) ||
      any(threshold <= 0 | threshold >= 1, na.rm = TRUE))
    stop("'threshold' must have one value between 0 and 1 for each measure.", call. = FALSE)
  J <- seq_along(measures)
  if (!is.null(K)) titles <- count_titles

  cnt <- object$data[c("tp", "fp", "fn", "tn")]
  k <- nrow(cnt)
  if (is.null(study))
    study <- if (!is.null(object$data$Study)) object$data$Study else paste("Study", seq_len(k))
  study <- as.character(study)
  if (length(study) != k) stop("'study' must have one name per study.", call. = FALSE)

  # 95% prediction intervals for a new study, one measure at a time
  pred <- if (inherits(object, "meta_diag_brms")) {
    as.matrix(object$prediction[, c("lci", "uci")])
  } else if (k > 2) {
    b <- .fix(object$model)
    v <- .re_var(object$model)
    s <- sqrt(diag(as.matrix(vcov(object$model))) + c(v$a, v$b))
    q <- stats::qt(0.975, k - 2)
    plogis(cbind(b - q * s, b + q * s))
  }

  base <- list(sens = list(ci = .exact_ci(cnt$tp, cnt$tp + cnt$fn, level), row = 1),
               spec = list(ci = .exact_ci(cnt$tn, cnt$tn + cnt$fp, level), row = 2))
  get_measure <- function(m) {
    error <- m %in% c("fpr", "fnr")
    o <- base[[c(sens = "sens", fnr = "sens", spec = "spec", fpr = "spec")[[m]]]]
    flip <- function(x) if (error) 1 - x[, c(1, 3, 2), drop = FALSE] else x
    pr <- if (!is.null(pred)) unname(pred[o$row, ])
    list(studies = flip(o$ci),
         summary = unname(flip(as.matrix(object$prob_sesp[o$row, ]))),
         pred = if (error && !is.null(pr)) rev(1 - pr) else pr, error = error)
  }
  M <- lapply(measures, get_measure)

  side <- function(lo, hi, t, error) {
    if (is.na(t)) return(NA_character_)
    if (error) { if (hi <= t) "favourable" else if (lo > t) "unfavourable" else "crosses" }
    else       { if (lo >= t) "favourable" else if (hi < t) "unfavourable" else "crosses" }
  }
  good <- Map(function(m, t) if (m$error) m$studies[, 1] <= t else m$studies[, 1] >= t,
              M, threshold)
  tab <- do.call(rbind, Map(function(m, t, g, name) data.frame(
    measure = name, threshold = t,
    favourable = if (is.na(t)) NA else sum(g, na.rm = TRUE),
    unfavourable = if (is.na(t)) NA else sum(!g, na.rm = TRUE),
    estimate = m$summary[1], lci = m$summary[2], uci = m$summary[3],
    summary_position = side(m$summary[2], m$summary[3], t, m$error),
    pred_lci = if (is.null(m$pred)) NA else m$pred[1],
    pred_uci = if (is.null(m$pred)) NA else m$pred[2],
    pred_position = if (is.null(m$pred)) NA else side(m$pred[1], m$pred[2], t, m$error)),
    M, threshold, good, titles[measures]))
  rownames(tab) <- NULL
  shown <- threshold
  if (!is.null(K)) {
    shown <- round(threshold * K, 6)
    for (v in c("threshold", "estimate", "lci", "uci", "pred_lci", "pred_uci"))
      tab[[v]] <- round(tab[[v]] * K, 1)
  }

  foot <- lapply(J, function(j) if (is.na(threshold[j])) c("", "") else c(
    sprintf("%s %s: %d studies", if (M[[j]]$error) "At or below" else "At or above",
            format(shown[j]), tab$favourable[j]),
    sprintf("%s %s: %d studies", if (M[[j]]$error) "Above" else "Below",
            format(shown[j]), tab$unfavourable[j])))
  .forest_revman(
    study, cnt, M[[1]]$studies, M[[length(M)]]$studies,
    cbind(M[[1]]$summary, M[[length(M)]]$summary), "Summary", digits, study.cex, save_plot, res,
    titles = unname(titles[measures]), thr = threshold,
    cols = lapply(good, function(g) ifelse(is.na(g) | g, "#0000B3", "#E07000")),
    pred = if (!is.null(pred)) lapply(M, `[[`, "pred")[c(1, length(M))], foot = foot,
    band = if (band != "none") lapply(J, function(j)
      if (!is.na(threshold[j])) if (M[[j]]$error) c(threshold[j], 1) else c(0, threshold[j])),
    band_style = band, scale = K)
  tab
}
