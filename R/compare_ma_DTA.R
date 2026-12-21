#' Comparison of two or more diagnostic tests
#'
#' Fits a bivariate model with test-specific sensitivity and specificity, and
#' estimates absolute and relative differences for every pair of tests.
#'
#' @param data A data frame with one row per 2x2 table.
#' @param TP,FP,FN,TN Names of the columns with true positives, false
#'   positives, false negatives and true negatives, as character strings.
#' @param Test Name of the column that identifies the test.
#' @param study Name of the column that identifies the study. Rows of tests
#'   evaluated in the same study must have the same value. If `NULL`, every row
#'   is treated as an independent study.
#'
#' @details
#' When at least one study evaluated more than one test, the model has random
#' effects for the study and for the 2x2 table within study. The first level
#' accounts for the correlation between tests; the second lets the difference
#' between tests vary across studies. With few studies the Wald p-values may
#' still be somewhat too small, so read borderline results with caution.
#'
#' The absence of a significant difference is not evidence of equivalence.
#'
#' @return A list with:
#' \describe{
#'   \item{summary_combined, model_combined}{the comparative model}
#'   \item{summary_by_test}{one separate bivariate model per test}
#'   \item{lrtest_global_combined}{likelihood ratio test of any difference
#'     between tests in sensitivity or specificity}
#'   \item{ci_tests}{sensitivity and specificity of each test, in percent}
#'   \item{diff_tests}{absolute and relative differences for each pair}
#'   \item{paired}{whether paired studies were found}
#' }
#'
#' @examples
#' \donttest{
#' res <- compare_ma_DTA(endometriosis, "TP", "FP", "FN", "TN",
#'                       Test = "Test", study = "Study")
#' res$ci_tests
#' res$diff_tests
#' }
#' @export
compare_ma_DTA <- function(data, TP, FP, FN, TN, Test, study = NULL) {

  cnt <- .get_counts(data, TP, FP, FN, TN)
  if (!Test %in% names(data)) stop("Column not found in 'data': ", Test)
  test <- droplevels(factor(data[[Test]]))
  if (anyNA(test)) stop("'Test' has missing values.")
  test_levels <- levels(test)
  if (length(test_levels) < 2) stop("'Test' must have at least two different tests.")

  # true study identifier, so that paired studies are recognised
  row_id <- seq_len(nrow(cnt))
  if (is.null(study)) {
    message("'study' not informed: every row is treated as an independent study. ",
            "If some studies evaluated more than one test, inform 'study'.")
    study_id <- factor(row_id)
  } else {
    if (!study %in% names(data)) stop("Column not found in 'data': ", study)
    if (anyNA(data[[study]])) stop("'study' has missing values.")
    study_id <- factor(data[[study]])
    if (anyDuplicated(data.frame(study_id, test)))
      warning("Some studies have more than one 2x2 table for the same test.", call. = FALSE)
  }
  paired <- any(tapply(as.integer(test), study_id, function(v) length(unique(v))) > 1)

  half <- function(s) data.frame(
    StudyID = study_id, TableID = factor(row_id), Test = test, sens = s, spec = 1 - s,
    n    = if (s == 1) cnt$tp + cnt$fn else cnt$fp + cnt$tn,
    true = if (s == 1) cnt$tp else cnt$tn
  )
  L <- rbind(half(1), half(0))

  # One bivariate model per test
  summary_by_test <- list()
  for (t in test_levels)
    summary_by_test[[t]] <- summary(lme4::glmer(
      cbind(true, n - true) ~ 0 + sens + spec + (0 + sens + spec | TableID),
      data = L[L$Test == t, ], family = binomial, nAGQ = 1))

  # Indicator columns; names are quoted, so "CT scan" or "MRI-3T" work
  se_n <- paste0("se_", test_levels)
  sp_n <- paste0("sp_", test_levels)
  for (i in seq_along(test_levels)) {
    L[[se_n[i]]] <- L$sens * (L$Test == test_levels[i])
    L[[sp_n[i]]] <- L$spec * (L$Test == test_levels[i])
  }
  q <- function(v) ifelse(make.names(v) == v, v, paste0("`", v, "`"))

  # random effects. With paired studies there are two levels: the study
  # (correlation between tests) and the 2x2 table (difference between tests
  # varying across studies). Using only the study level makes p-values too small.
  re <- if (paired)
    "(0 + sens + spec | StudyID) + (0 + sens + spec | TableID)"
  else "(0 + sens + spec | TableID)"
  fit <- function(fixed) lme4::glmer(
    as.formula(paste("cbind(true, n - true) ~ 0 +", fixed, "+", re)),
    data = L, family = binomial, nAGQ = 1)

  model_global   <- fit("sens + spec")
  model_combined <- fit(paste(q(c(se_n, sp_n)), collapse = " + "))
  lrtest_global_combined <- lmtest::lrtest(model_global, model_combined)

  sm  <- summary(model_combined)
  cX  <- sm$coefficients
  est <- cX[, 1]
  V   <- as.matrix(vcov(model_combined))
  names(est) <- rownames(cX) <- rownames(V) <- colnames(V) <- gsub("`", "", names(est))
  z <- qnorm(0.975)

  # Sensitivity and specificity of each test, in %
  ci_tests <- as.data.frame(round(100 * plogis(
    cbind(estimate = est, lci = est - z * cX[, 2], uci = est + z * cX[, 2])), 1))

  # Absolute and relative differences for one pair of coefficients
  contrast <- function(nm) {
    b <- unname(est[nm]); v <- V[nm, nm]; p <- plogis(b)
    d    <- p[1] - p[2]
    se_d <- msm::deltamethod(~ 1/(1+exp(-x1)) - 1/(1+exp(-x2)), b, v)
    lr    <- log(p[1] / p[2])
    # standard error of log(ratio), the scale on which it is used
    se_lr <- msm::deltamethod(~ log((1/(1+exp(-x1))) / (1/(1+exp(-x2)))), b, v)
    list(
      abs = data.frame(estimate = d, lci = d - z * se_d, uci = d + z * se_d,
                       p_value = 2 * pnorm(-abs(d / se_d))),
      rel = data.frame(estimate = exp(lr), lci = exp(lr - z * se_lr),
                       uci = exp(lr + z * se_lr), p_value = 2 * pnorm(-abs(lr / se_lr)))
    )
  }

  diff_tests <- list()
  pairs <- combn(length(test_levels), 2)
  for (k in seq_len(ncol(pairs))) {
    ij <- pairs[, k]
    s <- contrast(se_n[ij])
    p <- contrast(sp_n[ij])
    abs_t <- rbind(s$abs, p$abs)
    rel_t <- rbind(s$rel, p$rel)
    rownames(abs_t) <- paste("Absolute difference", c("Sens", "Spec"))
    rownames(rel_t) <- paste("Relative difference", c("Sens", "Spec"))
    diff_tests[[paste(test_levels[ij], collapse = "_vs_")]] <-
      list(absolute = abs_t, relative = rel_t)
  }

  list(
    summary_combined = sm,
    summary_by_test = summary_by_test,
    lrtest_global_combined = lrtest_global_combined,
    ci_tests = ci_tests,
    diff_tests = diff_tests,
    model_combined = model_combined,
    paired = paired
  )
}


# -------------------------------------------------------------------------
# HSROC PLOT FOR THE COMPARISON OF TESTS
# -------------------------------------------------------------------------
