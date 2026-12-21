#' Bivariate meta-analysis of diagnostic test accuracy
#'
#' Fits the bivariate generalized linear mixed model (binomial likelihood,
#' logit link) for sensitivity and specificity of one test.
#'
#' @param data A data frame with one row per 2x2 table.
#' @param TP,FP,FN,TN Names of the columns with true positives, false
#'   positives, false negatives and true negatives, as character strings.
#'
#' @details
#' `AUC` uses the closed form for a \emph{symmetric} SROC curve with the summary
#' diagnostic odds ratio, so it is adequate only when the between-study variances
#' of logit sensitivity and logit specificity are similar. `AUC_hsroc` is the area
#' under the curve drawn by [plot_hsroc()], which may be asymmetric. It covers the
#' whole 0-1 range and so extrapolates beyond the observed studies.
#'
#' @return A list with:
#' \describe{
#'   \item{model, output_model}{the `lme4` model and its summary}
#'   \item{data, data_long}{the data, in wide and long format}
#'   \item{logit_sesp, prob_sesp}{summary sensitivity and specificity with 95%
#'     confidence intervals, on the logit and probability scales}
#'   \item{covariance}{covariance of the two fixed effects}
#'   \item{diag_measures}{diagnostic odds ratio and likelihood ratios}
#'   \item{AUC, AUC_ci, AUC_hsroc}{areas under the curve; see Details}
#' }
#'
#' @references
#' Reitsma JB, Glas AS, Rutjes AWS, et al. (2005). Bivariate analysis of
#' sensitivity and specificity produces informative summary measures in
#' diagnostic reviews. \emph{Journal of Clinical Epidemiology}, 58, 982-990.
#' \doi{10.1016/j.jclinepi.2005.02.022}
#'
#' Chu H, Cole SR (2006). Bivariate meta-analysis of sensitivity and specificity
#' with sparse data: a generalized linear mixed model approach.
#' \emph{Journal of Clinical Epidemiology}. \doi{10.1016/j.jclinepi.2006.06.011}
#'
#' Walter SD (2002). Properties of the summary receiver operating characteristic
#' (SROC) curve for diagnostic test data. \emph{Statistics in Medicine}.
#' \doi{10.1002/sim.1099}
#'
#' @examples
#' m <- meta_diag(gca_halo, "TP", "FP", "FN", "TN")
#' m$prob_sesp
#' m$diag_measures
#' @export
meta_diag <- function(data, TP, FP, FN, TN) {

  cnt <- .get_counts(data, TP, FP, FN, TN)
  X <- as.data.frame(data)
  X[names(cnt)] <- cnt
  X$n1 <- X$tp + X$fn
  X$n0 <- X$fp + X$tn
  X$true1 <- X$tp
  X$true0 <- X$tn
  X$recordid <- seq_len(nrow(X))

  # Long format: one row for sensitivity and one for specificity per study
  Y <- rbind(
    data.frame(recordid = X$recordid, sens = 1L, n = X$n1, true = X$true1),
    data.frame(recordid = X$recordid, sens = 0L, n = X$n0, true = X$true0)
  )
  Y$spec <- 1L - Y$sens
  Y <- Y[order(Y$recordid, -Y$sens), ]
  rownames(Y) <- NULL

  # Bivariate GLMM (logit sensitivity and logit specificity)
  # Rows with n = 0 are kept: they add no information to the likelihood, and
  # removing them can make glmer() refuse the model.
  model <- lme4::glmer(
    cbind(true, n - true) ~ 0 + sens + spec + (0 + sens + spec | recordid),
    data = Y, family = binomial, nAGQ = 1
  )
  # a singular fit is now reported as a warning, not only as a message
  if (lme4::isSingular(model))
    warning("Singular fit: a between-study variance is close to zero or the ",
            "correlation is close to +/-1. Interpret the HSROC curve, the AUC ",
            "and the prediction region with caution.", call. = FALSE)

  ma_Y <- summary(model)
  b  <- unname(lme4::fixef(model))
  V  <- as.matrix(vcov(model))
  se <- unname(sqrt(diag(V)))
  z  <- qnorm(0.975)

  logit_sesp <- data.frame(estimate = b, lci = b - z * se, uci = b + z * se,
                           row.names = c("lSens", "lSpec"))
  prob_sesp <- as.data.frame(lapply(logit_sesp, plogis),
                             row.names = c("Sens", "Spec"))

  # DOR, LR+ and LR-: delta method on the log scale
  log_est <- c(
    b[1] + b[2],
    plogis(b[1], log.p = TRUE) - plogis(b[2], lower.tail = FALSE, log.p = TRUE),
    plogis(b[1], lower.tail = FALSE, log.p = TRUE) - plogis(b[2], log.p = TRUE)
  )
  log_se <- c(
    msm::deltamethod(~ x1 + x2, b, V),
    msm::deltamethod(~ log((exp(x1)/(1+exp(x1))) / (1 - exp(x2)/(1+exp(x2)))), b, V),
    msm::deltamethod(~ log((1 - exp(x1)/(1+exp(x1))) / (exp(x2)/(1+exp(x2)))), b, V)
  )
  diag_measures <- data.frame(
    estimate = exp(log_est),
    lci = exp(log_est - z * log_se),
    uci = exp(log_est + z * log_se),
    row.names = c("DOR", "LR+", "LR-")
  )

  # AUC of the SYMMETRIC SROC curve implied by the summary DOR.
  # Valid only when both between-study variances are similar.
  dor_to_auc <- function(dor) {
    if (abs(dor - 1) < 1e-4) return(0.5)
    dor / (dor - 1)^2 * ((dor - 1) - log(dor))
  }
  AUC    <- dor_to_auc(diag_measures["DOR", "estimate"])
  AUC_ci <- c(dor_to_auc(diag_measures["DOR", "lci"]),
              dor_to_auc(diag_measures["DOR", "uci"]))

  # AUC of the HSROC curve that plot_hsroc() draws (may be asymmetric).
  # It covers the whole 0-1 range, so it extrapolates beyond the studies.
  f <- .hsroc_fun(model)
  AUC_hsroc <- if (is.null(f)) NA_real_ else
    integrate(function(fpr) f(qlogis(fpr, lower.tail = FALSE)), 0, 1,
              stop.on.error = FALSE)$value

  list(
    model = model, data = X, output_model = ma_Y, data_long = Y,
    logit_sesp = logit_sesp, covariance = V[1, 2], prob_sesp = prob_sesp,
    diag_measures = diag_measures,
    AUC = AUC, AUC_ci = AUC_ci, AUC_hsroc = AUC_hsroc
  )
}


# -------------------------------------------------------------------------
# HSROC CURVE
# -------------------------------------------------------------------------
