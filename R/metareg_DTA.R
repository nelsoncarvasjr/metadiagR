#' Meta-regression with a continuous covariate
#'
#' Adds one study-level continuous covariate to the bivariate model, with one
#' slope for logit sensitivity and another for logit specificity.
#'
#' @param data A data frame with one row per study (one test only).
#' @param TP,FP,FN,TN Names of the columns with true positives, false
#'   positives, false negatives and true negatives, as character strings.
#' @param covariate Name of the column with the numeric covariate.
#' @param at Values of the covariate at which sensitivity and specificity are
#'   estimated. By default, the quartiles and the extremes observed.
#' @param unit Size of the increase for which the odds ratios are given. For
#'   example, `unit = 10` gives odds ratios per 10 years of age.
#'
#' @details
#' Studies with a missing covariate are excluded, with a message, from both the
#' model with and the model without the covariate. P-values come from likelihood
#' ratio tests; confidence intervals are of the Wald type, so the two may disagree
#' slightly in borderline cases. The tests are approximate: in simulations with 10
#' studies, false positives occurred in about 9% of the cases at a nominal 5%.
#'
#' Meta-regression is observational: it describes an association between studies.
#' A covariate that is a mean or percentage of patients (such as mean age) does not
#' show an effect at the patient level (ecological bias). At least 10 studies per
#' covariate is a common rule of thumb.
#'
#' @return An object of class `metareg_DTA`, a list with:
#' \describe{
#'   \item{coefficients}{slopes on the logit scale, odds ratios per `unit`, and
#'     p-values. An odds ratio above 1 means that sensitivity (or specificity)
#'     increases with the covariate}
#'   \item{lrt_joint}{test of both slopes together}
#'   \item{predicted}{sensitivity and specificity at the values in `at`}
#'   \item{heterogeneity}{between-study variances without and with the covariate}
#'   \item{model, model_null, data}{the two `lme4` models and the data used}
#' }
#'
#' @examples
#' r <- metareg_DTA(gca_halo, "TP", "FP", "FN", "TN", covariate = "Year", unit = 10)
#' r
#' plot(r)
#' @export
metareg_DTA <- function(data, TP, FP, FN, TN, covariate, at = NULL, unit = 1) {
  if (!covariate %in% names(data))
    stop("Column not found in 'data': ", covariate, call. = FALSE)
  x <- data[[covariate]]
  if (!is.numeric(x))
    stop("'covariate' must be numeric. For groups, use compare_ma_DTA().", call. = FALSE)
  if (!is.numeric(unit) || length(unit) != 1 || unit <= 0)
    stop("'unit' must be one positive number.", call. = FALSE)

  cnt <- .get_counts(data, TP, FP, FN, TN)
  keep <- is.finite(x)
  if (any(!keep))
    message(sum(!keep), " study(ies) excluded: missing covariate.")
  cnt <- cnt[keep, ]
  x <- x[keep]
  k <- length(x)
  if (length(unique(x)) < 3)
    stop("The covariate needs at least 3 different values.", call. = FALSE)
  if (k < 10)
    warning("Fewer than 10 studies: the meta-regression is unreliable.", call. = FALSE)

  # The covariate is standardised for the fit and transformed back afterwards
  mx <- mean(x)
  sx <- stats::sd(x)
  L <- data.frame(
    recordid = rep(seq_len(k), 2), sens = rep(1:0, each = k), spec = rep(0:1, each = k),
    n = c(cnt$tp + cnt$fn, cnt$fp + cnt$tn), true = c(cnt$tp, cnt$tn)
  )
  L$sens_x <- L$sens * (x - mx) / sx
  L$spec_x <- L$spec * (x - mx) / sx

  fit <- function(extra) lme4::glmer(
    as.formula(paste("cbind(true, n - true) ~ 0 + sens + spec", extra,
                     "+ (0 + sens + spec | recordid)")),
    data = L, family = binomial, nAGQ = 1,
    control = lme4::glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 1e5)))
  m1     <- fit("+ sens_x + spec_x")
  m0     <- fit("")
  no_se  <- fit("+ spec_x")
  no_sp  <- fit("+ sens_x")

  lrt <- function(small, df) {
    chi <- max(0, 2 * (as.numeric(stats::logLik(m1)) - as.numeric(stats::logLik(small))))
    c(chisq = chi, df = df, p_value = stats::pchisq(chi, df, lower.tail = FALSE))
  }

  b <- lme4::fixef(m1)
  V <- as.matrix(vcov(m1))
  dimnames(V) <- list(names(b), names(b))
  z <- qnorm(0.975)
  nm <- c("sens_x", "spec_x")
  slope <- unname(b[nm]) / sx
  se    <- unname(sqrt(diag(V)[nm])) / sx
  coefs <- data.frame(
    slope = slope, se = se,
    OR = exp(unit * slope), lci = exp(unit * (slope - z * se)),
    uci = exp(unit * (slope + z * se)),
    p_value = c(lrt(no_se, 1)[["p_value"]], lrt(no_sp, 1)[["p_value"]]),
    row.names = c("Sens", "Spec"))

  if (is.null(at)) at <- unique(unname(stats::quantile(x)))
  if (any(at < min(x) | at > max(x)))
    warning("Some values in 'at' are outside the observed range (extrapolation).",
            call. = FALSE)

  v0 <- .re_var(m0)
  v1 <- .re_var(m1)
  out <- list(
    coefficients = coefs, lrt_joint = lrt(m0, 2), predicted = NULL,
    heterogeneity = data.frame(without = c(v0$a, v0$b), with = c(v1$a, v1$b),
                               row.names = c("Var logit(Sens)", "Var logit(Spec)")),
    model = m1, model_null = m0, data = cbind(cnt, x = x),
    covariate = covariate, unit = unit, k = k, b = b, V = V, center = mx, scale = sx)
  class(out) <- "metareg_DTA"
  out$predicted <- .metareg_predict(out, at)
  out
}

# Sensitivity and specificity, with 95% CI, at given values of the covariate
.metareg_predict <- function(object, at) {
  s <- (at - object$center) / object$scale
  z <- qnorm(0.975)
  one <- function(i, j) {
    eta <- object$b[[i]] + object$b[[j]] * s
    V <- object$V
    se <- sqrt(V[i, i] + 2 * s * V[i, j] + s^2 * V[j, j])
    cbind(plogis(eta), plogis(eta - z * se), plogis(eta + z * se))
  }
  r <- data.frame(at, one("sens", "sens_x"), one("spec", "spec_x"))
  names(r) <- c("x", "sens", "sens_lci", "sens_uci", "spec", "spec_lci", "spec_uci")
  names(r)[1] <- object$covariate
  r
}

#' @rdname metareg_DTA
#' @param x An object returned by `metareg_DTA()`.
#' @param digits Number of digits printed.
#' @param ... Not used.
#' @export
print.metareg_DTA <- function(x, digits = 3, ...) {
  cat("Bivariate meta-regression:", x$k, "studies, covariate:", x$covariate, "\n\n")
  cat("Odds ratios per", x$unit, "unit(s) of the covariate:\n")
  tab <- round(x$coefficients, digits)
  tab$p_value <- format.pval(x$coefficients$p_value, digits = 2, eps = 0.001)
  print(tab)
  cat(sprintf("\nBoth slopes together: chi2 = %.2f, df = 2, p = %s\n",
              x$lrt_joint[["chisq"]], format.pval(x$lrt_joint[["p_value"]], digits = 3, eps = 0.001)))
  cat("\nEstimated sensitivity and specificity:\n")
  print(round(x$predicted, digits), row.names = FALSE)
  cat("\nBetween-study variances without and with the covariate:\n")
  print(round(x$heterogeneity, digits))
  invisible(x)
}

#' @rdname metareg_DTA
#' @param xlab Label of the x axis. By default, the name of the covariate.
#' @param col Colour of the line and of its 95% confidence band.
#' @export
plot.metareg_DTA <- function(x, xlab = x$covariate, col = "blue", ...) {
  op <- par(mfrow = c(1, 2), mar = c(4.5, 4.5, 2.5, 1), pty = "m")
  on.exit(par(op))
  d <- x$data
  g <- seq(min(d$x), max(d$x), length.out = 200)
  p <- .metareg_predict(x, g)
  panel <- function(event, n, est, title) {
    plot(d$x, event / n, type = "n", ylim = c(0, 1), xlab = xlab, ylab = title, main = title)
    polygon(c(g, rev(g)), c(p[[est + 1]], rev(p[[est + 2]])),
            col = grDevices::adjustcolor(col, 0.15), border = NA)
    lines(g, p[[est]], col = col, lwd = 2)
    # Bubble area is proportional to the number of patients
    points(d$x, event / n, cex = 0.6 + 2.2 * sqrt(n / max(n)))
  }
  panel(d$tp, d$tp + d$fn, 2, "Sensitivity")
  panel(d$tn, d$tn + d$fp, 5, "Specificity")
  invisible(NULL)
}
