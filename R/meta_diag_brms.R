#' Bayesian bivariate meta-analysis of diagnostic test accuracy
#'
#' Fits the same bivariate model as [meta_diag()] by MCMC, with the package
#' \pkg{brms}. The result can be used in [plot_hsroc()], [plot_compare_hsroc()],
#' [forest_DTA()], [forest_threshold()] and [test_consequences()].
#'
#' @param data A data frame with one row per 2x2 table.
#' @param TP,FP,FN,TN Names of the columns with true positives, false
#'   positives, false negatives and true negatives, as character strings.
#' @param prior_sens,prior_spec Priors of the summary sensitivity and specificity, on
#'   the logit scale, written as in Stan. The default, `"logistic(0, 1)"`, is exactly
#'   uniform between 0 and 1 on the probability scale.
#' @param prior_sd_sens,prior_sd_spec Priors of the between-study standard deviations
#'   of logit sensitivity and logit specificity. Only the positive half is used, so
#'   `"normal(0, 1)"` is a half-normal.
#' @param prior_rho Prior of the correlation between logit sensitivity and logit
#'   specificity. It must be an LKJ distribution: `"lkj(1)"` is uniform from -1 to 1,
#'   and larger values favour correlations close to 0.
#' @param prior Alternative to the five arguments above: priors created with
#'   `brms::prior()`. If given, the other five are ignored.
#' @param chains Number of chains.
#' @param iter Number of iterations of each chain, \strong{including} the warm-up.
#' @param warmup Number of warm-up (burn-in) iterations of each chain, which are
#'   discarded. The number of draws kept is `chains * (iter - warmup)`.
#' @param cores,seed Number of processor cores, and seed for reproducible results.
#' @param adapt_delta Target acceptance rate. Increase it if there are divergent
#'   transitions.
#' @param ... Other arguments of `brms::brm()`.
#'
#' @details
#' \pkg{brms} compiles the model, so a C++ toolchain is necessary and the first
#' step takes about one minute.
#'
#' A prior that looks vague on the logit scale may not be vague for sensitivity and
#' specificity: `"normal(0, 5)"`, for example, puts 56% of its mass below 0.05 or above
#' 0.95. Report the priors, and repeat the analysis with
#' other priors when there are few studies.
#'
#' @return A list of class `meta_diag_brms`:
#' \describe{
#'   \item{model}{the `brmsfit` object}
#'   \item{data, data_long}{the data, in wide and long format}
#'   \item{logit_sesp, prob_sesp, diag_measures}{posterior medians and 95% credible
#'     intervals, in the same format as in [meta_diag()]}
#'   \item{prediction}{95% prediction intervals for a new study}
#'   \item{draws, draws_new}{posterior draws of the summary sensitivity and
#'     specificity, and of those of a new study}
#'   \item{priors}{the priors used}
#'   \item{diagnostics}{largest Rhat, smallest effective sample size and number of
#'     divergent transitions}
#' }
#'
#' @references
#' Buerkner PC (2017). brms: An R package for Bayesian multilevel models using Stan.
#' \emph{Journal of Statistical Software}, 80. \doi{10.18637/jss.v080.i01}
#'
#' @examples
#' \dontrun{
#' b <- meta_diag_brms(gca_halo, "TP", "FP", "FN", "TN", seed = 2026)
#' b
#' plot_hsroc(b)
#'
#' # Choosing the priors and the MCMC settings
#' b2 <- meta_diag_brms(gca_halo, "TP", "FP", "FN", "TN",
#'                      prior_sens = "normal(0, 1.5)", prior_spec = "normal(0, 1.5)",
#'                      prior_sd_sens = "normal(0, 0.5)",
#'                      prior_sd_spec = "student_t(3, 0, 1)",
#'                      prior_rho = "lkj(1)",
#'                      iter = 6000, warmup = 2000, seed = 2026)
#' b2$priors
#'
#' # Probability that sensitivity is at least 0.70 and specificity at least 0.90
#' posterior_prob(b, sens = 0.70, spec = 0.90)
#' plot(b, threshold = c(0.70, 0.90))
#'
#' # The draws themselves, for any other question
#' mean(b$draws$sens > 0.70)
#'
#' # With the package tidybayes (logit scale)
#' # tidybayes::tidy_draws(b$model)
#' }
#' @export
meta_diag_brms <- function(data, TP, FP, FN, TN,
                           prior_sens = "logistic(0, 1)", prior_spec = "logistic(0, 1)",
                           prior_sd_sens = "normal(0, 1)", prior_sd_spec = "normal(0, 1)",
                           prior_rho = "lkj(2)", prior = NULL,
                           chains = 4, iter = 4000,
                           warmup = 1000, cores = min(chains, parallel::detectCores()),
                           seed = NA, adapt_delta = 0.95, ...) {
  .need("brms")
  if (warmup >= iter) stop("'warmup' must be smaller than 'iter'.", call. = FALSE)
  if (is.null(prior) && !grepl("^ *lkj *\\(", prior_rho))
    stop("'prior_rho' must be an LKJ prior, for example \"lkj(2)\".", call. = FALSE)
  cnt <- .get_counts(data, TP, FP, FN, TN)
  X <- as.data.frame(data)
  X[names(cnt)] <- cnt
  k <- nrow(X)
  L <- data.frame(study = factor(rep(seq_len(k), 2)),
                  sens = rep(1:0, each = k), spec = rep(0:1, each = k),
                  true = c(cnt$tp, cnt$tn),
                  n = c(cnt$tp + cnt$fn, cnt$fp + cnt$tn))
  L <- L[L$n > 0, ]

  if (is.null(prior))
    prior <- c(brms::set_prior(prior_sens, class = "b", coef = "sens"),
               brms::set_prior(prior_spec, class = "b", coef = "spec"),
               brms::set_prior(prior_sd_sens, class = "sd", coef = "sens", group = "study"),
               brms::set_prior(prior_sd_spec, class = "sd", coef = "spec", group = "study"),
               brms::set_prior(prior_rho, class = "cor", group = "study"))

  model <- brms::brm(
    brms::bf(true | trials(n) ~ 0 + sens + spec + (0 + sens + spec | study)),
    data = L, family = binomial(), prior = prior, chains = chains, iter = iter,
    warmup = warmup, cores = cores, seed = seed,
    control = list(adapt_delta = adapt_delta), ...)

  p   <- .brms_draws(model)
  new <- .brms_new_study(p)
  q <- function(x) {
    v <- unname(stats::quantile(x, c(0.5, 0.025, 0.975)))
    data.frame(estimate = v[1], lci = v[2], uci = v[3])
  }
  rows <- function(..., names) {
    r <- do.call(rbind, lapply(list(...), q))
    rownames(r) <- names
    r
  }
  se <- plogis(p$sens)
  sp <- plogis(p$spec)

  s <- summary(model)
  tab <- rbind(s$fixed[, c("Rhat", "Bulk_ESS", "Tail_ESS")],
               s$random$study[, c("Rhat", "Bulk_ESS", "Tail_ESS")])
  np <- brms::nuts_params(model)
  diagnostics <- c(max_rhat = max(tab$Rhat),
                   min_ess = min(tab$Bulk_ESS, tab$Tail_ESS),
                   divergent = sum(np$Value[np$Parameter == "divergent__"]))
  if (diagnostics[["max_rhat"]] > 1.01 || diagnostics[["min_ess"]] < 400 ||
      diagnostics[["divergent"]] > 0)
    warning("Check the MCMC: Rhat > 1.01, ESS < 400 or divergent transitions. ",
            "Try more iterations or a larger 'adapt_delta'.", call. = FALSE)

  out <- list(
    model = model, data = X, data_long = L,
    logit_sesp = rows(p$sens, p$spec, names = c("lSens", "lSpec")),
    prob_sesp = rows(se, sp, names = c("Sens", "Spec")),
    diag_measures = rows(exp(p$sens + p$spec), se / (1 - sp), (1 - se) / sp,
                         names = c("DOR", "LR+", "LR-")),
    prediction = rows(plogis(new$sens), plogis(new$spec), names = c("Sens", "Spec")),
    draws = data.frame(sens = se, spec = sp),
    draws_new = data.frame(sens = plogis(new$sens), spec = plogis(new$spec)),
    priors = brms::prior_summary(model),
    mcmc = c(chains = chains, iter = iter, warmup = warmup, draws = nrow(p)),
    diagnostics = diagnostics)
  class(out) <- "meta_diag_brms"
  out
}

#' @rdname meta_diag_brms
#' @param x An object returned by `meta_diag_brms()`.
#' @param digits Number of digits printed.
#' @export
print.meta_diag_brms <- function(x, digits = 3, ...) {
  cat("Bayesian bivariate meta-analysis:", nrow(x$data), "studies\n")
  cat("\nPosterior medians and 95% credible intervals:\n")
  print(round(rbind(x$prob_sesp, x$diag_measures), digits))
  cat("\nPrediction for a new study:\n")
  print(round(x$prediction, digits))
  cat(sprintf("\n%d chains, %d iterations each, %d of warm-up: %d draws kept\n",
              as.integer(x$mcmc[["chains"]]), as.integer(x$mcmc[["iter"]]),
              as.integer(x$mcmc[["warmup"]]), as.integer(x$mcmc[["draws"]])))
  cat(sprintf("MCMC: largest Rhat = %.3f, smallest ESS = %.0f, divergent transitions = %.0f\n",
              x$diagnostics[["max_rhat"]], x$diagnostics[["min_ess"]],
              x$diagnostics[["divergent"]]))
  invisible(x)
}

#' Posterior probabilities of accuracy
#'
#' Probability that sensitivity and specificity reach the chosen values, computed
#' directly from the posterior draws of a [meta_diag_brms()] object.
#'
#' @param object An object returned by [meta_diag_brms()].
#' @param sens,spec Minimum acceptable sensitivity and specificity.
#'
#' @return A data frame with the probabilities for the summary estimates (the average
#'   accuracy across studies) and for a new study (which also includes the
#'   heterogeneity). `both` is the joint probability, which takes the correlation into
#'   account and is not the product of the other two.
#'
#' @seealso [plot.meta_diag_brms()] for the distributions with the shaded area.
#' @examples
#' \dontrun{
#' b <- meta_diag_brms(gca_halo, "TP", "FP", "FN", "TN", seed = 2026)
#' posterior_prob(b, sens = 0.70, spec = 0.90)
#' }
#' @export
posterior_prob <- function(object, sens, spec) {
  if (!inherits(object, "meta_diag_brms"))
    stop("'object' must come from meta_diag_brms().", call. = FALSE)
  ok <- function(x) is.numeric(x) && length(x) == 1 && !is.na(x) && x >= 0 && x <= 1
  if (!ok(sens) || !ok(spec))
    stop("'sens' and 'spec' must be single values between 0 and 1.", call. = FALSE)
  one <- function(d) c(mean(d$sens >= sens), mean(d$spec >= spec),
                       mean(d$sens >= sens & d$spec >= spec))
  r <- as.data.frame(rbind(one(object$draws), one(object$draws_new)))
  names(r) <- c(paste("sens >=", sens), paste("spec >=", spec), "both")
  rownames(r) <- c("Summary", "New study")
  r
}

#' Posterior distributions of sensitivity and specificity
#'
#' Density of the posterior draws, with the area beyond a threshold shaded and its
#' probability.
#'
#' @param x An object returned by [meta_diag_brms()].
#' @param threshold Two thresholds, in the order of `measures`. If `NULL`, the 95%
#'   credible interval is shaded instead.
#' @param measures Two of `"sens"`, `"spec"`, `"fpr"` and `"fnr"`; see
#'   [forest_threshold()]. The shaded area is at or above the threshold for the first
#'   two, and at or below it for the error rates.
#' @param type `"summary"` for the average accuracy, or `"new"` for a new study.
#' @param col Colour of the shaded area.
#' @param xlim Limits of the x axis. By default, from 0 to 1. Use `NULL` to zoom in.
#' @param digits Number of decimal places of the probability.
#' @param ... Not used.
#'
#' @return Invisibly, the two probabilities.
#' @examples
#' \dontrun{
#' b <- meta_diag_brms(gca_halo, "TP", "FP", "FN", "TN", seed = 2026)
#' plot(b, threshold = c(0.70, 0.90))
#' plot(b, threshold = c(0.70, 0.10), measures = c("sens", "fpr"), type = "new")
#' }
#' @export
plot.meta_diag_brms <- function(x, threshold = NULL, measures = c("sens", "spec"),
                                type = c("summary", "new"), col = "#4C78A8",
                                xlim = c(0, 1), digits = 2, ...) {
  type <- match.arg(type)
  titles <- c(sens = "Sensitivity", spec = "Specificity",
              fpr = "False positive rate", fnr = "False negative rate")
  if (length(measures) != 2 || !all(measures %in% names(titles)))
    stop("'measures' must be two of: ", paste(names(titles), collapse = ", "), call. = FALSE)
  if (!is.null(threshold) && (!is.numeric(threshold) || length(threshold) != 2 ||
                              anyNA(threshold) || any(threshold <= 0 | threshold >= 1)))
    stop("'threshold' must have two values between 0 and 1.", call. = FALSE)

  op <- par(mfrow = c(1, 2), mar = c(4.5, 1.5, 3, 1.5), pty = "m")
  on.exit(par(op))
  D <- if (type == "summary") x$draws else x$draws_new
  prob <- c(NA_real_, NA_real_)
  for (j in 1:2) {
    m <- measures[j]
    error <- m %in% c("fpr", "fnr")
    v <- D[[if (m %in% c("sens", "fnr")) "sens" else "spec"]]
    if (error) v <- 1 - v
    # Density estimated on the logit scale, so it never goes beyond 0 or 1
    l <- stats::density(qlogis(pmin(pmax(v, 1e-9), 1 - 1e-9)), n = 1024)
    px <- plogis(l$x)
    py <- l$y / (px * (1 - px))
    lim <- if (!is.null(xlim)) xlim else {
      r <- stats::quantile(v, c(0.001, 0.999))
      if (!is.null(threshold)) r <- range(r, threshold[j])
      pmin(pmax(r + c(-0.02, 0.02), 0), 1)
    }
    inside <- px >= lim[1] & px <= lim[2]
    px <- px[inside]; py <- py[inside]

    if (is.null(threshold)) {
      ci <- stats::quantile(v, c(0.025, 0.975))
      shade <- px >= ci[1] & px <= ci[2]
      prob[j] <- 0.95
      lab <- sprintf("95%% interval: %.*f to %.*f", digits, ci[1], digits, ci[2])
    } else {
      t <- threshold[j]
      shade <- if (error) px <= t else px >= t
      prob[j] <- if (error) mean(v <= t) else mean(v >= t)
      p <- formatC(prob[j], format = "f", digits = digits)
      if (prob[j] > 1 - 0.5 * 10^-digits && prob[j] < 1)
        p <- paste0("> ", formatC(1 - 10^-digits, format = "f", digits = digits))
      if (prob[j] < 0.5 * 10^-digits) p <- paste0("< ", 10^-digits)
      lab <- sprintf("P(%s %s %s) %s", tolower(titles[[m]]), if (error) "<=" else ">=",
                     format(t), if (grepl("[<>]", p)) p else paste("=", p))
    }
    plot(px, py, type = "n", xlim = lim, ylim = c(0, max(py) * 1.05), yaxt = "n",
         xaxt = "n", xlab = titles[[m]], ylab = "", bty = "n", yaxs = "i", xaxs = "i")
    axis(1, at = if (identical(as.numeric(lim), c(0, 1))) seq(0, 1, 0.2) else pretty(lim),
         xpd = NA)
    if (any(shade))
      polygon(c(px[shade], rev(range(px[shade]))), c(py[shade], 0, 0),
              col = grDevices::adjustcolor(col, 0.55), border = NA)
    lines(px, py, lwd = 2, col = "grey20")
    if (!is.null(threshold)) segments(threshold[j], 0, threshold[j], max(py), lty = 2)
    segments(stats::median(v), 0, stats::median(v), max(py) * 0.04, lwd = 3)
    title(main = lab, line = 1, cex.main = 1.05)
  }
  names(prob) <- measures
  invisible(prob)
}
