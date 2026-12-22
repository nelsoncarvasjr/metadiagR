# Internal helpers (not exported)

# Stop with a clear message when a package is missing (never installs it)
.need <- function(pkgs) {
  ok <- vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)
  if (any(!ok))
    stop("Please install: ", paste(pkgs[!ok], collapse = ", "), call. = FALSE)
}

# Extract and validate the 2x2 counts
.get_counts <- function(data, TP, FP, FN, TN) {
  cols <- c(tp = TP, fp = FP, fn = FN, tn = TN)
  miss <- setdiff(cols, names(data))
  if (length(miss))
    stop("Column(s) not found in 'data': ", paste(miss, collapse = ", "), call. = FALSE)
  x <- lapply(cols, function(v) data[[v]])
  if (!all(vapply(x, is.numeric, logical(1))))
    stop("TP, FP, FN and TN must be numeric.", call. = FALSE)
  v <- unlist(x)
  if (anyNA(v) || any(v < 0) || any(v != round(v)))
    stop("TP, FP, FN and TN must be non-negative integers without missing values.",
         call. = FALSE)
  as.data.frame(x)
}

# Accessors that work for the models of meta_diag() (lme4) and meta_diag_brms()
.is_brms <- function(model) inherits(model, "brmsfit")

.brms_draws <- function(model) {
  p <- as.data.frame(model)
  data.frame(sens = p$b_sens, spec = p$b_spec,
             sd_sens = p$sd_study__sens, sd_spec = p$sd_study__spec,
             cor = p$cor_study__sens__spec)
}

# Summary logit sensitivity and logit specificity
.fix <- function(model) {
  if (!.is_brms(model)) return(unname(lme4::fixef(model)))
  p <- .brms_draws(model)
  c(stats::median(p$sens), stats::median(p$spec))
}

# Variances and covariance of the random effects of a bivariate model
.re_var <- function(model) {
  if (.is_brms(model)) {
    p <- .brms_draws(model)
    s <- c(stats::median(p$sd_sens), stats::median(p$sd_spec))
    return(list(a = s[1]^2, b = s[2]^2, ab = stats::median(p$cor) * s[1] * s[2]))
  }
  v <- as.data.frame(lme4::VarCorr(model))$vcov
  list(a = v[1], b = v[2], ab = v[3])     # sens, spec, covariance
}

# Draws (logit scale) for a new study, one for each posterior draw
.brms_new_study <- function(p, seed = 1) {
  old <- if (exists(".Random.seed", globalenv())) get(".Random.seed", globalenv())
  on.exit(if (!is.null(old)) assign(".Random.seed", old, globalenv()))
  set.seed(seed)
  z1 <- stats::rnorm(nrow(p))
  z2 <- stats::rnorm(nrow(p))
  data.frame(sens = p$sens + p$sd_sens * z1,
             spec = p$spec + p$sd_spec * (p$cor * z1 + sqrt(1 - p$cor^2) * z2))
}

# Ellipse on the logit scale that contains the proportion "level" of the draws, back on
# the probability scale. Same shape as the regions of meta_diag(), so it is smooth; the
# size comes from the draws and not from a normal or F approximation.
.draws_region <- function(d, level, n = 361) {
  m <- colMeans(d[c("spec", "sens")])
  S <- stats::cov(d[c("spec", "sens")])
  r <- sqrt(stats::quantile(stats::mahalanobis(d[c("spec", "sens")], m, S), level))
  a <- seq(0, 2 * pi, length.out = n)
  e <- cbind(cos(a), sin(a)) %*% chol(S) * r
  data.frame(spec = plogis(m[1] + e[, 1]), sens = plogis(m[2] + e[, 2]))
}

# HSROC curve as a function of logit(specificity); NULL when undefined
.hsroc_fun <- function(model) {
  b <- .fix(model)
  v <- .re_var(model)
  if (min(v$a, v$b) < 1e-8) return(NULL)
  beta   <- log(sqrt(v$b) / sqrt(v$a))
  Lambda <- (v$b / v$a)^0.25 * b[1] + (v$a / v$b)^0.25 * b[2]
  function(logit_spec) plogis(Lambda * exp(-beta / 2) - exp(-beta) * logit_spec)
}

# Confidence and prediction regions (probability scale); NULL when k < 3
.regions <- function(model, k, level = 0.95, n = 361) {
  if (.is_brms(model)) {
    p <- .brms_draws(model)
    return(list(conf = .draws_region(p, level),
                pred = .draws_region(.brms_new_study(p), level)))
  }
  if (k < 3) {
    warning("Regions need at least 3 studies; they were not drawn.", call. = FALSE)
    return(NULL)
  }
  b <- .fix(model)
  V <- as.matrix(vcov(model))
  v <- .re_var(model)
  croot <- sqrt(2 * qf(level, 2, k - 2))
  ang   <- seq(0, 2 * pi, length.out = n)
  ell <- function(varA, varB, covAB) {
    # correlation limited to [-1, 1] so that rounding never gives NaN
    r <- max(min(covAB / sqrt(varA * varB), 1), -1)
    data.frame(spec = plogis(b[2] + sqrt(varB) * croot * cos(ang)),
               sens = plogis(b[1] + sqrt(varA) * croot * cos(ang + acos(r))))
  }
  list(conf = ell(V[1, 1], V[2, 2], V[1, 2]),
       pred = ell(V[1, 1] + v$a, V[2, 2] + v$b, V[1, 2] + v$ab))
}

# Proportions with Clopper-Pearson intervals; NA when the denominator is zero
.exact_ci <- function(x, n, level = 0.95) {
  out <- t(mapply(function(x, n) {
    if (n == 0) return(c(NA, NA, NA))
    c(x / n, binom.test(x, n, conf.level = level)$conf.int)
  }, x, n))
  matrix(out, ncol = 3)
}

# Legend that is never larger than a part of the plot. recordGraphics() calculates it again
# when the window changes size (as the Zoom of RStudio does); a plain legend() keeps the
# positions of the first window, and covers the plot.
.legend_fit <- function(..., cex = 0.8, max_width = 0.5, max_height = 0.42) {
  args <- list(...)
  box <- grDevices::recordGraphics({
    usr <- graphics::par("usr")
    size <- function(cex) {
      r <- do.call(graphics::legend, c(args, list(cex = cex, plot = FALSE)))$rect
      max(r$w / abs(usr[2] - usr[1]) / max_width, r$h / abs(usr[4] - usr[3]) / max_height)
    }
    while (cex > 0.15 && size(cex) > 1) cex <- 0.95 * cex
    do.call(graphics::legend, c(args, list(cex = cex)))$rect
  }, list(args = args, cex = cex, max_width = max_width, max_height = max_height),
  baseenv())
  invisible(box)
}
