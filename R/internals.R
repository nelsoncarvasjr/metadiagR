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

# Variances and covariance of the random effects of a bivariate model
.re_var <- function(model) {
  v <- as.data.frame(lme4::VarCorr(model))$vcov
  list(a = v[1], b = v[2], ab = v[3])     # sens, spec, covariance
}

# HSROC curve as a function of logit(specificity); NULL when undefined
.hsroc_fun <- function(model) {
  b <- unname(lme4::fixef(model))
  v <- .re_var(model)
  if (min(v$a, v$b) < 1e-8) return(NULL)
  beta   <- log(sqrt(v$b) / sqrt(v$a))
  Lambda <- (v$b / v$a)^0.25 * b[1] + (v$a / v$b)^0.25 * b[2]
  function(logit_spec) plogis(Lambda * exp(-beta / 2) - exp(-beta) * logit_spec)
}

# Confidence and prediction regions (probability scale); NULL when k < 3
.regions <- function(model, k, level = 0.95, n = 361) {
  if (k < 3) {
    warning("Regions need at least 3 studies; they were not drawn.", call. = FALSE)
    return(NULL)
  }
  b <- unname(lme4::fixef(model))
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
