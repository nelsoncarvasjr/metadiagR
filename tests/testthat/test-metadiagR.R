quiet <- function(x) suppressWarnings(suppressMessages(x))
fit <- function(d) quiet(meta_diag(d, "TP", "FP", "FN", "TN"))
cmp <- function(d, study = "Study")
  quiet(compare_ma_DTA(d, "TP", "FP", "FN", "TN", "Test", study))
with_device <- function(code) { pdf(NULL); on.exit(dev.off()); force(code) }

test_that("DOR agrees with the likelihood ratios and with a direct delta method", {
  m <- fit(gca_halo)
  e <- m$diag_measures$estimate
  expect_equal(e[1], e[2] / e[3], tolerance = 1e-8)
  se <- sqrt(sum(as.matrix(vcov(m$model))))
  expect_equal(log(m$diag_measures$uci[1] / e[1]), qnorm(.975) * se, tolerance = 1e-6)
})

test_that("invalid input gives a clear error", {
  expect_error(meta_diag(gca_halo, "x", "FP", "FN", "TN"), "not found")
  d <- gca_halo; d$TP[1] <- -1
  expect_error(meta_diag(d, "TP", "FP", "FN", "TN"), "non-negative")
})

test_that("ratio p-value does not depend on the reference test", {
  d <- endometriosis
  d$Test <- factor(d$Test, levels = c("TVS", "MRI"))
  expect_equal(cmp(endometriosis)$diff_tests[[1]]$relative$p_value,
               cmp(d)$diff_tests[[1]]$relative$p_value, tolerance = 1e-2)
})

test_that("paired studies are recognised", {
  expect_true(cmp(endometriosis)$paired)
  expect_message(suppressWarnings(
    r <- compare_ma_DTA(endometriosis, "TP", "FP", "FN", "TN", "Test")), "independent")
  expect_false(r$paired)
})

test_that("plots run, also with a study without diseased patients", {
  m <- fit(gca_halo)
  d <- gca_halo; d$TP[1] <- d$FN[1] <- 0
  with_device({
    expect_null(plot_hsroc(m, fill_95_region = TRUE))
    for (s in c("classic", "revman")) {
      expect_null(forest_DTA(gca_halo, summary = m, style = s))
      expect_null(forest_DTA(d, style = s))
    }
    expect_null(plot_compare_hsroc(list(A = m, B = m)))
    par(mar = c(5, 4, 4, 2)); forest_DTA(d)
    expect_equal(par("mar"), c(5, 4, 4, 2))
  })
})

test_that("meta-regression agrees with a direct lme4 fit", {
  d <- gca_halo
  r <- quiet(metareg_DTA(d, "TP", "FP", "FN", "TN", "Year", unit = 10))
  L <- data.frame(id = rep(1:22, 2), s = rep(1:0, each = 22), c = rep(0:1, each = 22),
                  y = c(d$TP, d$TN), f = c(d$FN, d$FP), a = (d$Year - 2010) / 10)
  g <- quiet(lme4::glmer(cbind(y, f) ~ 0 + s + c + s:a + c:a + (0 + s + c | id),
                         data = L, family = binomial))
  expect_equal(r$coefficients$slope, unname(lme4::fixef(g)[3:4]) / 10, tolerance = 1e-2)
  expect_equal(r$coefficients$OR, exp(10 * r$coefficients$slope))
  p <- quiet(metareg_DTA(d, "TP", "FP", "FN", "TN", "Year", at = 2010))$predicted
  expect_equal(c(p$sens, p$spec), unname(plogis(lme4::fixef(g)[1:2])), tolerance = 1e-2)
  expect_output(print(r), "Odds ratios")
  with_device(expect_null(plot(r)))
})

test_that("meta-regression checks the covariate", {
  d <- gca_halo
  expect_error(metareg_DTA(d, "TP", "FP", "FN", "TN", "Study"), "numeric")
  d$Year[1] <- NA
  expect_message(suppressWarnings(metareg_DTA(d, "TP", "FP", "FN", "TN", "Year")), "excluded")
})

test_that("Deeks' p-value matches an independent weighted regression", {
  skip_if_not_installed("meta")
  d <- carotid                 # no zero cells, so no continuity correction
  n1 <- d$TP + d$FN; n0 <- d$FP + d$TN; ess <- 4 * n1 * n0 / (n1 + n0)
  f <- lm(log(d$TP * d$TN / (d$FP * d$FN)) ~ I(1 / sqrt(ess)), weights = ess)
  with_device(capture.output(quiet(r <- deeks_funnel(d, TP, FP, FN, TN))))
  expect_equal(unname(r$deeks$p.value), summary(f)$coefficients[2, 4], tolerance = 1e-6)
})

test_that("data sets reproduce the published summary estimates", {
  p <- function(d) fit(d)$prob_sesp$estimate
  e <- split(endometriosis, endometriosis$Test)
  expect_true(all(abs(p(e$TVS) - c(0.80, 0.94)) < 0.015))
  expect_true(all(abs(p(e$MRI) - c(0.82, 0.94)) < 0.015))
  expect_true(all(abs(p(gca_halo) - c(0.76, 0.93)) < 0.02))
  expect_true(abs(p(carotid)[1] - 0.85) < 0.015)
})
