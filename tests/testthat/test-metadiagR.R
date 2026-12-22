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

test_that("test_consequences reproduces a worked example", {
  r <- test_consequences(NULL, prevalence = 0.10, sens = 0.67, spec = 0.837)
  expect_equal(setNames(r$counts$number, r$counts$result),
               c(TP = 67, FN = 33, TN = 753, FP = 147))
  expect_equal(r$predictive_values$estimate, c(67 / (67 + 146.7), 753.3 / (753.3 + 33)))
  m <- fit(gca_halo)
  r <- test_consequences(m, prevalence = c(0.1, 0.37), n = 1000)
  expect_true(all(tapply(r$counts$number, r$counts$prevalence, sum) == 1000))
  expect_true(all(r$counts$lci <= r$counts$number & r$counts$number <= r$counts$uci))
  expect_error(test_consequences(m, prevalence = 10), "between 0 and 1")
  with_device({
    expect_s3_class(plot(r, which = 2, language = "pt"), "test_consequences")
    plot(r, implications = c(TP = "a", FP = "b", TN = "c", FN = "d"))
    q <- test_consequences(m, 0.4, test = "T", condition = "C", setting = "S",
                           implications = c(TP = "a", FP = "b", TN = "c", FN = "d"))
    expect_equal(q$labels$condition, "C")
    plot(q, condition = "other")
    expect_error(test_consequences(m, 0.4, implications = c(TP = "a")), "names")
  })
})

test_that("forest_threshold counts the studies on each side", {
  m <- fit(gca_halo)
  s <- gca_halo$TP / (gca_halo$TP + gca_halo$FN)
  f <- gca_halo$FP / (gca_halo$FP + gca_halo$TN)
  with_device({
    r <- forest_threshold(m, c(0.70, 0.10))
    e <- forest_threshold(m, c(0.30, 0.90), measures = c("fnr", "spec"))
  })
  expect_equal(r$unfavourable, c(sum(s < 0.70), sum(f > 0.10)))
  expect_equal(r$summary_position, c("crosses", "favourable"))
  # the same question asked with the complementary measures has the same answer
  expect_equal(e$unfavourable, r$unfavourable)
  expect_equal(e$summary_position, r$summary_position)
  expect_equal(1 - e$pred_uci[1], r$pred_lci[1])
  expect_error(with_device(forest_threshold(m, 70)), "one value")
  with_device({
    o <- forest_threshold(m, 0.10)
    h <- forest_threshold(m, 0.10, band = "hatch")
    n <- forest_threshold(m, c(NA, 0.10))
  })
  expect_equal(o$measure, "False positive rate")
  # numbers of patients: same classification, estimates multiplied by the scale
  with_device({
    p <- forest_threshold(m, 60, prevalence = 0.40)
    q <- forest_threshold(m, c(120, 60), measures = c("fnr", "fpr"), prevalence = 0.40)
  })
  expect_equal(p$measure, "False positives per 1000")
  expect_equal(p[c("favourable", "unfavourable", "summary_position", "pred_position")],
               o[c("favourable", "unfavourable", "summary_position", "pred_position")])
  expect_equal(p$estimate, round(600 * o$estimate, 1))
  r <- test_consequences(m, 0.40)$counts
  expect_equal(round(q$estimate), r$number[match(c("FN", "FP"), r$result)])
  expect_error(with_device(forest_threshold(m, 700, prevalence = 0.40)), "between 0 and 600")
  expect_equal(o$unfavourable, sum(f > 0.10))
  expect_equal(o, h)
  expect_equal(unlist(n[2, -1]), unlist(o[1, -1]))
  expect_true(is.na(n$unfavourable[1]))
})

test_that("the Bayesian model agrees with the frequentist one", {
  skip_on_cran()
  skip_if(Sys.getenv("METADIAGR_TEST_BRMS") == "", "slow test")
  skip_if_not_installed("brms")
  expect_error(meta_diag_brms(gca_halo, "TP", "FP", "FN", "TN", prior_rho = "normal(0,1)"), "LKJ")
  expect_error(meta_diag_brms(gca_halo, "TP", "FP", "FN", "TN", warmup = 5000), "smaller")
  b <- meta_diag_brms(gca_halo, "TP", "FP", "FN", "TN", seed = 1, refresh = 0)
  # the default prior is the logistic one, and it is really used in the model
  pr <- as.data.frame(b$priors)
  expect_equal(pr$prior[pr$class == "b" & pr$coef != ""], rep("logistic(0, 1)", 2))
  # each region has 95% of its own draws, and the credible one is close to the lme4 one
  inside <- function(r, d) {
    x <- qlogis(as.matrix(r[c("spec", "sens")])); y <- qlogis(as.matrix(d[c("spec", "sens")]))
    m <- colMeans(y); S <- cov(y)
    mean(mahalanobis(y, m, S) <= max(mahalanobis(x, m, S)) + 1e-8)
  }
  g <- .regions(b$model, 22)
  expect_equal(inside(g$conf, b$draws), 0.95, tolerance = 0.005)
  expect_equal(inside(g$pred, b$draws_new), 0.95, tolerance = 0.005)
  h <- .regions(fit(gca_halo)$model, 22)
  expect_equal(range(g$conf$sens), range(h$conf$sens), tolerance = 0.03)
  # a very narrow prior on one SD must change that SD only, and rho and MCMC settings count
  s <- suppressWarnings(meta_diag_brms(
    gca_halo, "TP", "FP", "FN", "TN", prior_sd_sens = "normal(0, 0.05)",
    prior_rho = "lkj(1)", chains = 2, iter = 1500, warmup = 500, seed = 1, refresh = 0))
  sd_of <- function(o) unlist(lapply(as.data.frame(o$model)[
    c("sd_study__sens", "sd_study__spec")], median))
  expect_lt(sd_of(s)[[1]], 0.6 * sd_of(b)[[1]])
  expect_gt(sd_of(s)[[2]], 0.7 * sd_of(b)[[2]])
  expect_equal(nrow(s$draws), 2 * (1500 - 500))
  m <- fit(gca_halo)
  expect_equal(b$prob_sesp$estimate, m$prob_sesp$estimate, tolerance = 0.02)
  expect_output(print(b), "Posterior")
  with_device({
    expect_null(plot_hsroc(b, fill_95_region = TRUE))
    expect_null(plot_compare_hsroc(list(brms = b, lme4 = m)))
    expect_null(forest_DTA(gca_halo, summary = b, style = "revman"))
    expect_s3_class(forest_threshold(b, c(0.7, 0.1)), "data.frame")
    plot(test_consequences(b, 0.4))
    expect_null(plot_hsroc(b, draws = 300, draws_type = "both"))
    expect_null(plot_hsroc(b, draws = 300, draws_from = "new", curve_ci = TRUE))
    plot(b, threshold = c(0.70, 0.90), xlim = NULL)
    a <- plot(b, threshold = c(0.70, 0.90))
    e <- plot(b, threshold = c(0.30, 0.10), measures = c("fnr", "fpr"))
    plot(b, type = "new")
  })
  r <- posterior_prob(b, 0.70, 0.90)
  expect_equal(unname(unlist(r["Summary", 1:2])), unname(a))
  expect_equal(unname(a), unname(e), tolerance = 1e-3)
  expect_true(all(r$both <= pmin(r[[1]], r[[2]])))
})

test_that("quadas_graph has the right percentages and legend", {
  key_of <- function(p) {
    s <- p$scales$get_scales("fill")
    expect_equal(s$limits, c("low", "unclear", "high"))
    s$labels[s$limits]
  }
  p <- quadas_graph(gca_quadas, graph = "summary")
  d <- p$data
  x <- d$pct[d$judgement == "high" & d$domain == "Reference standard" & d$group == "Risk of bias"]
  expect_equal(x, 7 / 22)
  expect_true(all(abs(tapply(d$pct, paste(d$domain, d$group), sum) - 1) < 1e-12))
  # the legend keeps its meaning when no study is "High"
  q <- gca_quadas
  q[q == "High"] <- "Low"
  k <- key_of(quadas_graph(q, graph = 2))
  expect_equal(unname(k), c("Low", "Unclear", "High"))
  # spelling variants give the same plot, and unknown text is an error
  v <- gca_quadas
  v[v == "Low"] <- "baixo risco"; v[v == "High"] <- " HIGH "; v[v == "Unclear"] <- "?"
  expect_equal(quadas_graph(v, graph = 2)$data, d)
  v[3, 2] <- "lwo"
  expect_error(quadas_graph(v), "lwo.*Aschwanden")
  expect_warning(quadas_graph(replace(gca_quadas, cbind(1, 2), NA)), "1 missing")
  expect_error(quadas_graph(gca_quadas[-8]), "exactly 7")
  # Portuguese domains also in the summary plot
  expect_true("Fluxo e tempo" %in% levels(quadas_graph(gca_quadas, graph = 2, language = "pt")$data$domain))
  # QUADAS-3: overall judgement follows the rule of the tool
  o <- quadas_graph(gca_quadas, tool = "QUADAS-3", graph = 2)$data
  high <- apply(gca_quadas[2:5] == "High", 1, any)
  expect_equal(o$pct[o$judgement == "high" & o$domain == "Overall" & o$group == "Risk of bias"],
               mean(high))
  # nothing overlaps, in small and large windows
  gap <- function(w, h, ...) {
    grobs <- lapply(quadas_graph(gca_quadas, ...)$layers, function(l) l$geom_params$grob)
    x <- Filter(function(g) inherits(g, "metadiagR_quadas_text"), grobs)[[1]]
    pdf(NULL, width = w, height = h); on.exit(dev.off())
    u <- min(w / diff(x$xr), h / diff(x$yr))            # inches in one row of the table
    grid::pushViewport(grid::viewport(width = grid::unit(u * diff(x$xr), "inches"),
                                      height = grid::unit(u * diff(x$yr), "inches")))
    ch <- grid::makeContent(x)$children
    wd <- function(label, size, face) vapply(label, function(l) grid::convertWidth(
      grid::grobWidth(grid::textGrob(l, gp = grid::gpar(fontsize = size, fontface = face))),
      "inches", TRUE), 1)
    s1 <- ch$studies$gp$fontsize
    c(rows = u - s1 / 72,
      names = (x$x_studies - x$xr[1]) * u - max(wd(x$studies$label, s1, "plain")),
      heads = diff(x$heads$x) * u - sum(wd(x$heads$label, ch$heads$gp$fontsize, "bold")) / 2)
  }
  for (z in list(c(5.3, 7.5), c(4, 3), c(7, 4.5), c(12, 12))) {
    expect_true(all(gap(z[1], z[2]) > -1e-6))
    expect_true(all(gap(z[1], z[2], tool = "QUADAS-3", language = "pt") > -1e-6))
  }
  # no character is lost in a PDF, also in Portuguese and when a judgement never occurs
  expect_silent(with_device(for (l in c("en", "pt")) {
    print(quadas_graph(gca_quadas, tool = "QUADAS-3", language = l))
    print(quadas_graph(q, language = l))
    print(quadas_graph(q, graph = 2, language = l))
  }))
})

test_that("the legend of the HSROC plot never covers the plot, also after a resize", {
  m <- meta_diag(gca_halo, "TP", "FP", "FN", "TN")
  share <- function(w, h) {
    pdf(NULL, width = w, height = h); on.exit(dev.off())
    par(pty = "s", mar = c(5, 5, 2, 2)); plot(0:1, 0:1, xaxs = "i", yaxs = "i")
    r <- .legend_fit("bottomright", legend = rep("Draws: average accuracy", 8), pch = 1)
    c(r$w, r$h)
  }
  for (z in c(2.6, 3.5, 5, 9)) expect_true(all(share(z, z) <= c(0.5, 0.42) + 1e-6))
  expect_silent({
    pdf(NULL, 3, 3); dev.control("enable"); plot_hsroc(m, legend = TRUE)
    p <- recordPlot(); dev.off(); pdf(NULL, 8, 8); replayPlot(p); dev.off()
  })
})
