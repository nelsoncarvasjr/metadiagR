#' Consequences of testing a hypothetical cohort
#'
#' Turns summary sensitivity and specificity into the expected numbers of true
#' positives, false positives, true negatives and false negatives in a cohort (1000
#' people by default), and draws a test consequence graphic.
#'
#' @param object An object returned by [meta_diag()] or [meta_diag_brms()]. Use `NULL`
#'   to give `sens` and `spec` directly.
#' @param prevalence Prevalence (pre-test probability) of the condition, between 0
#'   and 1. More than one value is allowed.
#' @param n Size of the cohort.
#' @param sens,spec Sensitivity and specificity, used only when `object` is `NULL`.
#' @param test,condition,population,setting Texts for the graphic: index test, target
#'   condition, people tested and setting (for example, `"primary care"`). They can
#'   be given here or in `plot()`.
#' @param implications Named vector with the implications of `TP`, `FP`, `TN` and
#'   `FN`. If `NULL`, that column is not drawn.
#'
#' @details
#' The numbers are expected counts, not a random simulation: running the function
#' again gives the same result. The intervals reflect only the uncertainty of the
#' summary sensitivity and specificity; the prevalence is taken as known. Those of
#' the predictive values come from the intervals of the likelihood ratios. Use a
#' prevalence that is plausible for the setting, and preferably more than one.
#'
#' @return An object of class `test_consequences`, a list with `counts` and
#'   `predictive_values` (data frames with one block per prevalence).
#'
#' @references
#' Whiting P, Davenport C (2018). Understanding test accuracy research: a test
#' consequence graphic. \emph{Diagnostic and Prognostic Research}, 2, 2.
#' \doi{10.1186/s41512-017-0023-0}
#'
#' @examples
#' m <- meta_diag(gca_halo, "TP", "FP", "FN", "TN")
#' r <- test_consequences(
#'   m, prevalence = 0.40,
#'   test = "Doppler ultrasound", condition = "giant cell arteritis",
#'   population = "patients", setting = "rheumatology clinic",
#'   implications = c(TP = "Start appropriate treatment",
#'                    FP = "Unnecessary treatment and its adverse effects",
#'                    TN = "Avoid unnecessary treatment",
#'                    FN = "Delayed treatment, with risk of visual loss"))
#' r
#' plot(r)
#'
#' # Several prevalences, and values typed by hand
#' test_consequences(m, prevalence = c(0.1, 0.4))
#' test_consequences(NULL, prevalence = 0.1, sens = 0.67, spec = 0.837)
#' @export
test_consequences <- function(object, prevalence, n = 1000, sens = NULL, spec = NULL,
                              test = NULL, condition = NULL, population = NULL,
                              setting = NULL, implications = NULL) {
  .check_implications(implications)
  if (!is.numeric(prevalence) || anyNA(prevalence) || any(prevalence <= 0 | prevalence >= 1))
    stop("'prevalence' must be between 0 and 1 (for example, 0.10).", call. = FALSE)
  if (!is.numeric(n) || length(n) != 1 || n < 1) stop("'n' must be one positive number.")

  if (is.null(object)) {
    ok <- function(x) is.numeric(x) && length(x) == 1 && x >= 0 && x <= 1
    if (!ok(sens) || !ok(spec))
      stop("Give 'object', or both 'sens' and 'spec' between 0 and 1.", call. = FALSE)
    se <- c(sens, NA, NA)
    sp <- c(spec, NA, NA)
    lrp <- c(sens / (1 - spec), NA, NA)
    lrn <- c((1 - sens) / spec, NA, NA)
  } else {
    if (is.null(object$prob_sesp))
      stop("'object' must come from meta_diag() or meta_diag_brms().", call. = FALSE)
    se <- unlist(object$prob_sesp["Sens", ])
    sp <- unlist(object$prob_sesp["Spec", ])
    lrp <- unlist(object$diag_measures["LR+", ])
    lrn <- unlist(object$diag_measures["LR-", ])
  }

  one <- function(prev) {
    # Rounded so that the four numbers always add up to n
    d  <- round(n * prev)
    nd <- n - d
    TP <- round(d * se)
    TN <- round(nd * sp)
    data.frame(prevalence = prev, result = c("TP", "FN", "TN", "FP"),
               rbind(TP, (d - TP)[c(1, 3, 2)], TN, (nd - TN)[c(1, 3, 2)]))
  }
  counts <- do.call(rbind, lapply(prevalence, one))
  names(counts)[3:5] <- c("number", "lci", "uci")
  rownames(counts) <- NULL

  pv <- function(prev) {
    odds <- prev / (1 - prev)
    ppv <- odds * lrp / (1 + odds * lrp)
    ppv[is.nan(ppv)] <- 1                       # specificity of exactly 1
    npv <- 1 / (1 + odds * lrn)
    data.frame(prevalence = prev, measure = c("PPV", "NPV"),
               rbind(ppv, npv[c(1, 3, 2)]))
  }
  values <- do.call(rbind, lapply(prevalence, pv))
  names(values)[3:5] <- c("estimate", "lci", "uci")
  rownames(values) <- NULL

  out <- list(counts = counts, predictive_values = values, n = n,
              sens = unname(se), spec = unname(sp),
              labels = list(test = test, condition = condition, population = population,
                            setting = setting, implications = implications))
  class(out) <- "test_consequences"
  out
}

.check_implications <- function(x) {
  if (!is.null(x) && !all(c("TP", "FP", "TN", "FN") %in% names(x)))
    stop("'implications' must have the names TP, FP, TN and FN.", call. = FALSE)
}

#' @rdname test_consequences
#' @param x An object returned by `test_consequences()`.
#' @param ... Not used.
#' @export
print.test_consequences <- function(x, ...) {
  drop_na <- function(d) if (all(is.na(d$lci))) d[setdiff(names(d), c("lci", "uci"))] else d
  cat("Expected results in", x$n, "people tested\n")
  cat(sprintf("(sensitivity = %.3f, specificity = %.3f)\n\n", x$sens[1], x$spec[1]))
  print(drop_na(x$counts), row.names = FALSE)
  cat("\nPredictive values:\n")
  v <- drop_na(x$predictive_values)
  v[-(1:2)] <- round(v[-(1:2)], 3)
  print(v, row.names = FALSE)
  invisible(x)
}

#' @rdname test_consequences
#' @param which Which prevalence to draw, when there is more than one.
#' @param language `"en"` or `"pt"`.
#' @param show_ci Show the 95% intervals of the numbers?
#' @param cex Text size.
#' @param save_plot,res File name without extension, to save as JPEG, and resolution.
#' @export
plot.test_consequences <- function(x, test = NULL, condition = NULL, population = NULL,
                                   setting = NULL, implications = NULL, which = 1,
                                   language = c("en", "pt"), show_ci = TRUE, cex = 1,
                                   save_plot = NULL, res = 150, ...) {
  language <- match.arg(language)
  en <- language == "en"
  tr <- function(a, b) if (en) a else b
  # Texts given here have priority over those given in test_consequences()
  if (is.null(test))         test         <- x$labels$test
  if (is.null(condition))    condition    <- x$labels$condition
  if (is.null(population))   population   <- x$labels$population
  if (is.null(setting))      setting      <- x$labels$setting
  if (is.null(implications)) implications <- x$labels$implications
  .check_implications(implications)
  if (is.null(test))       test       <- tr("Index test", "Teste \u00edndice")
  if (is.null(condition))  condition  <- tr("the condition", "a condi\u00e7\u00e3o")
  if (is.null(population)) population <- tr("people", "pessoas")

  prevs <- unique(x$counts$prevalence)
  if (!which %in% seq_along(prevs)) stop("'which' is out of range.", call. = FALSE)
  d <- x$counts[x$counts$prevalence == prevs[which], ]
  rownames(d) <- d$result

  if (!is.null(save_plot)) {
    jpeg(paste0(save_plot, ".jpeg"), width = 28, height = 17, units = "cm", res = res)
    on.exit(dev.off())
  } else {
    op <- par(mar = par("mar"), pty = par("pty"), xpd = par("xpd"))
    on.exit(par(op))
  }
  par(mar = c(0, 0, 0, 0), pty = "m", xpd = NA)
  plot.new()
  n.col <- if (is.null(implications)) 3 else 4
  plot.window(c(0, n.col), c(0, 1), xaxs = "i", yaxs = "i")

  hw <- 0.41                                   # half width of the boxes
  xc <- seq_len(n.col) - 0.5
  yc <- c(TP = 0.80, FP = 0.59, TN = 0.36, FN = 0.15)
  hh <- 0.088
  green <- "#D9E5BE"; red <- "#F7A79E"

  # Splits a text in lines that fit the box
  wrap <- function(s, cx, font = 1) {
    words <- strsplit(s, " ")[[1]]
    out <- character(0); cur <- words[1]
    for (w in words[-1]) {
      if (strwidth(paste(cur, w), cex = cx, font = font) <= 2 * hw * 0.94) cur <- paste(cur, w)
      else { out <- c(out, cur); cur <- w }
    }
    c(out, cur)
  }
  # Box with centred lines; the text shrinks if necessary
  box_text <- function(xm, ym, txt, font = rep(1, length(txt)), fill = "white", h = hh) {
    rect(xm - hw, ym - h, xm + hw, ym + h, col = fill)
    cx <- cex
    repeat {
      l <- Map(function(s, f) wrap(s, cx, f), txt, font)
      f <- rep(font, lengths(l)); l <- unlist(l)
      step <- strheight("Mg", cex = cx) * 1.5
      fits <- step * length(l) <= 2 * h * 0.96 &&
        max(strwidth(l, cex = cx, font = 2)) <= 2 * hw * 0.98
      if (fits || cx < 0.35) break
      cx <- cx * 0.95
    }
    y <- ym + step * ((length(l) - 1) / 2 - (seq_along(l) - 1))
    for (i in seq_along(l)) text(xm, y[i], l[i], cex = cx, font = f[i])
  }
  branch <- function(x1, y1, x2, ys) {         # connector between columns
    xm <- (x1 + hw + x2 - hw) / 2
    segments(x1 + hw, y1, xm, y1)
    segments(xm, min(ys, y1), xm, max(ys, y1))
    segments(xm, ys, x2 - hw, ys)
  }

  heads <- c(tr("Hypothetical cohort", "Coorte hipot\u00e9tica"),
             tr("Test result", "Resultado do teste"),
             tr("Actual diagnosis", "Diagn\u00f3stico real"),
             tr("Implications", "Implica\u00e7\u00f5es"))[seq_len(n.col)]
  text(xc, 0.945, heads, font = 2, cex = 1.15 * cex)

  num <- function(v) format(v, big.mark = tr(",", "."), decimal.mark = tr(".", ","),
                            trim = TRUE, scientific = FALSE)
  pct <- function(v) paste0(sub("\\.", tr(".", ","), format(round(100 * v, 1))), "%")
  npos <- d["TP", "number"] + d["FP", "number"]
  nneg <- d["TN", "number"] + d["FN", "number"]
  ypos <- mean(yc[c("TP", "FP")]); yneg <- mean(yc[c("TN", "FN")])
  y0 <- (ypos + yneg) / 2

  branch(xc[1], y0, xc[2], c(ypos, yneg))
  branch(xc[2], ypos, xc[3], yc[c("TP", "FP")])
  branch(xc[2], yneg, xc[3], yc[c("TN", "FN")])

  box_text(xc[1], y0, c(paste(num(x$n), population),
                        paste(tr("tested with", "teste aplicado:"), test),
                        paste0(tr("Prevalence: ", "Preval\u00eancia: "), pct(prevs[which])),
                        if (!is.null(setting)) paste0(tr("Setting: ", "Contexto: "), setting)),
           font = c(2, 1, 1, if (!is.null(setting)) 1))
  box_text(xc[2], ypos, c(tr("Positive", "Positivo"), paste(num(npos), population),
                          paste(tr("test suggests", "o teste indica"), condition)),
           font = c(1, 2, 1))
  box_text(xc[2], yneg, c(tr("Negative", "Negativo"), paste(num(nneg), population),
                          paste(tr("test does not suggest", "o teste n\u00e3o indica"), condition)),
           font = c(1, 2, 1))

  name <- c(TP = tr("True positives", "Verdadeiros positivos"),
            FP = tr("False positives", "Falsos positivos"),
            TN = tr("True negatives", "Verdadeiros negativos"),
            FN = tr("False negatives", "Falsos negativos"))
  has <- c(TP = tr("with", "com"), FP = tr("without", "sem"),
           TN = tr("without", "sem"), FN = tr("with", "com"))
  for (r in names(yc)) {
    v <- d[r, ]
    pos <- r %in% c("TP", "FP")
    tot <- if (pos) npos else nneg
    share <- if (tot > 0) paste0(pct(v$number / tot), " ",
      if (pos) tr("of the positive results", "dos resultados positivos")
      else tr("of the negative results", "dos resultados negativos"))
    ci <- if (show_ci && !is.na(v$lci))
      sprintf(tr("95%% interval: %s to %s", "Intervalo de 95%%: %s a %s"), num(v$lci), num(v$uci))
    fill <- if (r %in% c("TP", "TN")) green else red
    box_text(xc[3], yc[r], c(name[[r]], num(v$number), paste(has[[r]], condition), share, ci),
             font = c(1, 2, 1, 1, if (!is.null(ci)) 1), fill = fill)
    if (n.col == 4) {
      segments(xc[3] + hw, yc[r], xc[4] - hw, yc[r])
      box_text(xc[4], yc[r], implications[[r]], fill = fill)
    }
  }
  text(0.09, 0.022, adj = c(0, 0.5), cex = 0.7 * cex, col = "grey30",
       paste0(tr("Sensitivity ", "Sensibilidade "), pct(x$sens[1]),
              tr("; specificity ", "; especificidade "), pct(x$spec[1]),
              tr(". Graphic based on Whiting and Davenport (2018).",
                 ". Gr\u00e1fico baseado em Whiting e Davenport (2018).")))
  invisible(x)
}
