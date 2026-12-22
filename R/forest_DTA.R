# Layout similar to Review Manager. All positions are in inches and the columns
# adapt to the text, so long study names do not overlap the counts.
# Optional arguments used by forest_threshold(): titles of the two measures, one
# threshold per panel, colour of each point, prediction intervals, foot notes and the
# limits of the shaded band. With "scale", rates are shown as numbers of patients
# (rate x scale); positions in the panels do not change.
.forest_revman <- function(authors, cnt, se, sp, summary, summary_label,
                           digits, cex, save_plot, res,
                           titles = c("Sensitivity", "Specificity"), thr = NULL,
                           cols = NULL, pred = NULL, foot = NULL,
                           band = NULL, band_style = "grey", scale = NULL) {
  P <- length(titles)                         # one or two panels
  N <- nrow(cnt)
  n.sum <- if (is.null(summary)) 0 else nrow(summary)
  n.pred <- if (is.null(pred)) 0 else 1
  rows <- N + n.sum + n.pred

  if (!is.null(save_plot)) {
    jpeg(paste0(save_plot, ".jpeg"), width = 28, height = 0.64 * (rows + 1) + 1.6 + 0.6 * length(foot[[1]]),
         units = "cm", res = res)
    on.exit(dev.off())
  } else {
    op <- par(mar = par("mar"), xpd = par("xpd"), pty = par("pty"))
    on.exit(par(op))
  }

  fmt <- function(m, K = 1) {
    # Round half up (0.625 -> 0.63), as Review Manager does
    m <- m * K
    f <- function(v) formatC(floor(v * 10^digits + 0.5 + 1e-9) / 10^digits,
                             format = "f", digits = digits)
    ifelse(is.na(m[, 1]), "Not estimable",
           paste0(f(m[, 1]), " [", f(m[, 2]), ", ", f(m[, 3]), "]"))
  }
  fmt_int <- function(v, K = 1) {
    v <- formatC(v * K, format = "f", digits = digits)
    paste0("[", v[1], ", ", v[2], "]")
  }
  if (n.sum > 0) {
    S1 <- summary[, 1:3, drop = FALSE]
    S2 <- summary[, 4:6, drop = FALSE]
    blank <- rep("", n.sum + n.pred)
  } else {
    S1 <- S2 <- matrix(numeric(0), 0, 3)
    summary_label <- blank <- character(0)
  }
  K <- if (is.null(scale)) rep(1, P) else scale
  # Text of each column; the first column is left-aligned, the others right-aligned
  tab <- list(Study = c(authors, summary_label, if (n.pred) "Prediction interval"),
              TP = c(cnt$tp, blank), FP = c(cnt$fp, blank),
              FN = c(cnt$fn, blank), TN = c(cnt$tn, blank),
              Sensitivity = c(fmt(se, K[1]), if (n.sum) fmt(S1, K[1]),
                              if (n.pred) fmt_int(pred[[1]], K[1])),
              Specificity = c(fmt(sp, K[P]), if (n.sum) fmt(S2, K[P]),
                              if (n.pred) fmt_int(pred[[2]], K[P])))
  tab <- tab[seq_len(5 + P)]
  names(tab)[5 + seq_len(P)] <- titles

  par(mar = c(0, 0, 0, 0), xpd = NA, pty = "m")
  plot.new()
  W <- par("pin")[1]; H <- par("pin")[2]
  plot.window(c(0, W), c(0, H), xaxs = "i", yaxs = "i")

  # Column widths; the text shrinks if the panels would get too narrow
  width <- function(cx) mapply(function(h, v)
    max(strwidth(c(h, v), units = "inches", cex = cx, font = 2)), names(tab), tab)
  gap <- 0.16; edge <- 0.10; panel.min <- 1.2; panel.gap <- 0.30
  text_total <- function(cx) sum(width(cx)) + gap * (4 + P) + edge
  need <- function(cx) text_total(cx) + P * (panel.min + panel.gap) + 0.15
  while (need(cex) > W && cex > 0.4) cex <- cex - 0.05
  if (need(cex) > W)
    warning("The plot window is too narrow; enlarge it or use 'save_plot'.", call. = FALSE)
  w <- width(cex)
  right <- edge + cumsum(w) + gap * (0:(4 + P))     # right edge of each column

  pw <- (W - right[5 + P] - P * panel.gap - 0.15) / P
  pw <- max(min(pw, if (P == 1) 4.5 else 2.6), 0.3)
  p1 <- right[5 + P] + panel.gap                  # start of the sensitivity panel
  p2 <- p1 + pw + panel.gap                   # start of the specificity panel

  # Rows, from top to bottom; the last space is for the axes
  h  <- min(0.27, (H - 0.55 - 0.2 * length(foot[[1]])) / (rows + 1))
  y  <- H - 0.12 - h * (seq_len(rows + 1) - 0.5)
  yh <- y[1]; y <- y[-1]

  font <- c(rep(1:2, c(N, n.sum)), rep(1, n.pred))
  text(edge, yh, "Study", adj = c(0, 0.5), font = 2, cex = cex)
  text(edge, y, tab$Study, adj = c(0, 0.5), cex = cex, font = font)
  for (j in 2:(5 + P)) {
    text(right[j], yh, names(tab)[j], adj = c(1, 0.5), font = 2, cex = cex)
    text(right[j], y, tab[[j]], adj = c(1, 0.5), cex = cex, font = font)
  }

  draw_panel <- function(x0, est, S, j) {
    title <- titles[j]
    at <- function(v) x0 + pw * v
    text(at(0.5), yh, title, font = 2, cex = cex)
    ya <- y[rows] - h * 0.65
    if (!is.null(band) && !is.null(band[[j]])) {       # unfavourable zone
      b <- at(band[[j]])
      if (band_style == "grey")
        rect(b[1], ya, b[2], yh - h * 0.5, col = "grey88", border = NA)
      else
        rect(b[1], ya, b[2], yh - h * 0.5, col = "grey60", border = NA,
             density = 12, angle = 45)
    }
    if (!is.null(thr) && !is.na(thr[j]))
      segments(at(thr[j]), yh - h * 0.5, at(thr[j]), ya, lty = 2, col = "grey40")
    i <- which(!is.na(est[, 1]))
    pcol <- if (is.null(cols)) rep("#0000B3", N) else cols[[j]]
    segments(at(est[i, 2]), y[i], at(est[i, 3]), y[i])
    points(at(est[i, 1]), y[i], pch = 15, col = pcol[i], cex = 1.3 * cex)
    # Summary estimate: diamond as wide as its confidence interval
    for (k in seq_len(n.sum)) {
      yk <- y[N + k]
      polygon(at(S[k, c(2, 1, 3, 1)]), yk + c(0, 1, 0, -1) * h * 0.28, col = "black")
    }
    # Axis from 0 to 1
    if (n.pred) {
      v <- at(pred[[j]])
      segments(v[1], y[rows], v[2], y[rows], lwd = 2, col = "grey30")
      segments(v, y[rows] - h * 0.18, v, y[rows] + h * 0.18, lwd = 2, col = "grey30")
    }
    tk <- if (is.null(scale)) seq(0, 1, 0.2) else pretty(c(0, K[j]), 5) / K[j]
    tk <- tk[tk <= 1 + 1e-9]
    segments(at(0), ya, at(1), ya)
    segments(at(tk), ya - 0.05, at(tk), ya + 0.05)
    text(at(tk), ya - 0.07, tk * K[j], adj = c(0.5, 1.1), cex = 0.9 * cex)
    for (k in seq_along(foot[[j]]))
      text(at(0.5), ya - 0.13 - 0.2 * k, foot[[j]][k], cex = 0.85 * cex,
           col = c("#0000B3", "#C44E00", "black")[k])
  }
  draw_panel(p1, se, S1, 1)
  if (P == 2) draw_panel(p2, sp, S2, 2)
  invisible(NULL)
}

#' Paired forest plot of sensitivity and specificity
#'
#' Exact (Clopper-Pearson) confidence intervals are used for each study.
#'
#' @param data A data frame with one row per 2x2 table.
#' @param study Vector with the study names (for example `data$Study`).
#' @param level Confidence level of the study intervals.
#' @param se.axis,sp.axis Kept for compatibility; they have no effect.
#' @param save_plot File name, without extension, to save the plot as JPEG. If
#'   `NULL`, the plot goes to the current device.
#' @param res Resolution of the saved file, in dpi.
#' @param summary Pooled estimates: an object returned by [meta_diag()] or
#'   [meta_diag_brms()], its
#'   `prob_sesp` element, or a matrix with one row per summary and six columns
#'   (sensitivity, lower, upper, specificity, lower, upper).
#' @param digits Number of decimal places.
#' @param summary_label Labels of the summary rows.
#' @param study.cex,summary.cex Text size of study and summary rows
#'   (`summary.cex` applies to `"classic"` only).
#' @param col.headers Column headers (`"classic"` only).
#' @param TP,FP,FN,TN Names of the columns with the counts, as character strings.
#' @param style `"classic"`, or `"revman"` for a layout similar to Review Manager.
#' @param Data Former name of `data`; still accepted.
#'
#' @return `NULL`, invisibly. Called for the plot.
#' @section Credits:
#' The interface and the `"classic"` layout follow the function `Forest()` of the
#' package \pkg{DTAplots}, by Ian Schiller and Nandini Dendukuri (GPL >= 2).
#'
#' @examples
#' m <- meta_diag(gca_halo, "TP", "FP", "FN", "TN")
#' forest_DTA(gca_halo, study = gca_halo$Study, style = "revman", summary = m)
#' @export
forest_DTA <- function(data, study = NULL, level = 0.95,
                       se.axis = NULL, sp.axis = NULL, save_plot = NULL, res = 90,
                       summary = NULL, digits = 2, summary_label = NULL,
                       study.cex = 1, summary.cex = 1.1,
                       col.headers = c("Study", "TP", "FP", "FN", "TN",
                                       "Sensitivity (95%-CI)", "Specificity (95%-CI)",
                                       "Sensitivity (95%-CI)", "Specificity (95%-CI)"),
                       TP = "TP", FP = "FP", FN = "FN", TN = "TN",
                       style = c("classic", "revman"), Data = NULL) {

  # the argument is now "data", as in the other functions.
  # "Data" (the original name) still works.
  if (missing(data)) data <- Data
  if (is.null(data)) stop("Please inform 'data'.", call. = FALSE)

  style <- match.arg(style)
  cnt <- .get_counts(data, TP, FP, FN, TN)
  N <- nrow(cnt)
  authors <- if (is.null(study)) paste("Study", seq_len(N)) else as.character(study)
  if (length(authors) != N) stop("'study' must have one name per row of 'data'.")

  # accept the output of meta_diag() directly
  if (!is.null(summary)) {
    if (is.list(summary) && !is.null(summary$prob_sesp)) summary <- summary$prob_sesp
    summary <- as.matrix(summary)
    if (all(dim(summary) == c(2, 3))) summary <- matrix(t(summary), nrow = 1)
    if (ncol(summary) != 6)
      stop("'summary' must be a meta_diag() object, its $prob_sesp, or have 6 columns.")
    if (is.null(summary_label))
      summary_label <- if (nrow(summary) == 1) "Summary" else
        paste("Summary", seq_len(nrow(summary)))
  }
  n.sum <- if (is.null(summary)) 0 else nrow(summary)

  # Clopper-Pearson (exact) intervals
  # a study without diseased (or non-diseased) patients gives NA, not an error
  se <- .exact_ci(cnt$tp, cnt$tp + cnt$fn, level)
  sp <- .exact_ci(cnt$tn, cnt$tn + cnt$fp, level)
  fmt <- function(m) {
    f <- function(v) formatC(v, format = "f", digits = digits)
    ifelse(is.na(m[, 1]), "not estimable",
           paste0(f(m[, 1]), " (", f(m[, 2]), "-", f(m[, 3]), ")"))
  }

  if (style == "revman") {
    .forest_revman(authors, cnt, se, sp, summary, summary_label, digits,
                   study.cex, save_plot, res)
    return(invisible(NULL))
  }

  # Horizontal layout
  n.char <- max(nchar(authors))
  X <- if (n.char <= 15) 0 else round(n.char / 10)
  x <- c(1.5, c(3.5, 4.5, 5.5, 6.5, 7.5, 11, 14.5, 18, 21.5) + X)
  y.2 <- N + 1.5 + 2 * n.sum

  # graphical parameters are really restored, and the file is always closed
  if (!is.null(save_plot)) {
    jpeg(paste0(save_plot, ".jpeg"), width = 30 + X, height = N + 2.5 + 2 * n.sum,
         units = "cm", res = res)
    on.exit(dev.off())
  } else {
    op <- par(mar = par("mar"), pty = par("pty"))
    on.exit(par(op))
  }

  # pty = "m" undoes the square region left by plot_hsroc()
  par(mar = c(2.1, 0.1, 0.1, 0.1), pty = "m")
  plot(c(x[1], x[10]), c(0, y.2), type = "n", xlab = "", ylab = "",
       xaxs = "i", yaxs = "i", axes = FALSE, frame.plot = FALSE)

  # One estimate with its interval; panel 8 = sensitivity, 9 = specificity
  draw_ci <- function(est, y, panel, pch, col, lwd) {
    if (is.na(est[1])) return(invisible())
    pos <- x[panel] + (x[panel + 1] - 0.5 - x[panel]) * est
    lines(pos[2:3], c(y, y), lwd = lwd)
    points(pos[1], y, pch = pch, cex = 1.5, col = col)
  }

  se.txt <- fmt(se); sp.txt <- fmt(sp)
  for (i in seq_len(N)) {
    y <- n.sum + N + 1 - i            # first study at the top
    lab <- c(authors[i], cnt$tp[i], cnt$fp[i], cnt$fn[i], cnt$tn[i], se.txt[i], sp.txt[i])
    text(x[1:7], y, labels = lab, pos = 4, cex = study.cex)
    draw_ci(se[i, ], y, 8, 15, "blue", 1)
    draw_ci(sp[i, ], y, 9, 15, "blue", 1)
  }

  # Header
  y.h <- N + n.sum + 1
  text(x[seq_along(col.headers)], y.h, labels = col.headers, pos = 4, cex = 1, font = 2)
  segments(x[1], y.h - 0.3, x[10], y.h - 0.3, lwd = 1)

  # Axes from 0 to 1
  ticks <- seq(0, 1, by = 0.2)
  for (p in 8:9)
    axis(1, at = seq(x[p], x[p + 1] - 0.5, length.out = 6), labels = ticks, cex.axis = 0.8)

  # Summary lines
  for (i in seq_len(n.sum)) {
    s1 <- summary[i, 1:3]; s2 <- summary[i, 4:6]
    text(x[c(1, 6, 7)], i, labels = c(summary_label[i], fmt(t(s1)), fmt(t(s2))),
         pos = 4, cex = summary.cex)
    draw_ci(s1, i, 8, 16, "black", 2.25)
    draw_ci(s2, i, 9, 16, "black", 2.25)
  }
  invisible(NULL)
}


# -------------------------------------------------------------------------
# COMPARISON OF DIAGNOSTIC TESTS
# -------------------------------------------------------------------------
