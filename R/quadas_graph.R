#' Risk of bias and applicability plots for QUADAS-2 and QUADAS-3
#'
#' Draws the judgements of each study ("traffic light" plot) or the percentage of
#' studies with each judgement by domain (summary plot).
#'
#' @param data A data frame with one row per study (or per accuracy estimate, in
#'   QUADAS-3): a column with the study names, four columns with the risk of bias and
#'   three with the applicability concerns, in the order of the tool.
#'   \itemize{
#'     \item QUADAS-2: patient selection, index test, reference standard, flow and timing;
#'       then patient selection, index test, reference standard.
#'     \item QUADAS-3: participants, index test, target condition, analysis; then
#'       participants, index test, target condition.
#'   }
#'   Judgements may be written in English or Portuguese, in upper or lower case: `"Low"`,
#'   `"High"`, `"Unclear"`, `"Insufficient information"`, `"Baixo"`, `"Alto"`,
#'   `"Incerto"`, or the symbols `+`, `-` and `?`. Anything else gives an error.
#' @param tool `"QUADAS-2"` or `"QUADAS-3"`.
#' @param graph `1` or `"traffic"` for the judgements of each study; `2` or `"summary"` for
#'   the percentages.
#' @param language `"en"` or `"pt"`.
#' @param study Name of the column with the study names. By default `Study` or, if it does
#'   not exist, the first column.
#' @param overall Add the overall judgements? Only for QUADAS-3, where the default is
#'   `TRUE`. They follow the rule of the tool: high if any domain is high, low if all are
#'   low, and insufficient information otherwise.
#' @param palette `"classic"` (green, yellow and red) or `"colorblind"`.
#' @param text_size Largest size of the text, in points. In the traffic light plot the text
#'   gets smaller when the window is small, so that nothing overlaps.
#'
#' @return A `ggplot` object, which can be modified or saved with `ggplot2::ggsave()`.
#'
#' @references
#' Whiting PF, Rutjes AWS, Westwood ME, et al. (2011). QUADAS-2: a revised tool for the
#' quality assessment of diagnostic accuracy studies. \emph{Annals of Internal Medicine},
#' 155, 529-536.
#'
#' Whiting PF, Tomlinson E, Rutjes AWS, et al. (2026). QUADAS-3: a revised tool for the
#' quality assessment of diagnostic test accuracy studies. \emph{Annals of Internal
#' Medicine}, 179, 548-555. \doi{10.7326/ANNALS-25-02104}
#'
#' @examples
#' quadas_graph(gca_quadas)
#' quadas_graph(gca_quadas, graph = "summary")
#' quadas_graph(gca_quadas, graph = "summary", language = "pt")
#' @export
quadas_graph <- function(data, tool = c("QUADAS-2", "QUADAS-3"), graph = 1,
                         language = c("en", "pt"), study = NULL,
                         overall = tool == "QUADAS-3",
                         palette = c("classic", "colorblind"), text_size = 11) {
  tool <- match.arg(tool)
  language <- match.arg(language)
  palette <- match.arg(palette)
  graph <- match.arg(as.character(graph), c("1", "2", "traffic", "summary"))
  if (overall && tool == "QUADAS-2")
    stop("'overall' is available only for QUADAS-3.", call. = FALSE)
  en <- language == "en"

  data <- as.data.frame(data, stringsAsFactors = FALSE)
  if (is.null(study)) study <- if ("Study" %in% names(data)) "Study" else names(data)[1]
  if (!study %in% names(data)) stop("Column not found in 'data': ", study, call. = FALSE)
  J <- data[setdiff(names(data), study)]
  if (ncol(J) != 7)
    stop("Besides the study names, 'data' must have exactly 7 columns of judgements ",
         "(4 of risk of bias and 3 of applicability); it has ", ncol(J), ".", call. = FALSE)
  labels <- as.character(data[[study]])
  J <- as.data.frame(lapply(J, .read_judgement, labels = labels), stringsAsFactors = FALSE)

  dom <- if (tool == "QUADAS-2") {
    if (en) c("Patient selection", "Index test", "Reference standard", "Flow and timing")
    else c("Sele\u00e7\u00e3o dos pacientes", "Teste \u00edndice",
           "Padr\u00e3o de refer\u00eancia", "Fluxo e tempo")
  } else {
    if (en) c("Participants", "Index test", "Target condition", "Analysis")
    else c("Participantes", "Teste \u00edndice", "Condi\u00e7\u00e3o-alvo", "An\u00e1lise")
  }
  group <- if (en) c("Risk of bias", "Applicability concerns")
           else c("Risco de vi\u00e9s", "Preocupa\u00e7\u00f5es com aplicabilidade")
  bias <- J[1:4]
  appl <- J[5:7]
  dom_bias <- dom
  dom_appl <- dom[1:3]
  if (overall) {
    worst <- function(d) apply(d, 1, function(v) {
      if (any(v == "high", na.rm = TRUE)) "high"
      else if (anyNA(v)) NA_character_
      else if (all(v == "low")) "low" else "unclear"
    })
    bias$overall <- worst(bias)
    appl$overall <- worst(appl)
    all_txt <- if (en) "Overall" else "Geral"
    dom_bias <- c(dom_bias, all_txt)
    dom_appl <- c(dom_appl, all_txt)
  }
  nb <- length(dom_bias)
  na <- length(dom_appl)
  k <- nrow(J)
  long <- data.frame(
    row = rep(seq_len(k), nb + na),
    group = factor(rep(group, c(nb, na) * k), levels = group),
    domain = rep(c(dom_bias, dom_appl), each = k),
    pos = rep(c(seq_len(nb), nb + 0.6 + seq_len(na)), each = k),
    judgement = factor(c(unlist(bias), unlist(appl)), levels = c("low", "unclear", "high")),
    stringsAsFactors = FALSE)
  if (anyNA(long$judgement)) {
    warning(sum(is.na(long$judgement)), " missing judgement(s): blank in the plot and ",
            "excluded from the percentages.", call. = FALSE)
    long <- long[!is.na(long$judgement), ]
  }

  unclear_txt <- if (tool == "QUADAS-2") { if (en) "Unclear" else "Incerto" }
                 else { if (en) "Insufficient information" else "Informa\u00e7\u00e3o insuficiente" }
  key <- c(low = if (en) "Low" else "Baixo", unclear = unclear_txt,
           high = if (en) "High" else "Alto")
  cols <- if (palette == "classic") c(low = "#02C100", unclear = "#E2DF07", high = "#BF0000")
          else c(low = "#0072B2", unclear = "#F0E442", high = "#D55E00")
  .data <- rlang::.data
  # limits, drop and show.legend = TRUE below: the legend is right even when a judgement never occurs
  fill <- ggplot2::scale_fill_manual(values = cols, limits = names(cols), labels = key,
                                     drop = FALSE, name = NULL)

  if (graph %in% c("1", "traffic")) {
    long$y <- k + 1 - long$row
    a <- seq(0, 2 * pi, length.out = 41)[-41]
    circle <- data.frame(
      id = rep(seq_len(nrow(long)), each = 40),
      x = rep(long$pos, each = 40) + 0.37 * cos(a),
      y = rep(long$y, each = 40) + 0.37 * sin(a),
      judgement = rep(long$judgement, each = 40))
    grid <- expand.grid(x = c(seq_len(nb), nb + 0.6 + seq_len(na)), y = seq_len(k))
    # "+" and "-" are drawn as bars in the units of the table: they follow the size of the
    # window, and do not depend on the fonts of a PDF
    s <- 0.17; w <- 0.045
    hz <- long[long$judgement != "unclear", ]
    vt <- long[long$judgement == "low", ]
    signs <- data.frame(xmin = c(hz$pos - s, vt$pos - w), xmax = c(hz$pos + s, vt$pos + w),
                        ymin = c(hz$y - w, vt$y - s), ymax = c(hz$y + w, vt$y + s))
    un <- long[long$judgement == "unclear", ]
    # Space for the names, in units of the table (one row = 1)
    room <- function(v) 0.6 + 0.34 * max(nchar(v))
    xc <- c(seq_len(nb), nb + 0.6 + seq_len(na))
    xr <- c(0.5 - room(labels), max(xc) + 1.1)
    yr <- c(-1.2, k + 0.5 + room(dom_bias))
    texts <- grid::gTree(
      studies = data.frame(label = labels, y = k + 1 - seq_len(k)), x_studies = 0.3,
      domains = data.frame(label = c(dom_bias, dom_appl), x = xc), y_domains = k + 0.7,
      unclear = un[c("pos", "y")],
      heads = data.frame(label = c(group[1], sub(" ", "\n", group[2])),
                         x = c((nb + 1) / 2, nb + 0.6 + (na + 1) / 2),
                         width = c(nb, na) + 0.5, stringsAsFactors = FALSE),
      xr = xr, yr = yr, size = text_size, cl = "metadiagR_quadas_text")
    return(
      ggplot2::ggplot() +
        ggplot2::geom_tile(ggplot2::aes(.data$x, .data$y), data = grid, fill = "white",
                           colour = "grey85", linewidth = 0.3) +
        ggplot2::geom_polygon(ggplot2::aes(.data$x, .data$y, group = .data$id,
                                           fill = .data$judgement), data = circle,
                              show.legend = TRUE) +
        ggplot2::geom_rect(ggplot2::aes(xmin = .data$xmin, xmax = .data$xmax,
                                        ymin = .data$ymin, ymax = .data$ymax),
                           data = signs, fill = "black") +
        ggplot2::annotation_custom(texts) +
        fill +
        ggplot2::coord_fixed(xlim = xr, ylim = yr, expand = FALSE, clip = "off") +
        ggplot2::theme_void(base_size = text_size) +
        ggplot2::theme(legend.position = "bottom",
                       plot.margin = ggplot2::margin(6, 6, 6, 6),
                       plot.background = ggplot2::element_rect(fill = "white", colour = NA)))
  }

  # Percentages
  tab <- as.data.frame(table(judgement = long$judgement, domain = long$domain,
                             group = long$group), stringsAsFactors = FALSE)
  total <- stats::ave(tab$Freq, tab$domain, tab$group, FUN = sum)
  tab <- tab[total > 0, ]
  tab$pct <- tab$Freq / total[total > 0]
  tab$judgement <- factor(tab$judgement, levels = c("high", "unclear", "low"))
  tab$domain <- factor(tab$domain, levels = rev(dom_bias))
  tab$group <- factor(tab$group, levels = group)
  ggplot2::ggplot(tab, ggplot2::aes(.data$pct, .data$domain, fill = .data$judgement)) +
    ggplot2::geom_col(width = 0.7, colour = "black", linewidth = 0.3, show.legend = TRUE) +
    fill +
    ggplot2::facet_wrap(ggplot2::vars(.data$group), nrow = 1) +
    ggplot2::scale_x_continuous(labels = function(v) paste0(100 * v, "%"),
                                expand = ggplot2::expansion(c(0, 0.03))) +
    ggplot2::theme_minimal(base_size = text_size) +
    ggplot2::theme(axis.title = ggplot2::element_blank(),
                   axis.text = ggplot2::element_text(colour = "black", size = text_size),
                   axis.line.x = ggplot2::element_line(linewidth = 0.4),
                   axis.ticks.x = ggplot2::element_line(linewidth = 0.4),
                   panel.grid = ggplot2::element_blank(),
                   panel.spacing.x = ggplot2::unit(1.5, "lines"),
                   strip.text = ggplot2::element_text(face = "bold", size = 1.05 * text_size),
                   legend.position = "bottom",
                   plot.background = ggplot2::element_rect(fill = "white", colour = NA))
}

# All the texts of the traffic light plot. The font size is calculated when the plot is
# drawn: at most "size", and smaller when needed, so that nothing overlaps in small windows.
#' @exportS3Method grid::makeContent
makeContent.metadiagR_quadas_text <- function(x) {
  unit_in <- grid::convertWidth(grid::unit(1, "npc"), "inches", TRUE) / diff(x$xr)
  X <- function(v) grid::unit((v - x$xr[1]) / diff(x$xr), "npc")
  Y <- function(v) grid::unit((v - x$yr[1]) / diff(x$yr), "npc")
  width_at <- function(label, size, face = "plain") max(vapply(label, function(l)
    grid::convertWidth(grid::grobWidth(grid::textGrob(
      l, gp = grid::gpar(fontsize = size, fontface = face))), "inches", TRUE), numeric(1)))
  # Largest size that fits one row, and the space reserved for the longest text
  fit <- function(label, room, face = "plain") {
    s <- min(x$size, 0.68 * unit_in * 72)
    # measured again after each step, because some devices (as pdf) round the font size
    while (s > 1 && width_at(label, s, face) > room * unit_in) s <- 0.97 * s
    s
  }
  s1 <- min(fit(x$studies$label, x$x_studies - x$xr[1]),
            fit(x$domains$label, x$yr[2] - x$y_domains))
  s2 <- min(x$size, fit(x$heads$label[1], x$heads$width[1], "bold"),
            fit(x$heads$label[2], x$heads$width[2], "bold"))
  kids <- list(
    grid::textGrob(x$studies$label, X(x$x_studies), Y(x$studies$y), just = c("right", "centre"),
                   gp = grid::gpar(fontsize = s1), name = "studies"),
    grid::textGrob(x$domains$label, X(x$domains$x), Y(x$y_domains), rot = 90,
                   just = c("left", "centre"), gp = grid::gpar(fontsize = s1), name = "domains"),
    grid::textGrob(x$heads$label, X(x$heads$x), Y(0.3), vjust = 1, name = "heads",
                   gp = grid::gpar(fontsize = s2, fontface = "bold", lineheight = 0.95)))
  if (nrow(x$unclear) > 0)
    kids <- c(kids, list(grid::textGrob("?", X(x$unclear$pos), Y(x$unclear$y), name = "unclear",
      gp = grid::gpar(fontsize = 0.62 * unit_in * 72, fontface = "bold"))))
  grid::setChildren(x, do.call(grid::gList, kids))
}

# Reads judgements written in different ways; an unknown text is an error, never blank
.read_judgement <- function(x, labels) {
  v <- tolower(trimws(as.character(x)))
  v <- gsub("\u00e7", "c", gsub("\u00e3", "a", v))
  v <- sub("^(low|high|unclear) (risk|concern|concerns)( of bias)?$", "\\1", v)
  v <- sub("^(baixo|alto|incerto) risco$", "\\1", sub("^risco ", "", v))
  key <- c(low = "low", "+" = "low", baixo = "low", baixa = "low",
           high = "high", "-" = "high", "\u2212" = "high", alto = "high", alta = "high",
           unclear = "unclear", "?" = "unclear", incerto = "unclear", incerta = "unclear",
           "insufficient information" = "unclear", ii = "unclear",
           "informacao insuficiente" = "unclear")
  v[v %in% c("", "na")] <- NA
  out <- unname(key[v])
  bad <- which(is.na(out) & !is.na(v))
  if (length(bad))
    stop("Judgement not recognised: \"", x[bad[1]], "\" (", labels[bad[1]],
         "). Use Low, High or Unclear.", call. = FALSE)
  out
}
