# Static group-examination views ------------------------------------------

utils::globalVariables(c(
  "display", "display_alpha", "display_group", "feature",
  "influence_energy", "metric_label", "review_label", "review_status",
  "subject", "surprise_energy", "validity_concern", "value", "x", "y",
  "column", "label_x", "label_y", "label_hjust", "rank_display",
  "gain_display", "contrast", "estimand", "assay", "label_vjust",
  "label_colour", "gain_text", "x_value", "y_value"
))

# Presentation constants shared by the static views. Colours are semantic
# (review flag, data-validity flag, reference lines); typography, grid and
# background are inherited from the active ggplot2 theme so that a caller's
# theme_set() applies.
.examination_colours <- list(
  review = "#D74A21",
  none = "white",
  insufficient = "grey80",
  outline = "grey30",
  validity = "#1F4E79",
  reference = "grey55",
  primary = "#AE1703",
  secondary = "#1F4E79"
)

.examination_review_fill <- function() {
  c(
    none = .examination_colours$none,
    review = .examination_colours$review,
    insufficient = .examination_colours$insufficient
  )
}

.examination_theme <- function() {
  ggplot2::theme(
    panel.grid.minor = ggplot2::element_blank(),
    plot.title.position = "plot",
    plot.caption.position = "plot",
    plot.caption = ggplot2::element_text(hjust = 0),
    legend.position = "bottom",
    legend.justification = "left",
    legend.box = "vertical",
    legend.box.just = "left",
    legend.title = ggplot2::element_text(size = ggplot2::rel(0.85)),
    legend.text = ggplot2::element_text(size = ggplot2::rel(0.85)),
    legend.spacing.y = ggplot2::unit(2, "pt"),
    legend.margin = ggplot2::margin(0, 0, 0, 0),
    legend.box.spacing = ggplot2::unit(6, "pt")
  )
}

# Capitalize the first letter of every sentence. Review reasons are composed
# from fragments (for example a component name after "met."), so a sentence
# can otherwise begin in lower case.
.examination_sentence_case <- function(text) {
  text <- sub("^([a-z])", "\\U\\1", text, perl = TRUE)
  gsub("([.!?]\\s+)([a-z])", "\\1\\U\\2", text, perl = TRUE)
}

# Place point labels next to their points. For each label, try eight
# directions (right, left, above, below and the diagonals) at one to four
# steps from the point, and keep the position whose approximate text box
# covers the fewest other points and already placed labels, stays inside the
# panel, and is closest to its point. Positions more than one step away get a
# leader line (`label_leader = TRUE`) so that the label still points at its
# mark. `points` holds every plotted point (columns x_value, y_value, and
# optionally panel). `char_width` and `line_height` give the approximate size
# of one character as fractions of the x and y spans; callers set them from
# the expected panel size so that the text box matches what is drawn.
.examination_label_layout <- function(data, xrange, yrange, points = data,
                                      char_width = 0.022, line_height = 0.06) {
  data$label_x <- numeric(nrow(data))
  data$label_y <- numeric(nrow(data))
  data$label_hjust <- numeric(nrow(data))
  data$label_vjust <- numeric(nrow(data))
  data$label_leader <- logical(nrow(data))
  if (!nrow(data)) return(data)
  span_x <- diff(xrange)
  if (!is.finite(span_x) || span_x <= 0) span_x <- 1
  span_y <- diff(yrange)
  if (!is.finite(span_y) || span_y <= 0) span_y <- 1
  dx <- 2 * char_width * span_x
  dy <- 0.8 * line_height * span_y
  margin_x <- char_width * span_x
  margin_y <- 0.4 * line_height * span_y
  # Direction: x step, y step, hjust, vjust. The first four are preferred.
  directions <- list(
    right = c(1, 0, 0, 0.5), left = c(-1, 0, 1, 0.5),
    above = c(0, 1, 0.5, 0), below = c(0, -1, 0.5, 1),
    upper_right = c(0.7, 0.7, 0, 0), upper_left = c(-0.7, 0.7, 1, 0),
    lower_right = c(0.7, -0.7, 0, 1), lower_left = c(-0.7, -0.7, 1, 1)
  )
  placed <- list()
  for (i in seq_len(nrow(data))) {
    x0 <- data$x_value[i]
    y0 <- data$y_value[i]
    width <- char_width * span_x * nchar(as.character(data$review_label[i]))
    height <- line_height * span_y
    panel_i <- if (!is.null(data$panel)) data$panel[i] else NA
    same_panel <- if (!is.null(points$panel) && !is.null(data$panel)) {
      points$panel == panel_i
    } else {
      rep(TRUE, nrow(points))
    }
    px <- points$x_value[same_panel]
    py <- points$y_value[same_panel]
    others <- Filter(function(box) identical(box$panel, panel_i), placed)
    best <- NULL
    best_cost <- Inf
    for (step in 1:4) {
      for (k in seq_along(directions)) {
        d <- directions[[k]]
        ax <- x0 + step * d[1L] * dx
        ay <- y0 + step * d[2L] * dy
        left <- ax - d[3L] * width
        bottom <- ay - d[4L] * height
        box <- c(left, left + width, bottom, bottom + height)
        hits <- sum(
          px >= box[1L] - margin_x & px <= box[2L] + margin_x &
            py >= box[3L] - margin_y & py <= box[4L] + margin_y,
          na.rm = TRUE
        )
        overlaps <- sum(vapply(others, function(other) {
          box[1L] < other$box[2L] && box[2L] > other$box[1L] &&
            box[3L] < other$box[4L] && box[4L] > other$box[3L]
        }, logical(1)))
        crossings <- if (step > 1L) {
          .examination_leader_crossings(
            x0, y0, ax, ay, px, py,
            unit_x = char_width * span_x / 0.07,
            unit_y = line_height * span_y / 0.15
          )
        } else {
          0
        }
        outside <- box[1L] < xrange[1L] - 0.02 * span_x ||
          box[2L] > xrange[2L] + 0.02 * span_x ||
          box[3L] < yrange[1L] - 0.04 * span_y ||
          box[4L] > yrange[2L] + 0.08 * span_y
        cost <- 3 * hits + 3 * overlaps + 3 * crossings + 4 * outside +
          1.5 * (step - 1) +
          if (k > 4L) 0.25 else 0.01 * k
        if (cost < best_cost) {
          best_cost <- cost
          best <- list(anchor = c(ax, ay, d[3L], d[4L]), box = box, step = step)
        }
      }
    }
    data$label_x[i] <- best$anchor[1L]
    data$label_y[i] <- best$anchor[2L]
    data$label_hjust[i] <- best$anchor[3L]
    data$label_vjust[i] <- best$anchor[4L]
    data$label_leader[i] <- best$step > 1L
    placed[[length(placed) + 1L]] <- list(panel = panel_i, box = best$box)
  }
  data
}

# Number of other points whose marker lies within about 0.09 inch of the
# leader segment from (x0, y0) to (x1, y1). `unit_x` and `unit_y` are the
# data units per inch on each axis.
.examination_leader_crossings <- function(x0, y0, x1, y1, px, py, unit_x, unit_y) {
  sx <- (x1 - x0) / unit_x
  sy <- (y1 - y0) / unit_y
  qx <- (px - x0) / unit_x
  qy <- (py - y0) / unit_y
  length2 <- sx^2 + sy^2
  if (!is.finite(length2) || length2 <= 0) return(0)
  t <- pmin(1, pmax(0, (qx * sx + qy * sy) / length2))
  distance <- sqrt((qx - t * sx)^2 + (qy - t * sy)^2)
  own <- abs(qx) < 1e-9 & abs(qy) < 1e-9
  sum(distance < 0.09 & !own, na.rm = TRUE)
}

# Leader segments from each point to its label anchor, for labels placed more
# than one step away; NULL when no label needs one.
.examination_leader_layer <- function(labelled) {
  leaders <- labelled[labelled$label_leader %in% TRUE, , drop = FALSE]
  if (!nrow(leaders)) return(NULL)
  ggplot2::geom_segment(
    data = leaders,
    ggplot2::aes(x = x_value, y = y_value, xend = label_x, yend = label_y),
    inherit.aes = FALSE,
    colour = "grey55",
    linewidth = 0.3
  )
}

# Wrap a plot caption to a width that fits a 7-inch figure.
.examination_wrap_caption <- function(pieces, width = 88L) {
  paste(
    unlist(lapply(pieces, function(piece) strwrap(piece, width = width))),
    collapse = "\n"
  )
}

# Reader-facing names for diagnostic modes. Unknown modes fall back to the
# identifier with underscores replaced by spaces.
.examination_mode_labels <- function(mode) {
  mode <- as.character(mode)
  known <- c(
    exact = "exact deletion",
    tau2_fixed_full = "analytic deletion, \u03c4\u00b2 fixed at the full fit",
    tau2_refit_exact = "exact refit, \u03c4\u00b2 re-estimated",
    tau2_deleted_exact = "exact refit, \u03c4\u00b2 re-estimated",
    observed = "observed",
    descriptive = "descriptive"
  )
  out <- unname(known[mode])
  missing <- is.na(out)
  out[missing] <- gsub("_", " ", mode[missing], fixed = TRUE)
  out
}

# Reader-facing names for estimands. A model-matrix coefficient such as
# "grouppatient" is split into the formula variable and the factor level it
# encodes ("group: patient"); interaction terms are joined with a multiplication sign.
# Names that cannot be matched to a formula variable are returned unchanged.
.examination_estimand_labels <- function(x, estimand) {
  estimand <- as.character(estimand)
  formula <- x$cohort$formula %||% x$config$formula
  variables <- tryCatch(
    all.vars(stats::as.formula(formula)),
    error = function(e) character()
  )
  variables <- variables[order(-nchar(variables))]
  subject_data <- x$subject_data %||% data.frame()
  label_term <- function(term) {
    if (term %in% variables) return(term)
    for (variable in variables) {
      if (!startsWith(term, variable)) next
      level <- substring(term, nchar(variable) + 1L)
      values <- subject_data[[variable]]
      levels <- if (is.factor(values)) levels(values) else unique(as.character(values))
      if (nzchar(level) && level %in% levels) return(paste0(variable, ": ", level))
    }
    term
  }
  vapply(estimand, function(name) {
    if (is.na(name)) return(NA_character_)
    terms <- strsplit(name, ":", fixed = TRUE)[[1L]]
    paste(vapply(terms, label_term, character(1)), collapse = " \u00d7 ")
  }, character(1), USE.NAMES = FALSE)
}

# Short reason labels placed next to subjects under review.
.examination_source_labels <- function(source) {
  source <- as.character(source)
  known <- c(
    quality = "data validity",
    surprise = "surprise",
    influence = "influence"
  )
  out <- unname(known[source])
  out[is.na(out)] <- "review"
  out
}

.validate_gds_examination <- function(x) {
  if (!inherits(x, "gds_examination")) {
    stop("x must be a gds_examination.", call. = FALSE)
  }
  invisible(x)
}

.require_examination_plotting <- function() {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop(
      "Static group-examination plots require the suggested ggplot2 package.",
      call. = FALSE
    )
  }
}

#' Plot a group examination
#'
#' The default action plane places model surprise on the horizontal axis and
#' influence on the requested group estimand on the vertical axis. Secondary
#' views show subject-by-diagnostic summaries or the residual geometry. When
#' `subject` is supplied, the retained observed, expected, predictive-residual,
#' and deletion maps are shown for that subject.
#'
#' @param x A `gds_examination`.
#' @param subject Optional retained subject ID. Supplying it selects the linked
#'   subject view regardless of `type`.
#' @param type One of `"action"`, `"heatmap"`, or `"embedding"`.
#' @param contrast Optional contrast subset.
#' @param estimand Optional estimand subset.
#' @param group_by Optional column in `subject_data` mapped to point shape.
#' @param assays Optional selected-subject assays to display.
#' @param slice Optional one-based axial slice for voxel-space subject maps.
#' @param ... Reserved for future plot controls.
#'
#' @return A `ggplot` object.
#' @examples
#' if (requireNamespace("ggplot2", quietly = TRUE)) {
#'   set.seed(1)
#'   g <- as_gds(
#'     list(beta = array(rnorm(30), c(5, 6, 1)), var = array(0.2, c(5, 6, 1))),
#'     subjects = paste0("s", 1:6), contrasts = "c1"
#'   )
#'   exam <- examine_group(g, method = "fixed")
#'   p <- plot(exam)
#'   inherits(p, "ggplot")
#' }
#' @export
plot.gds_examination <- function(x,
                                 subject = NULL,
                                 type = c("action", "heatmap", "embedding"),
                                 contrast = NULL,
                                 estimand = NULL,
                                 group_by = NULL,
                                 assays = NULL,
                                 slice = NULL,
                                 ...) {
  .validate_gds_examination(x)
  .require_examination_plotting()
  if (!is.null(subject)) {
    return(.plot_examination_subject(
      x,
      subject = subject,
      contrast = contrast,
      estimand = estimand,
      assays = assays,
      slice = slice
    ))
  }
  type <- match.arg(type)
  switch(
    type,
    action = .plot_examination_action(
      x, contrast = contrast, estimand = estimand, group_by = group_by
    ),
    heatmap = .plot_examination_heatmap(
      x, contrast = contrast, estimand = estimand
    ),
    embedding = .plot_examination_embedding(x, group_by = group_by)
  )
}

.examination_select_values <- function(requested, available, name) {
  available <- unique(as.character(available))
  if (is.null(requested)) return(available)
  requested <- as.character(requested)
  unknown <- setdiff(requested, available)
  if (length(unknown)) {
    stop("Unknown ", name, ": ", paste(unknown, collapse = ", "), ".", call. = FALSE)
  }
  requested
}

.examination_screening_estimands <- function(x) {
  data <- x$estimand_data
  if ("ranking_stage" %in% names(data)) {
    data <- data[data$ranking_stage == "screening", , drop = FALSE]
  }
  data
}

.examination_action_data <- function(x,
                                     contrast = NULL,
                                     estimand = NULL,
                                     group_by = NULL) {
  contrasts <- .examination_select_values(
    contrast, x$contrast_data$contrast, "contrast"
  )
  influence <- .examination_screening_estimands(x)
  estimands <- .examination_select_values(
    estimand, influence$estimand, "estimand"
  )
  surprise <- x$contrast_data[
    x$contrast_data$contrast %in% contrasts,
    c(
      "subject", "contrast", "surprise_energy", "tail_extent",
      "surprise_eligible_n", "surprise_status", "surprise_stability",
      "zero_intercept_gain", "gain_status"
    ),
    drop = FALSE
  ]
  influence <- influence[
    influence$contrast %in% contrasts & influence$estimand %in% estimands,
    c(
      "subject", "contrast", "estimand", "mode", "influence_energy",
      "max_abs_delta_stat", "eligible_n", "status", "stability", "stable"
    ),
    drop = FALSE
  ]
  out <- merge(
    surprise,
    influence,
    by = c("subject", "contrast"),
    all = TRUE,
    sort = FALSE
  )
  out <- merge(out, x$subject_data, by = "subject", all.x = TRUE, sort = FALSE)
  out$available <- is.finite(out$surprise_energy) &
    is.finite(out$influence_energy) &
    out$surprise_status == "available" & out$status == "available"
  out$validity_concern <- factor(
    ifelse(
      !is.na(out$review_source) & out$review_source == "quality",
      "validity concern",
      "no validity concern"
    ),
    levels = c("no validity concern", "validity concern")
  )
  out$review_label <- ifelse(out$review_status == "review", out$subject, NA_character_)
  out$display_stability <- pmin(out$surprise_stability, out$stability, na.rm = TRUE)
  out$display_stability[!is.finite(out$display_stability)] <- NA_real_
  out$display_alpha <- ifelse(
    is.finite(out$display_stability),
    0.25 + 0.75 * pmax(0, pmin(1, out$display_stability)),
    0.35
  )
  if (!is.null(group_by)) {
    if (!is.character(group_by) || length(group_by) != 1L ||
        !group_by %in% names(out)) {
      stop("group_by must name one subject_data column.", call. = FALSE)
    }
    group_value <- as.character(out[[group_by]])
    group_value[is.na(group_value)] <- "(missing)"
    out$display_group <- factor(group_value)
  } else {
    out$display_group <- factor("cohort")
  }
  attr(out, "group_by") <- group_by
  out
}

.examination_empty_plot <- function(title, message, caption = NULL) {
  ggplot2::ggplot(data.frame(x = 0, y = 0), ggplot2::aes(x = x, y = y)) +
    ggplot2::annotate("text", x = 0, y = 0, label = message, colour = "grey40") +
    ggplot2::labs(title = title, caption = caption) +
    ggplot2::theme_void() +
    ggplot2::theme(
      plot.title.position = "plot",
      plot.caption = ggplot2::element_text(hjust = 0)
    )
}

# Provenance footnote for the static views, in reader-facing words. Counts of
# unavailable points are printed only when there are some.
.examination_caption <- function(data, embedding = NULL, n_features = NULL,
                                 collapse = " | ") {
  available <- data$available %||% rep(TRUE, nrow(data))
  modes <- unique(stats::na.omit(data$mode %||% character()))
  eligible <- c(
    data$surprise_eligible_n %||% numeric(),
    data$eligible_n %||% numeric()
  )
  eligible <- eligible[is.finite(eligible)]
  eligible_text <- if (length(eligible)) {
    span <- if (min(eligible) == max(eligible)) {
      format(min(eligible))
    } else {
      paste0(min(eligible), "\u2013", max(eligible))
    }
    total <- if (length(n_features) == 1L && is.finite(n_features)) {
      paste0(" of ", n_features)
    } else {
      ""
    }
    paste0("eligible features: ", span, total)
  }
  pieces <- c(
    if (length(modes)) {
      paste0("Influence mode: ", paste(.examination_mode_labels(modes), collapse = "; "))
    },
    eligible_text,
    if (sum(!available) > 0L) paste0("unavailable points: ", sum(!available))
  )
  if (!is.null(embedding)) {
    pieces <- c(
      pieces,
      paste0("residual geometry captured energy: ",
             formatC(100 * embedding$captured_energy, digits = 1, format = "f"), "%")
    )
  }
  if (is.null(collapse)) return(pieces)
  paste(pieces, collapse = collapse)
}

# Footnote for the action plane: the influence mode on its own line (it can
# be long), then the review gates with the remaining provenance pieces.
.examination_action_footnote <- function(pieces, surprise_gate, influence_gate) {
  is_mode <- startsWith(pieces, "Influence mode: ")
  gates <- paste0(
    "Filled points: under review | dashed lines: review gates (surprise ",
    format(surprise_gate), ", influence ", format(influence_gate), ")"
  )
  .examination_wrap_caption(c(
    pieces[is_mode],
    paste(c(gates, pieces[!is_mode]), collapse = " | ")
  ))
}

# Secondary axes that carry one break each, at the surprise and influence
# review gates, labelled with the gate name and value. A gate that is not
# configured gets no secondary axis.
.examination_gate_axes <- function(surprise_gate, influence_gate) {
  gate_axis <- function(gate, text) {
    if (length(gate) != 1L || !is.finite(gate)) return(ggplot2::waiver())
    ggplot2::sec_axis(
      ~., breaks = gate, labels = paste(text, format(gate)), name = NULL
    )
  }
  list(
    ggplot2::scale_x_continuous(sec.axis = gate_axis(surprise_gate, "surprise gate")),
    ggplot2::scale_y_continuous(sec.axis = gate_axis(influence_gate, "influence\ngate"))
  )
}

.plot_examination_action <- function(x,
                                     contrast = NULL,
                                     estimand = NULL,
                                     group_by = NULL) {
  data <- .examination_action_data(x, contrast, estimand, group_by)
  shown <- data[data$available, , drop = FALSE]
  if (!nrow(shown)) {
    return(.examination_empty_plot(
      "Group examination: action plane",
      "Surprise or influence is unavailable for this selection.",
      .examination_caption(data, n_features = x$cohort$n_samples)
    ))
  }
  surprise_gate <- x$config$control$review$surprise$energy_threshold
  influence_gate <- x$config$control$review$influence$energy_threshold
  xrange <- range(c(shown$surprise_energy, surprise_gate), finite = TRUE)
  yrange <- range(c(shown$influence_energy, influence_gate), finite = TRUE)
  # Direct labels replace the review and data-validity legends: each subject
  # under review is named with the source of its review status, and the most
  # influential subject for each estimand is named in grey. A subject under
  # review for surprise or influence is labelled only in the panels where it
  # passes that gate (its point stays filled elsewhere); data-validity and
  # other subject-level reasons are labelled in every panel.
  labelled <- shown[!is.na(shown$review_label), , drop = FALSE]
  shows_reason <- ifelse(
    labelled$review_source %in% "surprise",
    labelled$surprise_energy >= (surprise_gate %||% -Inf),
    ifelse(
      labelled$review_source %in% "influence",
      labelled$influence_energy >= (influence_gate %||% -Inf),
      TRUE
    )
  )
  shows_reason[is.na(shows_reason)] <- FALSE
  keep <- shows_reason | !labelled$subject %in% labelled$subject[shows_reason]
  labelled <- labelled[keep, , drop = FALSE]
  labelled$review_label <- if (nrow(labelled)) {
    paste0(labelled$subject, " \u00b7 ", .examination_source_labels(labelled$review_source))
  } else {
    character()
  }
  labelled$label_colour <- rep("grey10", nrow(labelled))
  top <- do.call(rbind, lapply(split(shown, shown$estimand), function(rows) {
    rows[which.max(rows$influence_energy), , drop = FALSE]
  }))
  top <- top[is.na(top$review_label), , drop = FALSE]
  if (nrow(top)) {
    top$review_label <- paste0(top$subject, " \u00b7 largest influence")
    top$label_colour <- rep("grey35", nrow(top))
    labelled <- rbind(labelled, top)
  }
  labelled$x_value <- labelled$surprise_energy
  labelled$y_value <- labelled$influence_energy
  labelled$panel <- paste(labelled$contrast, labelled$estimand)
  multi_estimand <- length(unique(shown$estimand)) > 1L
  n_cols <- length(unique(shown$contrast))
  n_rows <- if (multi_estimand) length(unique(shown$estimand)) else 1L
  # Approximate panel size (inches) in a 7 x 4.5 inch figure, used to size
  # label boxes in data units.
  panel_width <- 5.9 / n_cols
  panel_height <- 3 / n_rows
  labelled <- .examination_label_layout(
    labelled, xrange, yrange,
    points = data.frame(
      x_value = shown$surprise_energy,
      y_value = shown$influence_energy,
      panel = paste(shown$contrast, shown$estimand)
    ),
    char_width = 0.07 / panel_width,
    line_height = 0.15 / panel_height
  )
  estimand_labeller <- function(value) {
    vapply(
      .examination_estimand_labels(x, value),
      function(text) paste(strwrap(text, 14), collapse = "\n"),
      character(1)
    )
  }
  p <- ggplot2::ggplot(
    shown,
    ggplot2::aes(
      x = surprise_energy,
      y = influence_energy,
      fill = review_status,
      shape = display_group
    )
  ) +
    ggplot2::geom_vline(
      xintercept = surprise_gate,
      colour = .examination_colours$reference, linetype = "dashed",
      linewidth = 0.45
    ) +
    ggplot2::geom_hline(
      yintercept = influence_gate,
      colour = .examination_colours$reference, linetype = "dashed",
      linewidth = 0.45
    ) +
    .examination_leader_layer(labelled) +
    ggplot2::geom_point(
      size = 3, stroke = 1, colour = .examination_colours$outline, na.rm = TRUE
    ) +
    ggplot2::geom_text(
      data = labelled,
      ggplot2::aes(
        x = label_x, y = label_y, label = review_label,
        hjust = label_hjust, vjust = label_vjust, colour = label_colour
      ),
      inherit.aes = FALSE,
      show.legend = FALSE,
      size = 3.5,
      na.rm = TRUE
    ) +
    ggplot2::scale_colour_identity() +
    ggplot2::scale_fill_manual(
      values = .examination_review_fill(),
      labels = c(none = "not under review", review = "under review", insufficient = "insufficient data"),
      drop = TRUE
    ) +
    ggplot2::scale_shape_manual(values = rep(21:25, length.out = nlevels(shown$display_group))) +
    # The review gates are named where their dashed lines meet the panel
    # edge (top for surprise, right for influence), so they need no legend
    # and never collide with points or labels.
    .examination_gate_axes(surprise_gate, influence_gate) +
    ggplot2::coord_cartesian(clip = "off") +
    ggplot2::guides(
      # Filled points are named by their direct labels and the footnote.
      fill = "none",
      shape = if (is.null(attr(data, "group_by"))) {
        "none"
      } else {
        ggplot2::guide_legend(
          order = 2, nrow = 1,
          override.aes = list(fill = "white", colour = .examination_colours$outline)
        )
      }
    ) +
    ggplot2::labs(
      title = "Group examination: action plane",
      subtitle = "Unexpectedness and influence are separate review signals",
      x = "Model surprise (capped residual energy)",
      y = "Group influence (capped deletion-statistic energy)",
      fill = NULL,
      shape = .examination_sentence_case(attr(data, "group_by") %||% NULL),
      caption = .examination_action_footnote(
        .examination_caption(data, n_features = x$cohort$n_samples, collapse = NULL),
        surprise_gate, influence_gate
      )
    ) +
    .examination_theme() +
    ggplot2::theme(
      legend.box = "horizontal", legend.spacing.x = ggplot2::unit(1.2, "lines"),
      strip.placement = "outside",
      axis.text.x.top = ggplot2::element_text(colour = "grey35", size = ggplot2::rel(0.85)),
      axis.text.y.right = ggplot2::element_text(colour = "grey35", size = ggplot2::rel(0.85), hjust = 0),
      axis.ticks.x.top = ggplot2::element_blank(),
      axis.ticks.y.right = ggplot2::element_blank(),
      # Gate labels only: no rule on the secondary sides.
      axis.line.x.top = ggplot2::element_blank(),
      axis.line.y.right = ggplot2::element_blank()
    )
  if (n_cols > 1L || multi_estimand) {
    # Shared (fixed) scales so that the gate lines and positions can be
    # compared across contrasts and estimands.
    p <- p + ggplot2::facet_grid(
      rows = if (multi_estimand) ggplot2::vars(estimand) else NULL,
      cols = ggplot2::vars(contrast),
      labeller = ggplot2::labeller(estimand = estimand_labeller),
      scales = "fixed"
    ) +
      ggplot2::theme(
        strip.text.y = ggplot2::element_text(angle = 0, hjust = 0),
        panel.spacing.x = ggplot2::unit(1.5, "lines")
      )
  }
  p
}

.metric_percentile <- function(value) {
  value <- as.numeric(value)
  out <- rep(NA_real_, length(value))
  ok <- is.finite(value)
  if (!any(ok)) return(out)
  if (sum(ok) == 1L || diff(range(value[ok])) == 0) {
    out[ok] <- 0
  } else {
    out[ok] <- (rank(value[ok], ties.method = "average") - 1) / (sum(ok) - 1)
  }
  out
}

.examination_heatmap_data <- function(x, contrast = NULL, estimand = NULL) {
  contrasts <- .examination_select_values(contrast, x$contrast_data$contrast, "contrast")
  influence <- .examination_screening_estimands(x)
  estimands <- .examination_select_values(estimand, influence$estimand, "estimand")
  rows <- list()
  index <- 1L
  for (contrast_name in contrasts) {
    cd <- x$contrast_data[x$contrast_data$contrast == contrast_name, , drop = FALSE]
    rows[[index]] <- data.frame(
      subject = cd$subject,
      contrast = contrast_name,
      estimand = NA_character_,
      metric = "model surprise",
      metric_label = paste(contrast_name, "model surprise", sep = " / "),
      value = cd$surprise_energy,
      display = .metric_percentile(cd$surprise_energy),
      status = cd$surprise_status,
      mode = "predictive",
      stable = cd$surprise_stability,
      stringsAsFactors = FALSE
    )
    index <- index + 1L
    gain_display <- tanh(cd$zero_intercept_gain - 1)
    rows[[index]] <- data.frame(
      subject = cd$subject,
      contrast = contrast_name,
      estimand = NA_character_,
      metric = "map gain",
      metric_label = paste(contrast_name, "map gain minus one", sep = " / "),
      value = cd$zero_intercept_gain,
      display = gain_display,
      status = cd$gain_status,
      mode = "predictive",
      stable = cd$surprise_stability,
      stringsAsFactors = FALSE
    )
    index <- index + 1L
    for (estimand_name in estimands) {
      ed <- influence[
        influence$contrast == contrast_name & influence$estimand == estimand_name,
        , drop = FALSE
      ]
      rows[[index]] <- data.frame(
        subject = ed$subject,
        contrast = contrast_name,
        estimand = estimand_name,
        metric = "group influence",
        metric_label = paste(
          contrast_name, estimand_name, "group influence", sep = " / "
        ),
        value = ed$influence_energy,
        display = .metric_percentile(ed$influence_energy),
        status = ed$status,
        mode = ed$mode,
        stable = ed$stability,
        stringsAsFactors = FALSE
      )
      index <- index + 1L
    }
  }
  out <- do.call(rbind, rows)
  subject_order <- x$subject_data$subject[
    order(-x$subject_data$review_priority, x$subject_data$subject, na.last = TRUE)
  ]
  out$subject <- factor(out$subject, levels = subject_order)
  out$metric_label <- factor(out$metric_label, levels = rev(unique(out$metric_label)))
  out
}

.examination_heatmap_column <- function(metric, estimand_label) {
  ifelse(
    metric == "model surprise",
    "Surprise",
    ifelse(
      metric == "map gain",
      "Map\ngain",
      paste0("Influence\n", estimand_label)
    )
  )
}

# Two horizontal colour bars with titles above them. ggplot2 3.5.0 moved
# colour-bar sizing and title placement into the theme.
.examination_colourbar_guides <- function() {
  if (utils::packageVersion("ggplot2") >= "3.5.0") {
    list(
      ggplot2::guides(
        fill = ggplot2::guide_colourbar(order = 1),
        colour = ggplot2::guide_colourbar(order = 2)
      ),
      ggplot2::theme(
        legend.title.position = "top",
        legend.key.width = ggplot2::unit(2.2, "lines"),
        legend.key.height = ggplot2::unit(0.6, "lines")
      )
    )
  } else {
    ggplot2::guides(
      fill = ggplot2::guide_colourbar(
        order = 1, title.position = "top", barwidth = 11, barheight = 0.6
      ),
      colour = ggplot2::guide_colourbar(
        order = 2, title.position = "top", barwidth = 11, barheight = 0.6
      )
    )
  }
}

.plot_examination_heatmap <- function(x, contrast = NULL, estimand = NULL) {
  data <- .examination_heatmap_data(x, contrast, estimand)
  available <- is.finite(data$display) & data$status == "available"
  if (!any(available)) {
    return(.examination_empty_plot(
      "Subject by diagnostic heatmap",
      "The selected summaries are unavailable."
    ))
  }
  data$display[!available] <- NA_real_
  # Subjects run down the page in review-priority order (highest first);
  # diagnostics run across, grouped by contrast.
  data$subject <- factor(data$subject, levels = rev(levels(data$subject)))
  data$column <- .examination_heatmap_column(
    data$metric, .examination_estimand_labels(x, data$estimand)
  )
  data$column <- factor(data$column, levels = unique(data$column))
  data$contrast <- factor(data$contrast, levels = unique(data$contrast))
  is_gain <- data$metric == "map gain"
  ranks <- data[!is_gain, , drop = FALSE]
  ranks$rank_display <- ranks$display
  # Gain is drawn on a linear signed scale centred on unit gain. The limits
  # are symmetric about 1, so the breaks are evenly spaced and include 0;
  # values beyond the limits are drawn at the end colour and still printed.
  gain_limits <- c(-1, 3)
  gains <- data[is_gain, , drop = FALSE]
  gains$gain_display <- ifelse(
    is.finite(gains$display),
    pmin(pmax(gains$value, gain_limits[1L]), gain_limits[2L]),
    NA_real_
  )
  gains$gain_text <- ifelse(
    is.finite(gains$gain_display), sprintf("%.2f", gains$value), ""
  )
  gains$text_colour <- ifelse(
    is.finite(gains$gain_display) & abs(gains$gain_display - 1) > 1.2,
    "white", "grey15"
  )
  modes <- unique(stats::na.omit(data$mode[data$metric == "group influence"]))
  ggplot2::ggplot(data, ggplot2::aes(x = column, y = subject)) +
    ggplot2::geom_tile(
      data = ranks,
      ggplot2::aes(fill = rank_display)
    ) +
    ggplot2::geom_tile(
      data = gains,
      ggplot2::aes(
        colour = gain_display,
        fill = ggplot2::after_scale(colour)
      )
    ) +
    ggplot2::geom_tile(fill = NA, colour = "grey85", linewidth = 0.25) +
    ggplot2::geom_text(
      data = gains,
      ggplot2::aes(label = gain_text),
      colour = gains$text_colour,
      size = 3.5
    ) +
    ggplot2::scale_fill_gradient(
      low = "white", high = "grey25",
      limits = c(0, 1), breaks = c(0, 1),
      labels = c("lowest", "highest"),
      na.value = "grey92",
      name = "Rank among subjects"
    ) +
    ggplot2::scale_colour_gradient2(
      low = .examination_colours$secondary, mid = "white",
      high = .examination_colours$primary,
      midpoint = 1, limits = gain_limits,
      breaks = seq(gain_limits[1L], gain_limits[2L]),
      oob = function(v, range) pmin(pmax(v, range[1L]), range[2L]),
      na.value = "grey92",
      name = "Map gain (1 = unit gain)"
    ) +
    ggplot2::scale_x_discrete(position = "top") +
    ggplot2::facet_grid(
      cols = ggplot2::vars(contrast),
      scales = "free_x",
      space = "free_x"
    ) +
    .examination_colourbar_guides() +
    ggplot2::labs(
      title = "Subject by contrast and estimand",
      subtitle = "Surprise and influence as ranks; map gain on its own signed scale",
      x = NULL,
      y = NULL,
      caption = .examination_wrap_caption(c(
        "Subjects ordered by review priority (highest at top). Ranks discard magnitude.",
        if (length(modes)) paste0(
          "Influence mode: ", paste(.examination_mode_labels(modes), collapse = "; ")
        ),
        if (sum(!available) > 0L) paste0("Unavailable cells: ", sum(!available), ".")
      ))
    ) +
    .examination_theme() +
    # Both colour bars sit together at the bottom left, side by side, so
    # that neither reads as belonging to one contrast panel.
    ggplot2::theme(
      panel.grid = ggplot2::element_blank(),
      axis.ticks = ggplot2::element_blank(),
      axis.line = ggplot2::element_blank(),
      legend.box = "horizontal",
      legend.spacing.x = ggplot2::unit(3, "lines"),
      strip.placement = "outside"
    )
}

.plot_examination_embedding <- function(x, group_by = NULL) {
  embedding <- x$embedding
  coordinates <- embedding$coordinates %||% data.frame()
  dimensions <- grep("^dimension", names(coordinates), value = TRUE)
  if (!identical(embedding$status, "available") || !length(dimensions)) {
    return(.examination_empty_plot(
      "Model-adjusted residual geometry",
      paste0("Residual geometry is ", embedding$status %||% "unavailable", ".")
    ))
  }
  data <- merge(coordinates, x$subject_data, by = "subject", all.x = TRUE, sort = FALSE)
  data$x <- data[[dimensions[1L]]]
  data$y <- if (length(dimensions) >= 2L) data[[dimensions[2L]]] else 0
  data$review_label <- ifelse(data$review_status == "review", data$subject, NA_character_)
  if (!is.null(group_by)) {
    if (!is.character(group_by) || length(group_by) != 1L || !group_by %in% names(data)) {
      stop("group_by must name one subject_data column.", call. = FALSE)
    }
    group_value <- as.character(data[[group_by]])
    group_value[is.na(group_value)] <- "(missing)"
    data$display_group <- factor(group_value)
  } else {
    data$display_group <- factor("cohort")
  }
  explained <- embedding$explained_energy
  shown_dims <- seq_len(min(2L, length(explained)))
  labels <- paste0(
    "Residual dimension ", shown_dims,
    c(" (", "\n(")[shown_dims],
    formatC(100 * explained[shown_dims], digits = 1, format = "f"), "%)"
  )
  if (length(labels) == 1L) labels <- c(labels, "No second retained dimension")
  # Equal units on both axes (distances are comparable), with limits chosen
  # so that the panel is never flatter than about 2.4:1 and every point and
  # label has room inside it.
  xlim <- range(c(0, data$x), finite = TRUE)
  ylim <- range(c(0, data$y), finite = TRUE)
  xlim <- xlim + c(-0.06, 0.06) * max(diff(xlim), 1e-8)
  ylim <- ylim + c(-0.15, 0.15) * max(diff(ylim), 1e-8)
  min_height <- diff(xlim) / 2.4
  if (diff(ylim) < min_height) ylim <- mean(ylim) + c(-0.5, 0.5) * min_height
  # Subject IDs only: the action plane names the review source, and short
  # labels fit beside their points in a crowded residual cloud.
  labelled <- data[!is.na(data$review_label), , drop = FALSE]
  labelled$x_value <- labelled$x
  labelled$y_value <- labelled$y
  # A 6-inch-wide panel: one character is about 0.07 in, one line 0.15 in.
  panel_width <- 6
  panel_height <- panel_width * diff(ylim) / diff(xlim)
  labelled <- .examination_label_layout(
    labelled, xlim, ylim,
    points = data.frame(x_value = data$x, y_value = data$y),
    char_width = 0.07 / panel_width,
    line_height = 0.15 / panel_height
  )
  plotted <- paste0(
    if (length(shown_dims) > 1L) "Plotted dimensions 1-2 capture " else
      "Plotted dimension 1 captures ",
    formatC(100 * sum(explained[shown_dims]), digits = 1, format = "f"),
    "% of residual energy"
  )
  ggplot2::ggplot(
    data,
    ggplot2::aes(x = x, y = y, shape = display_group)
  ) +
    ggplot2::geom_hline(yintercept = 0, colour = "grey80", linewidth = 0.3) +
    ggplot2::geom_vline(xintercept = 0, colour = "grey80", linewidth = 0.3) +
    .examination_leader_layer(labelled) +
    ggplot2::geom_point(
      ggplot2::aes(fill = review_status), colour = .examination_colours$outline,
      size = 3, stroke = 0.9
    ) +
    ggplot2::geom_text(
      data = labelled,
      ggplot2::aes(
        x = label_x, y = label_y, label = review_label,
        hjust = label_hjust, vjust = label_vjust
      ),
      inherit.aes = FALSE,
      show.legend = FALSE,
      size = 3.5
    ) +
    ggplot2::scale_fill_manual(
      values = .examination_review_fill(),
      labels = c(none = "not under review", review = "under review", insufficient = "insufficient data"),
      drop = TRUE
    ) +
    ggplot2::scale_shape_manual(values = rep(21:25, length.out = nlevels(data$display_group))) +
    ggplot2::coord_equal(xlim = xlim, ylim = ylim, expand = FALSE, clip = "off") +
    ggplot2::guides(
      # Filled points are named by their labels and the footnote.
      fill = "none",
      shape = if (is.null(group_by)) {
        "none"
      } else {
        ggplot2::guide_legend(
          order = 2, nrow = 1,
          override.aes = list(fill = "white", colour = .examination_colours$outline)
        )
      }
    ) +
    ggplot2::labs(
      title = "Model-adjusted residual geometry",
      subtitle = "A navigational low-rank view, not a subject classification",
      x = labels[1L],
      y = labels[2L],
      fill = NULL,
      shape = .examination_sentence_case(group_by %||% NULL),
      # Coordinate stability is reported in x$embedding$coordinates, not
      # here: it depends on split geometry and can vary in the second decimal.
      caption = .examination_wrap_caption(paste0(
        "Filled points: under review. ",
        plotted, ". Captured residual energy at sketch rank ",
        embedding$sketch_rank, ": ",
        formatC(100 * embedding$captured_energy, digits = 1, format = "f"), "%."
      ))
    ) +
    .examination_theme() +
    ggplot2::theme(legend.box = "horizontal", legend.spacing.x = ggplot2::unit(1.2, "lines"))
}

.examination_subject_assays <- function(x,
                                        estimand = NULL,
                                        requested_assays = NULL) {
  available <- names(x$subject_maps$assays)
  if (!is.null(requested_assays)) {
    unknown <- setdiff(requested_assays, available)
    if (length(unknown)) {
      stop("Unknown selected-subject assays: ", paste(unknown, collapse = ", "), ".", call. = FALSE)
    }
    return(requested_assays)
  }
  screening <- .examination_screening_estimands(x)
  estimand <- .examination_select_values(estimand, screening$estimand, "estimand")[1L]
  first_available <- function(candidates) candidates[candidates %in% available][1L]
  selected <- c(
    first_available("observed"),
    first_available(c("expected_exact", "expected")),
    first_available(c("predictive_residual_exact", "predictive_residual")),
    first_available(c(
      paste0("delta_stat_exact:", estimand),
      paste0("delta_stat:", estimand)
    ))
  )
  unique(stats::na.omit(selected))
}

.examination_subject_map_data <- function(x,
                                          subject,
                                          contrast = NULL,
                                          estimand = NULL,
                                          requested_assays = NULL,
                                          slice = NULL) {
  if (is.null(x$subject_maps)) {
    stop("This examination retained no selected-subject maps.", call. = FALSE)
  }
  subject <- as.character(subject)
  if (length(subject) != 1L || !subject %in% subjects(x$subject_maps)) {
    stop("subject must identify one retained subject.", call. = FALSE)
  }
  map_contrasts <- x$subject_maps$contrasts
  selected_contrasts <- .examination_select_values(
    contrast, map_contrasts, "contrast"
  )
  assay_names <- .examination_subject_assays(x, estimand, requested_assays)
  subject_index <- match(subject, subjects(x$subject_maps))
  contrast_index <- match(selected_contrasts, map_contrasts)
  values <- x$subject_maps$assays[assay_names]
  sp <- space(x$subject_maps)
  if (inherits(sp, "space_voxel")) {
    if (is.null(slice)) slice <- as.integer(ceiling(sp$dim[3L] / 2))
    slice <- as.integer(slice)
    if (length(slice) != 1L || is.na(slice) || slice < 1L || slice > sp$dim[3L]) {
      stop("slice must be a valid one-based axial slice.", call. = FALSE)
    }
    rows <- list()
    index <- 1L
    # Only packed storage maps rows to mask voxels; dense storage carries
    # one row per grid voxel even when a mask is recorded.
    sample_index <- if (identical(sp$storage, "packed") && !is.null(sp$mask_idx)) {
      sp$mask_idx
    } else {
      seq_len(prod(sp$dim))
    }
    for (assay_name in assay_names) {
      for (k in seq_along(selected_contrasts)) {
        full <- rep(NA_real_, prod(sp$dim))
        full[sample_index] <- values[[assay_name]][, subject_index, contrast_index[k]]
        volume <- array(full, dim = sp$dim)
        grid <- expand.grid(x = seq_len(sp$dim[1L]), y = seq_len(sp$dim[2L]))
        grid$value <- as.vector(volume[, , slice])
        grid$assay <- assay_name
        grid$contrast <- selected_contrasts[k]
        grid$slice <- slice
        rows[[index]] <- grid
        index <- index + 1L
      }
    }
    out <- do.call(rbind, rows)
    out$assay <- factor(out$assay, levels = assay_names)
    out$contrast <- factor(out$contrast, levels = selected_contrasts)
    attr(out, "display") <- "voxel"
    return(out)
  }

  labels <- if (inherits(sp, c("space_parcels", "space_sample_labels"))) {
    sp$labels
  } else {
    as.character(seq_len(dim(values[[1L]])[1L]))
  }
  rows <- list()
  index <- 1L
  for (assay_name in assay_names) {
    for (k in seq_along(selected_contrasts)) {
      rows[[index]] <- data.frame(
        feature = seq_along(labels),
        feature_label = labels,
        value = values[[assay_name]][, subject_index, contrast_index[k]],
        assay = assay_name,
        contrast = selected_contrasts[k],
        stringsAsFactors = FALSE
      )
      index <- index + 1L
    }
  }
  out <- do.call(rbind, rows)
  out$assay <- factor(out$assay, levels = assay_names)
  out$contrast <- factor(out$contrast, levels = selected_contrasts)
  attr(out, "display") <- "feature"
  out
}

# Readable strip labels for selected-subject assays.
.examination_assay_labels <- function(assay, label_estimand = identity,
                                      subject = NULL) {
  removed <- if (length(subject) == 1L) paste("without", subject) else "with subject removed"
  assay <- as.character(assay)
  vapply(assay, function(name) {
    estimand <- if (grepl(":", name, fixed = TRUE)) sub("^[^:]*:", "", name) else NA_character_
    if (!is.na(estimand)) estimand <- label_estimand(estimand)
    base <- sub(":.*$", "", name)
    base <- sub("_exact$", "", base)
    lines <- switch(
      base,
      observed = "Observed",
      expected = c("Expected", "(leave-one-out)"),
      predictive_residual = c("Residual", "(leave-one-out)"),
      delta_stat = c("Change in", estimand, "statistic", removed),
      delta_effect = c("Change in", estimand, "estimate", removed),
      gsub("_", " ", name, fixed = TRUE)
    )
    # Exact and analytic maps are distinguished in the footnote's map modes.
    paste(lines, collapse = "\n")
  }, character(1), USE.NAMES = FALSE)
}

.plot_examination_subject <- function(x,
                                      subject,
                                      contrast = NULL,
                                      estimand = NULL,
                                      assays = NULL,
                                      slice = NULL) {
  data <- .examination_subject_map_data(
    x, subject, contrast, estimand, assays, slice
  )
  reason <- .examination_sentence_case(.examination_review_reason(x, subject))
  modes <- unique(metadata(x$subject_maps)$examination$assay_modes[as.character(unique(data$assay))])
  caption <- .examination_wrap_caption(
    paste0(
      reason, " | map modes: ",
      paste(unique(.examination_mode_labels(stats::na.omit(modes))), collapse = "; ")
    )
  )
  assay_labeller <- ggplot2::labeller(assay = function(value) {
    .examination_assay_labels(
      value, function(estimand) .examination_estimand_labels(x, estimand),
      subject = subject
    )
  })
  if (identical(attr(data, "display"), "voxel")) {
    limit <- max(abs(data$value), na.rm = TRUE)
    if (!is.finite(limit) || limit == 0) limit <- 1
    return(
      ggplot2::ggplot(data, ggplot2::aes(x = x, y = y, fill = value)) +
        ggplot2::geom_raster(na.rm = TRUE) +
        ggplot2::coord_equal(expand = FALSE) +
        ggplot2::facet_grid(
          rows = ggplot2::vars(assay),
          cols = ggplot2::vars(contrast),
          labeller = assay_labeller,
          switch = "y"
        ) +
        ggplot2::scale_fill_gradient2(
          low = .examination_colours$secondary, mid = "white",
          high = .examination_colours$primary,
          midpoint = 0, limits = c(-limit, limit), na.value = "grey92"
        ) +
        ggplot2::labs(
          title = paste("Selected subject", subject),
          subtitle = paste("Axial slice", unique(data$slice)),
          x = NULL, y = NULL, fill = "value", caption = caption
        ) +
        .examination_theme() +
        ggplot2::theme(
          axis.text = ggplot2::element_blank(),
          axis.ticks = ggplot2::element_blank(),
          panel.grid = ggplot2::element_blank(),
          strip.placement = "outside",
          strip.text.y.left = ggplot2::element_text(angle = 0, hjust = 1)
        )
    )
  }
  ggplot2::ggplot(data, ggplot2::aes(x = feature, y = value)) +
    ggplot2::geom_hline(yintercept = 0, colour = .examination_colours$reference, linewidth = 0.35) +
    ggplot2::geom_line(colour = .examination_colours$primary, linewidth = 0.55, na.rm = TRUE) +
    ggplot2::scale_y_continuous(n.breaks = 4) +
    ggplot2::facet_grid(
      rows = ggplot2::vars(assay),
      cols = ggplot2::vars(contrast),
      labeller = assay_labeller,
      scales = "free_y",
      switch = "y"
    ) +
    ggplot2::labs(
      title = paste("Selected subject", subject),
      subtitle = "Observed, expected, residual, and deletion profiles",
      x = "Canonical sample index", y = NULL, caption = caption
    ) +
    .examination_theme() +
    ggplot2::theme(
      strip.placement = "outside",
      strip.text.y.left = ggplot2::element_text(
        angle = 0, hjust = 1, size = ggplot2::rel(0.85)
      ),
      strip.background.y = ggplot2::element_blank(),
      panel.spacing.y = ggplot2::unit(0.8, "lines")
    )
}
