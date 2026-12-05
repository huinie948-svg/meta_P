# Render the fertilizer panels via co_amendment_subgroups.R --plot.
suppressPackageStartupMessages(library(orchaRd))
suppressPackageStartupMessages(library(ggplot2))

# Original fertilizer-panel frames, zero positions and tick spacings, in PDF points.
fertilizer_frames <- list(
  AP = list(fig = 2, x = c(136.735, 228.303), height = 73.895, zero = 174.813,
            step = 15.591, ticks = -2:3, stroke = 0.326042),
  Phosphatase = list(fig = 3, x = c(135.670, 227.932), height = 72.550, zero = 173.246,
                     step = 20.152, ticks = -1:2, stroke = 0.320071),
  TP = list(fig = 4, x = c(135.404, 228.783), height = 72.938, zero = 178.700,
            step = 37.930, ticks = seq(-1, 1, 0.5), stroke = 0.321777)
)
fertilizer_labels <- c(
  "No reported co-amendment" = "No reported\nco-amendment",
  "Mineral P fertilizer" = "Mineral P fertilizer",
  "Organic amendments" = "Organic amendments",
  "Biochar / soil conditioners" = "Biochar /\nsoil conditioners",
  "Combined amendments" = "Combined amendments"
)
fertilizer_colours <- setNames(c("#88CCEE", "#CC6677", "#DDCC77", "#117733", "#332288"),
                               names(fertilizer_labels))

draw_fertilizer_panel <- function(result, frame, raw_directory, labels = fertilizer_labels,
                                  colours = fertilizer_colours, title = "Co-amendment",
                                  prefix = "Fig", suffix = "Co_amendment_panel",
                                  moderator = "amendment", effect_label = NULL,
                                  label_offsets = c(count = 0.20, letter = 0)) {
  summary <- if (is.null(result$display)) result$summary else result$display
  levels <- rev(names(labels))
  stopifnot(setequal(summary$group, names(labels)))
  summary$position <- factor(summary$group, levels = levels)
  summary$count <- sprintf("k = %d (%d)", summary$observations, summary$studies)
  summary$stars <- ifelse(is.na(summary$p), "", ifelse(summary$p < .001, "***", ifelse(summary$p < .01, "**",
                          ifelse(summary$p < .05, "*", ""))))
  summary$count[is.na(summary$p)] <- paste0(summary$count[is.na(summary$p)], " †")
  summary$letter[is.na(summary$letter)] <- ""
  axis_limits <- (frame$x - frame$zero) / frame$step
  span <- diff(axis_limits)
  figure <- orchard_plot(result$model, mod = moderator, group = "study.id",
                         xlab = "Effect size(lnRR)", trunk.size = 0.5, branch.size = 2,
                         angle = 0, legend.pos = "none", k = FALSE, cb = FALSE,
                         tree.order = levels[levels %in% result$summary$group], flip = FALSE) +
    geom_text(data = summary, aes(x = position, label = count),
              y = axis_limits[2] - 0.017 * span, nudge_x = label_offsets[["count"]], hjust = 1, size = 6) +
    geom_text(data = summary, aes(x = position, label = letter),
              y = axis_limits[2] - 0.021 * span, nudge_x = label_offsets[["letter"]], hjust = 1, size = 6) +
    geom_text(data = summary, aes(x = position, label = stars),
              y = axis_limits[1] + 0.014 * span, hjust = 0, size = 6.8, fontface = "bold") +
    scale_fill_manual(values = colours) +
    scale_colour_manual(values = colours) +
    scale_x_discrete(limits = levels, labels = labels) +
    scale_y_continuous(breaks = frame$ticks, expand = expansion(mult = 0)) +
    coord_flip(ylim = axis_limits) +
    labs(title = title, x = NULL, y = effect_label) +
    theme(
      panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
      panel.background = element_blank(), plot.background = element_blank(),
      panel.border = element_rect(color = "black", fill = NA, linewidth = 0.6),
      plot.title = element_text(size = 21, face = "plain", margin = margin(b = 1)),
      axis.text.y = element_text(size = 20.5, colour = "black", hjust = 1,
                                 lineheight = 0.9, margin = margin(r = 4)),
      axis.text.x = element_text(size = 19, colour = "#444444", margin = margin(t = 3)),
      plot.margin = margin(2, 2, 1, 2),
      text = element_text(family = "Arial")
    )
  if (!is.null(result$display)) {
    # Default width grows with the distance between populated rows.
    stopifnot(inherits(figure$layers[[1]]$position, "PositionQuasirandom"))
    figure$layers[[1]]$position$width <- 0.38
  }

  scale <- frame$stroke / 1.280374
  filename <- sprintf("%s%d_%s.pdf", prefix, frame$fig, suffix)
  raw <- file.path(raw_directory, filename)
  cairo_pdf(raw, width = 1, height = 1, family = "Arial")
  grob <- ggplotGrob(figure)
  panel <- grob$layout[grob$layout$name == "panel", ]
  stopifnot(nrow(panel) == 1, panel$l == panel$r, panel$t == panel$b)
  grob$widths[panel$l] <- grid::unit(diff(frame$x) / (72 * scale), "inches")
  grob$heights[panel$t] <- grid::unit(frame$height / (72 * scale), "inches")
  width <- grid::convertWidth(sum(grob$widths), "inches", valueOnly = TRUE)
  height <- grid::convertHeight(sum(grob$heights), "inches", valueOnly = TRUE)
  dev.off()

  cairo_pdf(raw, width = width + 0.014, height = height + 0.014, family = "Arial")
  grid::grid.newpage()
  grid::grid.draw(grob)
  dev.off()
  data.frame(raw, scale, frame_width = diff(frame$x), frame_height = frame$height,
             stroke = frame$stroke, filename)
}

export_co_amendment_panels <- function(results, out, labels = fertilizer_labels,
                                       colours = fertilizer_colours,
                                       title = "Co-amendment", suffix = "Co_amendment_panel",
                                       preview = "co_amendment_fig2_4_preview", headings = NULL,
                                       notes = NULL, label_offsets = c(count = 0.20, letter = 0)) {
  raw_directory <- tempfile("co-amendment-orchard-")
  dir.create(raw_directory)
  panels <- Map(function(result, frame) {
    shown <- labels[names(labels) %in% result$summary$group]
    draw_fertilizer_panel(result, frame, raw_directory, labels = shown, colours = colours,
                          title = title, suffix = suffix, label_offsets = label_offsets)
  }, results[names(fertilizer_frames)], fertilizer_frames)
  panels <- do.call(rbind, panels)
  panels$title <- headings
  panels$note <- notes
  manifest <- file.path(raw_directory, "panels.csv")
  write.csv(panels, manifest, row.names = FALSE, fileEncoding = "UTF-8")
  status <- system2("python", shQuote(c(file.path(out, "export_stress_panels.py"), manifest, out, preview)))
  stopifnot(status == 0)
}
