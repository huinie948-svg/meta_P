# Run from the project root after stress_subgroups.R --with-no-stress.
user_library <- file.path(Sys.getenv("USERPROFILE"), "AppData", "Local", "R", "win-library",
                          paste(R.version$major, sub("\\..*$", "", R.version$minor), sep = "."))
.libPaths(c("R_libs", user_library, .libPaths()))
suppressPackageStartupMessages(library(metafor))
suppressPackageStartupMessages(library(orchaRd))
suppressPackageStartupMessages(library(ggplot2))
suppressPackageStartupMessages(library(multcompView))

out <- "JIA/revision"
audit <- read.csv(file.path(out, "stress_all_observations_classified.csv"), fileEncoding = "UTF-8")
labels <- c("No reported stress" = "No stress", "Metal/metalloid" = "Metal/metalloid",
            Drought = "Drought", Salinity = "Salinity")
colours <- c("No stress" = "#88CCEE", "Metal/metalloid" = "#117733",
             Drought = "#DDCC77", Salinity = "#CC6677")
# Original vector PDF axis bounds, tick coordinates and frame widths.
frames <- list(
  AP = list(fig = 2, x = c(266.626, 358.186), height = 73.895, zero = 304.702,
            step = 15.591, ticks = -2:3, stroke = 0.326042),
  Phosphatase = list(fig = 3, x = c(269.471, 361.735), height = 72.550, zero = 307.047,
                     step = 20.147, ticks = -1:2, stroke = 0.320071),
  TP = list(fig = 4, x = c(269.140, 362.519), height = 72.936, zero = 312.435,
            step = 37.930, ticks = seq(-1, 1, 0.5), stroke = 0.321777)
)
raw_directory <- tempfile("stress-orchard-")
dir.create(raw_directory)

draw_panel <- function(endpoint, frame) {
  points <- audit[audit$endpoint == endpoint & audit$stress_class != "Unresolved", ]
  group_sizes <- table(points$stress_class)
  retained <- names(group_sizes[group_sizes >= 5])
  stopifnot(all(retained %in% names(labels)))
  points <- points[points$stress_class %in% retained, ]
  groups <- unname(labels[names(labels) %in% retained])
  points$stress_plot <- factor(labels[points$stress_class], levels = groups)

  # Original p11 moderator model, followed by its Wald Z / Holm letter display.
  model <- rma.mv(yi = RR, V = Vi, mods = ~ 0 + stress_plot,
                  random = ~ 1 | study.id, data = points, method = "REML", sparse = TRUE)
  estimates <- coef(model)
  covariance <- vcov(model)
  stopifnot(identical(names(estimates), paste0("stress_plot", groups)))
  pairs <- t(combn(seq_along(groups), 2))
  first <- pairs[, 1]
  second <- pairs[, 2]
  difference <- unname(estimates[first] - estimates[second])
  se <- sqrt(diag(covariance)[first] + diag(covariance)[second] - 2 * covariance[pairs])
  p_raw <- 2 * pnorm(abs(difference / se), lower.tail = FALSE)
  p_adjusted <- p.adjust(p_raw, method = "holm")
  p_matrix <- matrix(1, nrow = length(groups), ncol = length(groups), dimnames = list(groups, groups))
  p_matrix[pairs] <- p_adjusted
  p_matrix[pairs[, 2:1]] <- p_adjusted
  sorted <- groups[order(estimates, decreasing = TRUE)]
  letters <- multcompLetters(p_matrix[sorted, sorted, drop = FALSE])$Letters

  summary <- data.frame(
    endpoint, group = groups, lnRR = unname(estimates), lower = model$ci.lb, upper = model$ci.ub,
    p = model$pval, letter = unname(letters[groups]),
    effects = as.integer(table(points$stress_plot)[groups]),
    studies = vapply(groups, function(group) length(unique(points$study.id[points$stress_plot == group])), integer(1))
  )
  summary$count <- sprintf("k = %s (%s)", summary$effects, summary$studies)
  summary$star <- ifelse(summary$p < .001, "***", ifelse(summary$p < .01, "**",
                         ifelse(summary$p < .05, "*", "")))
  tests <- data.frame(endpoint, group1 = groups[first], group2 = groups[second],
                      difference, se, p_raw, p_adjusted)

  axis_limits <- (frame$x - frame$zero) / frame$step
  span <- diff(axis_limits)
  summary$position <- factor(summary$group, levels = groups)
  p <- orchard_plot(model, mod = "stress_plot", group = "study.id",
                    xlab = "Effect size(lnRR)", trunk.size = 0.5, branch.size = 2,
                    angle = 0, legend.pos = "none", k = FALSE, cb = FALSE, tree.order = groups,
                    flip = FALSE) +
    geom_text(data = summary, aes(x = position, label = count),
              y = axis_limits[2] - 0.017 * span, nudge_x = 0.20, hjust = 1, size = 6.0) +
    geom_text(data = summary, aes(x = position, label = letter),
              y = axis_limits[2] - 0.021 * span, hjust = 1, size = 6.0) +
    geom_text(data = summary, aes(x = position, label = star),
              y = axis_limits[1] + 0.014 * span, hjust = 0, size = 6.8, fontface = "bold") +
    scale_fill_manual(values = colours) +
    scale_colour_manual(values = colours) +
    scale_y_continuous(breaks = frame$ticks, expand = expansion(mult = 0)) +
    coord_flip(ylim = axis_limits) +
    labs(title = "Stress", y = NULL, x = NULL) +
    theme(
      panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
      panel.background = element_blank(), plot.background = element_blank(),
      panel.border = element_rect(color = "black", fill = NA, linewidth = 0.6),
      plot.title = element_text(size = 21, face = "plain", margin = margin(b = 1)),
      axis.text.y = element_text(size = 20.5, colour = "black", hjust = 1, margin = margin(r = 4)),
      axis.text.x = element_text(size = 19, colour = "#444444", margin = margin(t = 3)),
      plot.margin = margin(2, 2, 1, 2),
      text = element_text(family = "Arial")
    )

  # Draw in the original logical units, then reduce the complete vector panel
  # by the original figure's scale so point sizes and stroke widths scale too.
  scale <- frame$stroke / 1.280374
  raw <- file.path(raw_directory, sprintf("Fig%d_Stress_panel.pdf", frame$fig))
  cairo_pdf(raw, width = 1, height = 1, family = "Arial")
  grob <- ggplotGrob(p)
  panel <- grob$layout[grob$layout$name == "panel", ]
  stopifnot(nrow(panel) == 1, panel$l == panel$r, panel$t == panel$b)
  grob$widths[panel$l] <- grid::unit(diff(frame$x) / scale, "inches") / 72
  grob$heights[panel$t] <- grid::unit(frame$height / scale, "inches") / 72

  width <- grid::convertWidth(sum(grob$widths), "inches", valueOnly = TRUE)
  height <- grid::convertHeight(sum(grob$heights), "inches", valueOnly = TRUE)
  dev.off()
  cairo_pdf(raw, width = width + 0.014, height = height + 0.014, family = "Arial")
  grid::grid.newpage()
  grid::grid.draw(grob)
  dev.off()

  list(summary = summary[c("endpoint", "group", "effects", "studies", "lnRR", "lower", "upper", "p", "letter")],
       tests = tests, export = data.frame(raw, scale, width, height,
                                          frame_width = diff(frame$x), frame_height = frame$height,
                                          stroke = frame$stroke, filename = basename(raw)))
}

plots <- Map(draw_panel, names(frames), frames)
write.csv(do.call(rbind, lapply(plots, `[[`, "summary")),
          file.path(out, "stress_fig2_4_subgroup_results.csv"), row.names = FALSE)
write.csv(do.call(rbind, lapply(plots, `[[`, "tests")),
          file.path(out, "stress_fig2_4_holm_comparisons.csv"), row.names = FALSE)
manifest <- file.path(raw_directory, "panels.csv")
write.csv(do.call(rbind, lapply(plots, `[[`, "export")), manifest, row.names = FALSE, fileEncoding = "UTF-8")
status <- system2("python", shQuote(c(file.path(out, "export_stress_panels.py"), manifest, out)))
stopifnot(status == 0)
