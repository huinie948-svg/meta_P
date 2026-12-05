
# Run from the project root. Use the current workbook's enzyme and substrate classifications.
Sys.setlocale("LC_CTYPE", ".UTF-8")
user_library <- file.path(Sys.getenv("USERPROFILE"), "AppData", "Local", "R", "win-library",
                          paste(R.version$major, sub("\\..*$", "", R.version$minor), sep = "."))
.libPaths(c(user_library, .libPaths()))
suppressPackageStartupMessages({
  library(metafor)
  library(orchaRd)
  library(ggplot2)
  library(patchwork)
})


out <- "JIA/revision/Geographic_coverage"
read_output <- function(name) read.csv(file.path(out, paste0(name, ".csv")),
                                      fileEncoding = "UTF-8-BOM")
geography <- unique(read_output("study_geography_audit")[c("study_id", "continent")])
stopifnot(nrow(geography) == 308L, !anyDuplicated(geography$study_id))
summary <- read_output("continent_subgroups")
omnibus <- read_output("continent_omnibus")
sources <- c(AP = "AP", PHOSPHATASE = "phosphatase", TP = "TP")
titles <- c(AP = "Available phosphorus (AP)", PHOSPHATASE = "Phosphatase activity",
            TP = "Total phosphorus (TP)")
colours <- c(Asia = "#88CCEE", Africa = "#CC6677", Europe = "#DDCC77",
             "North America" = "#117733", "South America" = "#AA4499", Oceania = "#4477AA")
results <- lapply(names(sources), function(ep) {
  e <- read.csv(file.path(sources[[ep]], "ap_effects.csv"), fileEncoding = "UTF-8-BOM")
  d <- data.frame(study_id = e$study.id, RR = e$RR, Vi = e$Vi,
                  continent = geography$continent[match(e$study.id, geography$study_id)])
  stopifnot(!anyNA(d$continent))
  displayed <- summary[summary$endpoint == ep & summary$included, ]
  displayed <- displayed[order(match(displayed$continent, names(colours))), ]
  d <- d[d$continent %in% displayed$continent, ]
  d$continent <- factor(d$continent, levels = displayed$continent)
  stopifnot(identical(as.integer(table(d$continent)), displayed$observations),
            all(vapply(split(d$study_id, d$continent), function(x) length(unique(x)), integer(1)) ==
                  displayed$studies))
  m <- rma.mv(RR, Vi, mods = ~ 0 + continent, random = ~ 1 | study_id, data = d,
              method = "REML", sparse = TRUE)
  stopifnot(isTRUE(all.equal(unname(coef(m)), displayed$lnRR, tolerance = 1e-6)),
            isTRUE(all.equal(m$ci.lb, displayed$lower, tolerance = 1e-6)))
  bounds <- range(d$RR, predict(m)$pi.lb, predict(m)$pi.ub, 0)
  test_p <- omnibus$p[match(ep, omnibus$endpoint)]
  list(model = m, observations = d, summary = displayed, limits = bounds + diff(bounds) * c(-.07, .14),
       title = titles[[ep]], subtitle = sprintf("Omnibus P = %.3f", test_p))
})

make_panel <- function(result) {
  display <- result$summary
  levels <- rev(display$continent)
  display$position <- factor(display$continent, levels = levels)
  limits <- result$limits
  span <- diff(limits)
  display$count <- sprintf("k = %d (%d)", display$observations, display$studies)
  display$stars <- ifelse(display$p < .001, "***",
                          ifelse(display$p < .01, "**", ifelse(display$p < .05, "*", "")))
  orchard <- orchard_plot(result$model, mod = "continent", group = "study_id",
                         xlab = "Effect size (lnRR)", trunk.size = 0.5, branch.size = 2,
                         angle = 0, legend.pos = "none", k = FALSE, cb = FALSE,
                         tree.order = levels, flip = FALSE)
  figure <- orchard +
    geom_text(data = display, aes(x = position, label = count), y = limits[2] - 0.015 * span,
              nudge_x = 0.20, hjust = 1, size = 3.15) +
    geom_text(data = display, aes(x = position, label = letter), y = limits[2] - 0.015 * span,
              hjust = 1, size = 3.15) +
    geom_text(data = display, aes(x = position, label = stars), y = limits[1] + 0.014 * span,
              hjust = 0, size = 3.6, fontface = "bold") +
    scale_fill_manual(values = colours) +
    scale_colour_manual(values = colours) +
    scale_size_continuous(range = c(0.25, 3.3)) +
    scale_x_discrete(limits = levels) +
    scale_y_continuous(breaks = scales::breaks_pretty(6), expand = expansion(mult = 0)) +
    coord_flip(ylim = limits) +
    labs(title = result$title, subtitle = result$subtitle, x = NULL, y = "Effect size (lnRR)") +
    theme(
      panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
      panel.background = element_blank(), plot.background = element_blank(),
      panel.border = element_rect(color = "black", fill = NA, linewidth = 0.6),
      plot.title = element_text(size = 13, face = "plain", margin = margin(b = 4)),
      axis.text = element_text(size = 10, colour = "black"),
      axis.title = element_text(size = 10), plot.margin = margin(3, 4, 5, 4),
      text = element_text(family = "Arial")
    )
  figure$layers[[1]]$position$width <- 0.34
  # Keep the short confidence bars visible around the pooled estimate.
  figure$layers[[5]]$aes_params$size <- 1.6
  figure$layers[[5]]$aes_params$stroke <- 0.6
  layers <- ggplot_build(figure)$data
  stopifnot(nrow(layers[[1]]) == nrow(result$observations),
            !anyNA(layers[[1]]$x), !anyNA(layers[[4]]$x),
            isTRUE(all.equal(sort(layers[[4]]$y), sort(display$lnRR))))
  figure
}

save_figure <- function(figure, name, width, height) {
  ggsave(file.path(out, paste0(name, ".pdf")), figure, width = width, height = height,
         device = cairo_pdf, bg = "white")
  ggsave(file.path(out, paste0(name, ".png")), figure, width = width, height = height,
         dpi = 300, bg = "white")
}
figure <- wrap_plots(lapply(results, make_panel), nrow = 1) +
  plot_annotation(tag_levels = "A",
    caption = paste("k = observations (studies). Letters summarize Holm-adjusted comparisons within panels.",
                    "Groups with fewer than five observations are omitted."),
    theme = theme(plot.caption = element_text(hjust = 0, size = 9, family = "Arial")))
save_figure(figure, "Continent_subgroups", 13.4, 4.5)

sensitivity <- read_output("exclude_dominant_country")
stopifnot(setequal(sensitivity$excluded_country, c("None (full data)", "China")))
sensitivity$endpoint <- factor(unname(titles[sensitivity$endpoint]), levels = unname(titles))
sensitivity$sample <- factor(ifelse(sensitivity$excluded_country == "China", "Excluding China", "Full dataset"),
                             levels = c("Excluding China", "Full dataset"))
sensitivity$count <- sprintf("k = %d (%d)", sensitivity$observations, sensitivity$studies)
ci_span <- range(sensitivity$lower, sensitivity$upper, 0)
count_anchor <- ci_span[2] + 0.045
sensitivity_plot <- ggplot(sensitivity, aes(x = lnRR, y = sample, colour = sample)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey55", linewidth = 0.45) +
  geom_segment(aes(x = lower, xend = upper, yend = sample), linewidth = 0.75) +
  geom_point(size = 2.6) +
  geom_text(aes(label = count), x = count_anchor, hjust = 0, size = 3.15,
            colour = "black", show.legend = FALSE) +
  facet_grid(endpoint ~ .) +
  scale_colour_manual(values = c("Full dataset" = "#2A6176", "Excluding China" = "#B44B5A"),
                      guide = "none") +
  scale_x_continuous(breaks = seq(-0.2, 0.4, 0.1)) +
  coord_cartesian(xlim = c(ci_span[1] - .03, .59)) +
  labs(x = "Effect size (lnRR)", y = NULL,
       caption = "Points and lines show pooled lnRR and 95% confidence intervals. k = observations (studies).") +
  theme_bw(base_family = "Arial", base_size = 11) +
  theme(panel.grid = element_blank(),
        panel.border = element_rect(linewidth = 0.6),
        strip.background = element_rect(fill = "#F0F3F5", linewidth = 0.6),
        strip.text.y = element_text(angle = 0, size = 9),
        axis.text = element_text(colour = "black"),
        panel.spacing.y = grid::unit(0.65, "lines"),
        plot.caption = element_text(hjust = 0, size = 9))
stopifnot(nrow(ggplot_build(sensitivity_plot)$data[[3]]) == 6L)
save_figure(sensitivity_plot, "Exclude_China_comparison", 8.0, 4.25)
