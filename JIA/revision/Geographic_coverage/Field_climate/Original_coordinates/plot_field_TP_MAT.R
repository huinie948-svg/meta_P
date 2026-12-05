invisible(Sys.setlocale("LC_CTYPE", ".UTF-8"))
user_library <- file.path(Sys.getenv("USERPROFILE"), "AppData", "Local", "R", "win-library",
                          paste(R.version$major, sub("\\..*$", "", R.version$minor), sep = "."))
.libPaths(c(user_library, .libPaths()))
suppressPackageStartupMessages({
  library(metafor)
  library(ggplot2)
})
out <- "JIA/revision/Geographic_coverage/Field_climate/Original_coordinates"
read_audit <- function(name) {
  read.csv(file.path(out, name), fileEncoding = "UTF-8-BOM", na.strings = c("", "NA"))
}
climate <- read_audit("TP_climate_original_coordinates.csv")
source_tp <- read.csv("TP/ap_effects.csv", fileEncoding = "UTF-8-BOM")
usable <- trimws(tolower(source_tp$experimental.type)) == "field" &
          source_tp$study.id %in% climate$StudyID
d <- source_tp[which(usable), c("study.id", "RR", "Vi")]
idx <- match(d$study.id, climate$StudyID)
d$Country <- climate$Country[idx]
d$MAT_C <- climate$MAT_C[idx]
stopifnot(nrow(d) == 32L, nrow(climate) == 12L, !anyDuplicated(climate$StudyID), !anyNA(d), all(is.finite(d$RR)), all(is.finite(d$Vi) & d$Vi > 0),
          all(as.integer(table(factor(d$study.id, levels = climate$StudyID))) == climate$Observations))
q1 <- unname(quantile(climate$MAT_C, .25, type = 7))
samples <- list("All field studies" = d)
model_table <- predictions <- samples_plot <- tail_list <- vector("list", length(samples))
weights <- function(x) length(unique(x))
for (i in seq_along(samples)) {
  part <- samples[[i]]
  label <- names(samples)[i]
  model <- rma.mv(RR, Vi, mods = ~ MAT_C, random = ~ 1 | study.id,
                  data = part, method = "REML", sparse = TRUE)
  slope <- match("MAT_C", names(coef(model)))
  stopifnot(!is.na(slope))
  low <- part[part$MAT_C <= q1, ]
  low_sites <- unique(low[c("study.id", "Country", "MAT_C")])
  low_sites$Sample <- rep(label, nrow(low_sites))
  low_sites$Observations <- as.integer(table(factor(low$study.id, levels = low_sites$study.id)))
  tail_list[[i]] <- low_sites[order(low_sites$MAT_C, decreasing = FALSE), ]
  model_table[[i]] <- data.frame(
    Sample = label, Observations = nrow(part), Studies = weights(part$study.id),
    Countries = weights(part$Country), MAT_min_C = min(part$MAT_C), MAT_max_C = max(part$MAT_C),
    Slope_per_C = unname(coef(model)[slope]), CI_lower = model$ci.lb[slope],
    CI_upper = model$ci.ub[slope], P = model$pval[slope],
    Low_MAT_threshold_C = q1, Low_MAT_studies = nrow(low_sites),
    Low_MAT_observations = nrow(low), Low_MAT_countries = weights(low$Country)
  )
  x <- seq(min(part$MAT_C), max(part$MAT_C), length.out = 201)
  p <- predict(model, newmods = x)
  predictions[[i]] <- data.frame(Sample = label, MAT_C = x,
                                lnRR = p$pred, lower = p$ci.lb, upper = p$ci.ub)
  samples_plot[[i]] <- transform(part, Sample = label,
                                 Region = ifelse(Country == "China", "China", "Other countries"))
}
summary <- do.call(rbind, model_table)
tail <- do.call(rbind, tail_list)
previous <- read_audit("TP_climate_REML_summary.csv")
expected <- previous[previous$Moderator == "MAT_C", ]
stopifnot(nrow(expected) == 1L, summary$Observations == expected$Observations,
          summary$Studies == expected$Studies,
          isTRUE(all.equal(c(summary$Slope_per_C, summary$CI_lower, summary$CI_upper),
                           c(expected$Slope, expected$CI_lower, expected$CI_upper), tolerance = 1e-10)))
panel_names <- setNames(sprintf("%s  |  k = %d (%d)\nSlope per 1 °C = %+.3f [%.3f, %.3f]",
                               summary$Sample, summary$Observations, summary$Studies,
                               summary$Slope_per_C, summary$CI_lower, summary$CI_upper), summary$Sample)
points <- do.call(rbind, samples_plot)
curve <- do.call(rbind, predictions)
points$Sample <- factor(points$Sample, levels = names(samples))
curve$Sample <- factor(curve$Sample, levels = names(samples))
chart <- ggplot() +
  geom_hline(yintercept = 0, colour = "grey58", linetype = "dashed", linewidth = .4) +
  geom_vline(xintercept = q1, colour = "#43856B", linetype = "dotted", linewidth = .55) +
  geom_ribbon(data = curve, aes(x = MAT_C, ymin = lower, ymax = upper),
              fill = "#D2E7F0", alpha = .78) +
  geom_point(data = points, aes(x = MAT_C, y = RR, colour = Region), size = 1.65, alpha = .47) +
  geom_line(data = curve, aes(x = MAT_C, y = lnRR), colour = "#183E54", linewidth = .8) +
  facet_wrap(~ Sample, nrow = 1, labeller = labeller(Sample = panel_names)) +
  scale_colour_manual(values = c("China" = "#B64B52", "Other countries" = "#277397"),
                      limits = c("China", "Other countries")) +
  scale_x_continuous(breaks = seq(5, 30, 5)) +
  labs(x = "Mean annual temperature (°C)", y = "Total phosphorus response (lnRR)",
       colour = NULL,
       caption = sprintf("Shading shows 95%% confidence intervals for the fitted mean.\nThe dotted line marks %s °C (full-sample lower quartile). k = observations (studies).", format(round(q1, 2), trim = TRUE))) +
  theme_bw(base_size = 11, base_family = "Arial") +
  theme(panel.grid.minor = element_blank(), panel.grid.major = element_line(colour = "#E9EDF0", linewidth = .32),
        panel.border = element_rect(colour = "black", linewidth = .6),
        strip.background = element_rect(fill = "#F0F4F5", linewidth = .6),
        strip.text = element_text(size = 10, margin = margin(6, 5, 6, 5)),
        axis.text = element_text(colour = "black"), legend.position = "bottom",
        plot.caption = element_text(hjust = 0, size = 8.2))
ggsave(file.path(out, "TP_MAT_REML_field.pdf"), chart, width = 6.3, height = 4.6,
       device = cairo_pdf, bg = "white")
ggsave(file.path(out, "TP_MAT_REML_field.png"), chart, width = 6.3, height = 4.6,
       dpi = 300, bg = "white")
