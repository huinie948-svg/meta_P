# Run from the project root with lmerTest, metafor and ggplot2 available.
suppressPackageStartupMessages({
  library(lmerTest)
  library(metafor)
  library(ggplot2)
})

out <- "JIA/revision"
source_files <- c(AP = "AP/ap.csv", Phosphatase = "phosphatase/phophatase.csv", TP = "TP/TP.csv")
endpoint_names <- c(AP = "AP", Phosphatase = "Phosphatase activity", TP = "TP")
read_source <- function(endpoint) {
  raw <- read.csv(source_files[[endpoint]], fileEncoding = "UTF-8-BOM",
                  na.strings = c("", "na", "NA"), check.names = FALSE)
  stopifnot(tolower(names(raw)[13:16]) ==
              c("soil weight", "final inoculation amount", "log10", "unit"),
            names(raw)[60:66] == c("unit", "xc", "sc", "nc", "xe", "se", "ne"))
  effects <- with(raw, escalc(measure = "ROM", m1i = xe, m2i = xc,
                             sd1i = se, sd2i = sc, n1i = ne, n2i = nc))
  original <- read.csv(file.path(dirname(source_files[[endpoint]]), "ap_effects.csv"),
                       fileEncoding = "UTF-8-BOM", na.strings = c("", "na", "NA"))
  match_columns <- c(study.id = 1L, inoculant.type = 9L, unit = 16L,
                     experimental.duration = 56L, xc = 61L, sc = 62L,
                     nc = 63L, xe = 64L, se = 65L, ne = 66L)
  stopifnot(nrow(original) == nrow(raw))
  for (column in names(match_columns)) {
    left <- original[[column]]
    right <- raw[[match_columns[[column]]]]
    if (column %in% c("inoculant.type", "unit")) {
      left <- tolower(trimws(left))
      right <- tolower(trimws(right))
    } else {
      left <- as.numeric(left)
      right <- as.numeric(right)
    }
    if (!isTRUE(all.equal(left, right))) stop(endpoint, ": effect-file rows differ for ", column)
  }
  data.frame(endpoint, record = seq_len(nrow(raw)), study = raw[[1L]],
             type = tolower(trimws(raw[[9L]])), unit = tolower(trimws(raw[[16L]])),
             description = trimws(raw[[11L]]), description_2 = trimws(raw[[12L]]),
             soil_weight = raw[[13L]], dose = raw[[14L]], duration = raw[[56L]],
             missing_sd_or_n = !complete.cases(raw[c("sc", "se", "nc", "ne")]),
             yi = original$RR, vi = original$Vi,
             calculated_yi = effects$yi, calculated_vi = effects$vi)
}
data <- do.call(rbind, lapply(names(source_files), read_source))
rownames(data) <- NULL
stopifnot(all(table(data$endpoint)[names(source_files)] == c(1114L, 1706L, 187L)))

has_text <- function(x) !is.na(x) & nzchar(x) & tolower(x) != "na"
dose_text <- paste(ifelse(has_text(data$description), data$description, ""),
                   ifelse(has_text(data$description_2), data$description_2, ""))
data$mentions_volume <- grepl("(?<![a-z])(ml|litres?|liters?)\\b|[0-9]l\\b",
                              dose_text, ignore.case = TRUE, perl = TRUE)
data$mentions_percent <- grepl("%|percent", dose_text, ignore.case = TRUE)
data$eligible_fields <- with(data, has_text(unit) & is.finite(dose) & dose > 0 &
                               is.finite(yi) & is.finite(vi) & vi > 0 &
                               is.finite(duration) & !is.na(study))
data$complete_effect_inputs <- with(data, eligible_fields & is.finite(calculated_yi) &
                                      is.finite(calculated_vi) & calculated_vi > 0)
data$status <- ifelse(!has_text(data$unit), "No harmonized dose unit",
               ifelse(!is.finite(data$dose) | data$dose <= 0, "No usable harmonized dose",
               ifelse(!data$eligible_fields, "Missing duration or invalid lnRR/variance/study ID",
                      "Eligible before stratum screening")))

tally <- function(d) {
  dose_levels <- split(d$dose, d$study)
  c(n = nrow(d), studies = length(dose_levels),
    dose_levels = length(unique(signif(d$dose, 7))),
    studies_multiple_doses = sum(vapply(dose_levels, function(x) length(unique(signif(x, 7))) > 1L,
                                        logical(1))))
}
fit <- function(d) {
  counts <- tally(d)
  result <- as.list(c(counts, beta = NA_real_, lower = NA_real_, upper = NA_real_, df = NA_real_,
                      p = NA_real_, singular = NA_real_))
  if (counts[["n"]] < 5L || counts[["studies"]] < 3L || counts[["dose_levels"]] < 3L) {
    return(list(result = result, status = "Fewer than 5 observations, 3 studies or 3 dose levels"))
  }
  if (length(unique(d$duration)) < 2L) {
    return(list(result = result, status = "Duration has no variation"))
  }
  d$log_dose <- log10(d$dose)
  d$duration_z <- as.numeric(scale(d$duration))
  d$weight <- 1 / d$vi
  model <- lmer(yi ~ duration_z + log_dose + (1 | study), data = d, weights = weight,
                control = lme4::lmerControl(check.conv.singular = "ignore"))
  if (!"log_dose" %in% names(fixef(model))) {
    return(list(result = result, status = "Dose slope is not estimable"))
  }
  model_coef <- coef(summary(model))["log_dose", ]
  critical <- qt(0.975, model_coef[["df"]])
  result$beta <- model_coef[["Estimate"]]
  result$lower <- result$beta - critical * model_coef[["Std. Error"]]
  result$upper <- result$beta + critical * model_coef[["Std. Error"]]
  result$df <- model_coef[["df"]]
  result$p <- model_coef[["Pr(>|t|)"]]
  result$singular <- as.integer(lme4::isSingular(model))
  grid <- data.frame(log_dose = seq(min(d$log_dose), max(d$log_dose), length.out = 100))
  prediction <- t(vapply(grid$log_dose, function(x) {
    interval <- contest1D(model, c(1, 0, x), confint = TRUE)
    as.numeric(interval[1, c("Estimate", "lower", "upper")])
  }, numeric(3)))
  names_grid <- c("estimate", "lower", "upper")
  grid[names_grid] <- as.data.frame(prediction)
  list(result = result, status = "Fitted", points = d, grid = grid)
}

data$stratum <- paste(data$endpoint, data$type, data$unit, sep = " | ")
units <- split(data, data$stratum)
coverage <- list()
results <- list()
points <- list()
predictions <- list()
for (key in names(units)) {
  group <- units[[key]]
  meta <- group[1L, c("endpoint", "type", "unit")]
  eligible <- group[group$eligible_fields, ]
  complete <- group[group$complete_effect_inputs, ]
  complete$yi <- complete$calculated_yi
  complete$vi <- complete$calculated_vi
  harmonized <- fit(eligible)
  recalculated <- fit(complete)
  coverage[[key]] <- data.frame(meta, labelled_n = nrow(group), labelled_studies = length(unique(group$study)),
                                mentions_volume = sum(group$mentions_volume),
                                mentions_percent = sum(group$mentions_percent),
                                complete_effect_inputs_n = nrow(complete),
                                complete_effect_inputs_studies = length(unique(complete$study)),
                                as.list(tally(eligible)), status = harmonized$status)
  for (version in c("Harmonized dose", "Recalculated effect sensitivity")) {
    model_fit <- if (version == "Harmonized dose") harmonized else recalculated
    if (model_fit$status != "Fitted") next
    results[[paste(key, version)]] <- data.frame(meta, version, model_fit$result)
    if (version != "Harmonized dose") next
    points[[key]] <- model_fit$points
    predictions[[key]] <- transform(model_fit$grid, stratum = key)
  }
}
coverage <- do.call(rbind, coverage)
results <- do.call(rbind, results)
data$included_Fig_S5 <- data$eligible_fields & data$stratum %in% names(points)
data$status[data$eligible_fields & !data$included_Fig_S5] <- "Stratum did not meet Fig. S5 screening criteria"
data$status[data$included_Fig_S5] <- "Included in Fig. S5"
write.csv(data, file.path(out, "Fig_S5_dose_observations.csv"), row.names = FALSE, na = "")
write.csv(coverage, file.path(out, "Fig_S5_dose_unit_counts.csv"), row.names = FALSE, na = "")
write.csv(results, file.path(out, "Fig_S5_dose_regressions.csv"), row.names = FALSE, na = "")

points <- do.call(rbind, points)
predictions <- do.call(rbind, predictions)
main <- results[results$version == "Harmonized dose", ]
main <- main[order(match(main$endpoint, names(endpoint_names)),
                   match(main$type, c("bacteria", "fungi", "amf")), main$unit), ]
keys <- with(main, paste(endpoint, type, unit, sep = " | "))
labels <- setNames(sprintf("%s | %s, %s\nk = %d (%d)   |   slope %+.3f [%+.3f, %+.3f]",
                            endpoint_names[main$endpoint], c(bacteria = "Bacteria", fungi = "Fungi", amf = "AMF")[main$type],
                            main$unit, main$n, main$studies, main$beta, main$lower, main$upper), keys)
no_model <- setdiff(names(endpoint_names), main$endpoint)
empty_panels <- data.frame(stratum = no_model, log_dose = rep(0, length(no_model)),
                           yi = rep(0.3, length(no_model)))
empty_panels$message <- vapply(no_model, function(endpoint) {
  best <- coverage[coverage$endpoint == endpoint, ]
  best <- best[order(-best$studies, -best$n), ][1L, ]
  sprintf("No unit stratum met the inclusion criteria\nLargest eligible group: k = %d (%d)",
          best$n, best$studies)
}, character(1))
labels <- c(labels, endpoint_names[no_model])
keys <- c(keys, no_model)
points$stratum <- factor(points$stratum, levels = keys)
predictions$stratum <- factor(predictions$stratum, levels = keys)
empty_panels$stratum <- factor(empty_panels$stratum, levels = keys)
plot <- ggplot(points, aes(log_dose, yi)) +
  geom_hline(yintercept = 0, color = "grey55", linetype = 2, linewidth = 0.35) +
  geom_ribbon(data = predictions, aes(x = log_dose, ymin = lower, ymax = upper),
              inherit.aes = FALSE, fill = "#88CCEE", alpha = 0.32) +
  geom_point(color = "#2F6C8C", size = 1.65, alpha = 0.48) +
  geom_line(data = predictions, aes(log_dose, estimate), inherit.aes = FALSE,
            color = "#174B63", linewidth = 0.65) +
  geom_text(data = empty_panels, aes(label = message), size = 3.2, color = "grey30") +
  geom_blank(data = empty_panels, aes(x = log_dose - 1, y = yi - 0.5)) +
  geom_blank(data = empty_panels, aes(x = log_dose + 1, y = yi + 0.5)) +
  facet_wrap(~ stratum, scales = "free", ncol = 3, labeller = as_labeller(labels)) +
  labs(x = "Log10 harmonized inoculant application rate", y = "Log response ratio (lnRR)",
       caption = paste("k = observations (studies). Slope is the change in lnRR per tenfold increase in dose.",
                       "Lines show fitted mean responses at the mean duration within each panel. Shading shows 95% confidence intervals.",
                       sep = "\n")) +
  theme_bw(base_size = 11) +
  theme(panel.grid.minor = element_blank(), strip.text = element_text(size = 9, lineheight = 1.15),
        panel.spacing = grid::unit(1.05, "lines"), plot.caption = element_text(hjust = 0))
height <- 2.6 * ceiling(length(keys) / 3) + 0.5
ggsave(file.path(out, "Fig_S5_dose_by_unit.pdf"), plot, width = 12, height = height)
ggsave(file.path(out, "Fig_S5_dose_by_unit.png"), plot, width = 12, height = height, dpi = 300)
print(main, row.names = FALSE)
