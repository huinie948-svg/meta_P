# Run via co_amendment_subgroups.R --ba-mineral --plot.

run_fertilizer_from_ba <- function(inputs, out, plot, split_biochar = FALSE) {
  classified <- read.csv(file.path(out, "original_fertilizer_five_categories_from_BA.csv"),
                         fileEncoding = "UTF-8-BOM", check.names = FALSE)
  labels <- c(
    "No fertilizer" = "No fertilizer",
    "Mineral fertilizer" = "Mineral fertilizer",
    "Organic amendments" = "Organic amendments",
    "Biochar / soil conditioners" = "Biochar /\nsoil conditioners",
    "Combined amendments" = "Combined amendments",
    "Inoculant carrier" = "Inoculant carrier"
  )
  file_prefix <- "fertilizer_BA_reclassified"
  panel_suffix <- "Fertilizer_BA_panel"
  if (split_biochar) {
    labels <- c(labels[1:3], "Biochar" = "Biochar",
                "Other soil conditioners" = "Other soil\nconditioners", labels[5:6])
    labels["Organic amendments"] <- "Organic\namendments"
    labels["Combined amendments"] <- "Combined\namendments"
    file_prefix <- "fertilizer_BA_biochar_separate"
    panel_suffix <- "Fertilizer_Biochar_panel"
  }
  figure_groups <- names(labels)
  scope_counts <- c(AP = 309L, Phosphatase = 493L, TP = 53L)
  mineral_labels <- c("n fertilizer", "n", "nk", "mineral nk fertilizer", "k-feldspar",
                      "orthoclase", "100-sul", "75-sul:25-fel", "50-sul:50-fel",
                      "25-sul:75-fel", "100-fel")
  excluded <- classified[["BA fertilizer type"]] %in% "chitooligosaccharides solution"
  previous_group <- classified[["Five-category group"]]
  add_to_mineral <- previous_group == "Outside five groups" &
    classified[["BA fertilizer type"]] %in% mineral_labels
  stopifnot(nrow(classified) == sum(scope_counts), !anyDuplicated(classified[c("Endpoint", "Analysis CSV record")]),
            sum(add_to_mineral) == 47L, sum(excluded) == 1L,
            identical(previous_group == "Outside five groups", add_to_mineral | excluded))
  classified$figure_group <- previous_group
  classified$figure_group[previous_group == "Mineral P fertilizer" | add_to_mineral] <- "Mineral fertilizer"
  classified$figure_group[excluded] <- "Excluded: chitooligosaccharides"
  if (split_biochar) {
    soil_conditioner <- classified$figure_group == "Biochar / soil conditioners"
    material <- tolower(trimws(classified[["BA fertilizer type"]]))
    biochar <- soil_conditioner & (grepl("(^| )biochar$", material) | material == "bc")
    diatomaceous_carrier <- soil_conditioner & classified$StudyID == 174 &
      material == "diatomaceous"
    stopifnot(sum(diatomaceous_carrier) == 1L, !any(biochar & diatomaceous_carrier))
    classified$figure_group[soil_conditioner] <- "Other soil conditioners"
    classified$figure_group[biochar] <- "Biochar"
    classified$figure_group[diatomaceous_carrier] <- "Inoculant carrier"
    classified[["Classification basis"]][diatomaceous_carrier] <-
      "StudyID 174 Methods: diatomaceous soil was the inoculant carrier and was matched in the control."
  }
  classified$included_in_figure <- !excluded
  if (split_biochar) {
    sizes <- table(classified$Endpoint, classified$figure_group)
    undersized <- sizes >= 1L & sizes < 5L
    classified$included_in_figure <- !excluded &
      !undersized[cbind(classified$Endpoint, classified$figure_group)]
  }
  stopifnot(all(classified$figure_group[!excluded] %in% figure_groups[-1L]))

  results <- list()
  for (endpoint in names(inputs)) {
    effects <- inputs[[endpoint]]
    scope <- classified[classified$Endpoint == endpoint, ]
    index <- scope[["Analysis CSV record"]] - 1L
    stopifnot(nrow(scope) == scope_counts[[endpoint]],
              all(effects$fertilizer %in% c("fertilizer", "no fertilizer")),
              setequal(index, which(effects$fertilizer == "fertilizer")),
              all(effects$study.id[index] == scope$StudyID))
    effects$amendment <- rep("No fertilizer", nrow(effects))
    effects$amendment[index] <- scope$figure_group
    included_groups <- c("No fertilizer", scope$figure_group[scope$included_in_figure])
    groups <- figure_groups[figure_groups %in% included_groups]
    result <- analyze(endpoint, effects, groups, adjustment = "holm")
    stopifnot(result$omnibus$observations == nrow(effects) - sum(!scope$included_in_figure))
    results[[endpoint]] <- result
  }

  write.csv(classified, file.path(out, paste0(file_prefix, "_membership.csv")), row.names = FALSE)
  for (statistic in c("summary", "pairwise", "omnibus")) {
    table <- do.call(rbind, lapply(results, `[[`, statistic))
    write.csv(table, file.path(out, paste0(file_prefix, "_", statistic, ".csv")), row.names = FALSE)
  }

  if (plot) {
    source(file.path(out, "plot_co_amendment_orchard.R"), local = TRUE)
    if (split_biochar) {
      colours <- setNames(c("#88CCEE", "#CC6677", "#DDCC77", "#117733", "#888888",
                            "#332288", "#AA4499"), names(labels))
    } else {
      colours <- setNames(c(unname(fertilizer_colours), "#AA4499"), names(labels))
    }
    label_offsets <- if (split_biochar) c(count = 0.23, letter = -0.18) else c(count = 0.20, letter = 0)
    export_co_amendment_panels(
      results, out, labels = labels, colours = colours, title = "Fertilizer / carrier",
      suffix = panel_suffix, preview = paste0(file_prefix, "_preview"), label_offsets = label_offsets
    )
  }
}
