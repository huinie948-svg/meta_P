# Run from the project root. The source effect sizes remain unchanged.
.libPaths(c("R_libs", .libPaths()))
suppressPackageStartupMessages(library(metafor))
suppressPackageStartupMessages(library(clubSandwich))

sources <- c(AP = "AP/ap_effects.csv",
             Phosphatase = "phosphatase/ap_effects.csv",
             TP = "TP/ap_effects.csv")
classes <- c("No reported stress", "Drought", "Salinity", "Metal/metalloid",
             "Alkalinity", "Combined salinity and alkalinity", "Organic contamination",
             "Disease/pathogen", "Unresolved")

classify <- function(endpoint, path) {
  d <- read.csv(path, fileEncoding = "UTF-8-BOM")
  label <- tolower(trimws(d$specific.background))
  absent <- is.na(label) | label == ""
  d$stress_class <- NA_character_
  d$coding_basis <- "Extracted treatment label"

  d$stress_class[absent & d$stress == "no stress"] <- "No reported stress"
  d$stress_class[label %in% "dry"] <- "Drought"
  d$stress_class[label %in% "salt"] <- "Salinity"
  d$stress_class[label %in% "alkali"] <- "Alkalinity"
  d$stress_class[label %in% "salt+alkali"] <- "Combined salinity and alkalinity"
  d$stress_class[label %in% c("as", "cd", "pb", "heavy metal") |
                   startsWith(ifelse(absent, "", label), "as(")] <- "Metal/metalloid"
  d$stress_class[label %in% "polychlorinated biphenyls"] <- "Organic contamination"

  copper <- d$study.id == 89 & label %in% "heavy metal"
  stopifnot(all(d$stress[copper] == "no stress"), all(grepl("^cu [2-8]00mg/kg$", d$rate[copper])))
  d$coding_basis[copper] <- "Duan et al. 2022, p. 3: separate Cu dose and zero-dose arms"
  saline_soil <- endpoint == "Phosphatase" & d$study.id == 131 & absent & d$stress == "stress"
  d$stress_class[saline_soil] <- "Salinity"
  d$coding_basis[saline_soil] <- "Shi et al. 2023, Fig. 5: saline versus neutral soil"
  sodium_chloride <- endpoint == "Phosphatase" & d$study.id == 294 &
    label %in% c("50mm", "100mm", "200mm", "300mm")
  d$stress_class[sodium_chloride] <- "Salinity"
  d$coding_basis[sodium_chloride] <- "Kumar et al. 2021, p. 4: NaCl treatment concentrations"
  # The cited AP source reports NaCl, whereas the worksheet codes field capacity.
  # The available record does not link those observations to the source arms.
  unresolved <- endpoint == "AP" & d$study.id == 186
  d$stress_class[unresolved] <- "Unresolved"
  d$coding_basis[unresolved] <- "Ouhaddou et al. 2023: source salinity design conflicts with worksheet"

  stopifnot(!anyNA(d$stress_class), all(d$stress_class %in% classes),
            all(is.finite(d$RR)), all(is.finite(d$Vi) & d$Vi > 0), !anyNA(d$study.id))
  d$endpoint <- endpoint
  d$source_csv_row <- seq_len(nrow(d)) + 1L
  d[c("endpoint", "source_csv_row", "study.id", "publication", "stress", "specific.background",
      "rate", "stress_class", "coding_basis", "RR", "Vi")]
}

out <- "JIA/revision"
args <- commandArgs(trailingOnly = TRUE)
with_baseline <- "--with-no-stress" %in% args
stress_only <- "--classified-stress" %in% args
if (stress_only || with_baseline) {
  audit <- read.csv(file.path(out, "stress_observations_classified.csv"), fileEncoding = "UTF-8-BOM")
  stopifnot(all(audit$stress == "stress"), all(audit$stress_class %in% classes),
            !any(audit$stress_class %in% c("No reported stress", "Unresolved")))
  for (endpoint in names(sources)) {
    source <- read.csv(sources[[endpoint]], fileEncoding = "UTF-8-BOM")
    selected <- audit$endpoint == endpoint
    index <- audit$source_csv_row[selected] - 1L
    stopifnot(identical(sort(index), which(source$stress == "stress")),
              all(audit$study.id[selected] == source$study.id[index]))
    audit$RR[selected] <- source$RR[index]
    audit$Vi[selected] <- source$Vi[index]
  }
  stopifnot(nrow(audit) == 498, all(audit$endpoint %in% names(sources)),
            all(is.finite(audit$RR)), all(is.finite(audit$Vi) & audit$Vi > 0))
  if (with_baseline) {
    original <- do.call(rbind, Map(classify, names(sources), sources))
    other <- original[original$stress == "no stress", names(audit)]
    additions <- other[other$stress_class == "Metal/metalloid", ]
    stopifnot(nrow(additions) == 8, all(additions$study.id == 89),
              sum(additions$endpoint == "AP") == 4, sum(additions$endpoint == "Phosphatase") == 4)
    audit <- rbind(audit, other)
    stopifnot(nrow(audit) == 3007, !anyDuplicated(audit[c("endpoint", "source_csv_row")]),
              sum(audit$stress_class == "Unresolved") == 12)
    write.csv(audit, file.path(out, "stress_all_observations_classified.csv"),
              row.names = FALSE, fileEncoding = "UTF-8")
    audit <- audit[audit$stress_class != "Unresolved", ]
    classes <- setdiff(classes, "Unresolved")
  } else {
    classes <- setdiff(classes, c("No reported stress", "Unresolved"))
  }
} else {
  audit <- do.call(rbind, Map(classify, names(sources), sources))
  stopifnot(nrow(audit) == 3007)
  write.csv(audit, file.path(out, "stress_subgroup_coding.csv"), row.names = FALSE, fileEncoding = "UTF-8")
}

summarize <- function(d, stress_class, endpoint) {
  selected <- d[d$stress_class == stress_class, ]
  studies <- length(unique(selected$study.id))
  result <- data.frame(endpoint, stress_class, effects = nrow(selected), studies,
                       original_stress_effects = sum(selected$stress == "stress"),
                       original_stress_studies = length(unique(selected$study.id[selected$stress == "stress"])),
                       lnRR = NA_real_, lower = NA_real_, upper = NA_real_, df = NA_real_)
  # Treat smaller groups as composition data in this exploratory analysis.
  if (studies >= 5 && stress_class != "Unresolved") {
    model <- rma.mv(RR, Vi, random = ~ 1 | study.id, data = selected, method = "REML", sparse = TRUE)
    robust <- coef_test(model, vcov = "CR2", cluster = selected$study.id, test = "Satterthwaite")
    half_width <- qt(0.975, df = robust$df_Satt) * robust$SE
    result[c("lnRR", "lower", "upper", "df")] <-
      list(robust$beta, robust$beta - half_width, robust$beta + half_width, robust$df_Satt)
  }
  result
}

results <- do.call(rbind, lapply(names(sources), function(endpoint) {
  d <- audit[audit$endpoint == endpoint, ]
  do.call(rbind, lapply(classes, function(group) summarize(d, group, endpoint)))
}))
result_name <- if (with_baseline) {
  "stress_with_no_stress_model_results.csv"
} else if (stress_only) {
  "stress_only_model_results.csv"
} else {
  "stress_subgroup_results.csv"
}
write.csv(results, file.path(out, result_name), row.names = FALSE)
print(results, row.names = FALSE, digits = 3)

salinity_checks <- do.call(rbind, lapply(c("AP", "Phosphatase"), function(endpoint) {
  saline <- audit[audit$endpoint == endpoint & audit$stress_class == "Salinity", ]
  most_records <- as.integer(names(which.max(table(saline$study.id))))
  checked <- summarize(saline[saline$study.id != most_records, ], "Salinity", endpoint)
  checked$omitted_study <- most_records
  checked
}))
if (stress_only || with_baseline) {
  # Show each study's unweighted mean for classes with too few studies for the pooled model.
  sparse_classes <- results[is.na(results$lnRR) & results$effects > 0, c("endpoint", "stress_class")]
  sparse_rows <- merge(audit, sparse_classes, by = c("endpoint", "stress_class"))
  group <- sparse_rows[c("endpoint", "stress_class", "study.id")]
  descriptive <- aggregate(list(mean_lnRR = sparse_rows$RR), group, mean)
  counts <- aggregate(list(effects = sparse_rows$RR), group, length)
  descriptive <- merge(descriptive, counts, by = names(group))
  sparse_name <- if (with_baseline) "stress_with_no_stress_sparse_study_means.csv" else
    "stress_only_sparse_study_means.csv"
  write.csv(descriptive, file.path(out, sparse_name), row.names = FALSE)
  print(descriptive, row.names = FALSE, digits = 3)
  checks <- salinity_checks
  if (with_baseline) {
    baseline_checks <- do.call(rbind, lapply(names(sources), function(endpoint) {
      baseline <- audit[audit$endpoint == endpoint & audit$stress_class == "No reported stress", ]
      most_precise <- baseline$study.id[which.min(baseline$Vi)]
      checked <- summarize(baseline[baseline$study.id != most_precise, ], "No reported stress", endpoint)
      checked$omitted_study <- most_precise
      checked
    }))
    checks <- rbind(checks, baseline_checks)
  }
  sensitivity_name <- if (with_baseline) "stress_with_no_stress_sensitivity.csv" else
    "stress_only_sensitivity.csv"
} else {
  baseline_checks <- do.call(rbind, lapply(names(sources), function(endpoint) {
    baseline <- audit[audit$endpoint == endpoint & audit$stress_class == "No reported stress", ]
    most_precise <- baseline$study.id[which.min(baseline$Vi)]
    checked <- summarize(baseline[baseline$study.id != most_precise, ], "No reported stress", endpoint)
    checked$omitted_study <- most_precise
    checked
  }))
  checks <- rbind(baseline_checks, salinity_checks)
  sensitivity_name <- "stress_subgroup_sensitivity.csv"
}
write.csv(checks, file.path(out, sensitivity_name), row.names = FALSE)
print(checks, row.names = FALSE, digits = 3)
