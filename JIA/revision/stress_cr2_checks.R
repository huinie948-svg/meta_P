# Run from the project root after stress_subgroups.R --with-no-stress.
user_library <- file.path(Sys.getenv("USERPROFILE"), "AppData", "Local", "R", "win-library",
                          paste(R.version$major, sub("\\..*$", "", R.version$minor), sep = "."))
.libPaths(c("R_libs", user_library, .libPaths()))
suppressPackageStartupMessages(library(metafor))
suppressPackageStartupMessages(library(clubSandwich))
suppressPackageStartupMessages(library(multcompView))

out <- "JIA/revision"
audit <- read.csv(file.path(out, "stress_all_observations_classified.csv"), fileEncoding = "UTF-8")
plotted <- read.csv(file.path(out, "stress_fig2_4_subgroup_results.csv"))
labels <- c("No reported stress" = "No stress", "Metal/metalloid" = "Metal/metalloid",
            Drought = "Drought", Salinity = "Salinity")
audit$group <- unname(labels[audit$stress_class])

fit_joint <- function(points, groups) {
  points$stress_plot <- factor(points$group, levels = groups)
  rma.mv(yi = RR, V = Vi, mods = ~ 0 + stress_plot, random = ~ 1 | study.id,
         data = points, method = "REML", sparse = TRUE)
}

endpoints <- c("AP", "Phosphatase", "TP")
checks <- lapply(endpoints, function(endpoint) {
  figure <- plotted[plotted$endpoint == endpoint, ]
  groups <- figure$group
  points <- audit[audit$endpoint == endpoint & audit$group %in% groups, ]
  model <- fit_joint(points, groups)
  estimates <- unname(coef(model))
  stopifnot(isTRUE(all.equal(estimates, figure$lnRR)),
            identical(as.integer(table(factor(points$group, levels = groups))), figure$effects))

  pairs <- t(combn(seq_along(groups), 2))
  first <- pairs[, 1]
  second <- pairs[, 2]
  contrasts <- diag(length(groups))[first, , drop = FALSE] - diag(length(groups))[second, , drop = FALSE]
  rownames(contrasts) <- paste(groups[first], groups[second], sep = " minus ")
  robust <- linear_contrast(model, vcov = "CR2", cluster = points$study.id, contrasts = contrasts,
                            test = "Satterthwaite", p_values = TRUE)
  adjusted <- p.adjust(robust$p_val, method = "holm")
  stopifnot(all(is.finite(adjusted)), all(robust$df > 0))
  p_matrix <- matrix(1, length(groups), length(groups), dimnames = list(groups, groups))
  p_matrix[pairs] <- adjusted
  p_matrix[pairs[, 2:1]] <- adjusted
  ordered <- groups[order(estimates, decreasing = TRUE)]
  lettering <- multcompLetters(p_matrix[ordered, ordered, drop = FALSE])$Letters
  pairwise <- data.frame(endpoint, group1 = groups[first], group2 = groups[second],
                         difference = robust$Est, SE_CR2 = robust$SE, df = robust$df,
                         lower = robust$CI_L, upper = robust$CI_U,
                         p_raw = robust$p_val, p_holm = adjusted)
  figure$letter_cr2_holm <- unname(lettering[groups])
  list(pairwise = pairwise, letters = figure, points = points)
})

pairwise <- do.call(rbind, lapply(checks, `[[`, "pairwise"))
letters <- do.call(rbind, lapply(checks, `[[`, "letters"))
write.csv(pairwise, file.path(out, "stress_fig2_4_CR2_Holm_comparisons.csv"), row.names = FALSE)
write.csv(letters[c("endpoint", "group", "effects", "studies", "letter", "letter_cr2_holm")],
          file.path(out, "stress_fig2_4_CR2_Holm_letters.csv"), row.names = FALSE)

ap <- checks[[1]]$points
salinity <- ap[ap$group == "Salinity", ]
stopifnot(sum(salinity$study.id == 186) == 6)
sensitivity <- do.call(rbind, lapply(c(FALSE, TRUE), function(omit) {
  subgroup <- if (omit) salinity[salinity$study.id != 186, ] else salinity
  joint_data <- if (omit) ap[ap$study.id != 186, ] else ap
  subgroup_model <- rma.mv(yi = RR, V = Vi, random = ~ 1 | study.id,
                           data = subgroup, method = "REML", sparse = TRUE)
  joint_model <- fit_joint(joint_data, plotted$group[plotted$endpoint == "AP"])
  subgroup_cr2 <- coef_test(subgroup_model, vcov = "CR2", cluster = subgroup$study.id,
                            test = "Satterthwaite")
  joint_cr2 <- coef_test(joint_model, vcov = "CR2", cluster = joint_data$study.id,
                         coefs = "stress_plotSalinity", test = "Satterthwaite")
  estimates <- rbind(subgroup_cr2, joint_cr2)
  half_width <- qt(0.975, estimates$df_Satt) * estimates$SE
  data.frame(model = c("Salinity subgroup", "Figure joint model"), excluded_186 = omit,
             effects = nrow(subgroup), studies = length(unique(subgroup$study.id)),
             lnRR = estimates$beta, lower = estimates$beta - half_width,
             upper = estimates$beta + half_width, df = estimates$df_Satt, p = estimates$p_Satt,
             row.names = NULL)
}))
write.csv(sensitivity, file.path(out, "AP_salinity_Study186_CR2_sensitivity.csv"), row.names = FALSE)
print(pairwise, row.names = FALSE, digits = 4)
print(letters[c("endpoint", "group", "letter", "letter_cr2_holm")], row.names = FALSE)
print(sensitivity, row.names = FALSE, digits = 4)
