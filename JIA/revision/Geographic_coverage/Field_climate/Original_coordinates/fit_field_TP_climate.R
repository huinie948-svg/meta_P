invisible(Sys.setlocale("LC_CTYPE", ".UTF-8"))
user_library <- file.path(Sys.getenv("USERPROFILE"), "AppData", "Local", "R", "win-library",
                          paste(R.version$major, sub("\\..*$", "", R.version$minor), sep = "."))
.libPaths(c(user_library, .libPaths()))
suppressPackageStartupMessages(library(metafor))

out <- "JIA/revision/Geographic_coverage/Field_climate/Original_coordinates"
climate <- read.csv(file.path(out, "TP_climate_original_coordinates.csv"), fileEncoding = "UTF-8-BOM")
source_tp <- read.csv("TP/ap_effects.csv", fileEncoding = "UTF-8-BOM")
d <- source_tp[which(trimws(tolower(source_tp$experimental.type)) == "field"),
               c("study.id", "RR", "Vi")]
stopifnot(!anyDuplicated(climate$StudyID), nrow(d) == 32L, nrow(climate) == 12L,
          all(as.integer(table(factor(d$study.id, levels = climate$StudyID))) == climate$Observations))
idx <- match(d$study.id, climate$StudyID)
d$MAP_100 <- climate$MAP_mm[idx] / 100
d$MAT_C <- climate$MAT_C[idx]
stopifnot(all(vapply(d, function(x) all(is.finite(x)), logical(1))), all(d$Vi > 0))

results <- lapply(c("MAP_100", "MAT_C"), function(moderator) {
  model <- rma.mv(RR, Vi, mods = reformulate(moderator), random = ~ 1 | study.id,
                  data = d, method = "REML", sparse = TRUE)
  i <- match(moderator, names(coef(model)))
  data.frame(Moderator = moderator, Observations = model$k, Studies = length(unique(d$study.id)),
             Slope = unname(coef(model)[i]), SE = model$se[i], CI_lower = model$ci.lb[i],
             CI_upper = model$ci.ub[i], P = model$pval[i], Study_variance = model$sigma2[1])
})
summary <- do.call(rbind, results)
write.csv(summary, file.path(out, "TP_climate_REML_summary.csv"), row.names = FALSE)
print(summary, row.names = FALSE, digits = 8)
