# Run from the project root. Use the current methods column in the collection workbook.
user_library <- file.path(Sys.getenv("USERPROFILE"), "AppData", "Local", "R", "win-library",
                          paste(R.version$major, sub("\\..*$", "", R.version$minor), sep = "."))
.libPaths(c(user_library, .libPaths()))
suppressPackageStartupMessages({
  library(metafor)
  library(multcompView)
})
out <- "JIA/revision"
source(file.path(out, "plot_co_amendment_orchard.R"))
input <- Sys.getenv("PHOSPHATASE_FIG3_WORKBOOK", unset = "data_collection.xlsx")
collection <- readxl::read_excel(input, sheet = "Sheet1", col_types = "text", na = c("", "NA"),
                                .name_repair = "minimal")
fields <- c("study id", "variable", "methods", "xc", "sc", "nc", "xe", "se", "ne")
stopifnot(all(fields %in% names(collection)))
data <- as.data.frame(collection[tolower(trimws(collection[["variable"]])) == "phosphatase",
                                 match(fields, names(collection))])
names(data)[1L] <- "study.id"
stopifnot(nrow(data) == 1706L)

labels <- c("Phosphodiesterase" = "Phosphodiesterase",
            "Neutral phosphatase" = "Neutral\nphosphatase",
            "Alkaline phosphatase" = "Alkaline\nphosphatase",
            "Acid phosphatase" = "Acid\nphosphatase")
groups <- names(labels)
colours <- setNames(c("#117733", "#DDCC77", "#CC6677", "#88CCEE"), groups)
data$enzyme_type <- factor(trimws(data$methods), levels = groups)
selected <- data[!is.na(data$enzyme_type), ]
numeric_fields <- c("xc", "sc", "nc", "xe", "se", "ne")
selected[numeric_fields] <- lapply(selected[numeric_fields], as.numeric)
stopifnot(all(complete.cases(selected[c("study.id", "xc", "xe")])),
          all(selected$xc > 0 & selected$xe > 0))
selected <- escalc(measure = "ROM", m1i = xe, m2i = xc, sd1i = se, sd2i = sc,
                   n1i = ne, n2i = nc, data = selected, var.names = c("RR", "Vi"))
# The original analysis file used a common variance for rows with missing SD or n.
prior <- read.csv("phosphatase/ap_effects.csv", fileEncoding = "UTF-8-BOM")
prior_missing <- !complete.cases(prior[numeric_fields])
fallback <- unique(prior$Vi[prior_missing])
stopifnot(length(fallback) == 1L, is.finite(fallback), fallback > 0)
uses_fallback <- !complete.cases(selected[numeric_fields])
selected$RR[uses_fallback] <- log(selected$xe[uses_fallback] / selected$xc[uses_fallback])
selected$Vi[uses_fallback] <- fallback
blocks <- split(selected$study.id, selected$enzyme_type)
stopifnot(all(lengths(blocks) > 0L),
          all(is.finite(selected$RR) & is.finite(selected$Vi) & selected$Vi > 0))
model <- rma.mv(RR, Vi, mods = ~ 0 + enzyme_type, random = ~ 1 | study.id,
                data = selected, method = "REML", sparse = TRUE)
stopifnot(identical(names(coef(model)), paste0("enzyme_type", groups)))

identity <- diag(length(groups))
pairs <- t(combn(length(groups), 2))
contrast <- identity[pairs[, 1], , drop = FALSE] - identity[pairs[, 2], , drop = FALSE]
difference <- drop(contrast %*% coef(model))
se <- sqrt(diag(contrast %*% vcov(model) %*% t(contrast)))
raw_p <- 2 * pnorm(abs(difference / se), lower.tail = FALSE)
adjusted <- p.adjust(raw_p, method = "holm")
p_matrix <- matrix(1, length(groups), length(groups), dimnames = list(groups, groups))
p_matrix[pairs] <- adjusted
p_matrix[pairs[, 2:1]] <- adjusted
ordered <- groups[order(coef(model), decreasing = TRUE)]
letters <- multcompLetters(p_matrix[ordered, ordered])$Letters
omnibus <- anova(model, X = identity[-1, , drop = FALSE] -
                          rep(1, length(groups) - 1L) %o% identity[1, ])
summary <- data.frame(group = groups,
                      observations = unname(lengths(blocks)),
                      studies = unname(vapply(blocks, function(x) length(unique(x)), integer(1))),
                      fallback_variance_n = unname(as.integer(tapply(uses_fallback, selected$enzyme_type, sum))),
                      lnRR = unname(coef(model)), lower = model$ci.lb, upper = model$ci.ub,
                      p = model$pval, letter = unname(letters[groups]))
comparisons <- data.frame(group1 = groups[pairs[, 1]], group2 = groups[pairs[, 2]],
                          difference, lower = difference - qnorm(.975) * se,
                          upper = difference + qnorm(.975) * se, p_raw = raw_p, p_holm = adjusted)
overall <- data.frame(observations = model$k, studies = length(unique(selected$study.id)),
                      QM = omnibus$QM, df = omnibus$QMdf[1], p = omnibus$QMp)
for (table in c("summary", "comparisons", "overall")) {
  result <- get(table)
  write.csv(result, file.path(out, paste0("Fig3_Phosphatase_types_", table, ".csv")), row.names = FALSE)
  print(result, row.names = FALSE, digits = 6)
}

frame <- list(fig = 3L, x = c(412.361389, 504.634308), height = 72.549927,
              zero = 449.985, step = 20.152, ticks = -1:2, stroke = 0.32007056)
render_dir <- Sys.getenv("PHOSPHATASE_FIG3_RENDER_DIR", unset = tempdir())
manifest <- draw_fertilizer_panel(list(summary = summary, model = model), frame,
                                  render_dir, labels, colours, title = "Methods",
                                  suffix = "Methods_panel_raw", moderator = "enzyme_type",
                                  effect_label = "Effect size (lnRR)")
write.csv(manifest, file.path(render_dir, "phosphatase_types_panel_manifest.csv"), row.names = FALSE)
