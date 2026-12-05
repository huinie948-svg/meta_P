
# Run from the project root. Use the current workbook's enzyme and substrate classifications.
Sys.setlocale("LC_CTYPE", ".UTF-8")
user_library <- file.path(Sys.getenv("USERPROFILE"), "AppData", "Local", "R", "win-library",
                          paste(R.version$major, sub("\\..*$", "", R.version$minor), sep = "."))
.libPaths(c(user_library, .libPaths()))
suppressPackageStartupMessages({
  library(metafor)
  library(multcompView)
  library(orchaRd)
  library(ggplot2)
  library(patchwork)
})

out <- "JIA/revision"

input <- Sys.getenv("PHOSPHATASE_SUBSTRATE_WORKBOOK", unset = "data_collection.xlsx")
collection <- readxl::read_excel(input, sheet = "Sheet1", col_types = "text",
                                na = c("", "NA"), .name_repair = "minimal")
fields <- c("study id", "variable", "methods", "phosphatase_substrate",
            "xc", "sc", "nc", "xe", "se", "ne")
indices <- match(fields, names(collection))
stopifnot(!anyNA(indices), identical(indices[3:4], 59:60))
data <- as.data.frame(collection[which(collection[["variable"]] == "phosphatase"), indices])
names(data)[c(1L, 3:4)] <- c("study.id", "enzyme", "substrate")
stopifnot(nrow(data) == 1706L, sum(data$study.id == "99") == 6L)

strata <- setNames(c("Acid phosphatase", "Neutral phosphatase", "Alkaline phosphatase",
                     "Phosphodiesterase"),
                   c("Acid phosphatase", "Neutral phosphatase", "Alkaline phosphatase",
                     "Phosphodiesterase"))
labels <- c("pNPP" = "PNPP", "Disodium phenyl phosphate" = "Disodium phenyl phosphate",
            "4-MUF phosphate" = "4-MUF phosphate", "bis-pNPP" = "Bis-pNPP",
            "Disodium diphenylphosphate" = "Disodium diphenylphosphate",
            "Immunoassay" = "Immunoassay")
colours <- setNames(c("#88CCEE", "#CC6677", "#DDCC77", "#AA4499", "#117733", "#4477AA"),
                    unname(labels))
data <- data[data$study.id != "99" & data$enzyme %in% strata &
             data$substrate %in% names(labels) &
             data$substrate != "Immunoassay" & data$enzyme != "Phosphodiesterase", ]
stopifnot(!any(data$substrate == "Immunoassay"), !any(data$enzyme == "Phosphodiesterase"))
strata <- strata[names(strata) != "Phosphodiesterase"]
# StudyID 106 used the phenol colorimetric assay consistent with disodium phenyl phosphate.
# The reported reagent name and evidence are retained in the substrate review table.
study_106_recode <- data$study.id == "106" & data$enzyme == "Acid phosphatase" &
  data$substrate == "Disodium diphenylphosphate"
stopifnot(sum(study_106_recode) == 8L)
data$substrate[study_106_recode] <- "Disodium phenyl phosphate"

numeric_fields <- c("xc", "sc", "nc", "xe", "se", "ne")
data[numeric_fields] <- lapply(data[numeric_fields], as.numeric)
stopifnot(all(data$xc > 0 & data$xe > 0))
data <- escalc(measure = "ROM", m1i = xe, m2i = xc, sd1i = se, sd2i = sc,
               n1i = ne, n2i = nc, data = data, var.names = c("RR", "Vi"))
# Match the original Fig. 3 variance imputation for missing SD or sample size.
prior <- read.csv("phosphatase/ap_effects.csv", fileEncoding = "UTF-8-BOM")
fallback <- unique(prior$Vi[!complete.cases(prior[numeric_fields])])
stopifnot(length(fallback) == 1L, is.finite(fallback), fallback > 0)
missing_variance_inputs <- !complete.cases(data[numeric_fields])
data$RR[missing_variance_inputs] <- log(data$xe[missing_variance_inputs] / data$xc[missing_variance_inputs])
data$Vi[missing_variance_inputs] <- fallback
stopifnot(all(is.finite(data$RR) & is.finite(data$Vi) & data$Vi > 0))

fit <- function(enzyme, inputs = data) {
  keep <- which(inputs[["enzyme"]] == enzyme)
  subset <- as.data.frame(inputs)[keep, , drop = FALSE]
  stopifnot(nrow(subset) > 0L, all(subset$enzyme == enzyme))
  subset$substrate <- unname(labels[subset$substrate])
  stopifnot(!anyNA(subset$substrate))
  groups <- unname(labels)[unname(labels) %in% subset$substrate]
  counts <- table(factor(subset$substrate, levels = groups))
  studies <- split(subset$study.id, subset$substrate)
  coverage <- data.frame(enzyme = strata[[enzyme]], substrate = groups,
                         observations = as.integer(counts),
                         studies = vapply(studies[groups], function(ids) length(unique(ids)), integer(1)),
                         included = as.integer(counts) >= 5L)
  groups <- groups[coverage$included]
  selected <- subset[subset$substrate %in% groups, ]
  selected$substrate <- factor(selected$substrate, levels = groups)
  if (length(groups) == 1L) {
    model <- rma.mv(RR, Vi, random = ~ 1 | study.id,
                    data = selected, method = "REML", sparse = TRUE)
    summary <- transform(coverage[coverage$included, ], lnRR = unname(coef(model)),
                         lower = model$ci.lb, upper = model$ci.ub, p = model$pval,
                         letter = "")
    omnibus <- data.frame(enzyme = strata[[enzyme]], observations = nrow(selected),
                          studies = length(unique(selected$study.id)), QM = NA_real_,
                          df = NA_integer_, p = NA_real_)
    return(list(model = model, observations = selected, coverage = coverage,
                summary = summary, comparisons = NULL, omnibus = omnibus))
  }
  model <- rma.mv(RR, Vi, mods = ~ 0 + substrate, random = ~ 1 | study.id,
                  data = selected, method = "REML", sparse = TRUE)
  coefficients <- coef(model)
  stopifnot(identical(names(coefficients), paste0("substrate", groups)))

  identity <- diag(length(groups))
  pairs <- t(combn(length(groups), 2))
  L <- identity[pairs[, 1], , drop = FALSE] - identity[pairs[, 2], , drop = FALSE]
  difference <- drop(L %*% coefficients)
  se <- sqrt(diag(L %*% vcov(model) %*% t(L)))
  raw_p <- 2 * pnorm(abs(difference / se), lower.tail = FALSE)
  adjusted <- p.adjust(raw_p, method = "holm")
  letters_p <- matrix(1, length(groups), length(groups), dimnames = list(groups, groups))
  letters_p[pairs] <- adjusted
  letters_p[pairs[, 2:1]] <- adjusted
  order_effect <- groups[order(coefficients, decreasing = TRUE)]
  letters <- multcompLetters(letters_p[order_effect, order_effect])$Letters
  test <- anova(model, X = identity[-1, , drop = FALSE] - rep(1, length(groups) - 1) %o% identity[1, ])

  summary <- transform(coverage[coverage$included, ], lnRR = unname(coefficients),
                       lower = model$ci.lb, upper = model$ci.ub, p = model$pval,
                       letter = unname(letters[groups]))
  comparisons <- data.frame(enzyme = strata[[enzyme]], group1 = groups[pairs[, 1]],
                            group2 = groups[pairs[, 2]], difference, lower = difference - qnorm(.975) * se,
                            upper = difference + qnorm(.975) * se, p_raw = raw_p, p_holm = adjusted,
                            shared_studies = mapply(function(a, b) length(intersect(studies[[a]], studies[[b]])),
                                                    groups[pairs[, 1]], groups[pairs[, 2]]))
  omnibus <- data.frame(enzyme = strata[[enzyme]], observations = nrow(selected),
                        studies = length(unique(selected$study.id)), QM = test$QM,
                        df = test$QMdf[1], p = test$QMp)
  list(model = model, observations = selected, coverage = coverage, summary = summary,
       comparisons = comparisons, omnibus = omnibus)
}


results <- lapply(names(strata), fit)
stopifnot(identical(vapply(results, function(x) nrow(x$observations), integer(1)),
                    c(639L, 60L, 653L)))
prefix <- "Phosphatase_Substrate_Subgroups_Three_Enzymes"
for (table in c("summary", "comparisons", "omnibus", "coverage")) {
  result <- do.call(rbind, lapply(results, `[[`, table))
  write.csv(result, file.path(out, paste0(prefix, "_", table, ".csv")), row.names = FALSE, na = "")
  print(result, row.names = FALSE, digits = 6)
}
values <- unlist(lapply(results, function(result) result$observations$RR))
limits <- range(-1.4, 2.6, values[is.finite(values)])
limits <- limits + c(-0.10, 0.32)
span <- diff(limits)
make_panel <- function(result) {
  display <- result$summary
  single <- nrow(display) == 1L
  levels <- if (single) "Overall" else rev(display$substrate)
  display$position <- factor(if (single) "Overall" else display$substrate, levels = levels)
  display$count <- sprintf("k = %d (%d)", display$observations, display$studies)
  display$stars <- ifelse(display$p < .001, "***",
                          ifelse(display$p < .01, "**", ifelse(display$p < .05, "*", "")))
  orchard <- orchard_plot(result$model, mod = if (single) "1" else "substrate", group = "study.id",
                         xlab = "Effect size (lnRR)", trunk.size = 0.5, branch.size = 2,
                         angle = 0, legend.pos = "none", k = FALSE, cb = FALSE,
                         tree.order = if (single) NULL else levels, flip = FALSE)
  panel_colours <- colours
  if (single) {
    levels <- base::levels(orchard$layers[[1]]$data$moderator)
    stopifnot(length(levels) == 1L)
    panel_colours <- setNames(colours[display$substrate], levels)
  }
  display$position <- factor(if (single) levels else display$substrate, levels = levels)
  figure <- orchard +
    geom_text(data = display, aes(x = position, label = count), y = limits[2] - 0.015 * span,
              nudge_x = 0.20, hjust = 1, size = 3.15) +
    geom_text(data = display, aes(x = position, label = letter), y = limits[2] - 0.015 * span,
              hjust = 1, size = 3.15) +
    geom_text(data = display, aes(x = position, label = stars), y = limits[1] + 0.014 * span,
              hjust = 0, size = 3.6, fontface = "bold") +
    scale_fill_manual(values = panel_colours) +
    scale_colour_manual(values = panel_colours) +
    scale_size_continuous(range = c(0.25, 3.3)) +
    scale_x_discrete(limits = levels, labels = function(s) if (single) ifelse(display$substrate == "Bis-pNPP", "bis-pNPP", display$substrate) else ifelse(
      s == "Disodium diphenylphosphate", "Disodium\ndiphenylphosphate",
      ifelse(s == "Disodium phenyl phosphate", "Disodium\nphenyl phosphate",
             ifelse(s == "PNPP", "pNPP", ifelse(s == "Bis-pNPP", "bis-pNPP", s))))) +
    scale_y_continuous(breaks = scales::breaks_pretty(6), expand = expansion(mult = 0)) +
    coord_flip(ylim = limits) +
    labs(title = display$enzyme[1], x = NULL, y = "Effect size (lnRR)") +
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
caption <- paste("k = observations (studies). Letters indicate Holm-adjusted comparisons within each panel.",
                 "Groups with fewer than five observations are omitted.")

figure <- wrap_plots(lapply(results, make_panel), nrow = 1) +
  plot_annotation(tag_levels = "A",
                  caption = caption,
                  theme = theme(plot.caption = element_text(hjust = 0, size = 9, family = "Arial")))
ggsave(file.path(out, paste0(prefix, ".pdf")), figure, width = 13.4, height = 3.6,
       device = cairo_pdf, bg = "white")
ggsave(file.path(out, paste0(prefix, ".png")), figure, width = 13.4, height = 3.6,
       dpi = 300, bg = "white")
