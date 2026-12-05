# Run from the project root. Reuses lnRR and sampling variances from the original analysis.
user_library <- file.path(Sys.getenv("USERPROFILE"), "AppData", "Local", "R", "win-library",
                          paste(R.version$major, sub("\\..*$", "", R.version$minor), sep = "."))
.libPaths(c("R_libs", user_library, .libPaths()))
suppressPackageStartupMessages(library(metafor))
suppressPackageStartupMessages(library(multcompView))

out <- "JIA/revision"
endpoints <- c(AP = "AP/ap.csv", Phosphatase = "phosphatase/phophatase.csv", TP = "TP/TP.csv")


load_endpoint <- function(endpoint, raw_path) {
  raw <- read.csv(raw_path, fileEncoding = "UTF-8-BOM", na.strings = c("", "NA", "na"))
  effect_path <- file.path(dirname(raw_path), "ap_effects.csv")
  effects <- read.csv(effect_path, fileEncoding = "UTF-8-BOM")
  verify <- c("study.id", "xe", "se", "ne", "xc", "sc", "nc")
  stopifnot(nrow(raw) == nrow(effects), all(verify %in% names(raw)),
            all(verify %in% names(effects)))
  for (column in verify) {
    stopifnot(isTRUE(all.equal(as.numeric(raw[[column]]), effects[[column]],
                                tolerance = 1e-10, check.attributes = FALSE)))
  }


  effects
}

analyze <- function(endpoint, all_effects, groups, adjustment = if (endpoint == "AP") "none" else "holm",
                    control = list()) {
  selected <- all_effects[all_effects$amendment %in% groups, ]
  selected$amendment <- factor(selected$amendment, levels = groups)
  blocks <- split(selected$study.id, selected$amendment)
  stopifnot(all(lengths(blocks) >= 5))
  model <- rma.mv(RR, Vi, mods = ~ 0 + amendment, random = ~ 1 | study.id,
                  data = selected, method = "REML", sparse = TRUE, control = control)
  stopifnot(identical(names(coef(model)), paste0("amendment", groups)))

  n_groups <- length(groups)
  indicator <- diag(n_groups)
  pairs <- t(combn(n_groups, 2))
  contrast <- indicator[pairs[, 1], , drop = FALSE] - indicator[pairs[, 2], , drop = FALSE]
  difference <- drop(contrast %*% coef(model))
  standard_error <- sqrt(diag(contrast %*% vcov(model) %*% t(contrast)))
  p <- 2 * pnorm(abs(difference / standard_error), lower.tail = FALSE)
  # The original fertilizer code uses raw p-values for AP and Holm for the other endpoints.
  p_used <- p.adjust(p, method = adjustment)
  p_matrix <- matrix(1, n_groups, n_groups, dimnames = list(groups, groups))
  p_matrix[pairs] <- p_used
  p_matrix[pairs[, 2:1]] <- p_used
  ordered_groups <- groups[order(coef(model), decreasing = TRUE)]
  letters <- multcompLetters(p_matrix[ordered_groups, ordered_groups])$Letters

  omnibus_contrast <- indicator[-1, ] - rep(1, n_groups - 1L) %o% indicator[1, ]
  omnibus <- anova(model, X = omnibus_contrast)

  summary <- data.frame(endpoint, group = groups, observations = unname(lengths(blocks)),
                        studies = unname(vapply(blocks, function(x) length(unique(x)), integer(1))),
                        lnRR = unname(coef(model)), lower = model$ci.lb, upper = model$ci.ub,
                        p = model$pval, letter = unname(letters[groups]))
  summary$percent <- 100 * expm1(summary$lnRR)
  summary$percent_lower <- 100 * expm1(summary$lower)
  summary$percent_upper <- 100 * expm1(summary$upper)
  comparisons <- data.frame(
    endpoint, group1 = groups[pairs[, 1]], group2 = groups[pairs[, 2]], difference,
    lower = difference - qnorm(.975) * standard_error,
    upper = difference + qnorm(.975) * standard_error, p_raw = p,
    adjustment, p_used, significant = p_used < .05,
    overlapping_studies = mapply(function(a, b) length(intersect(blocks[[a]], blocks[[b]])),
                                 pairs[, 1], pairs[, 2]))
  overall <- data.frame(
    endpoint, total = nrow(all_effects), observations = nrow(selected),
    studies = length(unique(selected$study.id)), QM = omnibus$QM, df = omnibus$QMdf[1],
    p = omnibus$QMp, adjustment, significant_pairs = sum(comparisons$significant))
  list(summary = summary, pairwise = comparisons, omnibus = overall, model = model)
}

inputs <- Map(load_endpoint, names(endpoints), endpoints)
args <- commandArgs(trailingOnly = TRUE)
source(file.path(out, "fertilizer_from_ba.R"))
run_fertilizer_from_ba(inputs, out, plot = "--plot" %in% args, split_biochar = TRUE)
