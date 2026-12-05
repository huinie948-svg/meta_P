invisible(Sys.setlocale("LC_CTYPE", ".UTF-8"))
user_library <- file.path(Sys.getenv("USERPROFILE"), "AppData", "Local", "R", "win-library",
                          paste(R.version$major, sub("\\..*$", "", R.version$minor), sep = "."))
.libPaths(c(user_library, "R_libs", .libPaths()))
suppressPackageStartupMessages(library(metafor))

sources <- c(AP = "AP/ap_effects.csv", Phosphatase = "phosphatase/ap_effects.csv", TP = "TP/ap_effects.csv")
# Published Table S1 rows, rounded to four decimals.
published <- rbind(AP = c(1114, 205, .2300, .1773, .2826, -.5108, .9707, .1421),
                   Phosphatase = c(1706, 197, .2623, .2214, .3033, -.2875, .8121, .0783),
                   TP = c(187, 49, .0182, -.0367, .0732, -.3487, .3852, .0343))
control <- list(optimizer = "optim", optmethod = "BFGS", maxit = 20000)
results <- lapply(names(sources), function(endpoint) {
  d <- read.csv(sources[[endpoint]], fileEncoding = "latin1")
  stopifnot(!anyNA(d$study.id), all(is.finite(d$RR)), all(is.finite(d$Vi) & d$Vi > 0))
  d$study.id <- factor(d$study.id)
  d$effect.id <- seq_len(nrow(d))
  base <- rma.mv(RR, Vi, random = ~ 1 | study.id, data = d, method = "REML",
                 sparse = FALSE, control = control)
  nested <- rma.mv(RR, Vi, random = ~ 1 | study.id/effect.id, data = d, method = "REML",
                   sparse = TRUE, control = control)
  check <- rma.mv(RR, Vi, random = ~ 1 | study.id/effect.id, data = d, method = "REML",
                  sparse = TRUE)
  stopifnot(nested$s.nlevels[1] == nlevels(d$study.id), nested$s.nlevels[2] == nrow(d),
            abs(as.numeric(logLik(nested) - logLik(check))) < 1e-5,
            max(abs(nested$sigma2 - check$sigma2)) < 2e-5)

  # Intercept-only trace formula: tr(P) = sum(w) - sum(w^2) / sum(w).
  w <- 1/d$Vi
  typical_vi <- (nrow(d) - 1)/(sum(w) - sum(w*(w/sum(w))))
  baseline_pi <- predict(base)
  original <- c(base$k, nlevels(d$study.id), coef(base), base$ci.lb, base$ci.ub,
                baseline_pi$pi.lb, baseline_pi$pi.ub, base$sigma2)
  stopifnot(all(abs(original - published[endpoint, ]) <= 0.00005 + 1e-7))

  summarize <- function(model, label) {
    prediction <- predict(model)
    tau <- model$sigma2
    i2 <- 100*tau/(sum(tau) + typical_vi)
    pi_check <- unname(coef(model)) + c(-1, 1)*qnorm(.975)*sqrt(model$se^2 + sum(tau))
    stopifnot(all(abs(pi_check - c(prediction$pi.lb, prediction$pi.ub)) < 1e-8))
    data.frame(endpoint = endpoint, model = label, k = model$k, studies = nlevels(d$study.id),
               lnRR = unname(coef(model)), CI_lower = model$ci.lb, CI_upper = model$ci.ub,
               p = model$pval, PI_lower = prediction$pi.lb, PI_upper = prediction$pi.ub,
               variance_between = tau[1], variance_within = if (length(tau) == 2) tau[2] else NA_real_,
               variance_total = sum(tau), I2_total = sum(i2), I2_between = i2[1],
               I2_within = if (length(i2) == 2) i2[2] else NA_real_, typical_sampling_variance = typical_vi)
  }
  rbind(summarize(base, "Table S1 original"), summarize(nested, "Three-level REML"))
})
output <- do.call(rbind, results)
write.csv(output, "JIA/revision/Comment_3_three_level_heterogeneity.csv", row.names = FALSE)
print(output, row.names = FALSE, digits = 7)
cat("metafor", as.character(packageVersion("metafor")), "\n")
