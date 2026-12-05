library(rfPermute)
library(randomForest)
library(ggplot2)
library(patchwork)

run_endpoint_rf <- function(csv_path, formula_obj, endpoint_label, seed = 123, num_cores = 16) {
  dat <- read.csv(csv_path, fileEncoding = "latin1")
  set.seed(seed)
  rf_mod <- rfPermute(
    formula_obj,
    data = dat,
    na.action = na.roughfix,
    importance = TRUE,
    ntree = 500,
    num.rep = 999,
    num.cores = num_cores
  )
  imp <- as.data.frame(importance(rf_mod))
  imp$Variable <- rownames(imp)
  imp$Endpoint <- endpoint_label
  imp <- imp[order(imp$`%IncMSE`, decreasing = TRUE), ]
  imp <- imp[, c("Endpoint", "Variable", "%IncMSE", "%IncMSE.pval", "IncNodePurity", "IncNodePurity.pval")]
  rownames(imp) <- NULL
  imp
}

res_ap <- run_endpoint_rf(
  "AP/ap_effects.csv",
  RR ~ experimental.duration + soil.ph + soil.tc + soil.soc + tn + tp + organic.p + tk + an + ap + ak,
  "AP"
)
res_phos <- run_endpoint_rf(
  "phosphatase/ap_effects.csv",
  RR ~ experimental.duration + soil.ph + soil.tc + soil.soc + tn + tp + organic.p + tk + an + ap + ak,
  "Phosphatase"
)
res_tp <- run_endpoint_rf(
  "TP/ap_effects.csv",
  RR ~ experimental.duration + soil.ph + soil.tc + soil.soc + tn + tp + tk + an + ap + ak,
  "TP"
)

all_res <- rbind(res_ap, res_phos, res_tp)
write.csv(all_res, "JIA/revision/Fig5A_rfPermute_999_results.csv", row.names = FALSE)

cat("\n=== AP (num.rep = 999) ===\n")
print(res_ap)
cat("\n=== Phosphatase (num.rep = 999) ===\n")
print(res_phos)
cat("\n=== TP (num.rep = 999) ===\n")
print(res_tp)

label_map <- c(
  soil.ph = "pH",
  experimental.duration = "Experimental duration",
  soil.soc = "Soil SOC",
  ap = "AP",
  tp = "TP",
  tn = "TN",
  ak = "AK",
  an = "AN",
  tk = "TK",
  soil.tc = "TC",
  organic.p = "OP"
)

make_panel <- function(df, title_txt) {
  df$Label <- ifelse(df$Variable %in% names(label_map), label_map[df$Variable], df$Variable)
  df$Label <- factor(df$Label, levels = df$Label)
  df$Sig <- ifelse(df$`%IncMSE.pval` < 0.05, "sig", "ns")
  df$P_lab <- ifelse(
    df$`%IncMSE.pval` <= 0.001,
    "P = 0.001",
    paste0("P = ", formatC(df$`%IncMSE.pval`, format = "f", digits = 3))
  )
  ymax <- max(df$`%IncMSE`, na.rm = TRUE) * 1.1
  ggplot(df, aes(x = Label, y = `%IncMSE`, fill = Sig)) +
    geom_col(width = 0.52, color = NA) +
    geom_text(
      aes(y = pmax(`%IncMSE` * 0.08, ymax * 0.02), label = P_lab),
      angle = 90, vjust = 0.5, hjust = 0, size = 3.0, color = "black"
    ) +
    scale_fill_manual(values = c(sig = "#4A90E2", ns = "grey80")) +
    scale_y_continuous(name = "Increase in MSE (%)", limits = c(0, ymax), expand = expansion(mult = c(0, 0.04))) +
    labs(x = NULL, title = title_txt) +
    theme_bw() +
    theme(
      panel.grid = element_blank(),
      legend.position = "none",
      axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, color = "black", size = 10),
      axis.text.y = element_text(color = "black", size = 10),
      axis.title = element_text(size = 11),
      plot.title = element_text(size = 11, hjust = 0)
    )
}

p1 <- make_panel(res_ap, "lnRR of Soil available P")
p2 <- make_panel(res_phos, "lnRR of Soil phosphatase")
p3 <- make_panel(res_tp, "lnRR of Soil total P")
p_combined <- p1 + p2 + p3 + plot_layout(ncol = 3)

ggsave("JIA/revision/Fig5A_rfPermute_999_panels.pdf", p_combined, width = 14, height = 4.5)
ggsave("JIA/revision/Fig5A_rfPermute_999_panels.png", p_combined, width = 14, height = 4.5, dpi = 300)
