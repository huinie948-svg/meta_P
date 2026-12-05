invisible(Sys.setlocale("LC_CTYPE", ".UTF-8"))
user_library <- file.path(Sys.getenv("USERPROFILE"), "AppData", "Local", "R", "win-library",
                          paste(R.version$major, sub("\\..*$", "", R.version$minor), sep = "."))
.libPaths(c(user_library, .libPaths()))
suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
})

out <- "JIA/revision/Geographic_coverage/Field_climate/Original_coordinates"
scripts <- c("fit_field_AP_MAP.R", "fit_field_AP_MAT.R",
             "fit_field_Phosphatase_MAP.R", "fit_field_Phosphatase_MAT.R",
             "plot_field_TP_MAP.R", "plot_field_TP_MAT.R")
panels <- lapply(scripts, function(script) {
  env <- new.env()
  # The individual-figure scripts also export files. Leave those files intact.
  env$ggsave <- env$write.csv <- env$print <- function(...) invisible(NULL)
  sys.source(file.path(out, script), envir = env)
  stopifnot(inherits(env$chart, "ggplot"))
  env$chart + labs(caption = NULL) +
    theme(axis.title = element_text(size = 10),
          strip.text = element_text(size = 9, margin = margin(5, 2, 5, 2)),
          plot.tag = element_text(face = "bold", size = 12),
          plot.tag.position = "topleft")
})

figure <- wrap_plots(panels, ncol = 2, guides = "collect") +
  plot_annotation(
    tag_levels = "A",
    caption = paste(
      "k = observations (studies). Shading shows 95% confidence intervals for the fitted mean.",
      "Green dotted lines mark the full-sample upper quartile of MAP and lower quartile of MAT, respectively.",
      sep = "\n"
    ),
    theme = theme(plot.caption = element_text(family = "Arial", size = 8.5, hjust = 0,
                                              margin = margin(6, 0, 0, 0)),
                  plot.margin = margin(8, 10, 8, 10))
  ) &
  theme(legend.position = "bottom")

file <- file.path(out, "Supplementary_AP_phosphatase_TP_climate")
ggsave(paste0(file, ".pdf"), figure, width = 13.2, height = 10.0, device = cairo_pdf, bg = "white")
ggsave(paste0(file, ".png"), figure, width = 13.2, height = 10.0, dpi = 300, bg = "white")
