invisible(Sys.setlocale("LC_CTYPE", ".UTF-8"))
user_library <- file.path(Sys.getenv("USERPROFILE"), "AppData", "Local", "R", "win-library",
                          paste(R.version$major, sub("\\..*$", "", R.version$minor), sep = "."))
.libPaths(c(user_library, .libPaths()))
suppressPackageStartupMessages(library(metafor))
out <- "JIA/revision/Geographic_coverage"
input <- Sys.getenv("GEOGRAPHIC_WORKBOOK", unset = "data_collection.xlsx")
xlsx <- readxl::read_excel(input, sheet = "Sheet1", col_types = "text", na = c("", "NA"),
                           .name_repair = "minimal")
number <- function(v) as.numeric(gsub("[−–]", "-", trimws(v)))
g <- data.frame(excel_row = seq_len(nrow(xlsx)) + 1L, study_id = as.integer(xlsx[[1]]),
                endpoint = toupper(trimws(xlsx[["variable"]])), locality = xlsx[[4]],
                latitude = number(xlsx[[5]]), longitude = number(xlsx[[6]]))
endpoints <- c("AP", "PHOSPHATASE", "TP")
g <- g[g$endpoint %in% endpoints, ]
stopifnot(nrow(g) == 3007L, length(unique(g$study_id)) == 308L,
          !anyNA(g[c("latitude", "longitude")]))
fig_s2 <- read.csv("map/map.csv", fileEncoding = "UTF-8-BOM", check.names = FALSE)
stopifnot(setequal(as.integer(fig_s2[["study id"]]), g$study_id))
g$map_country <- sub(":.*$", "", maps::map.where("world", g$longitude, g$latitude))
g$country <- g$map_country

# Verify offshore locations and country conflicts against experiment/site descriptions.
exceptions <- data.frame(
  study_id = c(17, 19, 87, 97, 111, 127, 135, 170, 218, 223, 224, 235, 321),
  country = c("Chile", "Spain", "China", "India", "Pakistan", "China", "China",
              "China", "China", "Pakistan", "Kazakhstan", "India", "Spain"),
  evidence = c(
    "PDF p. 3: pot experiment used Vilcun soil from southern Chile.",
    "PDF p. 2: El Picarcho range, Murcia, Spain. Workbook coordinates disagree with source.",
    "Local paper and associated candidate from the same team indicate China. Specific paper-to-row match was previously uncertain, so this is a country-level inference.",
    "PDF p. 3: greenhouse experiment at IARI in New Delhi, India.",
    "PDF pp. 2–3: Faisalabad, Pakistan. The source's west longitude conflicts with the named location.",
    "PDF pp. 1–3: China inferred from the Qinghai research institutions and study material; the growth-incubator location is not explicitly named.",
    "PDF p. 3: soil from Lijin County, Shandong, China (37.59 N, 118.36 E).",
    "PDF p. 4: soil from a wheat field in the Yellow River Delta, China.",
    "PDF pp. 1–2: the pot study was conducted in the Shandong Agricultural University greenhouse in China.",
    "PDF p. 4: field trial at Postgraduate Agricultural Research Station in Pakistan (31.26 N, 73.06 E).",
    "PDF pp. 2 and 4: experimental soil from Turgen, Almaty region, Kazakhstan.",
    "PDF pp. 2–3: original coordinates mark a marine inoculant source off Rameshwaram; pot soil came from the Vellar estuary area, India.",
    "PDF p. 2: experimental soils from agricultural lands across Spain."
  ),
  sources = paste0("research/", c(17, 19, 87, 97, 111, 127, 135, 170, 218, 223, 224, 235, 321), ".pdf")
)
idx <- match(g$study_id, exceptions$study_id)
g$country[!is.na(idx)] <- exceptions$country[idx[!is.na(idx)]]
g$country[g$country == "Czech Republic"] <- "Czechia"
g$country[g$country == "Turkey"] <- "Türkiye"
g$country[g$country == "USA"] <- "United States"
# UN M49 regions, with the Americas split geographically into North and South America.
region <- list(
  Africa = c("Cameroon", "Egypt", "Morocco", "Tunisia"),
  Asia = c("Bangladesh", "China", "India", "Indonesia", "Iran", "Kazakhstan", "Pakistan",
           "Philippines", "Saudi Arabia", "Thailand", "Türkiye"),
  Europe = c("Bulgaria", "Czechia", "Germany", "Greece", "Italy", "Poland", "Spain"),
  "North America" = c("Canada", "Mexico", "United States"),
  Oceania = "New Zealand",
  "South America" = c("Argentina", "Brazil", "Chile", "Colombia", "Paraguay")
)
lookup <- setNames(rep(names(region), lengths(region)), unlist(region, use.names = FALSE))
g$continent <- unname(lookup[g$country])
g$coding_basis <- ifelse(is.na(idx), "Workbook coordinates matched to world map polygons",
                         exceptions$evidence[idx])
calibration <- aggregate(study_id ~ country, g, function(x) length(unique(x)))
stopifnot(!anyNA(g$continent), !anyNA(g$country), nrow(calibration) == length(lookup),
          all(vapply(split(g$country, g$study_id), function(x) length(unique(x)), integer(1)) == 1L))

sources <- c(AP = "AP/ap_effects.csv", PHOSPHATASE = "phosphatase/ap_effects.csv", TP = "TP/ap_effects.csv")
g$original_csv_row <- NA_integer_
g$RR <- g$Vi <- NA_real_
for (ep in endpoints) {
  e <- read.csv(sources[[ep]], fileEncoding = "UTF-8-BOM")
  keep <- which(g$endpoint == ep)
  stopifnot(nrow(e) == length(keep), all(e$study.id == g$study_id[keep]),
            all(is.finite(e$RR)), all(is.finite(e$Vi) & e$Vi > 0))
  # Study IDs and row counts were checked above. Fit the archived effect sizes;
  # the current extraction workbook contains subsequent source-audit edits.
  g$original_csv_row[keep] <- seq_len(nrow(e)) + 1L
  g$RR[keep] <- e$RR
  g$Vi[keep] <- e$Vi
}
group_counts <- function(d) {
  c(studies = length(unique(d$study_id)), observations = nrow(d),
    setNames(vapply(endpoints, function(ep) sum(d$endpoint == ep), integer(1)),
             c("AP", "Phosphatase", "TP")))
}
coverage_row <- function(d, level, continent, country) {
  data.frame(level, continent, country, as.list(group_counts(d)))
}
coverage <- coverage_row(g, "Total", "All continents", "")
for (continent in names(region)) {
  d <- g[g$continent == continent, ]
  coverage <- rbind(coverage, coverage_row(d, "Continent", continent, ""))
  for (country in sort(unique(d$country))) {
    coverage <- rbind(coverage, coverage_row(d[d$country == country, ], "Country", continent, country))
  }
}
countries <- coverage[coverage$level == "Country", ]
stopifnot(all(colSums(countries[c("studies", "observations", "AP", "Phosphatase", "TP")]) ==
              unlist(coverage[1, c("studies", "observations", "AP", "Phosphatase", "TP")])))
major <- unique(c(countries$country[countries$studies == max(countries$studies)],
                  countries$country[countries$observations == max(countries$observations)]))

groups_out <- list()
tests <- list()
pairs_out <- list()
overall <- list()
for (ep in endpoints) {
  d <- g[g$endpoint == ep, ]
  counts <- data.frame(endpoint = ep, continent = names(region),
                       observations = as.integer(table(factor(d$continent, levels = names(region)))),
                       studies = vapply(names(region), function(x) length(unique(d$study_id[d$continent == x])),
                                        integer(1)))
  counts$included <- counts$observations >= 5L
  counts$lnRR <- counts$lower <- counts$upper <- counts$p <- NA_real_
  counts$letter <- NA_character_
  levels <- counts$continent[counts$included]
  stopifnot(length(levels) >= 2L)
  used <- d[d$continent %in% levels, ]
  used$continent <- factor(used$continent, levels = levels)
  m <- rma.mv(RR, Vi, mods = ~ 0 + continent, random = ~ 1 | study_id, data = used,
              method = "REML", sparse = TRUE)
  stopifnot(identical(names(coef(m)), paste0("continent", levels)))
  I <- diag(length(levels))
  positions <- t(combn(length(levels), 2L))
  X <- I[positions[, 1], , drop = FALSE] - I[positions[, 2], , drop = FALSE]
  differences <- drop(X %*% coef(m))
  se <- sqrt(diag(X %*% vcov(m) %*% t(X)))
  raw_p <- 2 * pnorm(-abs(differences / se))
  adjusted <- p.adjust(raw_p, method = "holm")
  p_matrix <- matrix(1, length(levels), length(levels), dimnames = list(levels, levels))
  p_matrix[positions] <- p_matrix[positions[, 2:1, drop = FALSE]] <- adjusted
  ordering <- levels[order(coef(m), decreasing = TRUE)]
  letters <- multcompView::multcompLetters(p_matrix[ordering, ordering])$Letters
  counts[counts$included, c("lnRR", "lower", "upper", "p")] <-
    cbind(unname(coef(m)), m$ci.lb, m$ci.ub, m$pval)
  counts$letter[counts$included] <- unname(letters[levels])
  groups_out[[ep]] <- counts
  t <- anova(m, X = I[-1, , drop = FALSE] - rep(1, length(levels) - 1L) %o% I[1, ])
  tests[[ep]] <- data.frame(endpoint = ep, observations = nrow(used), studies = length(unique(used$study_id)),
                            QM = t$QM, df = t$QMdf[1], p = t$QMp)
  pairs_out[[ep]] <- data.frame(endpoint = ep, continent1 = levels[positions[, 1]],
                                 continent2 = levels[positions[, 2]], difference = differences,
                                 lower = differences - qnorm(.975) * se, upper = differences + qnorm(.975) * se,
                                 p_raw = raw_p, p_holm = adjusted)
  # TP follows the BFGS optimizer settings in TP/ap.R for the overall model.
  overall_control <- if (ep == "TP") list(optimizer = "optim", optmethod = "BFGS",
                                          maxit = 10000, rel.tol = 1e-8) else list()
  full <- rma.mv(RR, Vi, random = ~ 1 | study_id, data = d, method = "REML",
                 sparse = ep != "TP", control = overall_control)
  for (country in c("", major)) {
    part <- d[d$country != country, ]
    reduced <- if (country == "") full else rma.mv(RR, Vi, random = ~ 1 | study_id, data = part,
                                                    method = "REML", sparse = ep != "TP",
                                                    control = overall_control)
    overall[[length(overall) + 1L]] <- data.frame(
      endpoint = ep, excluded_country = if (country == "") "None (full data)" else country,
      observations = nrow(part), studies = length(unique(part$study_id)),
      lnRR = unname(coef(reduced)), lower = reduced$ci.lb, upper = reduced$ci.ub, p = reduced$pval,
      change_from_full_lnRR = unname(coef(reduced) - coef(full))
    )
  }
}
publish <- function(frame, name) {
  write.csv(frame, file.path(out, paste0(name, ".csv")), row.names = FALSE, na = "", fileEncoding = "UTF-8")
}
publish(coverage, "coverage")
publish(do.call(rbind, groups_out), "continent_subgroups")
publish(do.call(rbind, tests), "continent_omnibus")
publish(do.call(rbind, pairs_out), "continent_pairwise")
publish(do.call(rbind, overall), "exclude_dominant_country")
publish(g[!duplicated(g[c("study_id", "latitude", "longitude")]),
          c("study_id", "locality", "latitude", "longitude", "map_country", "country", "continent", "coding_basis")],
        "study_geography_audit")
print(coverage[coverage$level != "Country" | coverage$country %in% major, ], row.names = FALSE)
print(do.call(rbind, groups_out), row.names = FALSE)
print(do.call(rbind, tests), row.names = FALSE)
print(do.call(rbind, pairs_out), row.names = FALSE)
print(do.call(rbind, overall), row.names = FALSE)
