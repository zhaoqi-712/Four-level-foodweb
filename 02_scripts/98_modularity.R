# 98_modularity.R — DESCRIPTIVE supplementary analysis added in stage 3 (no inference between configurations).
# For each configuration, the two crops' records are pooled into one quantitative
# bipartite web (aphid species x primary parasitoid species; aphid species x hyperparasitoid species), all weeks and
# weeks 8–14. Modularity Q (DIRTLPAwb+, bipartite::computeModules) is compared with 100 Patefield nulls (r2dtable);
# we also report the cross-crop link weight: for every upper-level taxon, records on its minority crop, summed, divided by all records.
# No inference between configurations (one web per configuration).
#
# Inputs : 01_clean_data/mummies_clean.csv
# Outputs: 03_results/tables/T_modularity_descriptive.csv
# Run    : Rscript 02_scripts/98_modularity.R   (from the project root; or via 02_scripts/99_run_all.R)
source("02_scripts/00_helpers.R")
suppressPackageStartupMessages(library(bipartite))
set.seed(SEED)
mum <- read_mum()
webs <- list()
for (cf in c("Mono", "Inter")) for (lv in c("primary", "hyper")) for (wn in c("all", "wk8-14")) {
  d <- mum |> filter(Config == cf, Fate == paste0(lv, "_emerged"))
  if (wn == "wk8-14") d <- d |> filter(Week %in% 8:14)
  d$upper <- if (lv == "primary") d$Parasitoid else d$Hyperparasitoid
  d <- d |> filter(!is.na(upper), upper != "")
  webs[[paste(cf, lv, wn, sep = "|")]] <- list(cf = cf, lv = lv, wn = wn, m = { t <- table(d$Aphid, d$upper); matrix(as.numeric(t), nrow(t), dimnames = list(rownames(t), colnames(t))) },
                                              crop_of_aphid = tapply(as.character(d$Crop), d$Aphid, function(x) names(sort(table(x), decreasing = TRUE))[1]))
}
qmod <- function(m) { r <- tryCatch(computeModules(m, method = "Beckett"), error = function(e) NULL); if (is.null(r)) NA else r@likelihood }
rows <- lapply(webs, function(w) {
  m <- w$m; q <- qmod(m)
  nulls <- r2dtable(100, rowSums(m), colSums(m)); qn <- sapply(nulls, function(x) { dimnames(x) <- dimnames(m); qmod(x) })
  mods <- tryCatch(listModuleInformation(computeModules(m, method = "Beckett"))[[2]], error = function(e) NULL)
  data.frame(Config = w$cf, level = w$lv, window = w$wn, n_records = sum(m), n_aphid = nrow(m), n_upper = ncol(m),
             n_modules = if (is.null(mods)) NA else length(mods), Q = q, Q_null_mean = mean(qn, na.rm = TRUE), Q_null_sd = sd(qn, na.rm = TRUE),
             z = (q - mean(qn, na.rm = TRUE)) / sd(qn, na.rm = TRUE),
             cross_crop_weight = { cr <- w$crop_of_aphid[rownames(m)]; o <- colSums(m[cr == "Oat", , drop = FALSE]); c2 <- colSums(m[cr == "Cabbage", , drop = FALSE]); sum(pmin(o, c2)) / sum(m) })
})
OUT <- bind_rows(rows)
write.csv(OUT, P("03_results/tables/T_modularity_descriptive.csv"), row.names = FALSE)
print(OUT, digits = 3)
