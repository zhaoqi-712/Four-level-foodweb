# 100_figures.R — stage 5: main and supplementary figures.
# Every figure is drawn only from tables written by earlier scripts (or from the cleaned data for webs/composition),
# and the exact data plotted are written next to it as <Fig>_source.csv. Output: PDF + SVG (vector) + TIFF (600 dpi, LZW).
# Colours: configuration = blue (monoculture) / orange (intercrop), always with a second encoding (shape or panel).
#
# Inputs : result tables in 03_results/tables; 01_clean_data/mummies_clean.csv
# Outputs: 04_figures/main/Fig1-4.{pdf,svg,tiff} and *_source.csv; 04_figures/supplement/figures/FigS1-S5.*
# Run    : Rscript 02_scripts/100_figures.R   (from the project root; or via 02_scripts/99_run_all.R)
source("02_scripts/00_helpers.R")
suppressPackageStartupMessages({ library(ggplot2); library(patchwork); library(svglite); library(ragg); library(bipartite) })
TB <- function(f) read.csv(P("03_results/tables", f), stringsAsFactors = FALSE, encoding = "UTF-8")
FD <- P("04_figures/main"); FS <- P("04_figures/supplement/figures")
for (d in c(FD, FS)) dir.create(d, showWarnings = FALSE, recursive = TRUE)
COL_CFG <- c(Mono = "#257de0", Inter = "#f47230"); SHP_CFG <- c(Mono = 16, Inter = 17)
LAB_CFG <- c(Mono = "Monoculture field", Inter = "Strip-intercrop field")
CAT <- c("#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#9c9c9c")
th <- theme_classic(base_size = 8, base_family = "sans") +
  theme(strip.background = element_blank(), strip.text = element_text(face = "bold", size = 8), legend.key.size = unit(3, "mm"),
        axis.line = element_line(linewidth = 0.3), axis.ticks = element_line(linewidth = 0.3), plot.tag = element_text(face = "bold", size = 9),
        panel.grid.major.y = element_line(colour = "grey92", linewidth = 0.25), axis.text = element_text(size = 8, colour = "black"), legend.text = element_text(size = 8))
save_fig <- function(p, name, w, h, dir = FD, src = NULL) {
  ggsave(file.path(dir, paste0(name, ".pdf")), p, width = w, height = h, units = "mm", device = cairo_pdf)
  ggsave(file.path(dir, paste0(name, ".svg")), p, width = w, height = h, units = "mm", device = svglite::svglite)
  ggsave(file.path(dir, paste0(name, ".tiff")), p, width = w, height = h, units = "mm", dpi = 600, device = ragg::agg_tiff, compression = "lzw")
  if (!is.null(src)) write.csv(src, file.path(dir, paste0(name, "_source.csv")), row.names = FALSE, fileEncoding = "UTF-8")
}
lab9 <- function(model_id, Period) {
  cr <- ifelse(grepl("_oat", model_id), "Oat", "Cabbage"); lv <- ifelse(grepl("R1", model_id), "primary", "hyper")
  paste0(cr, " ", lv, ", P", Period)
}

## ---------------- Figure 1: design and timeline ----------------
fx <- data.frame(field = c("A", "B", "C"), x0 = c(0, 60, 120), lab = c("A  Cabbage monoculture", "B  Oat–cabbage strip intercrop", "C  Oat monoculture"))
strips <- do.call(rbind, lapply(0:15, function(i) data.frame(x0 = 60, x1 = 110, y0 = i * 50 / 16, y1 = (i + 1) * 50 / 16, crop = ifelse(i %% 2 == 0, "Oat", "Cabbage"))))
fields <- rbind(data.frame(x0 = 0, x1 = 50, y0 = 0, y1 = 50, crop = "Cabbage"), data.frame(x0 = 120, x1 = 170, y0 = 0, y1 = 50, crop = "Oat"))
pos <- data.frame(y = c(8.5, 20.5, 32.5, 44.5) - 2.5, k = 1:4)
pa <- ggplot() +
  geom_rect(data = fields, aes(xmin = x0, xmax = x1, ymin = y0, ymax = y1, fill = crop), colour = "grey30", linewidth = 0.3) +
  geom_rect(data = strips, aes(xmin = x0, xmax = x1, ymin = y0, ymax = y1, fill = crop), colour = NA) +
  geom_rect(aes(xmin = 60, xmax = 110, ymin = 0, ymax = 50), fill = NA, colour = "grey30", linewidth = 0.3) +
  annotate("rect", xmin = c(50, 110), xmax = c(60, 120), ymin = 0, ymax = 50, fill = "#cfe8cf") +
  geom_text(data = fx, aes(x = x0 + 25, y = 55, label = lab), size = 2.85, fontface = "bold") +
  geom_text(data = pos, aes(x = -3, y = y, label = k), size = 2.85) +
  annotate("text", x = 85, y = -5, label = "vegetated buffers between fields; strips 3 m wide (schematic, not to scale)", size = 2.85, colour = "grey30") +
  annotate("segment", x = 140, xend = 170, y = -10, yend = -10, arrow = arrow(length = unit(1.2, "mm")), linewidth = 0.3) +
  annotate("text", x = 125, y = -10, label = "W → E", size = 2.85, hjust = 0) +
  scale_fill_manual(values = c(Oat = "#f2d98b", Cabbage = "#9fd3b0"), name = NULL) +
  coord_equal(clip = "off") + theme_void(base_size = 8) + theme(legend.position = "bottom", plot.tag = element_text(face = "bold", size = 9)) +
  labs(tag = "a")
tl <- rbind(
  data.frame(crop = "Oat", what = "Sampling period", period = c("P1", "P2"), w0 = c(3, 8), w1 = c(7, 14)),
  data.frame(crop = "Cabbage", what = "Sampling period", period = c("P1", "P2", "P3"), w0 = c(8, 12, 16), w1 = c(11, 15, 17)))
tl$y <- ifelse(tl$crop == "Oat", 2, 1)
ev <- data.frame(week = c(1, 5, 15, 18), y = c(2, 1, 2, 1), lab = c("sown", "planted", "harvested", "harvested"))
pb <- ggplot() +
  annotate("rect", xmin = 7.5, xmax = 14.5, ymin = 0.4, ymax = 2.6, fill = "grey90") +
  annotate("text", x = 11, y = 2.75, label = "shared window, weeks 8–14", size = 2.85) +
  geom_rect(data = tl, aes(xmin = w0 - 0.45, xmax = w1 + 0.45, ymin = y - 0.25, ymax = y + 0.25, fill = crop), colour = "grey30", linewidth = 0.25) +
  geom_text(data = tl, aes(x = (w0 + w1) / 2, y = y, label = period), size = 2.85) +
  geom_point(data = ev, aes(x = week, y = y), shape = 25, size = 1.6, fill = "black") +
  geom_text(data = ev, aes(x = week, y = y - 0.42, label = lab), size = 2.85) +
  scale_fill_manual(values = c(Oat = "#f2d98b", Cabbage = "#9fd3b0"), guide = "none") +
  scale_y_continuous(breaks = 1:2, labels = c("Cabbage", "Oat"), limits = c(0.3, 2.9)) +
  scale_x_continuous(breaks = 1:18, limits = c(0.5, 18.5), name = "Week (week 1 = week of 13 May 2024)") +
  th + theme(axis.title.y = element_blank(), panel.grid.major.y = element_blank()) + labs(tag = "b")
f1 <- pa / pb + plot_layout(heights = c(1.5, 1))
save_fig(f1, "Fig1_design_timeline", 180, 120, src = rbind(
  data.frame(element = "period", crop = tl$crop, label = tl$period, week_start = tl$w0, week_end = tl$w1),
  data.frame(element = "event", crop = ifelse(ev$y == 2, "Oat", "Cabbage"), label = ev$lab, week_start = ev$week, week_end = ev$week)))

## ---------------- Figure 2: composition of primary parasitoids and hyperparasitoids ----------------
mum <- read_mum()
comp <- function(lv) {
  d <- mum |> filter(Fate == paste0(lv, "_emerged"))
  d$genus <- if (lv == "primary") d$PrimaryTaxon else d$GenusHyper
  d <- d |> filter(!is.na(genus), genus != "")
  top <- d |> filter(genus != "Other") |> count(genus, sort = TRUE) |> slice_head(n = 6) |> pull(genus)
  d |> mutate(genus = ifelse(genus %in% top, genus, "Other")) |> count(Crop, Config, genus) |>
    group_by(Crop, Config) |> mutate(N = sum(n), share = n / N) |> ungroup() |>
    mutate(level = ifelse(lv == "primary", "Primary parasitoids", "Hyperparasitoids"), genus = factor(genus, levels = c(top, "Other")))
}
C2 <- bind_rows(comp("primary"), comp("hyper"))
pc <- function(lv, tag) {
  d <- C2 |> filter(level == lv) |> mutate(x = paste0(Crop, "
", ifelse(Config == "Mono", "monoculture", "intercrop")),
                                           x = factor(x, levels = c("Oat
monoculture", "Oat
intercrop", "Cabbage
intercrop", "Cabbage
monoculture")))
  gl <- d |> filter(genus != "Other") |> group_by(genus) |> summarise(t = sum(n)) |> arrange(desc(t)) |> pull(genus)
  d$genus <- factor(as.character(d$genus), levels = c(as.character(gl), "Other"))
  nn <- d |> distinct(x, N)
  ggplot(d, aes(x = x, y = share, fill = droplevels(genus))) + geom_col(width = 0.7, colour = "white", linewidth = 0.4) +
    geom_text(data = nn, aes(x = x, y = 1.04, label = paste0("n = ", N)), inherit.aes = FALSE, size = 2.85) +
    scale_fill_manual(values = { lv2 <- levels(droplevels(d$genus)); setNames(ifelse(lv2 == "Other", "#9c9c9c", CAT[seq_along(lv2)]), lv2) }, name = NULL) +
    scale_y_continuous(labels = function(x) paste0(100 * x, "%"), breaks = seq(0, 1, 0.25), expand = expansion(mult = c(0, 0.06))) +
    labs(x = NULL, y = "Share of reared records", title = lv, tag = tag) + th +
    guides(fill = guide_legend(ncol = 2, byrow = TRUE)) +
    theme(legend.text = element_text(face = "italic"), plot.title = element_text(size = 8, face = "bold"),
          legend.position = "bottom", legend.key.size = unit(3, "mm"))
}
f2 <- pc("Primary parasitoids", "a") + pc("Hyperparasitoids", "b")
save_fig(f2, "Fig2_composition", 180, 100, src = C2)

## ---------------- Figure 3: within-field spread and four estimators ----------------
SP <- TB("T_strip_period_values.csv") |> filter(family == "A_rates")
SP$contrast <- lab9(SP$model_id, SP$Period)
ord9 <- c("Oat primary, P1", "Oat primary, P2", "Cabbage primary, P1", "Cabbage primary, P2", "Cabbage primary, P3",
          "Oat hyper, P2", "Cabbage hyper, P1", "Cabbage hyper, P2", "Cabbage hyper, P3")
SP$contrast <- factor(SP$contrast, levels = ord9); SP$Config <- factor(SP$Config, levels = c("Mono", "Inter"))
mm <- SP |> group_by(contrast, Config) |> summarise(m = mean(value), .groups = "drop")
p3a <- ggplot(SP, aes(x = Config, y = value, colour = Config, shape = Config)) +
  geom_crossbar(data = mm, aes(y = m, ymin = m, ymax = m), width = 0.5, linewidth = 0.3, show.legend = FALSE) +
  geom_point(position = position_jitter(width = 0.08, seed = SEED), size = 1.4, alpha = 0.9) +
  facet_wrap(~contrast, nrow = 1, labeller = labeller(contrast = function(x) gsub(" |, ", "
", x))) + scale_colour_manual(values = COL_CFG, labels = LAB_CFG, name = NULL) +
  scale_shape_manual(values = SHP_CFG, labels = LAB_CFG, name = NULL) + scale_x_discrete(labels = c(Mono = "M", Inter = "I")) +
  labs(x = NULL, y = "Strip-level rate\n(empirical logit)", tag = "a") + th + theme(legend.position = "top")
MC <- TB("T_method_consistency.csv") |> filter(grepl("^R[12]_", response))
MC$contrast <- factor(lab9(MC$model_id, MC$Period), levels = rev(ord9))
F3B <- rbind(data.frame(contrast = MC$contrast, method = "Wald (GLMM)", OR = MC$OR, lo = MC$OR_lo, hi = MC$OR_hi),
             data.frame(contrast = MC$contrast, method = "Parametric bootstrap", OR = MC$OR, lo = MC$OR_pb_lo, hi = MC$OR_pb_hi),
             data.frame(contrast = MC$contrast, method = "Bayesian (brms)", OR = MC$B_OR, lo = MC$B_lo, hi = MC$B_hi))
F3B$method <- factor(F3B$method, levels = c("Wald (GLMM)", "Parametric bootstrap", "Bayesian (brms)"))
p3b <- ggplot(F3B, aes(x = OR, y = contrast, xmin = lo, xmax = hi, shape = method)) +
  geom_vline(xintercept = 1, linewidth = 0.3, linetype = 2, colour = "grey40") +
  geom_pointrange(position = position_dodge(width = 0.6), size = 0.18, linewidth = 0.35, colour = "grey15") +
  scale_x_log10(breaks = c(0.1, 0.25, 0.5, 1, 2, 4, 10), labels = c("0.1", "0.25", "0.5", "1", "2", "4", "10")) +
  scale_shape_manual(values = c(16, 1, 15), name = NULL) +
  labs(x = "Odds ratio, intercrop / monoculture field (95% interval)", y = NULL, tag = "b") + th + theme(legend.position = "top")
PERM <- MC |> transmute(contrast, P_signflip, P_relabel)
p3c <- ggplot(PERM, aes(y = contrast)) + geom_text(aes(x = 1, label = sprintf("%.3f", P_relabel)), size = 2.85) +
  scale_x_continuous(limits = c(0.5, 1.5), breaks = 1, labels = "Exact\nrelabelling P") + labs(x = NULL, y = NULL) + th +
  theme(axis.text.y = element_blank(), axis.ticks = element_blank(), axis.line = element_blank(), panel.grid.major.y = element_blank())
f3 <- p3a / (p3b + p3c + plot_layout(widths = c(6, 1))) + plot_layout(heights = c(1, 1.3))
save_fig(f3, "Fig3_within_field_and_estimators", 180, 130,
         src = bind_rows(SP |> transmute(panel = "a", contrast, Config, StripID, value, y, n),
                         F3B |> transmute(panel = "b", contrast, method, OR, lo, hi), PERM |> mutate(panel = "b_P")))

## ---------------- Figure 4: weekly hyperparasitism in the shared window and F3 ----------------
U <- TB("U_strip_week_counts.csv") |> filter(response == "R2_hyper_rate", Week %in% 8:14) |>
  group_by(Crop, Config, Week) |> summarise(y = sum(y), n = sum(n), .groups = "drop") |> mutate(prop = y / n)
U$Crop <- factor(U$Crop, levels = c("Oat", "Cabbage")); U$Config <- factor(U$Config, levels = c("Mono", "Inter"))
p4a <- ggplot(U, aes(x = Week, y = prop, colour = Config, shape = Config)) + geom_line(linewidth = 0.5) +
  geom_point(aes(size = n)) + facet_wrap(~Crop) + scale_size_area(max_size = 3, name = "Mummies") +
  scale_colour_manual(values = COL_CFG, labels = LAB_CFG, name = NULL) + scale_shape_manual(values = SHP_CFG, labels = LAB_CFG, name = NULL) +
  scale_y_continuous(labels = function(x) paste0(100 * x, "%"), limits = c(0, 1)) + scale_x_continuous(breaks = 8:14) +
  labs(y = "Hyperparasitised mummies\n(pooled over strips)", tag = "a") + th + theme(legend.position = "right")
BM <- TB("T_bayes_contrasts_main.csv") |> filter(model_id == "M_F3_joint_hyper")
BS <- TB("T_bayes_contrasts_sensitivity.csv") |> filter(model_id == "M_F3_joint_hyper")
FD3 <- TB("T_differences_F.csv") |> filter(id == "F3")
B <- bind_rows(BM, BS) |> mutate(quantity = case_when(grepl("Oat_minus", term) ~ "Ratio of ORs
oat / cabbage", grepl("CropF Cabbage", term) ~ "Cabbage
OR intercrop / mono",
                                                       TRUE ~ "Oat
OR intercrop / mono"),
                                 prior = factor(prior, levels = c("main", "skeptical", "sd_exp1", "student_t", "flat"),
                                                labels = c("main prior", "sceptical", "exp(1) SD", "Student t", "flat")))
F4B <- bind_rows(B |> transmute(quantity, estimator = paste("Bayesian,", prior), OR, lo = OR_lo, hi = OR_hi),
                 data.frame(quantity = "Ratio of ORs
oat / cabbage", estimator = "Wald (GLMM)", OR = exp(FD3$estimate), lo = exp(FD3$lo), hi = exp(FD3$hi)))
F4B$quantity <- factor(F4B$quantity, levels = c("Oat
OR intercrop / mono", "Cabbage
OR intercrop / mono", "Ratio of ORs
oat / cabbage"))
F4B$estimator <- factor(F4B$estimator, levels = rev(c("Wald (GLMM)", paste("Bayesian,", levels(B$prior)))))
p4b <- ggplot(F4B, aes(x = OR, y = estimator, xmin = lo, xmax = hi)) + geom_vline(xintercept = 1, linetype = 2, linewidth = 0.3, colour = "grey40") +
  geom_pointrange(size = 0.18, linewidth = 0.35) + facet_wrap(~quantity, nrow = 1) +
  scale_x_log10(breaks = c(0.1, 0.3, 1, 3), labels = c("0.1", "0.3", "1", "3")) +
  labs(x = "Odds ratio (95% interval), weeks 8–14", y = NULL, tag = "b") + th
f4 <- p4a / p4b + plot_layout(heights = c(1, 1))
save_fig(f4, "Fig4_hyperparasitism_window", 180, 120, src = bind_rows(U |> mutate(panel = "a"), F4B |> mutate(panel = "b")))

## ---------------- Supplementary figures ----------------
# S1: quantitative webs, aphid x primary parasitoid and aphid x hyperparasitoid, per crop x configuration
webm <- function(cr, cf, lv) {
  d <- mum |> filter(Crop == cr, Config == cf, Fate == paste0(lv, "_emerged"))
  d$upper <- if (lv == "primary") d$Parasitoid else d$Hyperparasitoid
  d <- d |> filter(!is.na(upper), upper != ""); t <- table(d$Aphid, d$upper)
  matrix(as.numeric(t), nrow(t), dimnames = list(rownames(t), colnames(t)))
}
SRC_S1 <- list()
draw_s1 <- function() {
  layout(matrix(1:16, nrow = 4, byrow = FALSE), heights = c(0.13, 1, 0.13, 1)); par(mar = c(0, 0, 0, 0))
  for (cr in c("Oat", "Cabbage")) for (cf in c("Mono", "Inter")) for (lv in c("primary", "hyper")) {
    m <- webm(cr, cf, lv); SRC_S1[[paste(lv, cr, cf)]] <<- as.data.frame(as.table(m)) |> setNames(c("aphid", "upper", "records")) |> mutate(level = lv, Crop = cr, Config = cf)
    par(mar = c(0, 0, 0, 0)); plot.new(); text(0.5, 0.45, paste0(cr, ", ", c(Mono = "monoculture", Inter = "strip intercrop")[cf], " field
", ifelse(lv == "primary", "primary parasitoids", "hyperparasitoids"), " (top) by aphid host, n = ", sum(m)), cex = 0.72)
    plotweb(m, srt = 90, higher_italic = TRUE, lower_italic = TRUE, text_size = 0.5, link_color = unname(COL_CFG[cf]), link_border = "same",
            link_alpha = 0.5, higher_color = "grey40", lower_color = "grey70", y_lim = c(-0.2, 1.25), mar = c(0.3, 0.3, 0.3, 0.3))
  }
}
cairo_pdf(file.path(FS, "FigS1_quantitative_webs.pdf"), width = 260 / 25.4, height = 170 / 25.4); draw_s1(); dev.off()
svglite::svglite(file.path(FS, "FigS1_quantitative_webs.svg"), width = 260 / 25.4, height = 170 / 25.4); draw_s1(); dev.off()
ragg::agg_tiff(file.path(FS, "FigS1_quantitative_webs.tiff"), width = 260, height = 170, units = "mm", res = 600, compression = "lzw"); draw_s1(); dev.off()
write.csv(bind_rows(SRC_S1) |> filter(records > 0), file.path(FS, "FigS1_quantitative_webs_source.csv"), row.names = FALSE, fileEncoding = "UTF-8")

# S2: diversity (Hill numbers q0-q2), ratio intercrop / monoculture field, Kenward-Roger intervals
DV <- TB("T_diversity_lmm_KR.csv") |> mutate(grp = sub("^D_", "", gid), lab = paste0(grp, ", P", Period))
pS2 <- ggplot(DV, aes(x = ratio, xmin = ratio_lo, xmax = ratio_hi, y = lab)) + geom_vline(xintercept = 1, linetype = 2, linewidth = 0.3) +
  geom_pointrange(size = 0.15, linewidth = 0.3) + facet_wrap(~q, nrow = 1) + scale_x_log10() +
  labs(x = "Ratio of strip-level Hill numbers, intercrop / monoculture field (95% CI, Kenward–Roger)", y = NULL) + th
save_fig(pS2, "FigS2_diversity", 180, 120, dir = FS, src = DV)

# S3: network metrics (rarefied and null-model z), intercrop minus monoculture field
NW <- TB("T_network_lmm_KR.csv") |> mutate(lab = paste0(sub("^W_", "", wid), ", P", Period))
pS3 <- ggplot(NW, aes(x = estimate, xmin = lo, xmax = hi, y = lab)) + geom_vline(xintercept = 0, linetype = 2, linewidth = 0.3) +
  geom_pointrange(size = 0.15, linewidth = 0.3) + facet_wrap(~variable, scales = "free_x", nrow = 3) +
  labs(x = "Intercrop minus monoculture field (log ratio for rarefied G, V, LD; difference otherwise; 95% CI)", y = NULL) + th
save_fig(pS3, "FigS3_network_metrics", 180, 170, dir = FS, src = NW)

# S4: standardised between-field difference d against the within-field yardstick, by family
WB <- TB("T_within_vs_between_field.csv")
WB$family <- factor(WB$family, levels = c("A_rates", "B_composition", "C_diversity", "D_network"),
                    labels = c("Rates", "Composition", "Diversity", "Network"))
pS4 <- ggplot(WB, aes(x = d_std, y = family, colour = ranges_overlap)) + annotate("rect", xmin = -1, xmax = 1, ymin = -Inf, ymax = Inf, fill = "grey92") +
  geom_vline(xintercept = 0, linewidth = 0.3) + geom_point(position = position_jitter(height = 0.18, seed = SEED), size = 1, alpha = 0.8) +
  scale_colour_manual(values = c(`TRUE` = "grey45", `FALSE` = "#f47230"), labels = c(`TRUE` = "strip ranges overlap", `FALSE` = "no overlap"), name = NULL) +
  labs(x = "Between-field difference / pooled within-field SD (d)", y = NULL) + th + theme(legend.position = "top")
save_fig(pS4, "FigS4_within_vs_between", 120, 70, dir = FS, src = WB |> select(family, model_id, metric, Crop, Period, diff, sd_within, d_std, ranges_overlap))

# S5: modularity of pooled two-crop webs (descriptive)
MD <- TB("T_modularity_descriptive.csv") |> mutate(web = paste(level, window, sep = ", "))
pS5 <- ggplot(MD, aes(y = web, colour = Config, shape = Config)) +
  geom_point(aes(x = Q), size = 1.8, position = position_dodge(width = 0.5)) +
  geom_errorbarh(aes(xmin = Q_null_mean - 1.96 * Q_null_sd, xmax = Q_null_mean + 1.96 * Q_null_sd), height = 0.2, position = position_dodge(width = 0.5), linewidth = 0.3) +
  scale_colour_manual(values = COL_CFG, labels = LAB_CFG, name = NULL) + scale_shape_manual(values = SHP_CFG, labels = LAB_CFG, name = NULL) +
  labs(x = "Modularity Q (points) and null range (mean ± 1.96 SD, 100 Patefield nulls)", y = NULL) + th + theme(legend.position = "top")
save_fig(pS5, "FigS5_modularity", 120, 70, dir = FS, src = MD)
cat("figures written\n")
