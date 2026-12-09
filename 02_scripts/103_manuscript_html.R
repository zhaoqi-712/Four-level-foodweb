# 103_manuscript_html.R — convert the rendered manuscript to a self-contained HTML (12 pt Arial as the journal recommends).
# Each figure (SVG from 04_figures) is embedded as a base64 image directly above its legend, so the file works on its own.
source("02_scripts/00_helpers.R")
md <- paste(readLines(P("05_manuscript/manuscript_rendered.md"), encoding = "UTF-8"), collapse = "\n")
body <- commonmark::markdown_html(md, extensions = TRUE)
figs <- c("Fig. 1 " = "main/Fig1_design_timeline", "Fig. 2 " = "main/Fig2_composition",
          "Fig. 3 " = "main/Fig3_within_field_and_estimators", "Fig. 4 " = "main/Fig4_hyperparasitism_window",
          "Supplementary Fig. 1 " = "supplement/figures/FigS1_quantitative_webs", "Supplementary Fig. 2 " = "supplement/figures/FigS2_diversity",
          "Supplementary Fig. 3 " = "supplement/figures/FigS3_network_metrics", "Supplementary Fig. 4 " = "supplement/figures/FigS4_within_vs_between",
          "Supplementary Fig. 5 " = "supplement/figures/FigS5_modularity")
for (k in names(figs)) {
  f <- P("04_figures", paste0(figs[[k]], ".svg")); if (!file.exists(f)) stop("missing ", f)
  b64 <- base64enc::base64encode(f)
  tag <- paste0("<p><strong>", k)
  if (lengths(regmatches(body, gregexpr(tag, body, fixed = TRUE))) != 1) stop("legend not unique: ", k)
  img <- sprintf('<figure><img alt="%s" src="data:image/svg+xml;base64,%s"><figcaption>File: 04_figures/%s.{pdf,svg,tiff}</figcaption></figure>\n',
                 trimws(k), b64, figs[[k]])
  body <- sub(tag, paste0(img, tag), body, fixed = TRUE)
}
html <- paste0('<!DOCTYPE html><html><head><meta charset="utf-8"><title>Manuscript draft</title><style>',
               'body{font-family:Arial,Helvetica,sans-serif;font-size:12pt;line-height:1.6;max-width:820px;margin:2em auto;padding:0 1em}',
               'h1{font-size:16pt}h2{font-size:14pt;margin-top:1.6em}h3{font-size:12pt}p{text-align:left}',
               'figure{margin:2em 0 0.5em}figure img{width:100%;height:auto;border:1px solid #ddd}figcaption{font-size:9pt;color:#666}</style></head><body>', body, '</body></html>')
writeLines(html, P("05_manuscript/manuscript_rendered.html"), useBytes = TRUE)
cat("written with", length(figs), "figures\n")
