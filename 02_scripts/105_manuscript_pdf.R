# 105_manuscript_pdf.R — PDF of the manuscript with main figures placed in the text.
# Each main figure (image + legend) is moved from the legends section to just after the first paragraph that cites it;
# supplementary figures stay at the end with their legends. Printed with headless Microsoft Edge.
# Run after 103_manuscript_html.R. Output: manuscript_with_figures.pdf in the project root (and the HTML used for it).
source("02_scripts/00_helpers.R")
html <- paste(readLines(P("05_manuscript/manuscript_rendered.html"), encoding = "UTF-8", warn = FALSE), collapse = "\n")
for (k in 1:4) {
  rx <- sprintf("<figure><img alt=\"Fig[.] %d\".*?</figure>\\s*<p><strong>Fig[.] %d .*?</p>", k, k)
  m <- regmatches(html, regexpr(rx, html, perl = TRUE)); if (length(m) != 1) stop("figure block ", k)
  html <- sub(m, "", html, fixed = TRUE)
  legends_at <- regexpr("<h2>Figure legends</h2>", html, fixed = TRUE)
  paras <- gregexpr("<p>.*?</p>", html, perl = TRUE)[[1]]
  ends <- paras + attr(paras, "match.length")
  hit <- which(sapply(seq_along(paras), function(i) {
    p <- substr(html, paras[i], ends[i] - 1)
    paras[i] < legends_at && grepl(sprintf("(?<!Supplementary )Figs?[.] %d(?![0-9])", k), p, perl = TRUE)
  }))[1]
  if (is.na(hit)) stop("no citing paragraph for Fig. ", k)
  html <- paste0(substr(html, 1, ends[hit] - 1), "\n<div class=\"fig\">", m, "</div>\n", substr(html, ends[hit], nchar(html)))
}
css <- paste0("<style>@page{size:A4;margin:20mm}body{max-width:none;margin:0;font-size:11pt}",
              ".fig{break-inside:avoid;margin:1em 0 1.5em}.fig p{font-size:9.5pt;line-height:1.4}figure{break-inside:avoid}</style></head>")
html <- sub("</head>", css, html, fixed = TRUE)
tmp <- P("05_manuscript/manuscript_with_figures.html"); writeLines(html, tmp, useBytes = TRUE)
out <- P("manuscript_with_figures.pdf")
edge <- "C:/Program Files (x86)/Microsoft/Edge/Application/msedge.exe"
system2(edge, c("--headless", "--disable-gpu", "--no-pdf-header-footer", paste0("--print-to-pdf=", shQuote(normalizePath(out, mustWork = FALSE))),
                shQuote(paste0("file:///", normalizePath(tmp, winslash = "/")))), stdout = FALSE, stderr = FALSE)
cat("pdf exists:", file.exists(out), file.size(out), "\n")
