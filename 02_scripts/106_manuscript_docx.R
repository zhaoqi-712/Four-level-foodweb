# 106_manuscript_docx.R — Word version for submission: Arial 12 pt, double spacing, continuous line numbers, page numbers,
# figure legends at the end and no embedded figures (figures are uploaded as separate files).
# Converts manuscript_rendered.md to HTML, then Microsoft Word (via 106_docx_word.ps1, COM automation) applies the layout and saves .docx.
# Windows with Microsoft Word only. Output: manuscript_submission.docx in the project root.
source("02_scripts/00_helpers.R")
md <- paste(readLines(P("05_manuscript/manuscript_rendered.md"), encoding = "UTF-8"), collapse = "\n")
body <- commonmark::markdown_html(md, extensions = TRUE)
html <- paste0('<!DOCTYPE html><html><head><meta charset="utf-8"><title>Manuscript</title><style>',
               'body{font-family:Arial;font-size:12pt}h1{font-size:16pt}h2{font-size:14pt}h3{font-size:12pt}p,li{font-size:12pt}</style></head><body>',
               body, '</body></html>')
tmp <- P("05_manuscript/manuscript_for_word.html"); writeLines(html, tmp, useBytes = TRUE)
out <- normalizePath(P("manuscript_submission.docx"), mustWork = FALSE)
if (file.exists(out)) file.remove(out)
st <- system2("powershell", c("-NoProfile", "-ExecutionPolicy", "Bypass", "-File", shQuote(normalizePath("02_scripts/106_docx_word.ps1")),
                              "-In", shQuote(normalizePath(tmp)), "-Out", shQuote(out)), stdout = TRUE, stderr = TRUE)
cat(st, sep = "\n"); if (!file.exists(out)) stop("docx not written")
cat("docx:", out, file.size(out), "bytes\n")
