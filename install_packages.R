# install_packages.R — install the R packages used by the workflow (current CRAN versions).
# The versions used for the published results are listed in docs/ENVIRONMENT.md.
# Usage: Rscript install_packages.R
pkgs <- c("dplyr", "tidyr", "readxl", "glmmTMB", "emmeans", "DHARMa", "brms", "rstan", "posterior", "coda", "iNEXT",
          "bipartite", "vegan", "lme4", "lmerTest", "pbkrtest", "car", "mgcv", "ggplot2", "patchwork", "ragg", "svglite",
          "base64enc", "commonmark")
missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) install.packages(missing, repos = "https://cloud.r-project.org") else message("all packages installed")
for (p in pkgs) message(sprintf("%-12s %s", p, as.character(packageVersion(p))))
