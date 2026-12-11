###############################################################################
# install_packages.R
# Installs the R packages used by the workflow (run once).
# Versions used for the published results are listed in results/sessionInfo.txt.
###############################################################################

pkgs <- c("mgcv", "MASS", "terra", "sf", "ggplot2", "patchwork", "ragg", "isoband")
missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) install.packages(missing, repos = "https://cloud.r-project.org")
cat("All packages available:", all(vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)), "\n")
