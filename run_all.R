###############################################################################
# run_all.R
# Runs the full workflow from the repository root, in dependency order.
# From RStudio (open Valdiviaetal_SDM-eDNA-cetaceans.Rproj):
#   source("run_all.R")                               full analysis
#   Sys.setenv(QUICK = "1"); source("run_all.R")      quick mode
# From a terminal:
#   Rscript run_all.R            full analysis
#   Rscript run_all.R --quick    few repeats and permutations, to test the
#                                workflow (overwrites results/ with values
#                                that are NOT the reported ones)
# The nested cross-validation (11) and the thinning analysis (12) refit 30
# candidate GAMs in every training set: the full run takes about 5-6 h on a
# 2-core machine and scales with the number of cores (set NCORES to override).
# The last step compares the outputs with the values reported in the
# manuscript and stops if any differs.
###############################################################################

if (!file.exists("R/00_setup.R"))
  stop("Run from the repository root: open Valdiviaetal_SDM-eDNA-cetaceans.Rproj ",
       "in RStudio or set the working directory to the repository folder.")
quick <- "--quick" %in% commandArgs(trailingOnly = TRUE) || identical(Sys.getenv("QUICK"), "1")
if (quick) Sys.setenv(QUICK = "1")             # inherited by every step
rscript <- file.path(R.home("bin"), "Rscript")  # same R as the calling session
sp <- c("pwsd", "mn", "gg"); ks <- c("8", "6", "4")
steps <- c(
  list("R/01_build_detection_tables.R",        # Table 1, derived data
       "R/02_fit_gams.R",                      # Table S3 (S3c: best models), Figure S1
       "R/03_validation.R",                    # Table S8 (fixed predictors), Table S6
       c("R/11_nested_cv.R", "obs")),          # Table 2, Figure S2
  lapply(sp, function(s) c("R/11_nested_cv.R", "perm", s)),
  list(c("R/11_nested_cv.R", "summary"),
       "R/04_prediction_maps.R",               # prediction grid (uncertainty map not shown in the manuscript)
       "R/05_occupancy.R",                     # Appendix S1 (occupancy maps not shown in the manuscript)
       "R/06_occupancy_sensitivity_detection.R", # Table S7, Figures S3-S4
       "R/07_detection_robustness.R"),         # Tables S3a, S3b, S5, S6; Moran's I; carry-over
  lapply(ks, function(k) c("R/12_detection_subsampling.R", "sub", k)),
  lapply(ks, function(k) c("R/12_detection_subsampling.R", "null", k)),
  list(c("R/12_detection_subsampling.R", "summary"),  # Figure 3, Table S9
       "R/13_literature_model.R",              # literature-based model (not shown in the manuscript)
       "R/14_figure2_pwsd.R",                  # Figure 2 (exploratory maps not shown in the manuscript)
       "R/09_figure1_detection_map.R",         # Figure 1
       "R/10_detection_structure.R",           # Figure 4
       "R/15_pcr_replicate_heterogeneity.R",   # Appendix S1 (replicate heterogeneity)
       "R/16_replicate_support.R",             # Table S10, Table S6 (run-maximum row)
       "R/17_haplotypes.R",                    # Appendix S2, Table S11, Figure S5
       "R/08_check_results.R"))                # checks against the manuscript

t0 <- Sys.time()
for (s in steps) {
  cat("\n####", paste(s, collapse = " "), "####\n")
  status <- system2(rscript, s)
  if (status != 0) stop("Step failed: ", paste(s, collapse = " "))
}

writeLines(c(sprintf("Run: %s (%s)", format(Sys.time(), "%Y-%m-%d %H:%M"),
                     if (quick) "quick" else "full"),
             sprintf("Elapsed: %.1f min", as.numeric(difftime(Sys.time(), t0, units = "mins"))),
             "", capture.output(sessionInfo())),
           "results/sessionInfo.txt")
