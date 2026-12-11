# Modeling cetacean habitat associations from environmental DNA collected on a systematic fisheries survey: a proof of concept from the Washington State coast

Code and data for:

> Valdivia-Carrillo, T., Shaffer, M., Parsons, K., Im, A., Shelton, A., Jacobson, E. K., Wells, A., Ramón-Laca, A., Nichols, K. M., Kelly, R. P., & Van Cise, A. *Modeling cetacean habitat associations from environmental DNA collected on a systematic fisheries survey: a proof of concept from the Washington State coast.* Submitted to *Environmental DNA*.

The workflow starts from the taxon tables of the three MiSeq runs (reads per
cetacean species and PCR replicate, produced by the
[metabarcoding QAQC pipeline](https://github.com/MMARINeDNA/metabarcoding_QAQC_pipeline))
and reproduces every table, figure and number of the manuscript and its
Supporting Information. The last step compares the outputs with the values
reported in the manuscript and stops if any differs.

## Quick start

The repository is an RStudio project. Open
`Valdiviaetal_SDM-eDNA-cetaceans.Rproj`, which sets the working directory
to the repository root, and run in the console:

```r
source("R/utils/install_packages.R")            # once
source("run_all.R")                             # full analysis, about 5-6 h on 2 cores
Sys.setenv(QUICK = "1"); source("run_all.R")    # few repeats and permutations, to test the workflow
```

Or from a terminal, in the repository root:

```bash
Rscript R/utils/install_packages.R   # once
Rscript run_all.R                    # full analysis
Rscript run_all.R --quick            # quick mode
```

All paths are relative to the repository root. Most of the run time is the nested
cross-validation (`11`) and the thinning analysis (`12`), which refit 30
candidate GAMs in every training set; they use all cores but one (set
`NCORES` to override). The quick mode overwrites `results/` with values that
are not the reported ones. R >= 4.1 and the packages `mgcv`, `MASS`,
`terra`, `sf`, `ggplot2`, `patchwork`, `ragg` and `isoband`. Cross-validation runs in
parallel with `parallel` (base R); on Windows it uses one core. The versions
used for the published results are in `results/sessionInfo.txt`.

## Workflow

| Script | What it does | Main outputs |
|---|---|---|
| `R/00_setup.R` | Paths, settings, focal species and model formulas, performance metrics | none |
| `R/01_build_detection_tables.R` | Builds reads per PCR replicate, the station table (coordinates, predictors extracted from the rasters, presence) and Table 1 from the raw inputs | `data/derived/*.csv`, `table1_detections_all_taxa.csv` (Table 1) |
| `R/02_fit_gams.R` | Best GAM per species (`bs = "ts"`, REML) and a regularized refit (`k = 4`, `select = TRUE`); partial effects | `model_comparison_original_vs_regularized.csv`, `fitted_models.rds`, `figS_partial_effects.png` (Table S3c, Figure S1) |
| `R/03_validation.R` | Cross-validation of the best model with its predictors fixed: 100 x five-fold CV stratified by response, pooled out-of-fold AUC, thresholds chosen within training folds (max TSS); permutation test (199 permutations x 10 CV repeats) | `fixed_predictor_cv_metrics.csv`, `fixed_predictor_permutation_test.csv` (Table S8) |
| `R/04_prediction_maps.R` | Predicted eDNA presence probability over the Washington coast, 200 m isobath, extrapolation flags; prediction uncertainty; map style shared by `05` and `14` | `prediction_grid.csv` (with the width of the 95% confidence interval of each cell), `not_in_paper/figS_prediction_uncertainty.png` |
| `R/05_occupancy.R` | Multi-scale occupancy model (complementary analysis, Appendix S1) (station, water sample, PCR replicate) fitted by penalized maximum likelihood; occupancy maps | `occupancy_summary.csv`, `occupancy_parameters.csv`, `not_in_paper/figS_occupancy_maps.png` (Table S7a) |
| `R/06_occupancy_sensitivity_detection.R` | Sensitivity to the penalty (SD 1.5, 2.5, 5); detection hierarchy; station detectability under alternative sampling designs | `occupancy_sensitivity.csv`, `detection_hierarchy.csv`, `design_curves.csv`, `figS_detection_hierarchy.png/.pdf`, `figS_design_curves.png` (Table S7b, Figures S3 and S4) |
| `R/07_detection_robustness.R` | All candidate GAMs ordered by AIC; multimodel variable importance; structure of detections by depth and PCR replicate; spatial autocorrelation of GAM residuals; carry-over test for the seawater intake; sensitivity to the presence-scoring criterion; predictor correlations | `tableS3a_model_selection.csv`, `tableS3b_variable_importance.csv`, `tableS5_detection_structure.csv`, `tableS6_threshold_sensitivity.csv`, `predictor_correlations.csv`, `spatial_autocorrelation_residuals.csv`, `intake_carryover_test.csv` (Tables S3a, S3b, S5, S6; carry-over test in Appendix S2; Methods, Results and Discussion) |
| `R/09_figure1_detection_map.R` | Map of the taxa detected at each station over bathymetric zones and the 200 m isobath | `fig1_detection_map.png/.pdf` (Figure 1) |
| `R/10_detection_structure.R` | Distribution of detections between the two water samples of each station and among PCR replicates (no model) | `figS_detection_structure.png/.pdf` (Figure 4) |
| `R/11_nested_cv.R` | Nested cross-validation: the 30 candidate GAMs are refitted and selected by AIC within every training set; permutation test repeating the full procedure (99 permutations x 2 CV repeats). Run `obs`, then `perm <code>` for each species, then `summary` | `nested_cv_metrics.csv`, `nested_permutation_test.csv`, `nested_cv_selection_frequency.csv`, `figS_permutation_null_auc.png` (Table 2, Table S8, Figure S2) |
| `R/12_detection_subsampling.R` | Detections required for predictive skill: Pacific white-sided dolphin detections thinned to 8, 6 and 4 stations (10 data sets each) and evaluated with the nested CV of `11`; permutation null per level. Run `sub <k>` and `null <k>` for k = 8, 6, 4, then `summary` | `detection_subsampling.csv`, `fig3_detection_subsampling.png/.pdf` (Figure 3, Table S9) |
| `R/13_literature_model.R` | Sensitivity analysis: literature-based GAM (bathymetry + SST, fixed) for all species, CV and permutation test | `not_in_paper/literature_model_cv.csv` |
| `R/14_figure2_pwsd.R` | Figure 2 (Pacific white-sided dolphin: map, partial effects, nested permutation test) and maps of the exploratory models | `fig2_pwsd.png/.pdf` (Figure 2), `not_in_paper/figS_exploratory_maps.png` |
| `R/15_pcr_replicate_heterogeneity.R` | Do PCR replicates differ in detection by sequencing run or extract dilution? Cochran's Q test across runs 306-308 (permutation p value) and sign test between dilutions d1 and d5 at the 12 samples amplified at both | `pcr_replicate_heterogeneity.csv` (Appendix S1) |
| `R/16_replicate_support.R` | Robustness checks: PCR-replicate support of each detection, lowest positive replicate as % of the species' maximum in the same run (index misassignment), detections with three replicates of a single extract; Table S6 row with a 1% run-maximum filter; humpback whale nested AUC against the number of folds selecting bathymetry + SST | `tableS11_replicate_support.csv`, `tableS6_run_maximum_filter.csv`, `nested_selection_frequency_humpback.csv` (Table S10, Table S6, Results) |
| `R/17_haplotypes.R` | Haplotype composition of the detections (Appendix S2): control-region ASVs of the three focal species by station, PCR replicate, run and collection method, with stations in sampling order; pairwise substitutions, probable PCR or sequencing errors, haplotypes shared between stations sampled within two positions of each other; GenBank matches for Pacific white-sided dolphin. Checks that the ASV tables reproduce the taxon tables | `tableS12a_pwsd_haplotypes.csv`, `tableS12b_pwsd_stations.csv` (Table S11a, b), `haplotype_library_composition.csv`, `haplotype_neighbour_pairs.csv`, `figS8_haplotypes.png/.pdf` (Appendix S2, Table S11, Figure S5) |
| `R/08_check_results.R` | Compares the outputs with the values reported in the manuscript | `check_manuscript_values.csv` |
| `R/occupancy_functions.R` | Likelihood and fitting routine shared by 05 and 06 | none |
| `R/utils/prepare_basemap.R` | Crops Natural Earth layers to the study area (run once; output in `data/basemap/`) | none |

`results/` holds the outputs of the full run used in the manuscript.
`results/not_in_paper/` holds outputs that the workflow still produces but
the manuscript does not report: the prediction-uncertainty map (the
confidence intervals are also in `prediction_grid.csv`), the occupancy
(psi) maps, which were almost perfectly rank-correlated with the GAM
predictions (Appendix S1), the maps of the humpback whale and Risso's
dolphin models, which did not predict better than chance, and the
cross-validation of the literature-based model.

## Data

| File | Description |
|---|---|
| `data/raw/306taxon_table.csv`, `307taxon_table.csv`, `308taxon_table.csv` | Reads per species (rows) and library (columns) after the QAQC pipeline, for MiSeq runs 306, 307 and 308. Library names are `DL-<sample>-<dilution>-<replicate>`. Libraries without target reads after filtering are absent. `Sus scrofa` and `Bos taurus` are removed as non-target taxa. |
| `data/raw/asv/30[678]_DL_ASV_table.csv`, `30[678]_DL_taxonomy_output.csv` | Output of the QAQC pipeline for MiSeq runs 306, 307 and 308: reads per ASV (sequence hash) and library, and the sequence and taxonomic assignment of each ASV. Used only by `17`, which checks that they reproduce the taxon tables. |
| `data/raw/pwsd_genbank_matches.csv` | GenBank matches of the Pacific white-sided dolphin haplotypes (megablast against the nucleotide collection restricted to the species, web BLAST, 3 December 2026, RID H3JYPEUN014): identical accession over the 351 bp amplicon, with the tissue haplotype name, or the identity of the closest sequence. |
| `data/raw/station_sampling_order.csv` | Order in which the 43 stations were sampled during the cruise (first sample number assigned at each station in the 2019 Pacific hake survey log) and date; used to test for carry-over in the ship's seawater intake (`07`). |
| `data/raw/sample_metadata.csv` | One row per extract and dilution (94 rows; 82 water samples at 43 stations): station, CTD bottle, sampling depth, depth class (0 or 50 m), date, coordinates, bottom depth, volume filtered and Qubit concentration. |
| `data/predictors/*.tif` | Bathymetry, distance to shore and slope (MARSPEC; Sbrocco & Barber, 2013) and seawater temperature, August 2019 mean (Copernicus Global Ocean Physics Reanalysis); 0.083 degree grid. `SWT.tif` holds three layers; the first (surface) is used. |
| `data/predictors/Mask_WA_Coast_short_B.geojson` | Prediction mask for the Washington coast. |
| `data/basemap/*.geojson` | Natural Earth 1:10m land and state/province boundaries (public domain). |
| `data/derived/*.csv` | Written by `01`: reads per PCR replicate for all taxa and for the focal species, and the station table. |

Raw reads: NCBI Sequence Read Archive, BioProject [accession to be added].

### Sampling and sequencing design

Each station was sampled at the surface (ship's seawater intake) and at 50 m
(CTD rosette); at four shallow stations the deeper sample was taken at
40-48 m, and at station 81-1 the near-surface sample was taken with a CTD
bottle at 3 m. No surface water was collected at stations 85-1, 85-3, 85-5
and 85-8, giving 82 water samples. Each extract was amplified and sequenced
once in each run (306 = PCR replicate 1, 307 = 2, 308 = 3). At 12 stations
the surface extract was amplified both undiluted (d1) and diluted (d5), which are pooled
as additional PCR replicates of the same water sample in the occupancy model.
Run 308 also holds two additional replicates of four 50 m samples (stations
75-2, 81-2, 83-8 and 85-5).

## Notes on interpretation

* Spatial inference rests on Pacific white-sided dolphin, the only species
  whose model predicted held-out stations better than chance under nested
  cross-validation; for humpback whale and Risso's dolphin, the selected
  models and their partial effects are reported (Table S3, Figure S1), but
  their predictions are not mapped or interpreted.
* The GAMs model eDNA presence probability: the probability that cetacean
  eDNA is detected at a station sampled as in this survey, which combines the
  presence of eDNA with its detection. The occupancy model separates the two
  using replication at the water-sample and PCR-replicate levels. Because
  only 2 of the 24 station-level detections occurred in both water samples, the
  water-sample level is weakly identified, and the occupancy model is reported as a
  complementary analysis (Appendix S1 of the Supporting Information).
* Table 2 reports nested cross-validation, in which variable selection is
  repeated inside each training set; its permutation p value (99
  permutations of the full procedure) cannot fall below 0.01. Cross-validation
  with the predictors of the best model fixed (Table S8, 199 permutations) is
  optimistic, because those predictors were chosen with all stations.
* The literature-based model (`13`) was specified after the main analysis;
  it is retained here for transparency but is not reported in the manuscript.
* Map cells where any covariate lies outside the range sampled by the survey
  are marked as extrapolation.

## License

CC0 1.0 Universal (see `LICENSE`).
