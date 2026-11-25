# =====================================================================
# Failure-mode analysis with Slice Finder (degree 1)
# Usage: set the working directory to metamodels/, then
#   source("run_mean_difference.R")
# Inputs:  pdf_mimic.Rds, pdf_chexpert.Rds              (predictions, from pred_correct.R)
#          data_di_vlm_mimic/, data_di_vlm_chexpert/     (feature values per finding, from prep_vlm_di_dat.R)
# Outputs in md_results/ (all used in the paper):
#   failure_modes_retained.csv          all failure modes                 -> Supplementary Table
#   failure_modes_counts.csv            number per finding and VLM        -> Fig. 5a
#   failure_modes_top_per_finding.csv   two strongest per finding         -> Table 3
#   failure_modes_top_pneumonia.csv     three strongest per medical VLM   -> Fig. 5b
#   failure_modes_numbers.txt           numbers quoted in the Results
#   figures/fig_failure_modes_zoom.pdf  Fig. 5
# =====================================================================

source("md_functions.R")

# ---------------------------------------------------------------------
# Settings
# ---------------------------------------------------------------------
files = c("MIMIC-CXR" = "pdf_mimic.Rds", "CheXpert" = "pdf_chexpert.Rds")                  # predictions per model
attr_dirs = c("MIMIC-CXR" = "data_di_vlm_mimic", "CheXpert" = "data_di_vlm_chexpert")      # features per finding

cal_mod = "ip_platt"     # Platt scaling of the confidence score
rf_mod  = "grf"          # SGRE (random forest)

non_attr_cols = c("vlm", "index", "disease", "study_id", "patient_id",
                  "correct", "true_ill", "pred_ill", "prob_1", "raw_prob_0", "raw_prob_1",
                  "vlm_pred", ".fold")
exclude_levels = c("not applicable", "not_applicable", "na", "NA", "")   # not applicable: no slice

min_pairs  = 100      # at least 100 studies in the slice and 100 outside it
min_effect = 0.2      # effect size on each dataset (Cohen: 0.2 = small)
alpha      = 0.05     # initial alpha wealth of alpha-investing

out_dir = "md_results"
dir.create(out_dir, showWarnings = FALSE)
w = function(df, name) write.csv(df %>% mutate(across(where(is.numeric), ~ round(.x, 4))),
                                  file.path(out_dir, name), row.names = FALSE, na = "")

# ---------------------------------------------------------------------
# Step 1: improvement over Platt scaling per study-finding pair
# ---------------------------------------------------------------------
pairs = md_load_pairs(files, cal_mod = cal_mod, rf_mod = rf_mod)
cat("Pairs per dataset:\n"); print(pairs %>% count(dataset))

# ---------------------------------------------------------------------
# Step 2: Slice Finder statistics for every feature value
# ---------------------------------------------------------------------
effects = md_feature_effects(pairs, attr_dirs, non_attr_cols,
                             exclude_levels = exclude_levels, min_pairs = min_pairs)
saveRDS(effects, file.path(out_dir, "effects_all.Rds"))

# ---------------------------------------------------------------------
# Step 3: failure modes (effect size and alpha-investing, on both datasets)
# ---------------------------------------------------------------------
retained = md_retain(effects, min_effect = min_effect, alpha = alpha)

# ---------------------------------------------------------------------
# Step 4: results reported in the paper
# ---------------------------------------------------------------------
w(retained,                                  "failure_modes_retained.csv")
w(md_counts(retained),                       "failure_modes_counts.csv")
w(md_top_per_finding(retained, top_n = 2),   "failure_modes_top_per_finding.csv")
w(md_top_medical(retained, "pneumonia", 3),  "failure_modes_top_pneumonia.csv")
numbers = md_numbers(retained)
writeLines(numbers, file.path(out_dir, "failure_modes_numbers.txt"))
cat("\n", numbers, sep = "\n")

# ---------------------------------------------------------------------
# Step 5: figure (Fig. 5)
# ---------------------------------------------------------------------
md_plot_failure_zoom(retained, file.path(out_dir, "figures", "fig_failure_modes_zoom.pdf"))

cat("\nAll results written to", out_dir, "\n")
