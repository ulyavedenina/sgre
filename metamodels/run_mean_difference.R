# =====================================================================
# Failure-mode analysis with Slice Finder (degree 1): run everything
# Usage: set the working directory to the folder with the inputs, then
#   source("run_mean_difference.R")
# All results are written to out_dir. See README.md.
# =====================================================================

source("md_functions.R")

# ---------------------------------------------------------------------
# Settings
# ---------------------------------------------------------------------
files = c("MIMIC-CXR" = "pdf_mimic.Rds", "CheXpert" = "pdf_chexpert.Rds")   # predictions per model
attr_dirs = c("MIMIC-CXR" = "data_di_vlm_mimic", "CheXpert" = "data_di_vlm_chexpert")  # features per finding

cal_mod = "ip_platt"     # calibration baseline
rf_mod  = "grf"          # reliability estimate

non_attr_cols = c("vlm", "index", "disease", "study_id", "patient_id",
                  "correct", "true_ill", "pred_ill", "prob_1", "raw_prob_0", "raw_prob_1",
                  "vlm_pred", ".fold")
exclude_levels = c("not applicable", "not_applicable", "na", "NA", "")

min_pairs  = 100      # at least 100 studies in the slice and 100 in the rest
min_effect = 0.2      # Slice Finder effect size on each dataset (Cohen: 0.2 = small)
alpha      = 0.05     # initial alpha wealth of alpha-investing (one-sided Welch t-test on each dataset)
max_share  = 1        # not used (no maximum slice size)
min_departure = 0.05  # |mean RF - Platt| in the slice on both datasets, so that the direction is meaningful
significance = "alpha_investing"   # as in Slice Finder; "unadjusted" for plain P < alpha
direction = "none"                 # as in Slice Finder; "describe" or "filter" for overstated/understated
top_main = 2                       # main-text table: failure modes per finding
top_n     = 3         # supplementary table: per VLM, finding and direction
top_review = 20       # review file: per finding and direction

out_dir = "md_results"
dir.create(out_dir, showWarnings = FALSE)
dir.create(file.path(out_dir, "figures"), showWarnings = FALSE)
w = function(df, name) write.csv(df %>% mutate(across(where(is.numeric), ~ round(.x, 4))),
                                  file.path(out_dir, name), row.names = FALSE)

# ---------------------------------------------------------------------
# Step 1: pairs (d, improvement) and context
# ---------------------------------------------------------------------
pairs = md_load_pairs(files, cal_mod = cal_mod, rf_mod = rf_mod)
cat("Pairs per dataset:\n"); print(pairs %>% count(dataset))
saveRDS(pairs, file.path(out_dir, "pairs.Rds"))

context = md_cell_context(pairs)
w(context, "context_rf_vs_platt_per_cell.csv")
cat("\nVLM-finding cells in which the RF is significantly better than Platt scaling:\n")
print(context %>% group_by(dataset) %>% summarise(cells = n(), rf_better = sum(rf_better),
      max_abs_mean_d = max(abs(mean_d))))
cat("(max_abs_mean_d: the overall mean difference per cell should be close to 0)\n")

# ---------------------------------------------------------------------
# Step 2: check the feature files for the target's own features
# ---------------------------------------------------------------------
target_check = md_check_target_features(attr_dirs, sort(unique(pairs$disease)), non_attr_cols)
w(target_check, "check_target_features.csv")

# ---------------------------------------------------------------------
# Step 3: Slice Finder statistics for every feature value (slice)
# ---------------------------------------------------------------------
effects = md_feature_effects(pairs, attr_dirs, non_attr_cols,
                             exclude_levels = exclude_levels, min_pairs = min_pairs)
cat("\nMatching of pairs to feature values:\n"); print(attr(effects, "join_log"), n = 30)
saveRDS(effects, file.path(out_dir, "effects_all.Rds"))

# ---------------------------------------------------------------------
# Step 4: retained failure modes and summaries
# ---------------------------------------------------------------------
retained = md_retain(effects, min_effect = min_effect, alpha = alpha,
                     max_share = max_share, min_departure = min_departure, significance = significance,
                     direction = direction)
s = md_summaries(retained, top_n = top_n, top_review = top_review, top_main = top_main)

w(retained,         "failure_modes_retained.csv")
w(s$top,            "failure_modes_top3.csv")
w(s$review,         "failure_modes_top20_per_finding.csv")
w(s$recur_finding,  "failure_modes_recurrence_by_finding.csv")
w(s$recur_vlm,      "failure_modes_recurrence_by_vlm.csv")
w(s$counts,         "failure_modes_counts.csv")
w(s$main,           "failure_modes_main_text.csv")

cat("\nRetained feature values per finding and VLM:\n"); print(s$counts, n = 100)
cat("\nShared failure modes (retained in at least 3 VLMs for the same finding):\n")
print(s$recur_finding %>% filter(n_vlms >= 3) %>% select(finding, direction, feature, n_vlms, vlms), n = 60)

# ---------------------------------------------------------------------
# Step 5: sensitivity to the threshold
# ---------------------------------------------------------------------
sens = md_sensitivity(effects, main_effect = min_effect, thresholds = c(0.1, 0.2, 0.3), alpha = alpha, top_n = top_n,
                      max_share = max_share, min_departure = min_departure, significance = significance,
                      direction = direction)
w(sens, "sensitivity_min_effect.csv")
cat("\nSensitivity of the reported failure modes to the effect-size threshold:\n"); print(sens)

# ---------------------------------------------------------------------
# Step 6: supplementary table and figures
# ---------------------------------------------------------------------
md_supp_table_tex(s$top, file.path(out_dir, "supp_table_failure_modes.tex"), min_effect = min_effect, alpha = alpha)
md_main_table_tex(s$main, file.path(out_dir, "table_failure_modes.tex"))

p_trend = md_plot_trend(pairs)
ggsave(file.path(out_dir, "figures", "fig_disagreement_trend.pdf"), p_trend, width = 7.2, height = 4.0)

if (any(s$recur_finding$n_vlms >= 2)) {
  p_fm = md_plot_failure_heatmap(retained, s$recur_finding, min_vlms = 2, top_per_finding = 3)
  n_rows = length(unique(paste(s$recur_finding$finding[s$recur_finding$n_vlms >= 2])))
  ggsave(file.path(out_dir, "figures", "fig_failure_modes.pdf"), p_fm, width = 7.2,
         height = min(9, 1.2 + 0.32 * nrow(p_fm$data) / 8))
} else message("No shared failure modes (>= 2 VLMs): failure-mode figure skipped.")

# ---------------------------------------------------------------------
# Step 7: failure-mode figures
# ---------------------------------------------------------------------
top_k_fig = 3   # per VLM, finding and direction in the per-finding figures

ggsave(file.path(out_dir, "figures", "fig_failure_mode_counts.pdf"), md_plot_counts(retained), width = 7.2, height = 3.2)
ggsave(file.path(out_dir, "figures", "fig_failure_mode_types.pdf"), md_plot_types(retained), width = 7.2, height = 3.2)

dir.create(file.path(out_dir, "figures", "per_finding"), showWarnings = FALSE)
for (fi in names(MD_FINDING_NAMES)) {
  p = md_plot_finding(retained, fi, top_k = top_k_fig)
  if (is.null(p)) next
  n_rows = nrow(distinct(p$data, direction, feature))
  ggsave(file.path(out_dir, "figures", "per_finding", paste0("fm_", fi, ".pdf")), p,
         width = 7.2, height = 1.1 + 0.27 * n_rows)
}

cat("\nAll results written to", out_dir, "\n")
