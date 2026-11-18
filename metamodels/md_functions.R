# =====================================================================
# Failure-mode analysis with Slice Finder (degree 1): functions
#
# Question: in which clinical situations, described by the VLM's own feature
# values, does the reliability estimate (RF) gain most over Platt scaling, and
# in which direction did the confidence score misjudge reliability there?
#
# Per study-finding pair:
#   d      = r - r_cal                      RF minus Platt correctness probability
#   impr   = (c - r_cal)^2 - (c - r)^2      improvement in squared error (> 0: RF better)
#
# Slice Finder (Chung et al., ICDE 2019), lattice search at degree 1, applied
# within each VLM, dataset and finding, with impr as the per-example score:
#   slice      = studies with one feature value; rest = all other studies
#   effect size = (mean impr slice - mean impr rest) / sqrt((var slice + var rest) / 2)
#   test       = one-sided Welch t-test, impr higher in the slice than in the rest
# Retained if on BOTH datasets: effect size >= min_effect, P < alpha, and the mean
# difference d in the slice has the same sign (direction):
#   mean d < 0: RF trusts the prediction less than Platt -> confidence OVERSTATED
#   mean d > 0: RF trusts it more                        -> confidence UNDERSTATED
# Adaptations of Slice Finder: score = improvement over calibration, degree 1,
# replication across datasets instead of alpha-investing.
# See README.md for the full description.
# =====================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
})

MD_VLM_NAMES = c(mg27_aligned = "MG-27B", mg4_aligned = "MG-4B", mg15_aligned = "MG-1.5",
                 g27_aligned = "G-27B", g4_aligned = "G-4B", mistral_aligned = "Mistral",
                 qwen3_aligned = "Qwen3", llava_aligned = "LLaVA")
MD_MEDICAL = c("mg27_aligned", "mg4_aligned", "mg15_aligned")
MD_FINDING_NAMES = c(
  atelectasis = "Atelectasis", cardiomegaly = "Cardiomegaly", consolidation = "Consolidation",
  enlarged_cardiomediastinum = "Enlarged cardiomediastinum", fracture = "Fracture",
  lung_lesion = "Lung lesion", lung_opacity = "Lung opacity", pleural_effusion = "Pleural effusion",
  pneumonia = "Pneumonia", pneumothorax = "Pneumothorax", pulmonary_edema = "Pulmonary edema")
MD_DATASET_COLS = c(`MIMIC-CXR` = "#1f5f99", CheXpert = "#c8553d")

# ---------------------------------------------------------------------
# 1. Pairs: d and improvement per study-finding pair
# ---------------------------------------------------------------------
md_check_correctness_scale = function(pdf, mods, tol = 0.02) {
  for (m in mods) {
    x = pdf[pdf$mod == m, ]
    if (NROW(x) == 0) stop("Model '", m, "' not found in the prediction file.")
    mp = mean(x$pred, na.rm = TRUE); sc = mean(as.integer(x$correct), na.rm = TRUE)
    if (abs(mp - sc) > tol)
      warning(sprintf("Model '%s': mean(pred) = %.3f, share correct = %.3f. Is pred a correctness probability?",
                      m, mp, sc))
  }
  invisible(TRUE)
}

md_load_pairs = function(files, cal_mod = "ip_platt", rf_mod = "grf") {
  bind_rows(lapply(names(files), function(ds) {
    pdf = readRDS(files[[ds]])
    md_check_correctness_scale(pdf, c(rf_mod, cal_mod))
    x = pdf %>% filter(mod %in% c(rf_mod, cal_mod)) %>%
      select(vlm, disease, index, correct, mod, pred)
    dup = x %>% count(vlm, disease, index, mod) %>% filter(n > 1)
    if (nrow(dup) > 0) stop(ds, ": ", nrow(dup), " study-finding pairs appear more than once per model.")
    x %>%
      pivot_wider(names_from = mod, values_from = pred) %>%
      rename(r = all_of(rf_mod), r_cal = all_of(cal_mod)) %>%
      filter(!is.na(r), !is.na(r_cal), !is.na(correct)) %>%
      mutate(c = as.integer(correct), d = r - r_cal,
             impr = (c - r_cal)^2 - (c - r)^2, dataset = ds) %>%
      select(dataset, vlm, disease, index, c, r, r_cal, d, impr)
  }))
}

# Context: is the RF better than Platt at all, per VLM, dataset and finding?
md_cell_context = function(pairs) {
  pairs %>%
    group_by(dataset, vlm, disease) %>%
    summarise(n = n(), mean_d = mean(d), mean_impr = mean(impr),
              p = tryCatch(t.test(impr)$p.value, error = function(e) NA_real_), .groups = "drop") %>%
    mutate(rf_better = !is.na(p) & p < 0.05 & mean_impr > 0)
}

# ---------------------------------------------------------------------
# 2. Check that the per-finding feature files do not contain the target's own features
# ---------------------------------------------------------------------
md_check_target_features = function(attr_dirs, findings, non_attr_cols) {
  out = list()
  for (ds in names(attr_dirs)) for (fi in findings) {
    file = file.path(attr_dirs[[ds]], paste0(fi, ".Rds"))
    if (!file.exists(file)) next
    cols = setdiff(names(readRDS(file)), non_attr_cols)
    stems = strsplit(fi, "_")[[1]]
    stems = stems[nchar(stems) >= 5]            # e.g. "pleural", "effusion"; skips "lung"
    hit = cols[Reduce(`|`, lapply(stems, function(s) grepl(s, cols, fixed = TRUE)))]
    if (length(hit) > 0) out[[length(out) + 1]] = tibble(dataset = ds, disease = fi, attribute = hit)
  }
  res = bind_rows(out)
  if (nrow(res) > 0) {
    message("Features whose name contains the target finding were found in its own file.\n",
            "Check whether they are the finding itself (should not be there) or another entity:")
    print(res, n = 50)
  } else message("Target check passed: no feature names containing the target finding.")
  invisible(res)
}

# ---------------------------------------------------------------------
# 3. Shift and gain per feature value
# ---------------------------------------------------------------------
md_feature_effects = function(pairs, attr_dirs, non_attr_cols, id_cols = c("vlm", "index"),
                              exclude_levels = c("not applicable", "not_applicable", "na", "NA", ""),
                              min_pairs = 100) {
  res = list(); join_log = list()
  for (ds in names(attr_dirs)) {
    p_ds = pairs %>% filter(dataset == ds)
    for (fi in sort(unique(p_ds$disease))) {
      file = file.path(attr_dirs[[ds]], paste0(fi, ".Rds"))
      if (!file.exists(file)) { warning("Missing feature file: ", file); next }
      att = readRDS(file)
      attr_cols = setdiff(names(att), non_attr_cols)
      attr_cols = attr_cols[sapply(att[attr_cols], function(x) is.character(x) || is.factor(x) || is.logical(x))]
      p_fi = p_ds %>% filter(disease == fi) %>% select(vlm, index, d, impr)
      # totals over ALL studies of the VLM and finding: the rest of a slice is everything else
      tot = p_fi %>% group_by(vlm) %>%
        summarise(N = n(), S1 = sum(impr), S2 = sum(impr^2), .groups = "drop")
      dat = att %>% select(all_of(c(id_cols, attr_cols))) %>% inner_join(p_fi, by = id_cols)
      join_log[[length(join_log) + 1]] = tibble(dataset = ds, disease = fi,
                                                pairs = nrow(p_fi), joined = nrow(dat))
      if (nrow(dat) == 0) { warning("No pairs joined for ", ds, " / ", fi, ": check vlm and index"); next }

      for (a in attr_cols) {
        x = tibble(vlm = dat$vlm, value = as.character(dat[[a]]), d = dat$d, impr = dat$impr) %>%
          filter(!is.na(value), !(value %in% exclude_levels))      # slices are applicable values only
        if (nrow(x) == 0) next
        g = x %>% group_by(vlm, value) %>%
          summarise(n = n(), s1 = sum(impr), s2 = sum(impr^2), mean_d = mean(d), .groups = "drop") %>%
          left_join(tot, by = "vlm") %>%
          mutate(n_rest = N - n,
                 m_s = s1 / n,                 v_s = pmax((s2 - n * m_s^2) / (n - 1), 0),
                 m_r = (S1 - s1) / n_rest,     v_r = pmax(((S2 - s2) - n_rest * m_r^2) / (n_rest - 1), 0),
                 effect = ifelse(v_s + v_r > 0, (m_s - m_r) / sqrt((v_s + v_r) / 2), NA_real_),
                 se = sqrt(v_s / n + v_r / n_rest),
                 df = se^4 / ((v_s / n)^2 / (n - 1) + (v_r / n_rest)^2 / (n_rest - 1)),
                 p = pt((m_s - m_r) / se, df = df, lower.tail = FALSE)) %>%   # one-sided: slice higher
          filter(n >= min_pairs, n_rest >= min_pairs)
        if (nrow(g) == 0) next
        res[[length(res) + 1]] = g %>%
          transmute(dataset = ds, disease = fi, vlm, attribute = a, value, n, n_rest,
                    impr_slice = m_s, impr_rest = m_r, effect, p, mean_d)
      }
    }
  }
  log = bind_rows(join_log)
  if (any(log$joined < 0.95 * log$pairs))
    warning("For some findings, fewer than 95 % of pairs were matched to feature values. See attr(, 'join_log').")
  out = bind_rows(res); attr(out, "join_log") = log
  out
}

# ---------------------------------------------------------------------
# 4. Retained failure modes: replication, thresholds, mirror rule, labels
# ---------------------------------------------------------------------
md_feature_label = function(attribute, value) {
  entity = ifelse(grepl("_(has[a-z]+|locatedat|tipat)$", attribute),
                  sub("_(has[a-z]+|locatedat|tipat)$", "", attribute), attribute)
  rel = ifelse(grepl("_(has[a-z]+|locatedat|tipat)$", attribute),
               sub("^.*_(has[a-z]+|locatedat|tipat)$", "\\1", attribute), "")
  rel = dplyr::recode(sub("^has", "", rel), locatedat = "location", tipat = "tip position",
                      patientposition = "patient position", acquisitionmode = "acquisition mode",
                      sizeunit = "size unit", .default = sub("^has", "", rel))
  ent = gsub("_", " ", entity)
  val = gsub("_", " ", value)
  val = sub("^illdefined$", "ill-defined", val)
  ifelse(rel == "", paste0(ent, " = ", val), paste0(ent, ": ", rel, " = ", val))
}

# ---------------------------------------------------------------------
# alpha-investing, as in Slice Finder (Chung et al. 2019): within each search
# (one VLM, dataset and finding), the slices passing the effect-size threshold are
# candidates, tested one after another in order of priority (larger slices first).
# A candidate is significant if its P value is at most the current alpha wealth W.
# W starts at alpha, increases by alpha after a discovery and decreases by
# alpha / (1 - alpha) after a non-discovery (the authors' update rule).
# ---------------------------------------------------------------------
md_alpha_investing = function(effects, min_effect = 0.2, alpha = 0.05) {
  effects %>%
    mutate(candidate = !is.na(effect) & !is.na(p) & effect >= min_effect) %>%
    group_by(dataset, vlm, disease) %>%
    group_modify(function(g, key) {
      g$sig_ai = FALSE
      idx = which(g$candidate)
      idx = idx[order(-g$n[idx], -g$effect[idx])]       # priority: larger slices first
      W = alpha
      for (i in idx) {
        if (W > 0 && g$p[i] <= W) { g$sig_ai[i] = TRUE; W = W + alpha }
        else                      { W = W - alpha / (1 - alpha) }
      }
      g
    }) %>%
    ungroup()
}

md_retain = function(effects, min_effect = 0.2, alpha = 0.05, max_share = 1, min_departure = 0.05,
                     significance = c("alpha_investing", "unadjusted"),
                     direction = c("none", "describe", "filter"),
                     datasets = c("MIMIC-CXR", "CheXpert")) {
  # direction = "none" (default): selection exactly as in Slice Finder, no direction
  # direction = "describe": as "none", plus a label overstated / understated / inconsistent
  # direction = "filter": additionally require |mean d| >= min_departure with the same sign
  direction = match.arg(direction)
  significance = match.arg(significance)
  if (significance == "alpha_investing") {
    effects = md_alpha_investing(effects, min_effect = min_effect, alpha = alpha)
  } else {
    effects = effects %>% mutate(sig_ai = !is.na(p) & p < alpha)
  }
  # max_share:     a slice may cover at most this share of the studies of its VLM and finding
  # min_departure: |mean d| in the slice on both datasets, so that the direction is meaningful
  key = c(`MIMIC-CXR` = "m", CheXpert = "c")
  effects %>%
    filter(dataset %in% datasets) %>%
    mutate(ds = key[dataset]) %>%
    select(disease, vlm, attribute, value, ds, n, n_rest, impr_slice, impr_rest, effect, p, sig_ai, mean_d) %>%
    pivot_wider(names_from = ds, values_from = c(n, n_rest, impr_slice, impr_rest, effect, p, sig_ai, mean_d)) %>%
    filter(!is.na(effect_m), !is.na(effect_c),
           effect_m >= min_effect, effect_c >= min_effect,
           sig_ai_m, sig_ai_c,
           n_m / (n_m + n_rest_m) <= max_share, n_c / (n_c + n_rest_c) <= max_share,
           direction != "filter" | (sign(mean_d_m) == sign(mean_d_c) &
                                    abs(mean_d_m) >= min_departure & abs(mean_d_c) >= min_departure)) %>%
    mutate(direction  = if (direction == "none") "all" else
                          case_when(mean_d_m < 0 & mean_d_c < 0 ~ "overstated",
                                    mean_d_m > 0 & mean_d_c > 0 ~ "understated",
                                    TRUE ~ "inconsistent"),
           effect_min = pmin(effect_m, effect_c),
           effect_mean = (effect_m + effect_c) / 2,
           mean_d_min = (mean_d_m + mean_d_c) / 2,
           feature    = md_feature_label(attribute, value),
           vlm_name   = MD_VLM_NAMES[vlm],
           finding    = MD_FINDING_NAMES[disease],
           type       = ifelse(vlm %in% MD_MEDICAL, "medical", "general-purpose")) %>%
    select(finding, disease, vlm_name, vlm, type, direction, feature, attribute, value,
           effect_mimic = effect_m, effect_chexpert = effect_c, effect_min, effect_mean,
           mean_d_mimic = mean_d_m, mean_d_chexpert = mean_d_c, mean_d_min,
           impr_slice_mimic = impr_slice_m, impr_rest_mimic = impr_rest_m,
           impr_slice_chexpert = impr_slice_c, impr_rest_chexpert = impr_rest_c,
           p_mimic = p_m, p_chexpert = p_c, n_mimic = n_m, n_chexpert = n_c) %>%
    arrange(disease, vlm, direction, -effect_mean)
}

# ---------------------------------------------------------------------
# 5. Summaries
# ---------------------------------------------------------------------
md_summaries = function(retained, top_n = 3, top_review = 20, top_main = 1) {
  top = retained %>% group_by(disease, vlm, direction) %>%
    slice_max(effect_mean, n = top_n, with_ties = FALSE) %>% ungroup() %>%
    arrange(disease, vlm, direction, -effect_mean)
  review = retained %>% group_by(disease, direction) %>%
    slice_max(effect_mean, n = top_review, with_ties = FALSE) %>% ungroup() %>%
    arrange(disease, direction, -effect_mean)
  recur_finding = retained %>% group_by(finding, disease, direction, feature) %>%
    summarise(n_vlms = n_distinct(vlm), n_medical = sum(type == "medical"),
              n_general = sum(type == "general-purpose"),
              median_effect = median(effect_mean), median_mean_d = median(mean_d_min),
              vlms = paste(vlm_name, collapse = ", "), .groups = "drop") %>%
    arrange(disease, direction, -n_vlms, -median_effect)
  recur_vlm = retained %>% group_by(vlm_name, direction, feature) %>%
    summarise(n_findings = n_distinct(disease), median_effect = median(effect_mean),
              median_mean_d = median(mean_d_min),
              findings = paste(finding, collapse = ", "), .groups = "drop") %>%
    arrange(vlm_name, direction, -n_findings, -median_effect)
  counts = retained %>% count(finding, vlm_name, direction) %>%
    pivot_wider(names_from = direction, values_from = n, values_fill = 0)
  # main text: the strongest failure mode per finding and direction, over all VLMs
  main = retained %>% filter(direction != "inconsistent") %>% group_by(disease, direction) %>%
    slice_max(effect_mean, n = top_main, with_ties = FALSE) %>% ungroup() %>%
    arrange(match(disease, names(MD_FINDING_NAMES)), direction, -effect_mean)
  list(top = top, review = review, recur_finding = recur_finding, recur_vlm = recur_vlm, counts = counts,
       main = main)
}

# ---------------------------------------------------------------------
# 6. Sensitivity: how stable are the reported failure modes across thresholds?
#    Overlap (Jaccard) of the top-n sets with the main threshold.
# ---------------------------------------------------------------------
md_sensitivity = function(effects, main_effect = 0.2, thresholds = c(0.1, 0.2, 0.3), alpha = 0.05, top_n = 3,
                          max_share = 1, min_departure = 0.05, significance = "alpha_investing",
                          direction = "none") {
  key_set = function(th) {
    md_summaries(md_retain(effects, min_effect = th, alpha = alpha, max_share = max_share,
                           min_departure = min_departure, significance = significance,
                           direction = direction), top_n = top_n)$top %>%
      transmute(k = paste(disease, vlm, direction, attribute, value, sep = "|")) %>% pull(k)
  }
  main = key_set(main_effect)
  bind_rows(lapply(thresholds, function(th) {
    s = key_set(th)
    tibble(min_effect = th, n_reported = length(s),
           jaccard_with_main = if (length(union(s, main)) == 0) NA_real_ else
             length(intersect(s, main)) / length(union(s, main)),
           share_of_main_kept = if (length(main) == 0) NA_real_ else mean(main %in% s))
  }))
}

# ---------------------------------------------------------------------
# 7. Supplementary table (top n per VLM, finding and direction)
# ---------------------------------------------------------------------
md_supp_table_tex = function(top, file, min_effect = 0.2, alpha = 0.05) {
  esc = function(x) gsub("([%&_#$])", "\\\\\\1", x)
  no_dir = identical(md_dirs(top), "all")
  cell = function(df) if (nrow(df) == 0) "--" else
    paste(sprintf("%s (%.2f)", esc(df$feature), df$effect_mean), collapse = "\\newline ")
  rows = c()
  for (fi in names(MD_FINDING_NAMES)) {
    tf = top %>% filter(disease == fi, direction != "inconsistent")
    if (nrow(tf) == 0) next
    rows = c(rows, sprintf("\\multicolumn{%d}{@{}l}{\\textit{%s}} \\\\*", ifelse(no_dir, 2, 3), MD_FINDING_NAMES[[fi]]))
    for (v in names(MD_VLM_NAMES)) {
      tv = tf %>% filter(vlm == v)
      if (nrow(tv) == 0) next
      rows = c(rows, if (no_dir) sprintf("%s & %s \\\\", MD_VLM_NAMES[[v]], cell(tv))
                     else sprintf("%s & %s & %s \\\\", MD_VLM_NAMES[[v]],
                                  cell(tv %>% filter(direction == "overstated")),
                                  cell(tv %>% filter(direction == "understated"))))
    }
    rows = c(rows, "\\addlinespace[3pt]")
  }
  cap = paste0(
    "\\caption{\\textbf{Failure modes per finding.} Feature values in whose studies the reliability estimate of the random forest (RF) ",
    "improved most over Platt scaling, for each VLM and finding (at most three",
    ifelse(no_dir, "", " per direction"), "), identified with Slice Finder \\cite{8731353}. ",
    "Values in parentheses give the effect size of the improvement in squared error relative to all other studies, averaged over ",
    "the two datasets, by which the failure modes are ranked. Retained were feature values with an effect size of at least ", min_effect,
    " and a significantly larger improvement (one-sided Welch $t$-test with $\\alpha$-investing, $\\alpha=", alpha, "$) on both datasets. ",
    "VLM names are abbreviated as in Table~\\ref{tab:models}.}\\label{stab:failure_modes}\\\\")
  if (no_dir) {
    colspec = "\\begin{longtable}{@{}L{0.12\\textwidth}L{0.84\\textwidth}@{}}"
    header = "VLM & Failure modes (effect size) \\\\"; nc = 2
  } else {
    colspec = "\\begin{longtable}{@{}L{0.10\\textwidth}L{0.42\\textwidth}L{0.42\\textwidth}@{}}"
    header = "VLM & Confidence overstated & Confidence understated \\\\"; nc = 3
  }
  head = c("{\\footnotesize", "\\setlength{\\tabcolsep}{4pt}", "\\renewcommand{\\arraystretch}{1.1}", colspec, cap,
           "\\toprule", header, "\\midrule", "\\endfirsthead",
           sprintf("\\multicolumn{%d}{@{}l}{\\textit{Supplementary Table \\thetable\\ continued}}\\\\", nc),
           "\\toprule", header, "\\midrule", "\\endhead",
           "\\midrule", sprintf("\\multicolumn{%d}{r@{}}{\\textit{continued on next page}}\\\\", nc), "\\endfoot",
           "\\bottomrule", "\\endlastfoot")
  writeLines(c(head, rows, "\\end{longtable}", "}"), file)
  invisible(file)
}

# ---------------------------------------------------------------------
# 8. Figures
# ---------------------------------------------------------------------
# Fig. 2: improvement over Platt scaling as a function of the difference (trend only)
md_plot_trend = function(pairs, n_bins = 10) {
  b = pairs %>% group_by(dataset, vlm) %>% mutate(bin = ntile(abs(d), n_bins)) %>%
    group_by(dataset, vlm, bin) %>% summarise(impr = mean(impr), .groups = "drop") %>%
    mutate(vlm = factor(MD_VLM_NAMES[vlm], levels = unname(MD_VLM_NAMES)),
           dataset = factor(dataset, levels = names(MD_DATASET_COLS)))
  ggplot(b, aes(factor(bin), impr, fill = dataset)) +
    geom_hline(yintercept = 0, colour = "grey55", linewidth = 0.3) +
    geom_col(position = position_dodge(width = 0.8), width = 0.75) +
    facet_wrap(~ vlm, nrow = 2, scales = "free_y") +
    scale_fill_manual(values = MD_DATASET_COLS, name = NULL) +
    scale_x_discrete(labels = function(x) as.character(as.integer(x) * 100 / n_bins)) +
    labs(x = "Percentile of pairs ranked by the difference between RF and Platt scaling",
         y = "Improvement in Brier score") +
    theme_classic(base_size = 8) +
    theme(strip.background = element_blank(), strip.text = element_text(face = "bold", size = 8),
          axis.ticks.x = element_blank(),
          axis.text.x = element_text(size = 5.5, angle = 90, vjust = 0.5, hjust = 1),
          legend.position = "bottom", legend.key.size = unit(0.35, "cm"),
          panel.spacing = unit(0.8, "lines"))
}

# Failure-mode overview: shared failure modes (retained in >= min_vlms VLMs for a finding),
# at most top_per_finding per finding; cells give the mean difference per VLM, blank if not retained.
md_plot_failure_heatmap = function(retained, recur_finding, min_vlms = 2, top_per_finding = 3) {
  sel = recur_finding %>% filter(n_vlms >= min_vlms) %>%
    group_by(disease) %>% slice_max(n_vlms * 10 + median_effect, n = top_per_finding, with_ties = FALSE) %>%
    ungroup()
  if (nrow(sel) == 0) stop("No feature value is retained in at least ", min_vlms, " VLMs for the same finding.")
  rows = sel %>% mutate(row = paste0(finding, " | ", feature))
  d = retained %>% semi_join(sel, by = c("disease", "direction", "feature")) %>%
    mutate(row = paste0(finding, " | ", feature), shift_min = mean_d_min)
  grid = tidyr::expand_grid(row = unique(rows$row), vlm_name = unname(MD_VLM_NAMES)) %>%
    left_join(d %>% select(row, vlm_name, shift_min), by = c("row", "vlm_name")) %>%
    mutate(finding = sub(" \\| .*$", "", row), feature = sub("^.* \\| ", "", row),
           vlm_name = factor(vlm_name, levels = unname(MD_VLM_NAMES)),
           group = factor(ifelse(vlm_name %in% MD_VLM_NAMES[MD_MEDICAL], "Medical", "General-purpose"),
                          levels = c("Medical", "General-purpose")),
           finding = factor(finding, levels = MD_FINDING_NAMES),
           lab = ifelse(is.na(shift_min), "", sprintf("%+.2f", shift_min)))
  lim = max(abs(grid$shift_min), na.rm = TRUE)
  ggplot(grid, aes(vlm_name, feature)) +
    geom_tile(aes(fill = shift_min), colour = "white", linewidth = 0.5) +
    geom_text(aes(label = lab), size = 1.9) +
    facet_grid(finding ~ group, scales = "free", space = "free", switch = "y") +
    scale_fill_gradient2(low = "#c8553d", mid = "#f7f7f7", high = "#1f5f99", midpoint = 0,
                         limits = c(-lim, lim), na.value = "grey95",
                         name = "Mean difference\n(RF minus Platt)\n< 0 overstated\n> 0 understated") +
    labs(x = NULL, y = NULL) +
    theme_minimal(base_size = 7.5) +
    theme(panel.grid = element_blank(), strip.placement = "outside",
          strip.text.y.left = element_text(angle = 0, face = "bold", hjust = 1),
          strip.text.x = element_text(face = "bold"),
          axis.text.x = element_text(angle = 45, hjust = 1),
          legend.title = element_text(size = 6.5), legend.key.height = unit(0.5, "cm"),
          legend.key.width = unit(0.25, "cm"))
}

# ---------------------------------------------------------------------
# 9. Visualizations of the failure modes
# ---------------------------------------------------------------------
MD_DIR_COLS = c(overstated = "#c8553d", understated = "#1f5f99")
MD_DIR_LABELS = c(overstated = "Overstated", understated = "Understated", all = "Failure modes")
md_dirs = function(retained) intersect(c("overstated", "understated", "all"), unique(retained$direction))
MD_DEVICE_TERMS = c("catheter", "tube", "pacer", "pacemaker", "line", "wire", "port_a_cath", "clips",
                    "drain", "cardioverter", "sutures", "device", "stent", "valve")

md_feature_type = function(attribute) {
  ifelse(startsWith(attribute, "study"), "acquisition",
         ifelse(Reduce(`|`, lapply(MD_DEVICE_TERMS, function(t) grepl(t, attribute, fixed = TRUE))),
                "device", "observation"))
}

md_vlm_axis = function(x) factor(x, levels = unname(MD_VLM_NAMES))
md_group = function(vlm_name) factor(ifelse(vlm_name %in% MD_VLM_NAMES[MD_MEDICAL], "Medical VLMs", "General-purpose VLMs"),
                                     levels = c("Medical VLMs", "General-purpose VLMs"))

# (1) Overview: number of failure modes per finding and VLM, per direction
md_plot_counts = function(retained, legend = TRUE) {
  dirs = md_dirs(retained)
  grid = tidyr::expand_grid(finding = unname(MD_FINDING_NAMES), vlm_name = unname(MD_VLM_NAMES),
                            direction = dirs) %>%
    left_join(retained %>% count(finding, vlm_name, direction), by = c("finding", "vlm_name", "direction")) %>%
    mutate(n = ifelse(is.na(n), 0L, n),
           finding = factor(finding, levels = rev(unname(MD_FINDING_NAMES))),
           group = md_group(vlm_name), vlm_name = md_vlm_axis(vlm_name),
           direction = factor(direction, levels = dirs, labels = MD_DIR_LABELS[dirs]),
           lab = ifelse(n > 0, as.character(n), ""))
  ggplot(grid, aes(vlm_name, finding)) +
    geom_tile(aes(fill = ifelse(n > 0, n, NA)), colour = "white", linewidth = 0.5) +
    geom_text(aes(label = lab, colour = n > 15), size = 2.2, show.legend = FALSE) +
    scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = "grey15")) +
    { if (length(dirs) > 1) facet_grid(. ~ direction + group, scales = "free_x", space = "free_x",
                                       labeller = labeller(.multi_line = TRUE))
      else facet_grid(. ~ group, scales = "free_x", space = "free_x") } +
    scale_fill_gradient(low = "#e8edf3", high = "#2d3e50", trans = "sqrt", na.value = "grey96",
                        name = "Number of\nfailure modes") +
    labs(x = NULL, y = NULL) +
    theme_minimal(base_size = 8) +
    theme(panel.grid = element_blank(), strip.text = element_text(face = "bold", size = 7.5),
          axis.text.x = element_text(angle = 45, hjust = 1), panel.spacing.x = unit(0.6, "lines"),
          axis.text.y = element_text(hjust = 0, colour = "grey10"),
          legend.position = if (legend) "right" else "none",
          legend.key.height = unit(0.5, "cm"), legend.key.width = unit(0.25, "cm"))
}

md_wrap = function(x, width = 34) vapply(x, function(t) paste(strwrap(t, width = width), collapse = "\n"), character(1))

# (2) Per finding: top_k failure modes of every VLM and direction.
#     Rows: feature values; columns: VLMs; fill: mean difference RF - Platt (direction and size);
#     label: effect size. Blank: not a failure mode for that VLM.
md_plot_finding = function(retained, disease, top_k = 3, vlm_set = c("all", "medical", "general"),
                           wrap = TRUE, legend = TRUE) {
  # wrap:   break long feature labels into two lines (FALSE: one line each)
  # legend: show the colour legend (FALSE: numbers in the cells only)
  # vlm_set: "all" VLMs, only the "medical" ones, or only the "general"-purpose ones
  vlm_set = match.arg(vlm_set)
  keep = switch(vlm_set, all = names(MD_VLM_NAMES), medical = MD_MEDICAL,
                general = setdiff(names(MD_VLM_NAMES), MD_MEDICAL))
  r = retained %>% filter(disease == !!disease, vlm %in% keep)
  if (nrow(r) == 0) return(NULL)
  sel = r %>% group_by(vlm, direction) %>% slice_max(effect_mean, n = top_k, with_ties = FALSE) %>% ungroup()
  rows = sel %>% distinct(direction, feature)
  d = r %>% semi_join(rows, by = c("direction", "feature"))          # show a row's value in every VLM retaining it
  ord = d %>% group_by(direction, feature) %>%
    summarise(n_vlms = n_distinct(vlm), best = max(effect_mean), .groups = "drop") %>%
    arrange(direction, n_vlms, best)
  grid = tidyr::expand_grid(rows %>% select(direction, feature), vlm_name = unname(MD_VLM_NAMES[keep])) %>%
    left_join(d %>% select(direction, feature, vlm_name, mean_d_min, effect_mean),
              by = c("direction", "feature", "vlm_name")) %>%
    mutate(feature = factor(if (wrap) md_wrap(feature) else feature,
                            levels = unique(if (wrap) md_wrap(ord$feature) else ord$feature)),
           group = factor(ifelse(vlm_name %in% MD_VLM_NAMES[MD_MEDICAL], "Medical", "General"),
                          levels = c("Medical", "General")),
           vlm_name = md_vlm_axis(vlm_name),
           direction = factor(direction, levels = md_dirs(r), labels = MD_DIR_LABELS[md_dirs(r)]),
           lab = ifelse(is.na(effect_mean), "", sprintf("%.2f", effect_mean)))
  no_dir = identical(md_dirs(r), "all")
  lim = max(abs(grid$mean_d_min), na.rm = TRUE)
  ggplot(grid, aes(vlm_name, feature)) +
    geom_tile(aes(fill = if (no_dir) effect_mean else mean_d_min), colour = "white", linewidth = 0.5) +
    geom_text(aes(label = lab), size = 1.9) +
    { if (vlm_set != "all") { if (no_dir) NULL else facet_grid(direction ~ ., scales = "free", space = "free") }
      else if (no_dir) facet_grid(. ~ group, scales = "free", space = "free")
      else facet_grid(direction ~ group, scales = "free", space = "free") } +
    { if (no_dir) scale_fill_gradient(low = "#dfe7f0", high = "#1f4e8c", na.value = "grey96", name = "Effect size")
      else scale_fill_gradient2(low = MD_DIR_COLS[["overstated"]], mid = "#f7f7f7", high = MD_DIR_COLS[["understated"]],
                                midpoint = 0, limits = c(-lim, lim), na.value = "grey96",
                                name = "Mean difference\n(RF minus Platt)") } +
    labs(x = NULL, y = NULL, title = MD_FINDING_NAMES[[disease]]) +
    theme_minimal(base_size = 7.5) +
    theme(panel.grid = element_blank(), plot.title = element_text(face = "bold", size = 9),
          plot.title.position = "plot",
          legend.position = if (legend) "right" else "none",
          plot.subtitle = element_text(size = 6.5, colour = "grey30"),
          strip.text = element_text(face = "bold", size = 7), strip.text.y = element_text(angle = 0, hjust = 0),
          axis.text.x = element_text(angle = 45, hjust = 1),
          axis.text.y = element_text(size = 6.3, lineheight = 0.85, hjust = if (wrap) 1 else 0),
          legend.key.height = unit(0.45, "cm"), legend.key.width = unit(0.22, "cm"))
}

# (3) By feature type: number of failure modes per finding, type and direction (over all VLMs)
md_plot_types = function(retained) {
  d = retained %>% mutate(type_feat = factor(md_feature_type(attribute), levels = c("observation", "device", "acquisition")),
                          finding = factor(finding, levels = rev(unname(MD_FINDING_NAMES))),
                          direction = factor(direction, levels = md_dirs(retained), labels = MD_DIR_LABELS[md_dirs(retained)])) %>%
    count(finding, direction, type_feat, .drop = FALSE)
  ggplot(d, aes(n, finding, fill = type_feat)) +
    geom_col(width = 0.7) +
    facet_wrap(~ direction, nrow = 1) +
    scale_fill_manual(values = c(observation = "#8c9fb3", device = "#d9a441", acquisition = "#5b8c5a"),
                      drop = FALSE, name = "Feature type") +
    labs(x = "Number of failure modes (all VLMs)", y = NULL) +
    theme_classic(base_size = 8) +
    theme(strip.background = element_blank(), strip.text = element_text(face = "bold"),
          legend.position = "bottom", legend.key.size = unit(0.35, "cm"))
}


# Main-text table: the strongest failure mode per finding and direction
md_main_table_tex = function(main, file) {
  esc = function(x) gsub("([%&_#$])", "\\\\\\1", x)
  no_dir = identical(md_dirs(main), "all")
  if (no_dir) {
    rows = sprintf("%s & %s & %s & %.2f \\\\", main$finding, main$vlm_name, esc(main$feature), main$effect_mean)
    colspec = "\\begin{tabular}{@{}>{\\raggedright\\arraybackslash}p{0.20\\textwidth}l>{\\raggedright\\arraybackslash}p{0.50\\textwidth}r@{}}"
    header = "Finding & VLM & Feature value & ES \\\\"
    cap = paste0("\\caption{\\textbf{Strongest failure modes per finding.} For each finding, the feature value",
                 ifelse(any(duplicated(main$disease)), "s", ""),
                 " in whose studies the reliability estimate improved most over Platt scaling, over all VLMs. ",
                 "ES, effect size of the improvement in squared error relative to all other studies, averaged over the two datasets. ",
                 "No failure modes were found for findings not listed. VLM names are abbreviated as in Table~\\ref{tab:models}.}",
                 "\\label{tab:failure_modes}")
  } else {
    rows = sprintf("%s & %s & %s & %s & %.2f & %+.2f \\\\", main$finding,
                   ifelse(main$direction == "overstated", "Overstated", "Understated"),
                   main$vlm_name, esc(main$feature), main$effect_mean, main$mean_d_min)
    colspec = "\\begin{tabular}{@{}>{\\raggedright\\arraybackslash}p{0.17\\textwidth}ll>{\\raggedright\\arraybackslash}p{0.40\\textwidth}rr@{}}"
    header = "Finding & Direction & VLM & Feature value & ES & $d$ \\\\"
    cap = paste0("\\caption{\\textbf{Strongest failure mode per finding and direction.} For each finding and direction, ",
                 "the feature value with the largest effect size of the improvement over Platt scaling, over all VLMs. ",
                 "ES, effect size, and $d$, mean difference between the correctness probabilities of the reliability estimate and ",
                 "Platt scaling in these studies, both averaged over the two datasets. No failure modes were found for findings ",
                 "not listed. VLM names are abbreviated as in Table~\\ref{tab:models}.}\\label{tab:failure_modes}")
  }
  tex = c("\\begin{table}[t]", cap, "\\centering", "\\footnotesize", "\\setlength{\\tabcolsep}{3pt}",
          colspec, "\\toprule", header, "\\midrule", rows, "\\botrule", "\\end{tabular}", "\\end{table}")
  writeLines(tex, file)
  invisible(file)
}
