# =====================================================================
# Failure-mode analysis with Slice Finder (degree 1): functions
#
# In which clinical situations, described by the VLM's own feature values, do the
# refined diagnostic probabilities of SGRE improve most over Platt scaling?
#
# Per study-finding pair, with y the reference label, s the refined diagnostic
# probability of SGRE and s_cal the confidence score after Platt scaling:
#   impr = (y - s_cal)^2 - (y - s)^2     reduction in squared error (> 0: SGRE better)
# Its mean over a group of studies is the reduction in Brier score in that group.
#
# Slice Finder (Chung et al., ICDE 2019), lattice search at degree 1, within each
# VLM, dataset and finding, with impr as the per-study score:
#   slice       = studies with one feature value; rest = all other studies
#   effect size = (mean impr slice - mean impr rest) / sqrt((var slice + var rest) / 2)
#   test        = one-sided Welch t-test (impr higher in the slice), alpha-investing
# A feature value is a failure mode if, on BOTH datasets, its effect size is at
# least min_effect and it is significant under alpha-investing.
# Adaptations of Slice Finder: score = improvement over Platt scaling, single
# feature values (degree 1), at least min_pairs studies in the slice and outside,
# replication on both datasets, all failure modes kept (no top-k).
# =====================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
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

# ---------------------------------------------------------------------
# 1. Pairs: improvement per study-finding pair
# ---------------------------------------------------------------------
# The prediction files store, for every model, the probability that the VLM's
# prediction is correct (pred). It is converted into the probability that the
# finding is present: s = pred if the VLM predicted the finding, 1 - pred otherwise.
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
      mutate(s = ifelse(pred_ill == 1, pred, 1 - pred)) %>%          # probability that the finding is present
      select(vlm, disease, index, true_ill, mod, s)
    dup = x %>% count(vlm, disease, index, mod) %>% filter(n > 1)
    if (nrow(dup) > 0) stop(ds, ": ", nrow(dup), " study-finding pairs appear more than once per model.")
    x %>%
      pivot_wider(names_from = mod, values_from = s) %>%
      rename(s = all_of(rf_mod), s_cal = all_of(cal_mod)) %>%
      filter(!is.na(s), !is.na(s_cal), !is.na(true_ill)) %>%
      mutate(y = as.integer(true_ill), impr = (y - s_cal)^2 - (y - s)^2, dataset = ds) %>%
      select(dataset, vlm, disease, index, y, s, s_cal, impr)
  }))
}

# ---------------------------------------------------------------------
# 2. Slice Finder statistics for every feature value (slice)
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
      p_fi = p_ds %>% filter(disease == fi) %>% select(vlm, index, impr)
      # totals over ALL studies of the VLM and finding: the rest of a slice is everything else
      tot = p_fi %>% group_by(vlm) %>%
        summarise(N = n(), S1 = sum(impr), S2 = sum(impr^2), .groups = "drop")
      dat = att %>% select(all_of(c(id_cols, attr_cols))) %>% inner_join(p_fi, by = id_cols)
      join_log[[length(join_log) + 1]] = tibble(dataset = ds, disease = fi,
                                                pairs = nrow(p_fi), joined = nrow(dat))
      if (nrow(dat) == 0) { warning("No pairs joined for ", ds, " / ", fi, ": check vlm and index"); next }

      for (a in attr_cols) {
        x = tibble(vlm = dat$vlm, value = as.character(dat[[a]]), impr = dat$impr) %>%
          filter(!is.na(value), !(value %in% exclude_levels))      # slices are applicable values only
        if (nrow(x) == 0) next
        g = x %>% group_by(vlm, value) %>%
          summarise(n = n(), s1 = sum(impr), s2 = sum(impr^2), .groups = "drop") %>%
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
                    impr_slice = m_s, impr_rest = m_r, effect, p)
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
# 3. alpha-investing, as in Slice Finder (Chung et al. 2019): within each search
# (one VLM, dataset and finding), the slices passing the effect-size threshold are
# candidates, tested one after another in order of priority (larger slices first).
# A candidate is significant if its P value is at most the current alpha wealth W.
# W starts at alpha, increases by alpha after a discovery and decreases by
# alpha / (1 - alpha) after a non-discovery.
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

# ---------------------------------------------------------------------
# 4. Failure modes: both criteria on both datasets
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

md_retain = function(effects, min_effect = 0.2, alpha = 0.05, datasets = c("MIMIC-CXR", "CheXpert")) {
  effects = md_alpha_investing(effects, min_effect = min_effect, alpha = alpha)
  key = c(`MIMIC-CXR` = "m", CheXpert = "c")
  effects %>%
    filter(dataset %in% datasets) %>%
    mutate(ds = key[dataset]) %>%
    select(disease, vlm, attribute, value, ds, n, n_rest, impr_slice, impr_rest, effect, p, sig_ai) %>%
    pivot_wider(names_from = ds, values_from = c(n, n_rest, impr_slice, impr_rest, effect, p, sig_ai)) %>%
    filter(!is.na(effect_m), !is.na(effect_c),
           effect_m >= min_effect, effect_c >= min_effect,
           sig_ai_m, sig_ai_c) %>%
    mutate(effect_mean = (effect_m + effect_c) / 2,
           feature     = md_feature_label(attribute, value),
           vlm_name    = MD_VLM_NAMES[vlm],
           finding     = MD_FINDING_NAMES[disease],
           type        = ifelse(vlm %in% MD_MEDICAL, "medical", "general-purpose")) %>%
    select(finding, disease, vlm_name, vlm, type, feature, attribute, value,
           effect_mimic = effect_m, effect_chexpert = effect_c, effect_mean,
           impr_slice_mimic = impr_slice_m, impr_rest_mimic = impr_rest_m,
           impr_slice_chexpert = impr_slice_c, impr_rest_chexpert = impr_rest_c,
           p_mimic = p_m, p_chexpert = p_c, n_mimic = n_m, n_chexpert = n_c) %>%
    arrange(disease, vlm, -effect_mean)
}

# ---------------------------------------------------------------------
# 5. Results reported in the paper
# ---------------------------------------------------------------------
# Number of failure modes per finding and VLM (Fig. 5a; empty: none)
md_counts = function(retained) {
  retained %>% count(finding, vlm_name) %>%
    mutate(vlm_name = factor(vlm_name, levels = unname(MD_VLM_NAMES)),
           finding = factor(finding, levels = unname(MD_FINDING_NAMES))) %>%
    complete(finding, vlm_name) %>%
    pivot_wider(names_from = vlm_name, values_from = n) %>%
    arrange(finding)
}

# The top_n failure modes with the largest effect size per finding, over all VLMs (Table 3)
md_top_per_finding = function(retained, top_n = 2) {
  retained %>% group_by(disease) %>%
    slice_max(effect_mean, n = top_n, with_ties = FALSE) %>% ungroup() %>%
    arrange(match(disease, names(MD_FINDING_NAMES)), -effect_mean) %>%
    select(finding, vlm_name, feature, effect_mean, effect_mimic, effect_chexpert,
           impr_slice_mimic, impr_rest_mimic, impr_slice_chexpert, impr_rest_chexpert, n_mimic, n_chexpert)
}

# The top_n failure modes per medical VLM for one finding (Fig. 5b)
md_top_medical = function(retained, finding_key = "pneumonia", top_n = 3) {
  retained %>% filter(disease == finding_key, vlm %in% MD_MEDICAL) %>%
    group_by(vlm) %>% slice_max(effect_mean, n = top_n, with_ties = FALSE) %>% ungroup() %>%
    arrange(match(vlm, MD_MEDICAL), -effect_mean) %>%
    select(finding, vlm_name, feature, effect_mean, effect_mimic, effect_chexpert, n_mimic, n_chexpert)
}

# Numbers quoted in the Results
md_numbers = function(retained, n_studies = 20000) {
  per_vlm = retained %>% count(vlm_name) %>% arrange(match(vlm_name, MD_VLM_NAMES))
  per_finding = retained %>% count(finding) %>% arrange(match(finding, MD_FINDING_NAMES))
  top_cell = retained %>% count(vlm_name, finding) %>% slice_max(n, n = 1, with_ties = FALSE)
  c(sprintf("Failure modes: %d, in %d of %d findings", nrow(retained), n_distinct(retained$disease),
            length(MD_FINDING_NAMES)),
    sprintf("Findings without failure modes: %s",
            paste(setdiff(unname(MD_FINDING_NAMES), retained$finding), collapse = ", ")),
    sprintf("Median studies per failure mode: %s on MIMIC-CXR (%.1f%% of %d), %s on CheXpert (%.1f%%)",
            format(median(retained$n_mimic)), 100 * median(retained$n_mimic) / n_studies, n_studies,
            format(median(retained$n_chexpert)), 100 * median(retained$n_chexpert) / n_studies),
    "Failure modes per VLM:", sprintf("  %-8s %d", per_vlm$vlm_name, per_vlm$n),
    "Failure modes per finding:", sprintf("  %-27s %d", per_finding$finding, per_finding$n),
    sprintf("Largest number for one VLM and finding: %d (%s, %s)", top_cell$n, top_cell$vlm_name, top_cell$finding))
}

# ---------------------------------------------------------------------
# 6. Figure: a) number of failure modes per finding and VLM (all cells shown, grey = none),
#    b) zoom into one finding: the strongest failure modes of each medical VLM.
#    Panel labels a) and b) below the panels.
# ---------------------------------------------------------------------
md_plot_failure_zoom = function(retained, out_file, zoom_finding = "Pneumonia") {
  suppressPackageStartupMessages(library(ggplot2))
  MED  = c("MG-27B", "MG-4B", "MG-1.5"); GEN = c("G-27B", "G-4B", "Mistral", "Qwen3", "LLaVA")
  FIND = c("Atelectasis", "Cardiomegaly", "Consolidation", "Enlarged cardiomediastinum", "Fracture", "Lung lesion",
           "Lung opacity", "Pleural effusion", "Pneumonia", "Pneumothorax", "Pulmonary edema")   # fracture has no failure modes
  ACC  = "grey35"                                       # colour of the zoom outline and lines
  TXT  = 2.45                                           # text size (mm)

  r = retained

  # ---- panel a: compact heatmap -------------------------------------------------
  xpos = c(setNames(1:3, MED), setNames(4.05 + 0.74 * (0:4), GEN))
  colw = ifelse(names(xpos) %in% MED, 0.92, 0.66)
  yrow = setNames(rev(seq_along(FIND)), FIND)                    # Atelectasis on top
  counts = r %>% count(vlm_name, finding)
  cells = expand.grid(vlm_name = names(xpos), finding = FIND, stringsAsFactors = FALSE) %>%   # every finding x VLM cell
    left_join(counts, by = c("vlm_name", "finding")) %>%
    mutate(x = xpos[vlm_name], w = colw[match(vlm_name, names(xpos))], y = yrow[finding])
  fill_of = function(n) { f = colorRamp(c("#dbe6f3", "#173f6e")); rgb(f(sqrt(n / max(cells$n, na.rm = TRUE))), maxColorValue = 255) }
  cells = cells %>% mutate(fill = ifelse(is.na(n), "grey95", fill_of(ifelse(is.na(n), 0, n))),    # empty cell: no failure mode
                           tcol = ifelse(!is.na(n) & n >= 12, "white", "grey10"),
                           label = ifelse(is.na(n), "", as.character(n)))
  top = max(yrow) + 0.5
  xa_min = min(xpos) - 0.5; xa_max = max(xpos) + max(colw) / 2 + 0.05
  yz = yrow[[zoom_finding]]
  zx0 = min(xpos[MED]) - 0.5; zx1 = max(xpos[MED]) + 0.5           # the three medical cells of the row

  # ---- panel b: top 3 failure modes per medical VLM for the zoomed finding ------
  zb = r %>% filter(finding == zoom_finding, vlm_name %in% MED) %>%
    group_by(vlm_name) %>% slice_max(effect_mean, n = 3, with_ties = FALSE) %>% ungroup() %>%
    mutate(feature = sub("= illdefined$", "= ill-defined", feature), vlm_name = factor(vlm_name, levels = MED)) %>%
    arrange(vlm_name, desc(effect_mean))
  bx0 = 9.6; bx1 = 21.8                                # frame of panel b
  lab_x = bx0 + 0.35                                   # feature labels
  bar0 = 17.5; es_max = 0.4; bar_w = 3.0               # bars: x = bar0 + effect / es_max * bar_w
  step = 0.72
  rows = list(); yy = -1.0
  for (v in MED) {
    s = zb %>% filter(vlm_name == v); if (!nrow(s)) next
    rows[[length(rows) + 1]] = tibble(type = "head", label = v, y = yy); yy = yy - step
    for (i in seq_len(nrow(s))) { rows[[length(rows) + 1]] = tibble(type = "row", label = s$feature[i], es = s$effect_mean[i], y = yy); yy = yy - step }
    yy = yy - 0.25
  }
  rows = bind_rows(rows)
  h_b = 0.55 + (0 - (min(rows$y) - 1.7))             # height of panel b
  bottom_a = min(yrow) - 0.44                          # lower edge of the lowest row of tiles in a
  shift = bottom_a - (min(rows$y) - 1.7)               # align the lower edge of panel b with it
  rows = rows %>% mutate(y = y + shift); y_title = shift
  by1 = y_title + 0.55; by0 = min(rows$y) - 1.7
  bars = rows %>% filter(type == "row")
  tag_y = min(bottom_a, by0) - 0.75                     # panel labels a) and b) below the panels
  y_lo = tag_y - 0.45; y_hi = max(top + 2.6, by1 + 0.4)

  p = ggplot() +
    # a: tiles, numbers, labels
    geom_tile(data = cells, aes(x, y, width = w, height = 0.88), fill = cells$fill, colour = "white") +
    geom_text(data = cells, aes(x, y, label = label), colour = cells$tcol, size = TXT) +
    annotate("text", x = xa_min - 4.75, y = yrow, label = names(yrow), hjust = 0, size = TXT, colour = "grey10") +
    annotate("text", x = xpos, y = top + 0.2, label = names(xpos), angle = 45, hjust = 0, vjust = 0, size = TXT, colour = "grey10") +
    # group headers with brackets
    annotate("segment", x = min(xpos[MED]) - 0.4, xend = max(xpos[MED]) + 0.4, y = top + 2.0, yend = top + 2.0, linewidth = 0.4) +
    annotate("segment", x = min(xpos[GEN]) - 0.3, xend = max(xpos[GEN]) + 0.3, y = top + 2.0, yend = top + 2.0, linewidth = 0.4) +
    annotate("text", x = mean(xpos[MED]), y = top + 2.35, label = "Medical VLMs", fontface = "bold", size = TXT) +
    annotate("text", x = mean(xpos[GEN]), y = top + 2.35, label = "General-purpose VLMs", fontface = "bold", size = TXT) +
    # zoom: outline of the row, funnel, frame of b
    # outline of the zoomed cells (medical VLMs only); the lines run along the empty rest of the row, then open to b
    annotate("rect", xmin = zx0, xmax = zx1, ymin = yz - 0.5, ymax = yz + 0.5, fill = NA, colour = ACC, linewidth = 0.55) +
    annotate("segment", x = zx1 + 0.08, xend = bx0 - 0.08, y = yz, yend = yz, colour = ACC, linewidth = 0.45,
             arrow = arrow(length = unit(1.6, "mm"), type = "closed")) +
    annotate("rect", xmin = bx0, xmax = bx1, ymin = by0, ymax = by1, fill = "white", colour = "grey55", linewidth = 0.4) +
    # b: title, group heads, feature labels, bars
    annotate("text", x = lab_x, y = y_title, label = "Strongest failure modes per medical VLM",
             hjust = 0, fontface = "bold", size = TXT) +
    annotate("text", x = lab_x, y = rows$y[rows$type == "head"], label = rows$label[rows$type == "head"],
             hjust = 0, fontface = "bold", size = TXT, colour = "#173f6e") +
    annotate("text", x = lab_x + 0.3, y = bars$y, label = bars$label, hjust = 0, size = TXT, colour = "grey10") +
    annotate("segment", x = bar0 + 0.2 / es_max * bar_w, xend = bar0 + 0.2 / es_max * bar_w,
             y = max(bars$y) + 0.45, yend = min(bars$y) - 0.45, linetype = "dashed", colour = "grey60", linewidth = 0.3) +
    annotate("rect", xmin = bar0, xmax = bar0 + bars$es / es_max * bar_w, ymin = bars$y - 0.22, ymax = bars$y + 0.22, fill = "#2b6cb0") +
    annotate("text", x = bar0 + bars$es / es_max * bar_w + 0.12, y = bars$y, label = sprintf("%.2f", bars$es), hjust = 0, size = TXT - 0.2) +
    # b: axis
    annotate("segment", x = bar0, xend = bar0 + bar_w, y = min(bars$y) - 0.6, yend = min(bars$y) - 0.6, linewidth = 0.3, colour = "grey40") +
    annotate("text", x = bar0 + c(0, 0.2, 0.4) / es_max * bar_w, y = min(bars$y) - 0.9, label = c("0", "0.2", "0.4"), size = TXT - 0.3, colour = "grey30") +
    annotate("text", x = bar0 + bar_w / 2, y = min(bars$y) - 1.3, label = "Effect size", size = TXT - 0.1, colour = "grey20") +
    # panel tags
    annotate("text", x = (xa_min - 4.75 + xa_max) / 2, y = tag_y, label = "a)", fontface = "bold", size = 3.4) +
    annotate("text", x = (bx0 + bx1) / 2, y = tag_y, label = "b)", fontface = "bold", size = 3.4) +
    coord_fixed(xlim = c(xa_min - 5.0, bx1 + 0.1), ylim = c(y_lo, y_hi), expand = FALSE, clip = "off") +
    theme_void()
  dir.create(dirname(out_file), recursive = TRUE, showWarnings = FALSE)
  xr = (bx1 + 0.1) - (xa_min - 5.0); yr = y_hi - y_lo
  ggsave(out_file, p, width = 7.2, height = 7.2 * yr / xr + 0.1)
  invisible(p)
}
