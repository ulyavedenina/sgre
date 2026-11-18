
# ROC curve with ggplot2 and AUC
# y_true: numeric/logical vector of 0/1 labels (1 is positive)
# y_score: numeric vector of predicted probabilities or scores (higher = more positive)
# Returns a list with auc and a data.frame of ROC points; also plots with ggplot2.
roc_plot = function(y_true, y_score, plot = TRUE, just_auc=FALSE) {
  #restore.point("roc_plot")
  # Minimal coercion
  y = if (is.logical(y_true)) as.integer(y_true) else as.integer(y_true)
  s = as.numeric(y_score)

  # Sort by score descending
  ord = order(-s)
  y = y[ord]
  s = s[ord]

  # Cum sums
  tp = cumsum(y == 1L)
  fp = cumsum(y == 0L)

  # Keep unique thresholds (where score changes)
  change = c(diff(s) != 0, TRUE)
  tp_u = tp[change]
  fp_u = fp[change]
  thr_u = s[change]

  n_pos = sum(y == 1L)
  n_neg = sum(y == 0L)

  # Build ROC points
  fpr = c(0, fp_u / n_neg, 1)
  tpr = c(0, tp_u / n_pos, 1)
  thresholds = c(Inf, thr_u, -Inf)

  # AUC via trapezoidal rule
  dfpr = diff(fpr)
  tpr_mid = (tpr[-1] + tpr[-length(tpr)]) / 2
  auc = sum(dfpr * tpr_mid)

  if (just_auc) return(auc)


  roc_df = data.frame(fpr = fpr, tpr = tpr, threshold = thresholds)

  pl = NULL
  if (plot) {
    library(ggplot2)
    pl = ggplot(roc_df, aes(x = fpr, y = tpr)) +
      geom_path(linewidth = 1) +
      geom_abline(intercept = 0, slope = 1, linetype = 2) +
      coord_equal() +
      labs(
        title = paste0("ROC Curve"),
        x = "False Positive Rate",
        y = "True Positive Rate"
      ) +
      annotate("text",x=0.4, y=0.25,hjust = 0, label = paste0("AUC ", round(auc, 2))) +
      theme_bw(base_size = 12)
  }

  return(list(pl=pl, roc = roc_df,auc = auc))
}



grouped_auc_ci = function(df,true_col,score_col,grp_cols = NULL,conf_level = 0.95,ci_method = c("delong", "bootstrap"),boot_n = 2000,seed = 1, p_ref_mod=NULL) {
  # Compute AUROC + confidence interval per group using pROC.
  #
  # Returns a tibble with columns:
  # - grouping columns (if any)
  # - n_pos, n_neg
  # - auc
  # - ci_low, ci_high
  #
  # Notes:
  # - DeLong is fast and common for ROC AUC.
  # - Bootstrap is slower, but robust and often used with small samples.
  # - Groups with only one class return NA.

  suppressPackageStartupMessages({
    library(dplyr)
    library(tibble)
    library(pROC)
  })

  ci_method = match.arg(ci_method)
  #restore.point("grouped_pROC")

  df = df %>%
    mutate(
      y = as.integer(.data[[true_col]]),
      s = as.numeric(.data[[score_col]])
    )

  dummy_group = FALSE
  if (is.null(grp_cols) || length(grp_cols) == 0) {
    df = df %>% mutate(.__all__ = 1L)
    grp_cols = ".__all__"
    dummy_group = TRUE
  }

  if (ci_method == "bootstrap") {
    set.seed(seed)
  }

  group_df = df %>%
    group_by(across(all_of(grp_cols))) %>%
    summarize()

  proc_df = group_df

  proc_df$proc_li = df %>%
    group_by(across(all_of(grp_cols))) %>%
    group_map(function(.x, .g) {
      pROC::roc(
        response = .x$y,
        predictor = .x$s,
        levels = c(0, 1),
        direction = "<",
        quiet = TRUE
      )
    })

  auc_df = bind_rows(lapply(proc_df$proc_li, function(r) {
    #restore.point("hkhfkf")
    auc_ci = as.numeric(pROC::ci.auc(r, conf.level = conf_level, method = "delong"))
    names(auc_ci) = c("auc_ci_lo","auc", "auc_ci_up")
    as.data.frame(as.list(auc_ci[c(2,1,3)]))
  }))
  auc_df = bind_cols(group_df, auc_df)

  if (is.null(p_ref_mod)) return(auc_df)

  library(tidyr)
  if (!is.list(p_ref_mod)) p_ref_mod = list(mod=p_ref_mod)
  ref_mod = unlist(p_ref_mod)
  ref_col = names(p_ref_mod)
  other_groups = setdiff(grp_cols, ref_col)

  ref_wdf = proc_df %>%
    tidyr::pivot_wider(names_from=all_of(ref_col), values_from=proc_li)

  mods = setdiff(group_df[[ref_col]], ref_mod)
  p_df_raw = bind_rows(lapply(1:NROW(ref_wdf), function(i) {
    p_vals = lapply(mods, function(pmod) {
      if (is.null(ref_wdf[[pmod]][[i]])) return(NA)
      roc.test(ref_wdf[[ref_mod]][[i]], ref_wdf[[pmod]][[i]], method="delong")$p.value
    })
    names(p_vals) = paste0(mods)
    as.data.frame(p_vals)
  }))
  p_df = bind_cols(ref_wdf[other_groups], p_df_raw) %>%
    pivot_longer(cols = all_of(mods), names_to=all_of(ref_col), values_to = "pval")

  auc_df = left_join(auc_df, p_df, by = grp_cols)
  auc_df
}

p_to_sig_star = function(p_vals) {
  p = as.numeric(p_vals)
  out = rep("", length(p))

  out[!is.na(p) & p < 0.001] = "***"
  out[!is.na(p) & p >= 0.001 & p < 0.01] = "**"
  out[!is.na(p) & p >= 0.01 & p < 0.05] = "*"
  out[!is.na(p) & p >= 0.05 & p < 0.1] = "."

  out
}

