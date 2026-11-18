# bootstrap_ci.R
# 95% confidence intervals for metrics averaged over findings (Tables 1 and 2), and
# paired bootstrap tests of the differences shown in their Delta rows.
#
# For each VLM: studies are resampled with replacement separately within each finding,
# the SAME resampled studies are used for all methods, the metric is recomputed per
# finding and averaged over findings. From B such averages:
#   - 95% CI of each method: 2.5th and 97.5th percentiles            -> ci_results_<dataset>.csv
#   - difference between two methods: CI and two-sided P value (share of replicates on
#     the other side of zero, doubled, at least 1/B), Holm-adjusted across the VLMs
#     of the dataset, separately per comparison, with stars for 0.05 / 0.01 / 0.001 -> ci_tests_<dataset>.csv
#
# Usage (from the folder containing pdf_mimic.Rds / pdf_chexpert.Rds):
#   Rscript bootstrap_ci.R mimic
#   Rscript bootstrap_ci.R chexpert
# or in an R session:  dataset <- "mimic"; source("bootstrap_ci.R")

library(dplyr)
library(tidyr)
library(parallel)

if (!exists("dataset")) {
  args <- commandArgs(trailingOnly = TRUE)
  dataset <- if (length(args) > 0) args[1] else "mimic"
}
B <- 10000                      # bootstrap replicates; 10,000 so that P < 0.001 can be resolved after Holm
                                # (use 200 only for a quick test)
n_cores <- max(1, min(8, detectCores() - 1))   # VLMs run in parallel (on Windows, set n_cores <- 1)
include_ablation <- FALSE       # TRUE: also intervals for XGBoost and ridge (slower)

pdf <- readRDS(paste0("pdf_", dataset, ".Rds"))

# AUC via ranks (identical to pROC's AUC)
fast_auc <- function(y, s) {
  n1 <- sum(y == 1); n0 <- length(y) - n1
  if (n1 == 0 || n0 == 0) return(NA_real_)
  r <- rank(s)
  (sum(r[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}
brier <- function(y, p) mean((y - p)^2)

# disease probability: pred for positive predictions, 1 - pred for negative ones
prep <- pdf %>% mutate(pred_prob_ill = ifelse(pred_ill == 1, pred, 1 - pred))

# One VLM: point estimates and B replicates of the mean over findings for all methods,
# computed on the same resampled studies.
boot_vlm <- function(d, mods, y_col, s_col, fun, B, seed) {
  set.seed(seed)
  wide <- d %>%
    filter(mod %in% mods) %>%
    transmute(disease, index, y = as.integer(.data[[y_col]]), mod = as.character(mod), s = .data[[s_col]]) %>%
    pivot_wider(names_from = mod, values_from = s) %>%
    drop_na(all_of(mods))
  by_dis <- split(wide, wide$disease)
  per_finding <- function(idx_fun) colMeans(t(sapply(by_dis, function(x) {
    i <- idx_fun(nrow(x)); y <- x$y[i]
    sapply(mods, function(m) fun(y, x[[m]][i]))
  })), na.rm = TRUE)
  est   <- per_finding(seq_len)
  boots <- t(replicate(B, per_finding(function(n) sample.int(n, replace = TRUE))))
  colnames(boots) <- mods
  list(est = est, boots = boots)
}

# All VLMs for one metric: CIs per method and paired tests for the given pairs
run <- function(data, mods, y_col, s_col, fun, label, pairs) {
  vlms <- sort(unique(as.character(data$vlm)))
  out <- mclapply(seq_along(vlms), function(k) {
    v <- vlms[k]
    r <- boot_vlm(data %>% filter(as.character(vlm) == v), mods, y_col, s_col, fun, B, seed = k)
    message(label, " | ", v, " done")
    ci <- tibble(vlm = v, mod = mods, metric = label, est = unname(r$est[mods]),
                 lo = apply(r$boots, 2, quantile, 0.025, na.rm = TRUE),
                 hi = apply(r$boots, 2, quantile, 0.975, na.rm = TRUE))
    tests <- bind_rows(lapply(pairs, function(pr) {
      dd <- r$boots[, pr[1]] - r$boots[, pr[2]]
      p <- min(1, 2 * min(mean(dd <= 0), mean(dd >= 0)))
      tibble(vlm = v, metric = label, mod = pr[1], ref = pr[2],
             delta = unname(r$est[pr[1]] - r$est[pr[2]]),
             lo = unname(quantile(dd, 0.025, na.rm = TRUE)), hi = unname(quantile(dd, 0.975, na.rm = TRUE)),
             pval = max(p, 1 / B))
    }))
    list(ci = ci, tests = tests)
  }, mc.cores = n_cores)
  list(ci = bind_rows(lapply(out, `[[`, "ci")), tests = bind_rows(lapply(out, `[[`, "tests")))
}

meta   <- if (include_ablation) c("grf", "xgboost", "logit_ridge") else "grf"
calibs <- intersect(c("ip_temperature", "ip_platt", "ip_isotonic"), unique(as.character(prep$mod)))

r_dis <- run(prep, c("vlm_prob", meta), "true_ill", "pred_prob_ill", fast_auc, "disease_auc",
             pairs = list(c("grf", "vlm_prob")))
r_bri <- run(prep %>% filter(is_test), c(calibs, meta), "true_ill", "pred_prob_ill", brier, "brier",
             pairs = lapply(calibs, function(cm) c("grf", cm)))
r_cor <- run(prep, c("vlm_prob", "fa_platt", meta), "correct", "pred", fast_auc, "correctness_auc",
             pairs = list(c("grf", "fa_platt")))

# ---- confidence intervals (same format as before) ----
res <- bind_rows(r_dis$ci, r_bri$ci, r_cor$ci) %>%
  mutate(dataset = dataset, B = B,
         digits = ifelse(metric == "brier", 4, 3),
         cell = sprintf(paste0("%.", digits, "f (%.", digits, "f--%.", digits, "f)"), est, lo, hi))

res %>% select(metric, vlm, mod, cell) %>%
  pivot_wider(names_from = c(metric, mod), values_from = cell) %>%
  print(width = Inf)
write.csv(res, paste0("ci_results_", dataset, ".csv"), row.names = FALSE)

# ---- paired tests of the differences (Delta rows) ----
best <- r_bri$ci %>% filter(mod %in% calibs) %>% group_by(vlm) %>%
  slice_min(est, n = 1, with_ties = FALSE) %>% ungroup() %>% select(vlm, best_calib = mod)

tests <- bind_rows(r_dis$tests, r_bri$tests, r_cor$tests) %>%
  group_by(metric, mod, ref) %>%
  mutate(p_holm = p.adjust(pval, method = "holm")) %>%           # across the VLMs of this dataset
  ungroup() %>%
  left_join(best, by = "vlm") %>%
  mutate(is_best_calib = metric == "brier" & ref == best_calib,
         better = ifelse(metric == "brier", delta < 0, delta > 0),
         stars = case_when(p_holm < 0.001 ~ "***", p_holm < 0.01 ~ "**", p_holm < 0.05 ~ "*", TRUE ~ ""),
         stars = ifelse(better | stars == "", stars, paste0(stars, " (worse)")),
         dataset = dataset, B = B)

print(tests %>% filter(metric != "brier" | is_best_calib) %>%
        select(metric, vlm, ref, delta, p_holm, stars), n = Inf)
write.csv(tests, paste0("ci_tests_", dataset, ".csv"), row.names = FALSE)
