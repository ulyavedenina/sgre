# =====================================================================
# Figure: gain in disease AUC of the refined disease probability (RF) over the
# confidence score (CS), against the disease AUC of the CS, for each of the 88
# model-finding pairs, one panel per dataset; least-squares lines and Spearman's rho.
# Panels: a) MIMIC-CXR, b) CheXpert. Symbols (explained in the caption): circles, medical VLMs; triangles, general-purpose VLMs.
# Usage: Rscript fig1_disease_auc.R   (in the folder with pdf_mimic.Rds and pdf_chexpert.Rds)
# Output: fig2_disease_auc.pdf
# =====================================================================
library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)

fast_auc <- function(y, s) {
  n1 <- sum(y == 1); n0 <- length(y) - n1
  if (n1 == 0 || n0 == 0) return(NA_real_)
  r <- rank(s)
  (sum(r[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

auc_df <- bind_rows(
  readRDS("pdf_mimic.Rds")    %>% mutate(dataset = "MIMIC-CXR"),
  readRDS("pdf_chexpert.Rds") %>% mutate(dataset = "CheXpert")
) %>%
  filter(mod %in% c("vlm_prob", "grf")) %>%
  mutate(pred_prob_ill = ifelse(pred_ill == 1, pred, 1 - pred)) %>%
  group_by(dataset, vlm, disease, mod) %>%
  summarize(auc = fast_auc(true_ill, pred_prob_ill), .groups = "drop") %>%
  pivot_wider(names_from = mod, values_from = auc) %>%
  rename(cs = vlm_prob, rf = grf) %>%
  mutate(gain    = rf - cs,
         group   = factor(ifelse(vlm %in% c("mg27_aligned", "mg4_aligned", "mg15_aligned"),
                                 "Medical VLMs", "General-purpose VLMs"),
                          levels = c("Medical VLMs", "General-purpose VLMs")),
         dataset = factor(dataset, levels = c("MIMIC-CXR", "CheXpert")))

# Spearman's rho per dataset
rho_df <- auc_df %>% group_by(dataset) %>%
  summarize(r = cor.test(cs, gain, method = "spearman", exact = FALSE)$estimate,
            p = cor.test(cs, gain, method = "spearman", exact = FALSE)$p.value,
            .groups = "drop") %>%
  mutate(lab = sprintf("italic(rho) == %.2f*','~~italic(P) %s", r, ifelse(p < 0.001, "< 0.001", sprintf("== %.2f", p))))
print(rho_df)

cols   <- c("Medical VLMs" = "#0072B2", "General-purpose VLMs" = "#E69F00")
shapes <- c("Medical VLMs" = 16, "General-purpose VLMs" = 17)   # circles and triangles, also for b/w print

# same axis ranges in both panels, so that they can be compared directly
x_lim <- range(auc_df$cs)
y_lim <- range(c(0, auc_df$gain))

panel <- function(ds, y_title = TRUE) {
  d <- filter(auc_df, dataset == ds)
  ggplot(d, aes(cs, gain)) +
    geom_hline(yintercept = 0, linewidth = 0.3, colour = "grey40") +
    geom_point(aes(colour = group, shape = group), size = 1.8, alpha = 0.85) +
    geom_smooth(method = "lm", formula = y ~ x, se = FALSE, colour = "grey20", linewidth = 0.5) +
    geom_text(data = filter(rho_df, dataset == ds), aes(x = Inf, y = Inf, label = lab),
              parse = TRUE, hjust = 1.05, vjust = 1.5, size = 2.6, inherit.aes = FALSE) +
    scale_colour_manual(values = cols) +
    scale_shape_manual(values = shapes) +
    coord_cartesian(xlim = x_lim, ylim = y_lim) +
    labs(x = "Diagnostic AUC of the CS", y = if (y_title) expression("Gain in diagnostic AUC (SGRE" - "CS)") else NULL) +
    theme_bw(base_size = 8) +
    theme(panel.grid.minor = element_blank(), legend.position = "none")
}

fig <- (panel("MIMIC-CXR") | panel("CheXpert", y_title = FALSE)) +
  plot_annotation(tag_levels = "a", tag_suffix = ")") &
  theme(plot.tag = element_text(size = 9, face = "bold"), plot.tag.position = "bottom")

ggsave("fig2_disease_auc.pdf", fig, width = 183, height = 85, units = "mm")
cat("Written: fig1_disease_auc.pdf\n")
