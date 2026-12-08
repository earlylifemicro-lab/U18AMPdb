# ============================================================
#ROC curves for Fig.7A-B；Fig.S15A-D
# ============================================================

library(tidyverse)
library(pROC)
pred_files <- tibble(
  Dataset = c(
    "pre-NEC-Species",
    "pre-NEC-AMPs"
  ),
  Best_topn = c(
    "all",
    "4096"
  ),
  File = c(
    "C:/Users/taoch/Desktop/632751_clusters/Fig_7/new_figure_for_NEC/taxa/Pre-NEC/taxa_RF_predictions_gut.csv",
    "C:/Users/taoch/Desktop/632751_clusters/Fig_7/new_figure_for_NEC/amp/pre-NEC/amp_RF_predictions_gut_simple.csv"
  )
)

out_dir <- "C:/Users/taoch/Desktop/632751_clusters/Fig_7/new_figure_for_NEC/pre-NEC_taxa_and_amp"
dataset_cols <- c(
  "pre-NEC-Species"  = "#5F5A8E",
  "pre-NEC-AMPs" = "#CB9927"
)

  pred_raw <- read_csv(
    pred_raw_file,
    show_col_types = FALSE
  )
  
  if (!"Repeat_ID" %in% colnames(pred_raw) && "repeat" %in% colnames(pred_raw)) {
    pred_raw <- pred_raw %>%
      rename(Repeat_ID = `repeat`)
  }
  
  required_cols <- c("Repeat_ID", "top_n", "Run", "y_true", "y_pred")
  missing_cols <- setdiff(required_cols, colnames(pred_raw))
  
  if (length(missing_cols) > 0) {
    stop(
      dataset_name,
      " prediction 文件缺少以下列: ",
      paste(missing_cols, collapse = ", ")
    )
  }
  
  pred_raw <- pred_raw %>%
    mutate(
      Dataset = dataset_name,
      Repeat_ID = as.integer(Repeat_ID),
      top_n = as.character(top_n),
      y_true = as.character(y_true),
      y_pred = as.numeric(y_pred)
    )
  
  repeat_ids <- sort(unique(pred_raw$Repeat_ID))
  n_repeats <- length(repeat_ids)

  best_pred <- pred_raw %>%
    filter(top_n == best_topn)
  
  if (nrow(best_pred) == 0) {
    stop(dataset_name, ": best_topn = ", best_topn, " pred_raw not exist")
  }
  
  fpr_grid <- seq(0, 1, length.out = 101)
  
  roc_grid_list <- list()
  roc_auc_list <- list()
  
  for (r in repeat_ids) {
    
    df_r <- best_pred %>%
      filter(Repeat_ID == r)
    
    if (nrow(df_r) == 0) {
      warning(dataset_name, ": Repeat_ID = ", r, " jump")
      next
    }
    
    if (length(unique(df_r$y_true)) < 2) {
      warning(dataset_name, ": Repeat_ID = ", r, " jump")
      next
    }
    
    y_r <- factor(
      df_r$y_true,
      levels = c("Health", "Disease")
    )
    
    pred_r <- df_r$y_pred
    
    roc_r <- roc(
      response = y_r,
      predictor = pred_r,
      levels = c("Health", "Disease"),
      direction = "<",
      quiet = TRUE
    )
    
    auc_r <- as.numeric(auc(roc_r))
    
    roc_auc_list[[as.character(r)]] <- tibble(
      Dataset = dataset_name,
      Repeat_ID = r,
      top_n = best_topn,
      AUC = auc_r
    )
    
    tpr_r <- coords(
      roc_r,
      x = 1 - fpr_grid,
      input = "specificity",
      ret = "sensitivity",
      transpose = FALSE
    )
    
    if (is.data.frame(tpr_r)) {
      tpr_r <- tpr_r$sensitivity
    } else {
      tpr_r <- as.numeric(tpr_r)
    }
    
    roc_grid_list[[as.character(r)]] <- tibble(
      Dataset = dataset_name,
      Repeat_ID = r,
      top_n = best_topn,
      FPR = fpr_grid,
      TPR = tpr_r
    )
  }
  
  roc_grid_raw <- bind_rows(roc_grid_list)
  roc_auc_raw <- bind_rows(roc_auc_list)
  
  if (nrow(roc_grid_raw) == 0) {
    stop(dataset_name, "no ROC result")
  }
  
  roc_grid_summary <- roc_grid_raw %>%
    group_by(Dataset, top_n, FPR) %>%
    summarise(
      mean_TPR = mean(TPR, na.rm = TRUE),
      sd_TPR = sd(TPR, na.rm = TRUE),
      lower_TPR = pmax(mean_TPR - sd_TPR, 0),
      upper_TPR = pmin(mean_TPR + sd_TPR, 1),
      .groups = "drop"
    )
  
  auc_summary <- roc_auc_raw %>%
    summarise(
      Dataset = dataset_name,
      top_n = best_topn,
      n_repeats = n(),
      mean_AUC = mean(AUC, na.rm = TRUE),
      sd_AUC = sd(AUC, na.rm = TRUE),
      .groups = "drop"
    )
  
  cat("Mean AUROC =", round(auc_summary$mean_AUC, 4), "\n")
  cat("SD AUROC   =", round(auc_summary$sd_AUC, 4), "\n")
  
  return(
    list(
      roc_grid_raw = roc_grid_raw,
      roc_grid_summary = roc_grid_summary,
      roc_auc_raw = roc_auc_raw,
      auc_summary = auc_summary
    )
  )
}

all_results <- pmap(
  list(
    pred_raw_file = pred_files$File,
    dataset_name = pred_files$Dataset,
    best_topn = pred_files$Best_topn
  ),
  calculate_mean_roc
)

roc_grid_raw_all <- map_dfr(all_results, "roc_grid_raw")
roc_grid_summary_all <- map_dfr(all_results, "roc_grid_summary")
roc_auc_raw_all <- map_dfr(all_results, "roc_auc_raw")
auc_summary_all <- map_dfr(all_results, "auc_summary")

auc_label_df <- auc_summary_all %>%
  mutate(
    Dataset_label = paste0(
      Dataset,
      "; AUROC = ",
      sprintf("%.3f", mean_AUC),
      " ± ",
      sprintf("%.3f", sd_AUC)
    )
  ) %>%
  select(Dataset, top_n, Dataset_label)

roc_grid_summary_all <- roc_grid_summary_all %>%
  left_join(auc_label_df, by = c("Dataset", "top_n"))

roc_grid_raw_all <- roc_grid_raw_all %>%
  left_join(auc_label_df, by = c("Dataset", "top_n"))

plot_cols <- dataset_cols[auc_label_df$Dataset]
names(plot_cols) <- auc_label_df$Dataset_label

plot_cols <- plot_cols[!is.na(plot_cols)]

auc_compare_df <- roc_auc_raw_all %>%
  filter(
    Dataset %in% c(
      "pre-NEC-Species",
      "pre-NEC-AMPs"
    )
  ) %>%
  select(
    Dataset,
    Repeat_ID,
    AUC
  ) %>%
  distinct(
    Dataset,
    Repeat_ID,
    .keep_all = TRUE
  ) %>%
  pivot_wider(
    names_from = Dataset,
    values_from = AUC
  ) %>%
  filter(
    !is.na(`pre-NEC-Species`),
    !is.na(`pre-NEC-AMPs`)
  ) %>%
  arrange(Repeat_ID)


auc_compare_summary <- tibble(
  Dataset = c(
    "pre-NEC-Species",
    "pre-NEC-AMPs"
  ),
  n = c(
    sum(!is.na(auc_compare_df$`pre-NEC-Species`)),
    sum(!is.na(auc_compare_df$`pre-NEC-AMPs`))
  ),
  mean_AUC = c(
    mean(auc_compare_df$`pre-NEC-Species`, na.rm = TRUE),
    mean(auc_compare_df$`pre-NEC-AMPs`, na.rm = TRUE)
  ),
  sd_AUC = c(
    sd(auc_compare_df$`pre-NEC-Species`, na.rm = TRUE),
    sd(auc_compare_df$`pre-NEC-AMPs`, na.rm = TRUE)
  ),
  median_AUC = c(
    median(auc_compare_df$`pre-NEC-Species`, na.rm = TRUE),
    median(auc_compare_df$`pre-NEC-AMPs`, na.rm = TRUE)
  ),
  IQR_AUC = c(
    IQR(auc_compare_df$`pre-NEC-Species`, na.rm = TRUE),
    IQR(auc_compare_df$`pre-NEC-AMPs`, na.rm = TRUE)
  )
)

print(auc_compare_summary)

auc_wilcox_result <- wilcox.test(
  x = auc_compare_df$`pre-NEC-Species`,
  y = auc_compare_df$`pre-NEC-AMPs`,
  paired = TRUE,
  exact = FALSE,
  alternative = "two.sided",
  conf.int = TRUE
)

auc_p_value <- auc_wilcox_result$p.value

auc_p_adjusted <- p.adjust(
  auc_p_value,
  method = "BH"
)

auc_compare_df <- auc_compare_df %>%
  mutate(
    AUC_difference =
      `pre-NEC-Species` - `pre-NEC-AMPs`
  )

mean_auc_difference <- mean(
  auc_compare_df$AUC_difference,
  na.rm = TRUE
)

median_auc_difference <- median(
  auc_compare_df$AUC_difference,
  na.rm = TRUE
)

auc_significance_result <- tibble(
  Comparison = "pre-NEC-Species vs pre-NEC-AMPs",
  Test = "Paired Wilcoxon signed-rank test",
  n_pairs = nrow(auc_compare_df),
  Species_mean_AUC = mean(
    auc_compare_df$`pre-NEC-Species`,
    na.rm = TRUE
  ),
  Species_sd_AUC = sd(
    auc_compare_df$`pre-NEC-Species`,
    na.rm = TRUE
  ),
  AMPs_mean_AUC = mean(
    auc_compare_df$`pre-NEC-AMPs`,
    na.rm = TRUE
  ),
  AMPs_sd_AUC = sd(
    auc_compare_df$`pre-NEC-AMPs`,
    na.rm = TRUE
  ),
  Mean_AUC_difference = mean_auc_difference,
  Median_AUC_difference = median_auc_difference,
  Wilcoxon_statistic = unname(auc_wilcox_result$statistic),
  P_value = auc_p_value,
  P_adjusted_BH = auc_p_adjusted,
  Significance = case_when(
    auc_p_adjusted < 0.0001 ~ "****",
    auc_p_adjusted < 0.001  ~ "***",
    auc_p_adjusted < 0.01   ~ "**",
    auc_p_adjusted < 0.05   ~ "*",
    TRUE                    ~ "ns"
  )
)

auc_p_label <- case_when(
  auc_p_adjusted < 0.0001 ~ "P < 0.0001",
  TRUE ~ paste0(
    "P = ",
    format.pval(
      auc_p_adjusted,
      digits = 3,
      eps = 1e-4
    )
  )
)

auc_test_label <- paste0(
  "Paired Wilcoxon test, ",
  auc_p_label
)

write_csv(
  auc_significance_result,
  file.path(
    out_dir,
    "pre_NEC_Species_vs_AMPs_AUC_significance.csv"
  )
)

p_roc_all <- ggplot(
  roc_grid_summary_all,
  aes(
    x = FPR,
    y = mean_TPR,
    color = Dataset_label,
    fill = Dataset_label,
    group = Dataset_label
  )
) +
  geom_ribbon(
    aes(
      ymin = lower_TPR,
      ymax = upper_TPR
    ),
    alpha = 0.12,
    color = NA
  ) +
  geom_line(
    linewidth = 1.5
  ) +
  geom_abline(
    intercept = 0,
    slope = 1,
    linetype = "dashed",
    color = "grey70",
    linewidth = 0.8
  ) +
  annotate(
    "text",
    x = 0.97,
    y = 0.05,
    label = auc_test_label,
    hjust = 1,
    vjust = 0,
    size = 3.8,
    color = "black"
  ) +
  scale_color_manual(values = plot_cols) +
  scale_fill_manual(values = plot_cols) +
  coord_equal(
    xlim = c(0, 1),
    ylim = c(0, 1),
    expand = FALSE
  ) +
  labs(
    x = "1 - Specificity",
    y = "Sensitivity",
    title = "pre-NEC",
    color = NULL,
    fill = NULL
  ) +
  theme_classic(base_size = 14) +
  theme(
    plot.title = element_text(
      face = "bold",
      hjust = 0.5
    ),
    plot.subtitle = element_text(
      hjust = 0.5
    ),
    axis.line = element_line(
      linewidth = 0.7
    ),
    axis.ticks = element_line(
      linewidth = 0.7
    ),
    legend.position = c(0.62, 0.20),
    legend.background = element_rect(
      fill = "white",
      color = "grey80",
      linewidth = 0.4
    ),
    legend.key = element_blank(),
    legend.text = element_text(size = 9.5)
  )





# ============================================================
#Top 20 AMP clustersfor and species Gini for Fig.7C-D
# ============================================================
library(tidyverse)

amp_file <-read_csv(
  "C:/Users/taoch/Desktop/632751_clusters/Fig_7/new_figure_for_NEC/preNEC-GINI/AMP_RF_best_topn_4096_feature_importance_Gini_top30.csv",
  show_col_types = FALSE
)

U18AMPdb_name <-read_csv(
  "C:/Users/taoch/Desktop/632751_clusters/Supplementary_data/Supplementary Data 6_632751_cluster_summary_revise.csv",
  show_col_types = FALSE
)
U18AMPdb_name <-U18AMPdb_name%>%select(Cluster_name,U18AMPdb_name)

amp_file_U18AMPdb <-amp_file %>%inner_join(U18AMPdb_name,by=c("amp_id"="Cluster_name"))

amp_file_U18AMPdb <-amp_file_U18AMPdb%>%
arrange(desc(mean_Gini)) %>%
  slice_head(n = 20) %>%
  mutate(
    U18AMPdb_name = factor(
      U18AMPdb_name,
      levels = U18AMPdb_name
    )
  )

amp_file_U18AMPdb <- amp_file_U18AMPdb %>%
  arrange(desc(mean_Gini)) %>%
  mutate(
    U18AMPdb_name = factor(
      U18AMPdb_name,
      levels = rev(U18AMPdb_name)
    )
  )

p_gini <- ggplot(
  amp_file_U18AMPdb,
  aes(
    x = U18AMPdb_name,
    y = mean_Gini
  )
) +
  geom_col(
    width = 0.72,
    fill = "#C5952B"
  ) +
  coord_flip() +
  labs(
    x = NULL,
    y = "MeanDecreaseGini"
  ) +
  
  scale_y_continuous(
    limits = c(0, 2),
    breaks = seq(0, 2, by = 0.5),
    expand = expansion(mult = c(0, 0.02))
  ) +
  
  theme_classic(base_size = 12) +
  theme
    axis.text.x = element_text(
      size = 10,
      color = "black"
    ),
    
    axis.text.y = element_text(
      size = 9,
      color = "black"
    ),
    
    axis.title.x = element_text(
      size = 12,
      face = "bold"
    ),
    
    axis.title.y = element_blank(),
    
    axis.line = element_line(
      linewidth = 0.6,
      color = "black"
    ),
    
    axis.ticks = element_line(
      linewidth = 0.5,
      color = "black"
    ),
    
    plot.margin = margin(
      t = 10,
      r = 15,
      b = 10,
      l = 10
    )
  )





# ============================================================
#Precision–recall performance for Fig.S15E-F
# ============================================================

library(readxl)
library(dplyr)
library(pROC)
library(PRROC)
library(ggplot2)

input_file <- "C:/Users/taoch/Desktop/postNEC-765-Reapeat5.xlsx"

out_dir <- file.path(
  dirname(input_file),
  "postNEC_5repeats_comparison"
)

amp <- read_excel(
  input_file,
  sheet = "postNEC-AMP"
) %>%
  filter(as.character(top_n) == "4096") %>%
  transmute(
    Repeat_ID,
    Run = as.character(Run),
    True_Label = as.character(y_true),
    Pred_Prob_Disease = y_pred
  ) %>%
  as.data.frame()

species <- read_excel(
  input_file,
  sheet = "postNEC-Taxa"
) %>%
  filter(as.character(top_n) == "all") %>%
  transmute(
    Repeat_ID,
    Run = as.character(Run),
    True_Label = as.character(y_true),
    Pred_Prob_Disease = y_pred
  ) %>%
  as.data.frame()

key_amp <- paste(amp$Repeat_ID, amp$Run, sep = "::")
key_species <- paste(species$Repeat_ID, species$Run, sep = "::")

species <- species[
  match(key_amp, key_species),
  ,
  drop = FALSE
]

paired <- data.frame(
  Repeat_ID = amp$Repeat_ID,
  Run = amp$Run,
  True_Label = amp$True_Label,
  Pred_Prob_AMP = amp$Pred_Prob_Disease,
  Pred_Prob_Species = species$Pred_Prob_Disease
)

metrics_list <- list()
pr_list <- list()

for (r in 1:5) {
  
  dat <- paired[
    paired$Repeat_ID == r,
    ,
    drop = FALSE
  ]
  
  positive <- dat$True_Label == "Disease"

  for (model in c("AMP", "Species")) {
    
    prob <- dat[[paste0("Pred_Prob_", model)]]
    
    roc_obj <- pROC::roc(
      response = dat$True_Label,
      predictor = prob,
      levels = c("Health", "Disease"),
      direction = "<",
      quiet = TRUE
    )
    
    pr_obj <- PRROC::pr.curve(
      scores.class0 = prob[positive],
      scores.class1 = prob[!positive],
      curve = TRUE
    )
    
    id <- paste(r, model, sep = "_")
    
    metrics_list[[id]] <- data.frame(
      Repeat_ID = r,
      Model = model,
      N = nrow(dat),
      Disease = sum(positive),
      Health = sum(!positive),
      PR_Baseline = mean(positive),
      AUROC = as.numeric(pROC::auc(roc_obj)),
      AUPRC = pr_obj$auc.integral
    )
    
    pr_list[[id]] <- data.frame(
      Repeat_ID = r,
      Model = model,
      Recall = pr_obj$curve[, 1],
      Precision = pr_obj$curve[, 2]
    )
  }
}

metrics <- bind_rows(metrics_list)
pr_points <- bind_rows(pr_list)

baseline_df <- metrics %>%
  distinct(
    Repeat_ID,
    N,
    Disease,
    Health,
    PR_Baseline
  )


summary_metrics <- metrics %>%
  group_by(Model) %>%
  summarise(
    N_Repeats = n(),
    
    Mean_AUROC = mean(AUROC),
    SD_AUROC = sd(AUROC),
    
    Mean_AUPRC = mean(AUPRC),
    SD_AUPRC = sd(AUPRC),
    
    .groups = "drop"
  )

differences <- metrics %>%
  group_by(Repeat_ID) %>%
  summarise(
    Delta_AUROC =
      AUROC[Model == "AMP"] - AUROC[Model == "Species"],
    
    Delta_AUPRC =
      AUPRC[Model == "AMP"] - AUPRC[Model == "Species"],
    
    .groups = "drop"
  )

model_colors <- c(AMP = "#D9A620", Species = "#7A5195")
ci_level <- 0.90
ci_tag <- sprintf("%dCI", round(100 * ci_level))
recall_grid <- seq(0, 1, by = 0.005)

pr_grid <- pr_points %>%
  group_by(Model, Repeat_ID) %>%
  group_modify(function(dat, key) {
    points <- dat %>%
      filter(is.finite(Recall), is.finite(Precision)) %>%
      group_by(Recall) %>%
      summarise(Precision = max(Precision), .groups = "drop")
    
    data.frame(
      Recall = recall_grid,
      Precision = approx(
        points$Recall, points$Precision,
        xout = recall_grid, rule = 1
      )$y
    )
  }) %>%
  ungroup()

pr_summary <- pr_grid %>%
  filter(is.finite(Precision)) %>%
  group_by(Model, Recall) %>%
  summarise(
    N_Repeats = n(),
    Mean_Precision = mean(Precision),
    SD_Precision = sd(Precision),
    .groups = "drop"
  ) %>%
  filter(N_Repeats == 5L) %>%
  mutate(
    Half_Width = qt((1 + ci_level) / 2, df = N_Repeats - 1L) *
      SD_Precision / sqrt(N_Repeats),
    CI_Lower = pmax(0, Mean_Precision - Half_Width),
    CI_Upper = pmin(1, Mean_Precision + Half_Width)
  )

p_pr <- ggplot(
  pr_summary,
  aes(x = Recall, y = Mean_Precision, colour = Model)
) +
  geom_ribbon(
    aes(ymin = CI_Lower, ymax = CI_Upper, fill = Model),
    alpha = 0.10, colour = NA
  ) +
  geom_hline(
    yintercept = mean(baseline_df$PR_Baseline),
    colour = "grey65", linetype = 2, linewidth = 0.4
  ) +
  geom_line(linewidth = 0.95) +
  scale_colour_manual(values = model_colors, breaks = names(model_colors)) +
  scale_fill_manual(values = model_colors, guide = "none") +
  scale_x_continuous(breaks = seq(0, 1, by = 0.25)) +
  scale_y_continuous(breaks = seq(0, 1, by = 0.25)) +
  coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE) +
  ) +
  theme_classic(base_size = 11) +
  theme(
    legend.position = "bottom",
    panel.grid.major.y = element_line(colour = "grey92", linewidth = 0.35),
    plot.title = element_text(face = "bold", size = 13),
    plot.subtitle = element_text(colour = "grey30", size = 10),
    plot.caption = element_text(hjust = 0, colour = "grey35", size = 8),
    plot.margin = margin(10, 14, 8, 10)
  )





# ============================================================
#AMP clusters–bacteria association network for Fig.7E-F
# ============================================================
meta <- read.csv("C:/Users/taoch/Desktop/632751_clusters/Fig_7/gut_amp_with_taxa/postNEC-765/new-postNEC-765-metadata.csv", stringsAsFactors = FALSE)
amp_data <- read.csv("C:/Users/taoch/Desktop/632751_clusters/Fig_7/gut_amp_with_taxa/postNEC-765/postNEC_amp_filt_gut.csv", row.names = 1, check.names = FALSE)
bac_data <- read.csv("C:/Users/taoch/Desktop/632751_clusters/Fig_7/gut_amp_with_taxa/postNEC-765/postNEC_bac_species_filt_gut.csv", row.names = 1, check.names = FALSE)

library(WGCNA)
library(multtest)
library(dplyr)
library(igraph) 

colnames(meta) <- trimws(colnames(meta))
common_samples <- Reduce(intersect, list(colnames(amp_data), colnames(bac_data), meta$Run))

amp_mat_full <- as.matrix(amp_data[, common_samples, drop = FALSE])
bac_mat_full <- as.matrix(bac_data[, common_samples, drop = FALSE])
meta_full <- meta[match(common_samples, meta$Run), ]

cat(sprintf("Original Dimensions - AMP: %d, Bacteria: %d, Samples: %d/n", 
            nrow(amp_mat_full), nrow(bac_mat_full), ncol(amp_mat_full)))

keep_amp_base <- rowSums(amp_mat_full > 0) > (0.05 * ncol(amp_mat_full))
keep_bac_base <- rowSums(bac_mat_full > 0) > (0.05 * ncol(bac_mat_full))

amp_mat_filtered <- amp_mat_full[keep_amp_base, , drop = FALSE]
bac_mat_filtered <- bac_mat_full[keep_bac_base, , drop = FALSE]

cat(sprintf("After 5%% Prevalence Filter - AMP: %d, Bacteria: %d/n", 
            nrow(amp_mat_filtered), nrow(bac_mat_filtered)))

analyze_single_cohort <- function(cohort_name, meta_df, amp_mat, bac_mat) {
  
  samples_in_cohort <- meta_df %>% filter(Study == cohort_name) %>% pull(Run)
  samples_in_cohort <- intersect(samples_in_cohort, colnames(amp_mat))
  
  if (length(samples_in_cohort) < 10) {
    cat(sprintf(" Skip (%d)/n", cohort_name, length(samples_in_cohort)))
    return(NULL)
  }
  
  amp_sub <- amp_mat[, samples_in_cohort, drop = FALSE]
  bac_sub <- bac_mat[, samples_in_cohort, drop = FALSE]
  
  cor_res <- corAndPvalue(t(amp_sub), t(bac_sub), method = "spearman")
  cor_mat <- cor_res$cor
  p_mat <- cor_res$p
  
  df_flat <- data.frame(
    AMP = rep(rownames(cor_mat), times = ncol(cor_mat)),
    Bacteria = rep(colnames(cor_mat), each = nrow(cor_mat)),
    Correlation = as.vector(cor_mat),
    P.value = as.vector(p_mat)
  )
  
  df_flat <- na.omit(df_flat)
  if (nrow(df_flat) == 0) return(NULL)
  
  fdr_res <- mt.rawp2adjp(df_flat$P.value, proc = "BH")
  adj_p_sorted <- fdr_res$adjp[order(fdr_res$index), 2]
  df_flat$FDR <- adj_p_sorted
  
  sig_edges <- df_flat %>%
    filter(FDR < 0.05 & Correlation < -0.4) %>%
    mutate(Cohort = cohort_name) 
  
  cat(sprintf("  %s:%d significant/n", cohort_name, nrow(sig_edges)))
  
  return(sig_edges)
}

cohorts <- unique(meta_full$Study)
all_results_list <- list()

cat(sprintf("/n===Queue ===/n", length(cohorts)))

for (cq in cohorts) {
  res <- analyze_single_cohort(cq, meta_full, amp_mat_filtered, bac_mat_filtered)
  if (!is.null(res)) {
    all_results_list[[cq]] <- res
  }
}


if (length(all_results_list) == 0) {
  cat("no /n")
} else {
  all_edges <- bind_rows(all_results_list)

  min_cohorts_threshold <- 2
  
  final_edges <- all_edges %>%
    group_by(AMP, Bacteria) %>%
    summarise(
      Num_Cohorts = n(), # 
      Mean_Correlation = mean(Correlation),
      Min_FDR = min(FDR)
    ) %>%
    filter(Num_Cohorts >= min_cohorts_threshold) %>%
    arrange(desc(Num_Cohorts), desc(abs(Mean_Correlation)))
  


U18AMPdb <- read.csv("C:/Users/taoch/Desktop/632751_clusters/Supplementary_data/Supplementary Data 4_632751_cluster_summary.csv")
U18AMPdb <-U18AMPdb %>%select(Cluster_name,U18AMPdb_name)

final_edges <-final_edges %>%
  left_join(U18AMPdb,by=c("AMP"="Cluster_name"))

write.csv(final_edges,"C:/Users/taoch/Desktop/632751_clusters/Fig_7/gut_amp_with_taxa/postNEC-765/Consensus_Network_Edges_gut_postNEC_study_with_2_new.csv",row.names = FALSE) 

final_edges <-read.csv("C:/Users/taoch/Desktop/632751_clusters/Fig_7/gut_amp_with_taxa/postNEC-765/Consensus_Network_Edges_gut_postNEC_study_with_2_new.csv")

if (nrow(final_edges) > 0) {
  g <- graph_from_data_frame(final_edges %>% select(AMP, Bacteria), directed = FALSE)
  
  E(g)$weight <- abs(final_edges$Mean_Correlation)
  
  V(g)$color <- ifelse(V(g)$name %in% final_edges$AMP,"#D29D21","#625C93")
  V(g)$size <- ifelse(V(g)$name %in% final_edges$AMP, 6, 10) 
  
  # 绘图
  pdf("C:/Users/taoch/Desktop/632751_clusters/Fig_7/gut_amp_with_taxa/postNEC-765/postNEC-765—Consensus_Network_study_with_2.pdf", 
      width = 12, height = 8)
  
  plot(g, 
       main = paste("Consensus AMP-Bacteria Network/n(Reproducible in >=", min_cohorts_threshold, "Cohorts)"),
       vertex.label = V(g)$name,        
       vertex.label.cex = 0.3,        
       vertex.label.color = "black",  
       vertex.label.font = 2,           
       
       vertex.color = V(g)$color,      
       vertex.size = V(g)$size,        
       edge.color = "grey50",
       edge.width = E(g)$weight * 3,
       layout = layout_with_fr)         
  
  dev.off()
}




# ============================================================
#ROC curves for Fig.7H-I；Fig.S15G-H
# ============================================================
library(tidyverse)
library(pROC)

pred_files <- tibble(
  Dataset = c(
    "Nasal S. aureus",
    "Skin AD",
    "Skin RAG"
  ),
  Best_topn = c(
    "2048",
    "2048",
    "2048"
  ),
  File = c(
    "C:/Users/taoch/Desktop/632751_clusters/Fig_7/nasal/new_topn_repeat10_nasal/amp/amp_RF_repeated5fold_5repeats_predictions_nasal.csv",
    "C:/Users/taoch/Desktop/632751_clusters/Fig_7/skin_AD/new_topn_repeat10_skin_AD/amp/amp_RF_repeated5fold_5repeats_predictions_skin_AD.csv",
    "C:/Users/taoch/Desktop/632751_clusters/Fig_7/skin_RAG/new_topn_repeat10_skin_RAG/amp/amp_RF_repeated5fold_5repeats_predictions_skin_RAG.csv"
  )
)

out_dir <- "C:/Users/taoch/Desktop/632751_clusters/Fig_7/amp_cluster_4datasets_mean_ROC"

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)


dataset_cols <- c(
  "Nasal S. aureus"      = "#816320",
  "Skin AD"             = "#8B575A",
  "Skin RAG"            = "#4F7F52"
)
  
  pred_raw <- read_csv(
    pred_raw_file,
    show_col_types = FALSE
  )
  if (!"Repeat_ID" %in% colnames(pred_raw) && "repeat" %in% colnames(pred_raw)) {
    pred_raw <- pred_raw %>%
      rename(Repeat_ID = `repeat`)
  }
  
  required_cols <- c("Repeat_ID", "top_n", "Run", "y_true", "y_pred")
  missing_cols <- setdiff(required_cols, colnames(pred_raw))
  
  if (length(missing_cols) > 0) {
    stop(
      dataset_name,
      "colomn not exited: ",
      paste(missing_cols, collapse = ", ")
    )
  }
  
  pred_raw <- pred_raw %>%
    mutate(
      Dataset = dataset_name,
      Repeat_ID = as.integer(Repeat_ID),
      top_n = as.character(top_n),
      y_true = as.character(y_true),
      y_pred = as.numeric(y_pred)
    )
  
  repeat_ids <- sort(unique(pred_raw$Repeat_ID))
  n_repeats <- length(repeat_ids)

  best_pred <- pred_raw %>%
    filter(top_n == best_topn)
  
  if (nrow(best_pred) == 0) {
    stop(dataset_name, ": best_topn = ", best_topn, " no exit")
  }
  
  fpr_grid <- seq(0, 1, length.out = 101)
  
  roc_grid_list <- list()
  roc_auc_list <- list()
  
  for (r in repeat_ids) {
    
    df_r <- best_pred %>%
      filter(Repeat_ID == r)
    
    if (nrow(df_r) == 0) {
      warning(dataset_name, ": Repeat_ID = ", r, " jump")
      next
    }
    
    if (length(unique(df_r$y_true)) < 2) {
      warning(dataset_name, ": Repeat_ID = ", r, "jump")
      next
    }
    
    y_r <- factor(
      df_r$y_true,
      levels = c("Health", "Disease")
    )
    
    pred_r <- df_r$y_pred
    
    roc_r <- roc(
      response = y_r,
      predictor = pred_r,
      levels = c("Health", "Disease"),
      direction = "<",
      quiet = TRUE
    )
    
    auc_r <- as.numeric(auc(roc_r))
    
    roc_auc_list[[as.character(r)]] <- tibble(
      Dataset = dataset_name,
      Repeat_ID = r,
      top_n = best_topn,
      AUC = auc_r
    )
    
    tpr_r <- coords(
      roc_r,
      x = 1 - fpr_grid,
      input = "specificity",
      ret = "sensitivity",
      transpose = FALSE
    )
    
    if (is.data.frame(tpr_r)) {
      tpr_r <- tpr_r$sensitivity
    } else {
      tpr_r <- as.numeric(tpr_r)
    }
    
    roc_grid_list[[as.character(r)]] <- tibble(
      Dataset = dataset_name,
      Repeat_ID = r,
      top_n = best_topn,
      FPR = fpr_grid,
      TPR = tpr_r
    )
  }
  
  roc_grid_raw <- bind_rows(roc_grid_list)
  roc_auc_raw <- bind_rows(roc_auc_list)
  
  if (nrow(roc_grid_raw) == 0) {
    stop(dataset_name, ": no ROC")
  }
  
  
  roc_grid_summary <- roc_grid_raw %>%
    group_by(Dataset, top_n, FPR) %>%
    summarise(
      mean_TPR = mean(TPR, na.rm = TRUE),
      sd_TPR = sd(TPR, na.rm = TRUE),
      lower_TPR = pmax(mean_TPR - sd_TPR, 0),
      upper_TPR = pmin(mean_TPR + sd_TPR, 1),
      .groups = "drop"
    )
  
  auc_summary <- roc_auc_raw %>%
    summarise(
      Dataset = dataset_name,
      top_n = best_topn,
      n_repeats = n(),
      mean_AUC = mean(AUC, na.rm = TRUE),
      sd_AUC = sd(AUC, na.rm = TRUE),
      .groups = "drop"
    )
  
  cat("Mean AUROC =", round(auc_summary$mean_AUC, 4), "\n")
  cat("SD AUROC   =", round(auc_summary$sd_AUC, 4), "\n")
  
  return(
    list(
      roc_grid_raw = roc_grid_raw,
      roc_grid_summary = roc_grid_summary,
      roc_auc_raw = roc_auc_raw,
      auc_summary = auc_summary
    )
  )
}


all_results <- pmap(
  list(
    pred_raw_file = pred_files$File,
    dataset_name = pred_files$Dataset,
    best_topn = pred_files$Best_topn
  ),
  calculate_mean_roc
)

roc_grid_raw_all <- map_dfr(all_results, "roc_grid_raw")
roc_grid_summary_all <- map_dfr(all_results, "roc_grid_summary")
roc_auc_raw_all <- map_dfr(all_results, "roc_auc_raw")
auc_summary_all <- map_dfr(all_results, "auc_summary")


auc_label_df <- auc_summary_all %>%
  mutate(
    Dataset_label = paste0(
      Dataset,
      "; AUROC = ",
      sprintf("%.3f", mean_AUC),
      " ± ",
      sprintf("%.3f", sd_AUC)
    )
  ) %>%
  select(Dataset, top_n, Dataset_label)

roc_grid_summary_all <- roc_grid_summary_all %>%
  left_join(auc_label_df, by = c("Dataset", "top_n"))

roc_grid_raw_all <- roc_grid_raw_all %>%
  left_join(auc_label_df, by = c("Dataset", "top_n"))

plot_cols <- dataset_cols[auc_label_df$Dataset]
names(plot_cols) <- auc_label_df$Dataset_label


repeat_tag <- paste0(
  max(auc_summary_all$n_repeats, na.rm = TRUE),
  "repeats"
)

topn_tag <- "best_topn_2048"

roc_grid_raw_file <- file.path(
  out_dir,
  paste0("amp_cluster_RF_repeated5fold_", repeat_tag, "_", topn_tag, "_ROC_grid_raw_4datasets.csv")
)

roc_grid_summary_file <- file.path(
  out_dir,
  paste0("amp_cluster_RF_repeated5fold_", repeat_tag, "_", topn_tag, "_ROC_grid_summary_4datasets.csv")
)

roc_auc_raw_file <- file.path(
  out_dir,
  paste0("amp_cluster_RF_repeated5fold_", repeat_tag, "_", topn_tag, "_AUC_raw_4datasets.csv")
)

auc_summary_file <- file.path(
  out_dir,
  paste0("amp_cluster_RF_repeated5fold_", repeat_tag, "_", topn_tag, "_AUC_summary_4datasets.csv")
)

write_csv(roc_grid_raw_all, roc_grid_raw_file)
write_csv(roc_grid_summary_all, roc_grid_summary_file)
write_csv(roc_auc_raw_all, roc_auc_raw_file)
write_csv(auc_summary_all, auc_summary_file)


p_roc_all <- ggplot(
  roc_grid_summary_all,
  aes(
    x = FPR,
    y = mean_TPR,
    color = Dataset_label,
    fill = Dataset_label
  )
) +
  geom_ribbon(
    aes(
      ymin = lower_TPR,
      ymax = upper_TPR
    ),
    alpha = 0.12,
    color = NA
  ) +
  geom_line(
    linewidth = 1.5
  ) +
  geom_abline(
    intercept = 0,
    slope = 1,
    linetype = "dashed",
    color = "grey70",
    linewidth = 0.8
  ) +
  scale_color_manual(values = plot_cols) +
  scale_fill_manual(values = plot_cols) +
  coord_equal(
    xlim = c(0, 1),
    ylim = c(0, 1),
    expand = FALSE
  ) +
  labs(
    x = "1 - Specificity",
    y = "Sensitivity",
    title = "Mean ROC curves for AMP cluster-based random forest",
    subtitle = "(top_n = 2048)",
    color = NULL,
    fill = NULL
  ) +
  theme_classic(base_size = 14) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5),
    plot.subtitle = element_text(hjust = 0.5),
    axis.line = element_line(linewidth = 0.7),
    axis.ticks = element_line(linewidth = 0.7),
    legend.position = c(0.62, 0.20),
    legend.background = element_rect(fill = "white", color = "grey80", linewidth = 0.4),
    legend.key = element_blank(),
    legend.text = element_text(size = 9.5)
  )

print(p_roc_all)


roc_pdf <- file.path(
  out_dir,
  paste0("amp_cluster_RF_repeated5fold_", repeat_tag, "_", topn_tag, "_mean_ROC_4datasets.pdf")
)

ggsave(
  filename = roc_pdf,
  plot = p_roc_all,
  width = 8,
  height = 6
)





# ============================================================
#External validation of NEC for Fig.S15I-L
# ============================================================
library(tidyverse)
library(randomForest)
library(pROC)

external_amp_file <- paste0(
  "/mnt/data/project/amp/Revised_article/external_cohort/postNEC_external/",
  "amp_with_rpkm_2405_postNEC_external_cohort_coverm.tsv"
)
external_meta_file <- paste0(
  "/mnt/data/project/amp/Revised_article/external_cohort/postNEC_external/",
  "postNEC_external_cohort_metadata_selected.csv"
)
model_dir <- paste0(
  "/mnt/data/project/amp/R_new_for_632751cluster/Fig_7_disease_sep_random/AMP_disease_random/gut/postNEC-765/",
  "AUC_equal_ratio_5repeats_new_revise_rds"
)
plot_dir <- paste0(
  "/mnt/data/project/amp/Revised_article/external_cohort/postNEC_external/postNEC_AMP_external_ROC_PR_select/",
  "postNEC_AMP_external_ROC_PR_2048_to_all"
)
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

feature_sets <- c("2048", "4096", "8192", "16384", "all")
model_files <- setNames(
  file.path(
    model_dir,
    paste0("postNEC_AMP_RF_5repeats_models_feature_", feature_sets, ".rds")
  ),
  feature_sets
)

required_files <- c(external_amp_file, external_meta_file, model_files)

model_groups <- lapply(model_files, readRDS)

for (set_name in names(model_groups)) {
  models <- model_groups[[set_name]]
  valid <- vapply(models, function(x) {
    is.list(x) && inherits(x$model, "randomForest") &&
      !is.null(x$selected_features) && length(x$selected_features) > 0
  }, logical(1))
}

all_model_features <- unique(unlist(lapply(model_groups, function(models) {
  unlist(lapply(models, function(x) as.character(x$selected_features)),
         use.names = FALSE)
}), use.names = FALSE))


external_amp_df <- read_tsv(
  external_amp_file, show_col_types = FALSE, guess_max = Inf, progress = FALSE
)

colnames(external_amp_df)[1] <- "amp_id"
external_amp_df$amp_id <- trimws(as.character(external_amp_df$amp_id))


external_amp_df[-1] <- lapply(
  external_amp_df[-1], function(x) suppressWarnings(as.numeric(x))
)

X_external <- external_amp_df %>%
  column_to_rownames("amp_id") %>% as.matrix() %>% t()

storage.mode(X_external) <- "double"
X_external[!is.finite(X_external)] <- 0
rownames(X_external) <- trimws(rownames(X_external))
colnames(X_external) <- trimws(colnames(X_external))
cat("External matrix:", nrow(X_external), "samples x",
    ncol(X_external), "features\n")

external_meta <- read_csv(
  external_meta_file,
  col_types = cols(
    Run = col_character(), Study = col_character(),
    Health_Status = col_character(), .default = col_guess()
  ),
  show_col_types = FALSE, progress = FALSE
) %>%
  transmute(
    Run = trimws(Run), Study = as.character(Study),
    Health_Status = trimws(Health_Status)
  ) %>%
  distinct(Run, .keep_all = TRUE) %>%
  filter(Health_Status %in% c("Health", "Disease"))

common_runs <- intersect(rownames(X_external), external_meta$Run)
X_external <- X_external[common_runs, , drop = FALSE]
external_meta <- external_meta[match(common_runs, external_meta$Run), , drop = FALSE]

missing_features <- setdiff(all_model_features, colnames(X_external))
write_lines(missing_features, file.path(plot_dir, "missing_model_features.txt")))
}

if (length(missing_features) > 0) {
  X_external <- cbind(
    X_external,
    matrix(0, nrow(X_external), length(missing_features),
           dimnames = list(rownames(X_external), missing_features))
  )
}
X_external <- X_external[, all_model_features, drop = FALSE]

prediction_tables <- vector("list", length(model_groups))
names(prediction_tables) <- names(model_groups)

for (set_name in names(model_groups)) {
  models <- model_groups[[set_name]]
  repeat_prob <- matrix(
    NA_real_, nrow(X_external), length(models),
    dimnames = list(rownames(X_external), paste0("Repeat_", seq_along(models)))
  )
  for (i in seq_along(models)) {
    features_i <- as.character(models[[i]]$selected_features)
    prob_i <- predict(
      models[[i]]$model,
      newdata = X_external[, features_i, drop = FALSE], type = "prob"
    )
    repeat_prob[, i] <- prob_i[, "Disease"]
  }
  prediction_tables[[set_name]] <- bind_cols(
    external_meta, as_tibble(repeat_prob)
  ) %>%
    mutate(Feature_Set = set_name,
           y_pred = rowMeans(repeat_prob, na.rm = TRUE)) %>%
    relocate(Feature_Set, .after = Health_Status)
  cat("Finished feature set:", set_name, "\n")
}

external_predictions <- bind_rows(prediction_tables)
prediction_file <- file.path(plot_dir, "external_RF_predictions_2048_to_all.csv")
write_csv(external_predictions, prediction_file)

calculate_pr <- function(y_true, y_pred) {
  positive <- y_true == "Disease"
  idx <- order(y_pred, decreasing = TRUE)
  positive <- positive[idx]
  tp <- cumsum(positive)
  fp <- cumsum(!positive)
  recall <- c(0, tp / sum(positive))
  precision <- c(1, tp / (tp + fp))
  tibble(Recall = recall, Precision = precision,
         AUPRC = sum(diff(recall) * precision[-1]))
}
safe_name <- function(x) gsub("[^A-Za-z0-9_-]", "_", x)
feature_levels <- feature_sets
roc_rows <- list()
pr_rows <- list()
metric_rows <- list()

for (study_i in unique(external_predictions$Study)) {
  for (set_name in feature_sets) {
    dat <- external_predictions %>%
      filter(Study == study_i, Feature_Set == set_name)
    if (n_distinct(dat$Health_Status) < 2) {
      warning(study_i, " / ", set_name, "jump")
      next
    }
    roc_obj <- roc(
      factor(dat$Health_Status, levels = c("Health", "Disease")),
      dat$y_pred, levels = c("Health", "Disease"),
      direction = "<", quiet = TRUE
    )
    auc_i <- as.numeric(auc(roc_obj))
    pr_i <- calculate_pr(dat$Health_Status, dat$y_pred)
    auprc_i <- first(pr_i$AUPRC)

    roc_rows[[length(roc_rows) + 1]] <- tibble(
      Study = study_i, Feature_Set = set_name,
      FPR = 1 - roc_obj$specificities, TPR = roc_obj$sensitivities
    ) %>% arrange(FPR, TPR)
    pr_rows[[length(pr_rows) + 1]] <- pr_i %>%
      transmute(Study = study_i, Feature_Set = set_name, Recall, Precision)
    metric_rows[[length(metric_rows) + 1]] <- tibble(
      Study = study_i, Feature_Set = set_name, N = nrow(dat),
      Disease_N = sum(dat$Health_Status == "Disease"),
      Health_N = sum(dat$Health_Status == "Health"),
      AUC = auc_i, AUPRC = auprc_i
    )
  }
}

roc_all <- bind_rows(roc_rows) %>%
  mutate(Feature_Set = factor(Feature_Set, levels = feature_levels))
pr_all <- bind_rows(pr_rows) %>%
  mutate(Feature_Set = factor(Feature_Set, levels = feature_levels))
metrics <- bind_rows(metric_rows) %>%
  mutate(Feature_Set = factor(Feature_Set, levels = feature_levels))
write_csv(metrics, file.path(plot_dir, "external_metrics_by_study_and_model.csv"))
write_csv(roc_all, file.path(plot_dir, "external_ROC_curve_points.csv"))
write_csv(pr_all, file.path(plot_dir, "external_PR_curve_points.csv"))


palette_model <- c(
  "2048" = "#0072B2", "4096" = "#D55E00", "8192" = "#009E73",
  "16384" = "#CC79A7", "all" = "#000000"
)

for (study_i in unique(metrics$Study)) {
  metric_i <- metrics %>% filter(Study == study_i)
  legend_labels <- setNames(
    sprintf("%s (AUC=%.3f)", metric_i$Feature_Set, metric_i$AUC),
    as.character(metric_i$Feature_Set)
  )
  pr_labels <- setNames(
    sprintf("%s (AUPRC=%.3f)", metric_i$Feature_Set, metric_i$AUPRC),
    as.character(metric_i$Feature_Set)
  )
  prevalence <- first(metric_i$Disease_N / metric_i$N)

  p_roc <- ggplot(filter(roc_all, Study == study_i),
                  aes(FPR, TPR, color = Feature_Set)) +
    geom_abline(slope = 1, intercept = 0, linetype = 2, color = "grey65") +
    geom_line(linewidth = 1.15) +
    coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
    scale_color_manual(values = palette_model, labels = legend_labels) +
    labs(title = paste0(study_i, " - External ROC"),
         subtitle = paste0("N = ", first(metric_i$N)),
         x = "False positive rate", y = "True positive rate", color = "Model") +
    theme_bw(base_size = 14) +
    theme(panel.grid = element_blank(), plot.title = element_text(hjust = .5, face = "bold"),
          plot.subtitle = element_text(hjust = .5), legend.position = "right")

  tag <- safe_name(study_i)
  ggsave(file.path(plot_dir, paste0(tag, "_models_2048_to_all_ROC.png")),
         p_roc, width = 8, height = 6, dpi = 300)
  ggsave(file.path(plot_dir, paste0(tag, "_models_2048_to_all_ROC.pdf")),
         p_roc, width = 8, height = 6)
}
