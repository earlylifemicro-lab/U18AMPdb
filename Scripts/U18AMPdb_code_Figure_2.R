# ============================================================
## Antibacterial activity of 94 synthesized AMPs tested at 64 μM (Fig. 2A)
# ============================================================
library(tidyverse)

input_file <- paste0(
  "C:/Users/taoch/Desktop/",
  "64μM_final.csv"
)

output_dir <- "C:/Users/taoch/Desktop/"
control_label <- "Control"
min_replicates <- 2L
inhibition_threshold <- 5
alpha <- 0.05

strain_names <- c(
  Ecoli = "E. coli ATCC 11775",
  SA    = "S. aureus ATCC 12600",
  KP    = "K. pneumoniae ATCC 13883",
  PAO1  = "P. aeruginosa PAO1"
)

controls_by_strain <- list(
  Ecoli = c(0.048945783,0.0562249,-0.105170683),
  SA    = c(0.022865739,-0.031289959,0.00842422),
  KP    = c(-0.004904966,-0.020539546,0.025444513),
  PAO1  = c(-0.003543476,0.012226938,-0.008683462)
)

raw_data <- utils::read.csv(
  input_file,
  check.names = FALSE,
  stringsAsFactors = FALSE,
  na.strings = c("", "NA", "N/A", "NaN", "null", "NULL", "-")
)

names(raw_data) <- make.unique(
  trimws(names(raw_data)),
  sep = "."
)

column_pattern <- paste0(
  "^(", paste(names(strain_names), collapse = "|"), ")",
  "\\s*-\\s*64\\s*[μµu]M(?:\\.[0-9]+)?$"
)

columns_64uM <- grep(
  column_pattern,
  names(raw_data),
  value = TRUE,
  perl = TRUE
)

column_strains <- sub(
  column_pattern,
  "\\1",
  columns_64uM,
  perl = TRUE
)

missing_strains <- setdiff(names(strain_names), column_strains)


long_data <- raw_data %>%
  dplyr::select(U18AMPdb_name, all_of(columns_64uM)) %>%
  mutate(
    U18AMPdb_name = trimws(as.character(U18AMPdb_name)),
    across(all_of(columns_64uM), as.character)
  ) %>%
  filter(!is.na(U18AMPdb_name), U18AMPdb_name != "") %>%
  pivot_longer(
    cols = all_of(columns_64uM),
    names_to = "original_column",
    values_to = "raw_value"
  ) %>%
  mutate(
    raw_value = trimws(raw_value),
    strain_id = sub(column_pattern, "\\1", original_column, perl = TRUE),
    value = suppressWarnings(as.numeric(raw_value))
  )

invalid_values <- long_data %>%
  filter(!is.na(raw_value), raw_value != "", !is.finite(value))


long_data <- long_data %>%
  filter(is.finite(value)) %>%
  dplyr::select(U18AMPdb_name, strain_id, original_column, value)

amp_data <- long_data %>%
  filter(U18AMPdb_name != control_label)

amp_order <- unique(amp_data$U18AMPdb_name)


if (is.null(controls_by_strain)) {
  control_data <- long_data %>%
    filter(U18AMPdb_name == control_label) %>%
    dplyr::select(strain_id, value)
} else {
  if (
    !is.list(controls_by_strain) ||
    anyDuplicated(names(controls_by_strain)) > 0L ||
    !setequal(names(controls_by_strain), names(strain_names))
  ) 
  
  control_data <- purrr::imap_dfr(
    controls_by_strain,
    function(values, strain_id) {
      if (!is.numeric(values) || any(!is.finite(values))) {
        stop("control：", strain_id)
      }
      
      tibble(
        strain_id = rep(strain_id, length(values)),
        value = values
      )
    }
  )
}

control_counts <- table(
  factor(control_data$strain_id, levels = names(strain_names))
)

insufficient_controls <- names(control_counts)[
  control_counts < min_replicates
]


amp_summary <- amp_data %>%
  group_by(strain_id, U18AMPdb_name) %>%
  summarise(
    n = n(),
    mean_value = mean(value),
    sd_value = sd(value),
    .groups = "drop"
  ) %>%
  mutate(bubble_size = pmin(abs(mean_value), 100))

control_summary <- control_data %>%
  group_by(strain_id) %>%
  summarise(
    U18AMPdb_name = control_label,
    n = n(),
    mean_value = mean(value),
    sd_value = sd(value),
    .groups = "drop"
  )

amp_data_for_test <- amp_data %>%
  semi_join(
    amp_summary %>% filter(n >= min_replicates),
    by = c("strain_id", "U18AMPdb_name")
  )

empty_results <- tibble::tibble(
  strain_id = character(),
  U18AMPdb_name = character(),
  estimate = numeric(),
  statistic = numeric(),
  p_adjusted = numeric()
)

test_groups <- amp_data_for_test %>%
  dplyr::group_by(strain_id, U18AMPdb_name) %>%
  dplyr::group_split()

run_dunnett_pair <- function(treatment) {
  current_strain <- treatment$strain_id[[1L]]
  amp_name <- treatment$U18AMPdb_name[[1L]]
  
  controls <- control_data$value[
    control_data$strain_id == current_strain
  ]
  
  test_data <- tibble::tibble(
    value = c(controls, treatment$value),
    group = factor(
      c(
        rep("Control", length(controls)),
        rep("AMP", nrow(treatment))
      ),
      levels = c("Control", "AMP")
    )
  )

  estimate <- mean(treatment$value) - mean(controls)
  fit <- stats::aov(value ~ group, data = test_data)
  residual_sd <- stats::sigma(fit)
  
    
    return(tibble::tibble(
      strain_id = current_strain,
      U18AMPdb_name = amp_name,
      estimate = estimate,
      statistic = NA_real_,
      p_adjusted = NA_real_
    ))
  }
  
  test <- multcomp::glht(
    fit,
    linfct = multcomp::mcp(group = "Dunnett"),
    alternative = "two.sided"
  )
  
  result <- summary(
    test,
    test = multcomp::adjusted("single-step")
  )$test
  
  tibble::tibble(
    strain_id = current_strain,
    U18AMPdb_name = amp_name,
    estimate = estimate,
    statistic = as.numeric(result$tstat),
    p_adjusted = as.numeric(result$pvalues)
  )
}

dunnett_results <- dplyr::bind_rows(
  empty_results,
  purrr::map(test_groups, run_dunnett_pair)
) %>%
  dplyr::mutate(
    strain = unname(strain_names[strain_id]),
    .after = strain_id
  )


amp_results <- amp_summary %>%
  left_join(
    dunnett_results %>% dplyr::select(-strain),
    by = c("strain_id", "U18AMPdb_name")
  ) %>%
  mutate(
    test_status = case_when(
      n < min_replicates ~ "Insufficient data",
      is.na(p_adjusted)  ~ "Test failed",
      TRUE              ~ "Tested"
    ),
    significance = case_when(
      is.na(p_adjusted)    ~ NA_character_,
      p_adjusted <= 0.001  ~ "***",
      p_adjusted <= 0.01   ~ "**",
      p_adjusted < alpha   ~ "*",
      TRUE                 ~ "ns"
    ),
    effectiveness = if_else(
      !is.na(p_adjusted) &
        p_adjusted < alpha &
        mean_value >= inhibition_threshold,
      "Effective",
      "Non-effective"
    ),
    significance_label = if_else(
      effectiveness == "Effective",
      significance,
      ""
    )
  )

control_plot_data <- control_summary %>%
  mutate(
    bubble_size = 0,
    estimate = NA_real_,
    statistic = NA_real_,
    p_adjusted = NA_real_,
    test_status = "Control",
    significance = NA_character_,
    effectiveness = "Control",
    significance_label = ""
  )

plot_data <- bind_rows(amp_results, control_plot_data) %>%
  mutate(
    strain = factor(
      unname(strain_names[strain_id]),
      levels = unname(strain_names)
    ),
    U18AMPdb_name = factor(
      U18AMPdb_name,
      levels = c(rev(amp_order), control_label)
    ),
    effectiveness = factor(
      effectiveness,
      levels = c("Effective", "Non-effective", "Control")
    )
  )


utils::write.csv(
  plot_data,
  file.path(output_dir, "64uM_inhibition_bubble_results.csv"),
  row.names = FALSE,
  fileEncoding = "UTF-8"
)

utils::write.csv(
  dunnett_results,
  file.path(output_dir, "64uM_Dunnett_results.csv"),
  row.names = FALSE,
  fileEncoding = "UTF-8"
)

utils::write.csv(
  plot_data %>% dplyr::select(U18AMPdb_name, strain_id, strain, n),
  file.path(output_dir, "64uM_replicate_check.csv"),
  row.names = FALSE,
  fileEncoding = "UTF-8"
)

plot_data %>%
  filter(U18AMPdb_name == "U18AMPdb_207094") %>%
  dplyr::select(
    strain, n, mean_value, sd_value, estimate,
    p_adjusted, significance, test_status, effectiveness
  ) %>%
  print(n = Inf, width = Inf)

n_effective <- amp_results %>%
  filter(effectiveness == "Effective") %>%
  summarise(n = n_distinct(U18AMPdb_name)) %>%
  pull(n)


plot_data %>%
  dplyr::select(
    strain, n, mean_value, sd_value, estimate,
    statistic, p_adjusted, test_status
  )


bubble_plot_data <- plot_data %>%
  dplyr::mutate(
    bubble_fill = dplyr::case_when(
      effectiveness == "Control" ~ "Control",
      mean_value > 0              ~ "Above zero",
      TRUE                        ~ "Zero or below"
    )
  )

bubble_plot <- ggplot(
  bubble_plot_data,
  aes(x = strain, y = U18AMPdb_name)
) +
  geom_point(
    aes(size = bubble_size, fill = bubble_fill),
    shape = 21,
    colour = "black",
    stroke = 0.20,
    alpha = 0.95
  ) +
  geom_text(
    data = bubble_plot_data %>%
      dplyr::filter(bubble_fill == "Above zero", significance_label != ""),
    aes(label = significance_label),
    size = 1.8,
    colour = "black",
    fontface = "bold",
    show.legend = FALSE
  ) +
  scale_x_discrete(
    position = "top",
    drop = FALSE,
    expand = expansion(add = 0.35)
  ) +
  scale_y_discrete(expand = expansion(add = 0.30)) +
  scale_size_continuous(
    name = "Absolute inhibition (%)",
    range = c(1.0, 4.5),
    limits = c(0, 100),
    breaks = c(0, 25, 50, 75, 100)
  ) +
  scale_fill_manual(
    name = "Mean inhibition",
    values = c(
      "Above zero" = "#D77C78",
      "Zero or below" = "#BDBDBD",
      "Control" = "#BDBDBD"
    ),
    limits = c("Above zero", "Zero or below", "Control"),
    breaks = c("Above zero", "Zero or below"),
    labels = c("> 0%", "≤ 0%")
  ) +
  coord_fixed(ratio = 0.65, clip = "off") +
  labs(
    x = NULL,
    y = NULL,
    title = "Antimicrobial activity at 64 μM"
  ) +
  theme_bw(base_size = 9) +
  theme(
    panel.grid.major.y = element_line(colour = "grey90", linewidth = 0.25),
    panel.grid.major.x = element_blank(),
    panel.grid.minor = element_blank(),
    axis.text.x = element_text(
      angle = 90, hjust = 0, vjust = 0.5, size = 8, colour = "black"
    ),
    axis.text.y = element_text(size = 5.5, colour = "black"),
    axis.ticks = element_line(linewidth = 0.25),
    panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.5),
    plot.title = element_text(hjust = 0.5, face = "bold", size = 11),
    legend.position = "bottom",
    legend.box = "vertical",
    legend.title = element_text(face = "bold"),
    plot.margin = margin(t = 8, r = 8, b = 8, l = 8)
  ) +
  guides(
    fill = guide_legend(order = 1, nrow = 1, override.aes = list(size = 3)),
    size = guide_legend(order = 2, nrow = 1)
  )

print(bubble_plot)





# ======================================================================================================
# Minimum inhibitory concentration (MIC) analysis of 13 AMPs selected for follow-up testing (Fig. 2B)
# ======================================================================================================
library(tidyverse)
library(scales)

file_path <- "C:/Users/taoch/Desktop/new_MIC_summary/min-MIC.csv"

mic_raw <- read.csv(
  file_path,
  check.names = FALSE,
  fileEncoding = "UTF-8-BOM"
)

names(mic_raw)[1] <- "Strain"

strain_order <- c(
  # Gram-negative
  "A. baumannii ATCC19606",
  "E. coli ATCC 11775",
  "K. pneumoniae ATCC 13883",
  "P. aeruginosa PAO1",
  "P. aeruginosa PA14",
  "K. pneumoniae ATCC700603",
  
  # Gram-positive
  "S. aureus ATCC 12600",
  "S. aureus ATCC BAA-1556-MRSA",
  "E. faecalis ATCC700802-VRE",
  "E. faecium ATCC700221-VRE"
)


mic_long <- mic_raw %>%
  pivot_longer(
    cols = -Strain,
    names_to = "AMP",
    values_to = "MIC"
  ) %>%
  mutate(
    MIC = as.numeric(MIC),

    MIC_plot = if_else(MIC > 64, 80, MIC),
    
    label = if_else(MIC <= 32, as.character(MIC), ""),
    
    text_color = if_else(MIC <= 16, "white", "black"),
    
    Strain = factor(Strain, levels = strain_order),
    AMP = factor(AMP, levels = rev(names(mic_raw)[-1]))
  )

p <- ggplot(
  mic_long,
  aes(x = Strain, y = AMP, fill = MIC_plot)
) +
  geom_tile() +

  annotate(
    "segment",
    x = 1, xend = 6,
    y = 0.25, yend = 0.25,
    linewidth = 0.6
  ) +
  annotate(
    "segment",
    x = 1, xend = 1,
    y = 0.25, yend = 0.45,
    linewidth = 0.6
  ) +
  annotate(
    "segment",
    x = 6, xend = 6,
    y = 0.25, yend = 0.45,
    linewidth = 0.6
  ) +
  annotate(
    "text",
    x = 3.5, y = -0.1,
    label = "Gram-negatives",
    size = 3.5
  ) +
  
  annotate(
    "segment",
    x = 7, xend = 10,
    y = 0.25, yend = 0.25,
    linewidth = 0.6
  ) +
  annotate(
    "segment",
    x = 7, xend = 7,
    y = 0.25, yend = 0.45,
    linewidth = 0.6
  ) +
  annotate(
    "segment",
    x = 10, xend = 10,
    y = 0.25, yend = 0.45,
    linewidth = 0.6
  ) +
  annotate(
    "text",
    x = 8.5, y = -0.1,
    label = "Gram-positives",
    size = 3.5
  ) +
  
  geom_text(
    aes(label = label, color = text_color),
    size = 3
  ) +
  
  scale_fill_gradientn(
    colours = c(
      "#9E1B14", # 0
      "#D77C78", # 16
      "#E8B2AF", # 32
      "#E6EDF1", # 48
      "#075C92", # 64
      "#075C92"  # >64
    ),
    
    values = scales::rescale(c(0, 16, 32, 48, 64, 80)),
    limits = c(0, 80),
    breaks = c(0, 16, 32, 48, 64, 80),
    labels = c("0", "16", "32", "48", "64", ">64"),
    
    oob = scales::squish,
    na.value = "#075C92",
    name = expression("MIC (" * mu * "M)")
  ) +
  
  scale_color_identity() +
  
  scale_x_discrete(position = "top") +
  
  labs(x = NULL, y = NULL) +
  
  theme_classic(base_size = 11) +
  theme(
    axis.text.x = element_text(
      angle = 90,
      hjust = 0,
      vjust = 0.5,
      size = 10,
      face = "italic"
    ),
    axis.text.y = element_text(
      size = 10,
      face = "plain"
    ),
    axis.ticks = element_blank(),
    axis.line = element_blank(),
    panel.border = element_rect(
      color = "black",
      fill = NA,
      linewidth = 0.6
    ),
    legend.text = element_text(size = 9)
  ) +
  
  guides(
    fill = guide_colourbar(
      barheight = grid::unit(2.5, "cm"),
      barwidth = grid::unit(0.3, "cm"),
      ticks = TRUE
    )
  )+
  
  coord_cartesian(clip = "off") +
  theme(
    plot.margin = margin(
      t = 10,
      r = 10,
      b = 35,
      l = 10
    )
  )





# ======================================================================================================
#Analysis and visualization of metagenomic and metatranscriptomic sequencing data from 37 fecal samples (Fig. 2E–F)
# ======================================================================================================
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(scales)
  library(patchwork)

dna_dir <- "/mnt/data/project/amp/coverM/all_U18AMPdb/coverm_result/37_DNA_RNA/37_DNA"
rna_dir <- "/mnt/data/project/amp/coverM/all_U18AMPdb/coverm_result/37_DNA_RNA/37_RNA"
output_dir <- "/mnt/data/project/amp/Revised_article/paired_DNA_RNA_analysis/paired_DNA_RNA_analysis_37/paired_DNA_RNA_analysis_37_new"

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

detection_threshold <- 0
set.seed(2026)

get_files <- function(folder, assay) {
  if (!dir.exists(folder)) stop("not exit：", folder)

  prefix <- paste0(assay, "_")
  suffix <- "_coverm_rpkm_632751cluster.tsv"

  paths <- list.files(folder, full.names = TRUE)
  file_names <- basename(paths)

  keep <- startsWith(file_names, paste0(prefix, "TCL")) &
    endsWith(file_names, suffix)

  file_names <- file_names[keep]
  sample <- substr(
    file_names,
    nchar(prefix) + 1L,
    nchar(file_names) - nchar(suffix)
  )

  data.frame(sample = sample, path = paths[keep], stringsAsFactors = FALSE)
}

dna_files <- get_files(dna_dir, "DNA")
rna_files <- get_files(rna_dir, "RNA")

stopifnot(!anyDuplicated(dna_files$sample), !anyDuplicated(rna_files$sample))

cat("only DNA：", paste(setdiff(dna_files$sample, rna_files$sample),
                        collapse = ", "), "\n")
cat("only RNA：", paste(setdiff(rna_files$sample, dna_files$sample),
                        collapse = ", "), "\n")

paired_files <- merge(dna_files, rna_files, by = "sample",
                      suffixes = c("_DNA", "_RNA"))
cat("paired sample：", nrow(paired_files), "\n")


read_one <- function(path, sample_id) {
  x <- data.table::fread(path, sep = "\t", header = TRUE)
  cols <- grep("RPKM", names(x), ignore.case = TRUE)
  cluster <- trimws(as.character(x[[1L]]))
  abundance <- suppressWarnings(as.numeric(x[[cols]]))
  keep <- abundance > detection_threshold
  data.table(cluster = cluster[keep], sample = rep(sample_id, sum(keep)))
}

read_assay <- function(paths, ids, assay) {
  message("Reading ", assay, " files: ", length(paths))
  rbindlist(Map(read_one, paths, ids))
}
valid_pairs <- sort(paired_files$sample)
dna <- read_assay(paired_files$path_DNA, paired_files$sample, "DNA")
rna <- read_assay(paired_files$path_RNA, paired_files$sample, "RNA")
writeLines(valid_pairs, file.path(output_dir, "valid_paired_sample_ids.txt"))

paired <- full_join(
  mutate(dna, DNA_detected = TRUE),
  mutate(rna, RNA_detected = TRUE),
  by = c("cluster", "sample")
) %>%
  mutate(DNA_detected = replace_na(DNA_detected, FALSE),
         RNA_detected = replace_na(RNA_detected, FALSE))

sample_overlap <- paired %>%
  group_by(sample) %>%
  summarise(
    Both = sum(DNA_detected & RNA_detected),
    DNA_only = sum(DNA_detected & !RNA_detected),
    DNA_detected_total = sum(DNA_detected),
    Both_over_DNA_detected = if_else(
      DNA_detected_total > 0,
      Both / DNA_detected_total,
      NA_real_
    ),
    .groups = "drop"
  ) %>%
  complete(sample = valid_pairs, fill = list(Both = 0L, DNA_only = 0L, DNA_detected_total = 0L)) %>%
  arrange(desc(Both_over_DNA_detected), sample)


mean_overlap_fraction <- mean(
  sample_overlap$Both_over_DNA_detected,
  na.rm = TRUE
)
sd_overlap_fraction <- sd(
  sample_overlap$Both_over_DNA_detected,
  na.rm = TRUE
)

dna_detected_clusters <- unique(paired$cluster[paired$DNA_detected])
jointly_detected_clusters <- unique(
  paired$cluster[paired$DNA_detected & paired$RNA_detected]
)
n_unique_dna_clusters <- length(dna_detected_clusters)
n_unique_joint_clusters <- length(jointly_detected_clusters)
unique_overlap_fraction <- n_unique_joint_clusters / n_unique_dna_clusters


overlap_summary <- data.frame(
  n_paired_samples = nrow(sample_overlap),
  n_samples_with_DNA_detection = sum(sample_overlap$DNA_detected_total > 0),
  mean_sample_fraction = mean_overlap_fraction,
  sd_sample_fraction = sd_overlap_fraction,
  n_unique_DNA_detected_clusters = n_unique_dna_clusters,
  n_unique_jointly_detected_clusters = n_unique_joint_clusters,
  unique_cluster_overlap_fraction = unique_overlap_fraction,
  stringsAsFactors = FALSE
)

fwrite(
  sample_overlap,
  file.path(output_dir, "AMP_DNA_RNA_overlap_by_sample.tsv"),
  sep = "\t"
)
fwrite(
  overlap_summary,
  file.path(output_dir, "AMP_DNA_RNA_overlap_summary.tsv"),
  sep = "\t"
)


accumulation <- bind_rows(lapply(c("DNA", "RNA"), function(assay) {
  detection_col <- paste0(assay, "_detected")

  detections <- paired %>%
    transmute(
      cluster,
      sample,
      detected = .data[[detection_col]]
    ) %>%
    filter(detected) %>%
    distinct(cluster, sample)

  seen <- character(0)
  values <- integer(length(sample_order))

  for (i in seq_along(sample_order)) {
    seen <- union(
      seen,
      detections$cluster[detections$sample == sample_order[i]]
    )
    values[i] <- length(seen)
  }

  data.frame(
    n_samples = seq_along(sample_order),
    n_clusters = values,
    assay = assay
  )
}))


reference_cluster_count <- 632751L
rna_detected_cluster_count <- n_distinct(paired$cluster[paired$RNA_detected])
rna_reference_fraction <- rna_detected_cluster_count / reference_cluster_count

rna_reference_summary <- data.frame(
  paired_samples = length(valid_pairs),
  rna_detected_clusters = rna_detected_cluster_count,
  reference_clusters = reference_cluster_count,
  fraction = rna_reference_fraction,
  percent = 100 * rna_reference_fraction
)
fwrite(
  rna_reference_summary,
  file.path(output_dir, "AMP_RNA_detected_reference_fraction.tsv"),
  sep = "\t"
)
message(sprintf(
  "RNA-detected AMP clusters: %d / %d (%.2f%%) across %d paired samples",
  rna_detected_cluster_count, reference_cluster_count,
  100 * rna_reference_fraction, length(valid_pairs)
))

p_curve <- ggplot(
  accumulation,
  aes(x = n_samples, y = n_clusters, color = assay)
) +
  geom_line(linewidth = 1.1) +
  scale_color_manual(
    values = c(
      DNA = "#E64B35",
      RNA = "#2878B5"
    )
  ) +
  theme_classic(base_size = 13) +
  labs(
    x = "Number of paired samples",
    y = "Cumulative AMP clusters detected",
    color = NULL,
    title = "Cumulative detection of AMP clusters",
    subtitle = paste(
      length(valid_pairs),
      "valid paired metagenomes and metatranscriptomes"
    )
  ) +
  theme(
    legend.position = "top",
    plot.title = element_text(face = "bold")
  )

n_unique_rna_clusters <- n_distinct(paired$cluster[paired$RNA_detected])
n_venn_shared <- length(intersect(dna_detected_clusters, unique(rna$cluster)))
venn_data <- data.frame(
  assay = c("DNA", "RNA"),
  detected_clusters = c(n_unique_dna_clusters, n_unique_rna_clusters),
  shared_clusters = n_venn_shared
)
venn_data$fraction <- ifelse(
  venn_data$detected_clusters > 0,
  venn_data$shared_clusters / venn_data$detected_clusters,
  NA_real_
)

area_scale <- max(venn_data$detected_clusters)
radii <- sqrt(venn_data$detected_clusters / area_scale)
target_area <- pi * n_venn_shared / area_scale

lens_area <- function(distance) {
  r <- radii[1]
  s <- radii[2]
  if (distance <= abs(r - s)) return(pi * min(r, s)^2)
  if (distance >= r + s) return(0)
  cut <- (distance^2 + r^2 - s^2) / (2 * distance)
  segment <- function(radius, offset) {
    cosine <- max(-1, min(1, offset / radius))
    radius^2 * (acos(cosine) - cosine * sqrt(1 - cosine^2))
  }
  segment(r, cut) + segment(s, distance - cut)
}

distance <- if (n_venn_shared == 0L) {
  sum(radii) + 0.12
} else if (n_venn_shared == min(venn_data$detected_clusters)) {
  abs(diff(radii))
} else {
  uniroot(function(d) lens_area(d) - target_area,
          c(abs(diff(radii)), sum(radii)), tol = 1e-9)$root
}
centers <- c(0, distance)
angle <- seq(0, 2 * pi, length.out = 361)
venn_circles <- bind_rows(lapply(which(radii > 0), function(i) {
  data.frame(
    assay = venn_data$assay[i],
    x = centers[i] + radii[i] * cos(angle),
    y = radii[i] * sin(angle)
  )
}))
format_count <- function(x) format(x, big.mark = ",", trim = TRUE)
overlap_x <- (
  max(centers - radii) + min(centers + radii)
) / 2
shared_label <- data.frame(
  x = overlap_x,
  label = paste("Shared", format_count(n_venn_shared), sep = "\n")
)
ratio_labels <- ifelse(
  is.na(venn_data$fraction), "NA",
  scales::percent(venn_data$fraction, accuracy = 0.01)
)

p_venn <- ggplot(venn_circles, aes(x, y, group = assay)) +
  geom_polygon(aes(fill = assay), alpha = 0.55) +
  geom_path(aes(color = assay), linewidth = 0.6) +
  scale_fill_manual(values = c(DNA = "#E64B35", RNA = "#2878B5")) +
  scale_color_manual(values = c(DNA = "#A53223", RNA = "#195680")) +
  labs(
    title = paste0("DNA (red): ", format_count(n_unique_dna_clusters),
                   "   |   RNA (blue): ", format_count(n_unique_rna_clusters)),
    caption = paste0(
      "Shared / DNA: ", format_count(n_venn_shared), " / ",
      format_count(n_unique_dna_clusters), " = ", ratio_labels[1], "\n",
      "Shared / RNA: ", format_count(n_venn_shared), " / ",
      format_count(n_unique_rna_clusters), " = ", ratio_labels[2]
    )
  ) +
  coord_fixed(
    xlim = range(c(centers - radii, centers + radii)) + c(-0.08, 0.08),
    ylim = c(-1.05, 1.05), expand = FALSE
  ) +
  theme_void() +
  theme(
    legend.position = "none",
    plot.title = element_text(size = 10, hjust = 0.5, face = "bold"),
    plot.caption = element_text(size = 8, hjust = 0.5),
    plot.background = element_rect(fill = "white", colour = NA)
  )
if (n_venn_shared > 0L) {
  p_venn <- p_venn + geom_text(
    data = shared_label, aes(x, y = 0, label = label),
    inherit.aes = FALSE, size = 3.4
  )
}

message("Saving figure: AMP_DNA_RNA_detection_venn")
ggsave(file.path(output_dir, "AMP_DNA_RNA_detection_venn.png"),
       p_venn, width = 6, height = 4.3, dpi = 300)
ggsave(file.path(output_dir, "AMP_DNA_RNA_detection_venn.pdf"),
       p_venn, width = 6, height = 4.3)
fwrite(venn_data,
       file.path(output_dir, "AMP_DNA_RNA_detection_venn.tsv"), sep = "\t")

accumulation_figure <- p_curve +
  inset_element(p_venn, left = 0.46, bottom = 0.06, right = 0.98, top = 0.57)

message("Saving figure: AMP_cluster_accumulation_with_venn")
ggsave(file.path(output_dir, "AMP_cluster_accumulation_with_venn.png"),
       accumulation_figure, width = 8, height = 6, dpi = 300)
ggsave(file.path(output_dir, "AMP_cluster_accumulation_with_venn.pdf"),
       accumulation_figure, width = 8, height = 6)


cluster_prevalence <- paired %>%
  group_by(cluster) %>%
  summarise(
    DNA_prevalence = sum(DNA_detected) / length(valid_pairs),
    RNA_prevalence = sum(RNA_detected) / length(valid_pairs),
    .groups = "drop"
  )

prevalence_rho <- suppressWarnings(
  if (nrow(cluster_prevalence) < 2L) NA_real_ else cor(
    cluster_prevalence$DNA_prevalence,
    cluster_prevalence$RNA_prevalence,
    method = "spearman",
    use = "complete.obs"
  )
)

p_prevalence <- ggplot(
  cluster_prevalence,
  aes(x = DNA_prevalence, y = RNA_prevalence)
) +
  geom_point(
    alpha = 0.3,
    size = 0.8,
    color = "#24566A"
  ) +
  geom_abline(
    slope = 1,
    intercept = 0,
    linetype = "dashed",
    color = "firebrick"
  ) +
  coord_equal(
    xlim = c(0, 1),
    ylim = c(0, 1),
    expand = FALSE
  ) +
  scale_x_continuous(labels = scales::percent_format()) +
  scale_y_continuous(labels = scales::percent_format()) +
  theme_bw(base_size = 12) +
  labs(
    x = "DNA prevalence across paired samples",
    y = "RNA prevalence across paired samples",
    title = "AMP cluster detection prevalence: DNA vs RNA",
    subtitle = sprintf(
      "%s clusters; Spearman rho = %.3f",
      format(nrow(cluster_prevalence), big.mark = ","),
      prevalence_rho
    )
  )

message("Saving figure: DNA_RNA_detection_prevalence_scatter")
ggsave(
  file.path(output_dir, "DNA_RNA_detection_prevalence_scatter.png"),
  p_prevalence,
  width = 7,
  height = 7,
  dpi = 300
)

ggsave(
  file.path(output_dir, "DNA_RNA_detection_prevalence_scatter.pdf"),
  p_prevalence,
  width = 7,
  height = 7
)

