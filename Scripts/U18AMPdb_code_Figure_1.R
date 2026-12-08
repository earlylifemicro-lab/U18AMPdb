# ============================================================
#Amino acid frequency analysis for Fig.1D,1E
# ============================================================

AMP_public_database_AA <- read.csv("C:/Users/taoch/Desktop/632751_clusters_文章/Fig_2_homology/property/AA/new_AMP_public_database_AA_frequency.csv")

AMPSphere_AA <- read.csv("C:/Users/taoch/Desktop/632751_clusters_文章/Fig_2_homology/property/AA/AMPSphere_AA_frequency.csv")

AEPs_AA <- read.csv("C:/Users/taoch/Desktop/632751_clusters_文章/Fig_2_homology/property/AA/AEPs_AA_frequency.csv")

U18AMPdb_AA <- read.csv("C:/Users/taoch/Desktop/632751_clusters_文章/Fig_2_homology/property/AA/U18AMPdb_AA_frequency.csv")


combined_data_AA <- bind_rows(AMP_public_database_AA, AMPSphere_AA, AEPs_AA, U18AMPdb_AA)
write.csv(combined_data_AA,"C:/Users/taoch/Desktop/632751_clusters_文章/Fig_2_homology/R_code/for_AMPdatabase/AA_for_AMPdatabase.csv",row.names = FALSE)


Freq <- c("freq_A", "freq_C", "freq_D", "freq_E", "freq_F", "freq_G", "freq_H", "freq_I", "freq_K", "freq_L", "freq_M", "freq_N", "freq_P", "freq_Q", "freq_R", "freq_S", "freq_T", "freq_V", "freq_W", "freq_Y")

df_long_AA <- combined_data_AA %>%
  pivot_longer(
    cols = all_of(Freq),
    names_to = "Frequence",
    values_to = "Value"
  )

colors_AA <- c(
  "U18AMPdb" = "#AE1E24",
  
  "AMPSphere" = "#0F976F",  
  "AMP public datasets"= "#BDCCB5",
  "AEPs" = "#5f8a8b"
)

desired_order <- names(colors_AA)
df_long_AA <- df_long_AA %>%
  mutate(Group = factor(Group, levels = desired_order))

p3_freq <- ggplot(df_long_AA, aes(x = Frequence, y = Value, fill = Group)) +
  geom_col(position = "dodge",alpha = 0.8) +
  labs(title = "Amino Acid Frequency by Database", 
       x = "Amino Acid", 
       y = "Frequency") +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45,hjust = 1,size = 11),
    axis.text.y = element_text(size = 11),
    axis.ticks = element_line(),
    legend.position = "top",
    legend.title = element_text(size = 8),
    panel.border = element_rect(colour = "black",linewidth = 0.6,fill=NA),
    panel.grid = element_blank())+
  scale_fill_manual(values = colors_AA )

print(p3_freq)




# ============================================================
# physicochemical properties analysis for Fig.1F,1G; Fig.S1D,1E
# ============================================================

library(tidyverse)
library(ggplot2)
library(ggridges)
library(patchwork)
library(scales)


prop_dir <- "C:/Users/taoch/Desktop/632751_clusters_文章/Fig_2_homology/property/property"

read_prop <- function(file, db_name) {
  dat <- read.csv(
    file.path(prop_dir, file),
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
  dat$Database <- db_name
  return(dat)
}

AMP_public_database <- read_prop(
  "new_AMP_public_database_final_all_properties.csv",
  "AMP public datasets"
)

AMPSphere <- read_prop(
  "AMPSphere_final_all_properties.csv",
  "AMPSphere"
)

AEPs <- read_prop(
  "AEPs_final_all_properties.csv",
  "AEPs"
)

U18AMPdb <- read_prop(
  "U18AMPdb_final_all_properties.csv",
  "U18AMPdb"
)


combined_data <- bind_rows(
  U18AMPdb,
  AMPSphere,
  AMP_public_database,
  AEPs
)

write.csv(combined_data,"C:/Users/taoch/Desktop/632751_clusters/Fig_2_homology/R_code/for_AMPdatabase/combined_data_properity_for_AMPdatabase.csv",row.names = FALSE)


plot_properties <- c(
  "Length",
  "Charge",
  "pI",
  "BomanInd",
  "Hydrophobicity_H",
  "HydrophobicMoment_uH"
)


missing_cols <- setdiff(c("Database", plot_properties), colnames(combined_data))

if (length(missing_cols) > 0) {
  stop(
    paste0(
      "The following does not exist in combined_data. Please check the column names：",
      paste(missing_cols, collapse = ", ")
    )
  )
}



df_long <- combined_data %>%
  select(all_of(c("Database", plot_properties))) %>%
  pivot_longer(
    cols = all_of(plot_properties),
    names_to = "Property",
    values_to = "Value"
  ) %>%
  mutate(
    Value = suppressWarnings(as.numeric(Value)),
    Property = factor(Property, levels = plot_properties)
  ) %>%
  filter(!is.na(Value), is.finite(Value))


property_labels <- c(
  "Length" = "Length",
  "MW" = "MW",
  "Charge" = "Charge",
  "ChargeDensity" = "Charge density",
  "pI" = "pI",
  "InstabilityInd" = "Instability index",
  "Aromaticity" = "Aromaticity",
  "AliphaticInd" = "Aliphatic index",
  "BomanInd" = "Boman index",
  "HydrophRatio" = "Hydrophobic ratio",
  "Hydrophobicity_H" = "Hydrophobicity",
  "HydrophobicMoment_uH" = "Hydrophobic moment"
)


database_colors <- c(
  "U18AMPdb" = "#AE1E24",
  
  # AMP 库
  "AMPSphere" = "#0F976F",
  "AMP public datasets" = "#BDCCB5",
  "AEPs" = "#5f8a8b"
)


make_plot_df <- function(dat, group_cols = "Database", max_n = 50000,
                         q_low = 0.01, q_high = 0.99) {
  
  required_cols <- c(group_cols, "Property", "Value")
  missing_cols <- setdiff(required_cols, colnames(dat))
  
  if (length(missing_cols) > 0) {
    stop(
      paste0(
        "The following columns are missing: ",
        paste(missing_cols, collapse = ", ")
      )
    )
  }
  
  dat2 <- dat %>%
    filter(!is.na(Value), is.finite(Value)) %>%
    group_by(Property) %>%
    mutate(
      xmin_plot = quantile(Value, q_low, na.rm = TRUE),
      xmax_plot = quantile(Value, q_high, na.rm = TRUE)
    ) %>%
    ungroup() %>%
    filter(Value >= xmin_plot, Value <= xmax_plot) %>%
    select(-xmin_plot, -xmax_plot)
  
  dat2 <- dat2 %>%
    group_by(across(all_of(c(group_cols, "Property")))) %>%
    group_modify(~ {
      if (nrow(.x) > max_n) {
        dplyr::slice_sample(.x, n = max_n)
      } else {
        .x
      }
    }) %>%
    ungroup()
  
  return(dat2)
}

compare_dbs <- setdiff(unique(df_long$Database), "U18AMPdb")

wilcox_results <- map_dfr(compare_dbs, function(db) {
  
  map_dfr(plot_properties, function(prop) {
    
    x <- df_long %>%
      filter(Database == "U18AMPdb", Property == prop) %>%
      pull(Value)
    
    y <- df_long %>%
      filter(Database == db, Property == prop) %>%
      pull(Value)
    
    x <- x[is.finite(x)]
    y <- y[is.finite(y)]
    
    if (length(x) < 2 | length(y) < 2) {
      return(tibble(
        Property = prop,
        Comparison = paste0("U18AMPdb vs ", db),
        Database_ref = "U18AMPdb",
        Database_compared = db,
        n_U18AMPdb = length(x),
        n_compared = length(y),
        median_U18AMPdb = median(x, na.rm = TRUE),
        median_compared = median(y, na.rm = TRUE),
        delta_median = median(x, na.rm = TRUE) - median(y, na.rm = TRUE),
        p_value = NA_real_
      ))
    }
    
    test <- wilcox.test(
      x,
      y,
      alternative = "two.sided",
      exact = FALSE
    )
    
    tibble(
      Property = prop,
      Comparison = paste0("U18AMPdb vs ", db),
      Database_ref = "U18AMPdb",
      Database_compared = db,
      n_U18AMPdb = length(x),
      n_compared = length(y),
      median_U18AMPdb = median(x, na.rm = TRUE),
      median_compared = median(y, na.rm = TRUE),
      delta_median = median(x, na.rm = TRUE) - median(y, na.rm = TRUE),
      p_value = test$p.value
    )
  })
}) %>%
  group_by(Property) %>%  ##```r

# Wilcoxon test: U18AMPdb vs each external AMP databasewith BH correction
compare_dbs <- setdiff(unique(df_long$Database), "U18AMPdb")


wilcox_results <- map_dfr(compare_dbs, function(db) {
  
  map_dfr(plot_properties, function(prop) {
    
    x <- df_long %>%
      filter(Database == "U18AMPdb", Property == prop) %>%
      pull(Value)
    
    y <- df_long %>%
      filter(Database == db, Property == prop) %>%
      pull(Value)
    
    x <- x[is.finite(x)]
    y <- y[is.finite(y)]
    
    if (length(x) < 2 | length(y) < 2) {
      return(tibble(
        Property = prop,
        Comparison = paste0("U18AMPdb vs ", db),
        Database_ref = "U18AMPdb",
        Database_compared = db,
        n_U18AMPdb = length(x),
        n_compared = length(y),
        median_U18AMPdb = median(x, na.rm = TRUE),
        median_compared = median(y, na.rm = TRUE),
        delta_median = median(x, na.rm = TRUE) - median(y, na.rm = TRUE),
        p_value = NA_real_
      ))
    }
    
    test <- wilcox.test(
      x,
      y,
      alternative = "two.sided",
      exact = FALSE
    )
    
    tibble(
      Property = prop,
      Comparison = paste0("U18AMPdb vs ", db),
      Database_ref = "U18AMPdb",
      Database_compared = db,
      n_U18AMPdb = length(x),
      n_compared = length(y),
      median_U18AMPdb = median(x, na.rm = TRUE),
      median_compared = median(y, na.rm = TRUE),
      delta_median = median(x, na.rm = TRUE) - median(y, na.rm = TRUE),
      p_value = test$p.value
    )
  })
}) %>%
  group_by(Property) %>%  ##每个Property内部对 3 个比较做 BH 校正
  mutate(
    p_adj_BH = p.adjust(p_value, method = "BH"),
    significance = case_when(
      is.na(p_adj_BH) ~ "NA",
      p_adj_BH < 0.001 ~ "***",
      p_adj_BH < 0.01  ~ "**",
      p_adj_BH < 0.05  ~ "*",
      TRUE ~ "ns"
    ),
    direction = case_when(
      delta_median > 0 ~ "Higher in U18AMPdb",
      delta_median < 0 ~ "Lower in U18AMPdb",
      TRUE ~ "No median difference"
    )
  ) %>%
  ungroup()


print(wilcox_results)

  mutate(
    p_adj_BH = p.adjust(p_value, method = "BH"),
    significance = case_when(
      is.na(p_adj_BH) ~ "NA",
      p_adj_BH < 0.001 ~ "***",
      p_adj_BH < 0.01  ~ "**",
      p_adj_BH < 0.05  ~ "*",
      TRUE ~ "ns"
    ),
    direction = case_when(
      delta_median > 0 ~ "Higher in U18AMPdb",
      delta_median < 0 ~ "Lower in U18AMPdb",
      TRUE ~ "No median difference"
    )
  ) %>%
  ungroup()


print(wilcox_results)


write.csv(
  wilcox_results,
  file = "C:/Users/taoch/Desktop/632751_clusters_文章/Fig_2_homology/R_code/for_AMPdatabase/U18AMPdb_vs_AMP_databases_wilcox_BH.csv",
  row.names = FALSE
)



u18_median <- df_long %>%
  filter(Database == "U18AMPdb") %>%
  group_by(Property) %>%
  summarise(
    U18_median = median(Value, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(
    Property = factor(Property, levels = plot_properties)
  )

if (nrow(u18_median) == 0) {
  stop("没有找到 U18AMPdb 数据，请检查 Database 名称是否为 U18AMPdb。")
}


db_order_top_to_bottom <- c(
  "U18AMPdb",
  "AMPSphere",
  "AMP public datasets",
  "AEPs"
)

db_order_present <- db_order_top_to_bottom[
  db_order_top_to_bottom %in% unique(as.character(df_long$Database))
]

df_detail <- df_long %>%
  filter(Database %in% db_order_present)

df_detail_plot <- make_plot_df(
  df_detail,
  group_cols = "Database",
  max_n = 50000
)

df_detail_plot$Database <- factor(
  df_detail_plot$Database,
  levels = rev(db_order_present)
)

df_detail_plot <- df_detail_plot %>%
  mutate(
    Outline = if_else(as.character(Database) == "U18AMPdb", "U18AMPdb", "Others"),
    Ridge_alpha = if_else(as.character(Database) == "U18AMPdb", "U18AMPdb", "Others")
  )

database_label <- c(
  "U18AMPdb" = "18AMPdb",
  "AMPSphere" = "AMPSphere",
  "AEPs" = "AEPs",
  "AMP public datasets" = "AMP public datasets"
)

P_detail <- ggplot(
  df_detail_plot,
  aes(x = Value, y = Database, fill = Database)
) +
  geom_density_ridges(
    aes(color = Outline, alpha = Ridge_alpha),
    scale = 1.05,
    linewidth = 0.28,
    quantile_lines = TRUE,
    quantiles = 2,
    rel_min_height = 0.01
  ) +
  geom_vline(
    data = u18_median,
    aes(xintercept = U18_median),
    inherit.aes = FALSE,
    color = "#AE1E24",
    linetype = "dashed",
    linewidth = 0.45,
    alpha = 0.9
  ) +
  scale_fill_manual(
    values = database_colors,
    breaks = db_order_present,
    labels = database_label[db_order_present]
  ) +
  scale_color_manual(
    values = c(
      "U18AMPdb" = "black",
      "Others" = "white"
    ),
    guide = "none"
  ) +
  scale_alpha_manual(
    values = c(
      "U18AMPdb" = 0.95,
      "Others" = 0.55
    ),
    guide = "none"
  ) +
  scale_y_discrete(labels = function(x) database_label[x]) +
  facet_wrap(
    ~Property,
    scales = "free_x",
    ncol = 3,
    labeller = labeller(Property = property_labels)
  ) +
  labs(
    x = "Value",
    y = NULL,
    fill = "Database"
  ) +
  theme_ridges() +
  theme(
    strip.text = element_text(face = "bold", size = 13),
    strip.background = element_rect(fill = "grey85", color = NA),
    axis.text.x = element_text(size = 10),
    axis.text.y = element_text(size = 10),
    axis.ticks = element_line(),
    panel.border = element_rect(colour = "black", linewidth = 0.5, fill = NA),
    panel.grid = element_blank(),
    legend.position = "bottom",
    legend.title = element_text(face = "bold", size = 11),
    legend.text = element_text(size = 9),
    plot.title = element_text(face = "bold", size = 15),
    plot.subtitle = element_text(size = 11)
  )

print(P_detail)


#plot_sub_properties
plot_sub_properties <- c(
  "MW",
  "ChargeDensity",
  "InstabilityInd",
  "Aromaticity",
  "AliphaticInd",
  "HydrophRatio"
)


missing_cols <- setdiff(c("Database", plot_sub_properties ), colnames(combined_data))

if (length(missing_cols) > 0) {
  stop(
    paste0(
      "The following does not exist in combined_data：",
      paste(missing_cols, collapse = ", ")
    )
  )
}


df_long_sub <- combined_data %>%
  select(all_of(c("Database", plot_sub_properties ))) %>%
  pivot_longer(
    cols = all_of(plot_sub_properties ),
    names_to = "Property",
    values_to = "Value"
  ) %>%
  mutate(
    Value = suppressWarnings(as.numeric(Value)),
    Property = factor(Property, levels = plot_sub_properties )
  ) %>%
  filter(!is.na(Value), is.finite(Value))



property_labels <- c(
  "Length" = "Length",
  "MW" = "MW",
  "Charge" = "Charge",
  "ChargeDensity" = "Charge density",
  "pI" = "pI",
  "InstabilityInd" = "Instability index",
  "Aromaticity" = "Aromaticity",
  "AliphaticInd" = "Aliphatic index",
  "BomanInd" = "Boman index",
  "HydrophRatio" = "Hydrophobic ratio",
  "Hydrophobicity_H" = "Hydrophobicity",
  "HydrophobicMoment_uH" = "Hydrophobic moment"
)


database_colors <- c(
  "U18AMPdb" = "#AE1E24",
  
  # AMP datasets
  "AMPSphere" = "#0F976F",
  "AMP public datasets" = "#BDCCB5",
  "AEPs" = "#5f8a8b"
)



make_plot_df <- function(dat, group_cols = "Database", max_n = 50000,
                         q_low = 0.01, q_high = 0.99) {
  
  required_cols <- c(group_cols, "Property", "Value")
  missing_cols <- setdiff(required_cols, colnames(dat))
  
  if (length(missing_cols) > 0) {
    stop(
      paste0(
        "The following columns are missing: ",
        paste(missing_cols, collapse = ", ")
      )
    )
  }
  

  dat2 <- dat %>%
    filter(!is.na(Value), is.finite(Value)) %>%
    group_by(Property) %>%
    mutate(
      xmin_plot = quantile(Value, q_low, na.rm = TRUE),
      xmax_plot = quantile(Value, q_high, na.rm = TRUE)
    ) %>%
    ungroup() %>%
    filter(Value >= xmin_plot, Value <= xmax_plot) %>%
    select(-xmin_plot, -xmax_plot)
  
  dat2 <- dat2 %>%
    group_by(across(all_of(c(group_cols, "Property")))) %>%
    group_modify(~ {
      if (nrow(.x) > max_n) {
        dplyr::slice_sample(.x, n = max_n)
      } else {
        .x
      }
    }) %>%
    ungroup()
  
  return(dat2)
}


u18_median <- df_long_sub %>%
  filter(Database == "U18AMPdb") %>%
  group_by(Property) %>%
  summarise(
    U18_median = median(Value, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(
    Property = factor(Property, levels = plot_sub_properties )
  )

if (nrow(u18_median) == 0) {
  stop("No U18AMPdb data was found")
}


db_order_top_to_bottom <- c(
  "U18AMPdb",
  "AMPSphere",
  "AMP public datasets",
  "AEPs"
)

db_order_present <- db_order_top_to_bottom[
  db_order_top_to_bottom %in% unique(as.character(df_long$Database))
]

df_detail <- df_long_sub %>%
  filter(Database %in% db_order_present)

df_detail_plot <- make_plot_df(
  df_detail,
  group_cols = "Database",
  max_n = 50000
)

df_detail_plot$Database <- factor(
  df_detail_plot$Database,
  levels = rev(db_order_present)
)

df_detail_plot <- df_detail_plot %>%
  mutate(
    Outline = if_else(as.character(Database) == "U18AMPdb", "U18AMPdb", "Others"),
    Ridge_alpha = if_else(as.character(Database) == "U18AMPdb", "U18AMPdb", "Others")
  )

database_label <- c(
  "U18AMPdb" = "18AMPdb",
  "AMPSphere" = "AMPSphere",
  "AEPs" = "AEPs",
  "AMP public datasets" = "AMP public datasets"
)

P_detail_sub <- ggplot(
  df_detail_plot,
  aes(x = Value, y = Database, fill = Database)
) +
  geom_density_ridges(
    aes(color = Outline, alpha = Ridge_alpha),
    scale = 1.05,
    linewidth = 0.28,
    quantile_lines = TRUE,
    quantiles = 2,
    rel_min_height = 0.01
  ) +
  geom_vline(
    data = u18_median,
    aes(xintercept = U18_median),
    inherit.aes = FALSE,
    color = "#AE1E24",
    linetype = "dashed",
    linewidth = 0.45,
    alpha = 0.9
  ) +
  scale_fill_manual(
    values = database_colors,
    breaks = db_order_present,
    labels = database_label[db_order_present]
  ) +
  scale_color_manual(
    values = c(
      "U18AMPdb" = "black",
      "Others" = "white"
    ),
    guide = "none"
  ) +
  scale_alpha_manual(
    values = c(
      "U18AMPdb" = 0.95,
      "Others" = 0.55
    ),
    guide = "none"
  ) +
  scale_y_discrete(labels = function(x) database_label[x]) +
  facet_wrap(
    ~Property,
    scales = "free_x",
    ncol = 3,
    labeller = labeller(Property = property_labels)
  ) +
  labs(
    x = "Value",
    y = NULL,
    fill = "Database"
  ) +
  theme_ridges() +
  theme(
    strip.text = element_text(face = "bold", size = 13),
    strip.background = element_rect(fill = "grey85", color = NA),
    axis.text.x = element_text(size = 10),
    axis.text.y = element_text(size = 10),
    axis.ticks = element_line(),
    panel.border = element_rect(colour = "black", linewidth = 0.5, fill = NA),
    panel.grid = element_blank(),
    legend.position = "bottom",
    legend.title = element_text(face = "bold", size = 11),
    legend.text = element_text(size = 9),
    plot.title = element_text(face = "bold", size = 15),
    plot.subtitle = element_text(size = 11)
  )

print(P_detail_sub)
