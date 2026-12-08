# ============================================================
#Body-site distribution of U18AMPdb for Fig.3A-B; Fig.S3A-C
# ============================================================
##log scale for Fig.S3A

library(ggplot2)
library(dplyr)
library(tidyverse)
sizes <- read.csv("C:/Users/taoch/Desktop/632751_clusters/Fig_3AB/linux_data/632751_cluster_summary.csv")

# 1.log scale for Fig.S3A
ggplot(sizes, aes(x = AMP_counts)) +
  geom_histogram(bins = 50, fill = "#a30543") +
  scale_x_log10() +
  labs(x = "Number of AMPs (log10 scale)",
       y = "Count of AMP clusters") +
  theme_minimal()+
  theme(panel.border = element_rect(colour = "black",linewidth=0.5),
        axis.text.y = element_text(size=12, colour = "black"),
        axis.text.x = element_text(size=12, colour = "black"),
        panel.grid = element_blank())



# 2. Cumulative distribution for Fig.S3B
sizes_sorted <- sizes %>%
  arrange(desc(AMP_counts)) %>%
  mutate(
    cumsum = cumsum(AMP_counts),
    cumprop = cumsum / sum(AMP_counts),
    rank = row_number()  
  )

idx75 <- which(sizes_sorted$cumprop >= 0.75)[1]
cat("Top", idx75, "clusters cover 75% of all sequences\n")
##Top 66503 clusters cover 75% of all sequences

ggplot(sizes_sorted, aes(x = rank, y = cumprop)) +  
  geom_line(color = "#4DB6AC") +
  geom_vline(xintercept = idx75, linetype = "dashed", color = "red") +
  labs(
    x = "Cluster Rank (largest first)",
    y = "Cumulative Proportion of Sequences"
  ) +
  theme_minimal()


ggplot(sizes_sorted, aes(x = rank, y = cumprop)) +
  geom_line(color = "#4DB6AC") +
  geom_vline(xintercept = idx75, linetype = "dashed", color = "red") +
  geom_point(data = sizes_sorted[idx75, ], aes(x = rank, y = cumprop), 
             color = "red", size = 2) +
  annotate("text", x = idx75, y = 0.82, label = paste("Top", idx75), 
           color = "red", hjust = 0) +
  labs(
    x = " AMP cluster rank (largest first)",
    y = "Cumulative proportion of AMPs"
  ) +
  theme_minimal()+
  theme(
    axis.text.x = element_text(angle = 0, hjust = 0.5,size = 10),
    axis.text.y = element_text(size = 10),
    axis.ticks = element_line(),
    legend.position = "right",
    legend.title = element_text(size = 12),
    panel.border = element_rect(colour = "black",linewidth = 0.6,fill=NA),
    panel.grid = element_blank(),
  )

##6*4


# 3. Top-50 AMP clusters for Fig.S3C
top50 <- sizes_sorted[1:50, ]

ggplot(top50, aes(x = reorder(U18AMPdb_name, AMP_counts), y = AMP_counts)) +
  geom_col(fill = "#4DB6AC") +
  coord_flip() +
  labs(title = "Top 50 largest AMP clusters",
       x= "AMP cluster",
       y = "Number of AMPs") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))+
  theme(
    legend.position = "right",
    legend.title = element_text(size = 12),
    panel.border = element_rect(colour = "black",linewidth = 0.6,fill=NA),
    panel.grid = element_blank(),
  )



#4 Log-logarithmic scatter plot (power-law distribution) for Fig.3B
library(ggplot2)

ggplot(sizes_sorted, aes(x = log(rank), y = log(AMP_counts))) +
  geom_point(alpha = 0.6, color = "#4DB6AC") +
  geom_smooth(method = "lm", se = FALSE, color = "#a30543") +
  annotate(
    "text",
    x = Inf,
    y = Inf,
    label = paste0("α = ", round(alpha, 2)),
    hjust = 1.1,
    vjust = 1.5,
    size = 5
  ) +
  labs(
    x = "Log (Rank of AMP clusters)",
    y = "Log (AMPs counts)"
  ) +
  theme_minimal()+
  theme(panel.border = element_rect(colour = "black",linewidth=0.5))


model <- lm(log(AMP_counts) ~ log(rank), data = sizes_sorted)
alpha <- abs(coef(model)[2])  # 斜率的绝对值
cat("Power law exponent α =", round(alpha, 2), "\n")
#α = 1.24

write.csv(sizes_sorted,"C:/Users/taoch/Desktop/632751_clusters/Fig_3AB/linux_data/632751_cluster_summary_source_data.csv")


#5 UpSet plot for Fig.3A
library(tidyverse)
library(UpSetR)
library(cowplot)
library(grid)
library(gridExtra) 


df <- read.csv("C:/Users/taoch/Desktop/632751_clusters/Fig_3AB/linux_data/632751_cluster_body_site_multisite.csv")
head(df)


upset_data <- df%>%
  select(cluster_id, body_site) %>%
  distinct() %>%
  mutate(value = TRUE) %>%
  pivot_wider(names_from = body_site, values_from = value, values_fill = FALSE) %>%
  column_to_rownames("cluster_id")


df_binary <- upset_data %>%
  mutate(across(everything(), ~ ifelse(. == TRUE, 1, 0)))


p1 <- UpSetR::upset (
  df_binary,
  nsets = 5,
  order.by = "freq", 
  # 1. 设置X轴顺序：milk, nasal, oral, skin, gut
  sets = c("milk", "nasal", "oral", "skin", "gut"),  
  keep.order = TRUE, 
  decreasing = TRUE,
  mb.ratio = c(0.7, 0.3), 
  number.angles = 20,
  point.size = 3, 
  line.size = 1, 
  mainbar.y.label = "Number of AMP clusters", 
  sets.x.label = "Body site", 
  main.bar.color="#299d8f",
  matrix.color = "#274753",
  sets.bar.color = c("#16058b", "#8ab07c", "#e66d50", "#4DB6AC", "#a30543"),  
  text.scale = c(1.25, 1.25, 1.25, 1.25, 1.25, 1) 
)
print(p1)


p2 <- UpSetR::upset(
  df_binary,
  nsets = 5,
  order.by = "freq",
  sets = c("gut", "skin", "oral", "nasal","milk"),
  keep.order = TRUE, 
  decreasing = TRUE,
  
  # 可视化参数
  mb.ratio = c(0.7, 0.3),
  number.angles = 20,
  point.size = 3,
  line.size = 1,
  mainbar.y.label = "Number of AMP clusters",
  sets.x.label = "Site-specific AMP clusters",
  main.bar.color = "#299d8f",
  matrix.color = "#274753",
  

  sets.bar.color = c("#a30543","#4DB6AC","#e66d50","#8ab07c","#16058b"),
  queries = list(
    list(query = intersects, params = list("milk"), color = "#16058b", active = FALSE),
    list(query = intersects, params = list("nasal"), color = "#8ab07c", active = FALSE),
    list(query = intersects, params = list("oral"), color = "#e66d50", active = FALSE),
    list(query = intersects, params = list("skin"), color = "#4DB6AC", active = FALSE),
    list(query = intersects, params = list("gut"), color = "#a30543", active = FALSE)
  ),
  
  text.scale = c(1.25, 1.25, 1.25, 1.25, 1.25, 1)
)
print(p2)





# ============================================================
# prevalence and mean abundance of U18AMPdb for Fig.3C;Fig.S4
# ============================================================
#Scatter_plot 

library(tidyverse)

stats <- read.csv(
  "/mnt/data/project/amp/R_new_for_632751cluster/coverM/all_11958sample/all_11958sample_stats_with_U18AMPdb_name.csv",
  check.names = FALSE
)

out_dir <- "/mnt/data/project/amp/R_new_for_632751cluster/coverM/all_11958sample"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)


site_order <- c("milk", "nasal", "oral", "skin", "gut")

plot_data <- stats %>%
  mutate(
    body_site = str_extract(Cluster_name, "_(gut|skin|oral|nasal|milk)$"),
    body_site = str_remove(body_site, "^_"),
    body_site = replace_na(body_site, "unknown")
  ) %>%
  filter(body_site != "unknown") %>%
  mutate(
    body_site = factor(body_site, levels = site_order)
  )

print(table(plot_data$body_site))

p2_coverm_all_11958sample_Scatter_plot <- ggplot(
  plot_data,
  aes(
    x = prevalence,
    y = log10_mean_abundance,
    color = body_site
  )
) +
  geom_point(alpha = 0.8, size = 1.5) +
  scale_x_continuous(
    limits = c(0, 1),
    breaks = seq(0, 1, by = 0.2)
  ) +
  scale_y_continuous(
    limits = c(0, 6),
    breaks = seq(0, 6, by = 2)
  ) +
  labs(
    x = "Prevalence (proportion of samples with >0 abundance)",
    y = "Mean abundance (log10(rpkm + 1))",
    color = "Niche of representative"
  ) +
  theme_minimal() +
  scale_color_manual(
    breaks = site_order,
    values = c(
      milk  = "#16058b",
      nasal = "#8ab07c",
      oral  = "#e66d50",
      skin  = "#4DB6AC",
      gut   = "#a30543"
    )
  ) +
  theme(
    axis.ticks = element_line(),
    axis.title = element_text(size = 14, face = "bold"),
    axis.text = element_text(size = 14),
    legend.title = element_text(size = 14, face = "bold"),
    legend.text = element_text(size = 14),
    plot.title = element_text(size = 16, hjust = 0.5, face = "bold"),
    panel.grid = element_blank(),
    panel.border = element_rect(colour = "black", linewidth = 1),
    axis.line = element_blank()
  )

ggsave(
  file.path(out_dir, "p2_coverm_all_11958sample_Scatter_plot.png"),
  plot = p2_coverm_all_11958sample_Scatter_plot,
  width = 10,
  height = 8,
  units = "in"
)




#bar_plot
library(tidyverse)

stats <- read.csv(
  "/mnt/data/project/amp/R_new_for_632751cluster/coverM/all_11958sample/all_11958sample_stats_with_U18AMPdb_name.csv",
  check.names = FALSE
)

out_dir <- "/mnt/data/project/amp/R_new_for_632751cluster/coverM/all_11958sample"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

top_n <- 50

plot_data <- stats %>%
  arrange(desc(prevalence)) %>%
  slice_head(n = top_n) %>%
  mutate(
    Contig = factor(Contig, levels = rev(Contig))
  )

scale_factor <- 6  

p1_coverm_all_11958sample_bar <- ggplot(
  plot_data,
  aes(x = Contig)
) +
  geom_col(
    aes(y = log10_mean_abundance),
    fill = "#274753",
    alpha = 0.8
  ) +
  geom_line(
    aes(y = prevalence * scale_factor),  
    group = 1,
    color = "lightblue",
    linewidth = 0.8
  ) +
  geom_point(
    aes(y = prevalence * scale_factor),
    color = "lightblue",
    size = 2
  ) +
  scale_y_continuous(
    limits = c(0, 6),
    breaks = seq(0, 6, by = 2),
    name = "Mean abundance (log10(RPKM + 1), bar)",
    sec.axis = sec_axis(
      ~ . / scale_factor,                              
      name = "Prevalence (line)",
      breaks = seq(0, 1, by = 0.2)
    )
  ) +
  labs(
    x = "AMP cluster",
    title = paste("Top", top_n, "high-prevalence AMP clusters in all samples (N = 11958)")
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 12),
    axis.text.y = element_text(size = 12),
    axis.title = element_text(size = 14, face = "bold"),
    plot.title = element_text(size = 16, hjust = 0.5, face = "bold"),
    panel.grid.major.x = element_blank()
  ) +
  coord_flip()


ggsave(
  file.path(out_dir, "p1_coverm_all_11958sample_bar.pdf"),
  plot = p1_coverm_all_11958sample_bar,
  width = 10,
  height = 8,
  units = "in"
)






# ============================================================
# specialist and generalist AMP clusters for Fig.3D-E;Fig.S5A-B
# ============================================================

library(tidyverse)
library(ComplexHeatmap)
library(circlize)
library(grid)
library(dplyr)

df <- read.csv("C:/Users/taoch/Desktop/632751_clusters/Fig_3DE/linux_data/632751_cluster_prev_meanabudance.csv")
sites <- c(
  "prev_gut",
  "prev_milk",
  "prev_nasal",
  "prev_oral",
  "prev_skin"
) 

df_sel <- df %>%filter(df$n_sites == 5)
thresholds <- seq(0, 0.5, by = 0.05)
results <- map_dfr(thresholds, function(thresh) {
  sub_df <- df_sel[, sites]
  min_vals <- apply(sub_df, 1, min, na.rm = TRUE)
  is_match <- min_vals > thresh
  is_match[is.na(is_match)] <- FALSE 
  tibble(threshold = thresh, count = sum(is_match))
})

p_gen <- ggplot(results, aes(x = threshold, y = count)) +
  geom_line(color = "#2C3E50", linewidth = 1.5) + # 绿色代表通用菌
  geom_point(color = "#7BC0CD", size = 4) +
  geom_text(aes(label = scales::comma(count)), vjust = -1.5, hjust = 0.5, size = 4, fontface = "bold") +
  scale_x_continuous(breaks = thresholds, labels = scales::percent_format()) +
  scale_y_continuous(labels = scales::comma_format()) +
  labs(
    title = "Sensitivity Analysis: Threshold vs.Generalist Count",
    x = "Prevalence Threshold (Minimum for each site)",
    y = "Number of Generalists (n_sites = 5)"
  ) +
  theme_minimal(base_size = 13) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5),
    plot.subtitle = element_text(hjust = 0.5, color = "gray40"),
    panel.grid.minor = element_blank(),
    axis.text.x = element_text(angle = 45, hjust = 1),
    panel.border = element_rect(colour = "black",linewidth = 0.6,fill=NA)
  )

print(p_gen)
write.csv(results,"C:/Users/taoch/Desktop/632751_clusters/Fig_3DE/R_code/generalist/generalist_阈值.csv")



df <- df %>%filter(df$n_sites == 5)

fixed_thresh_gen <- 0.1

sub_df <- df[, sites]
min_vals <- apply(sub_df, 1, min, na.rm = TRUE)
cond_all_high <- min_vals >= fixed_thresh_gen
keep_rows_gen <- cond_all_high
df_filter_gen <- df[keep_rows_gen, ]
df_filter_gen <- if (nrow(df_filter_gen) > 0) {
  mean_vals <- rowMeans(df_filter_gen[, sites], na.rm = TRUE)
  df_final_gen <- df_filter_gen %>%
    mutate(
      class = "generalist",            # 定义类别
      mean_prevalence = mean_vals      # 记录平均值 (用于排序参考)
    ) %>%
    arrange(desc(mean_prevalence))     # 按平均丰度降序排列
}

# Top 40 选取40
Top_40_generalist <-df_filter_gen %>%
  slice_head(n = 40) %>%
  mutate(U18AMPdb_name = factor(U18AMPdb_name, levels = rev(U18AMPdb_name))) # 逆序排列，让最大值在最上面

write.csv(Top_40_generalist,"C:/Users/taoch/Desktop/632751_clusters/Fig_3DE/R_code/generalist/Top_40_generalist.csv")
write.csv(df_filter_gen,"C:/Users/taoch/Desktop/632751_clusters/Fig_3DE/R_code/generalist/df_filter_gen.csv")


##for tree
library(phangorn)  
library(ape) 
seqs <- read.FASTA("C:/Users/taoch/Desktop/632751_clusters/Fig_3DE/R_code/generalist/generalist_top40_amp_40_aligned.fasta", type = "AA") 
cat(paste("成功读取", length(seqs), "条序列\n"))
cat(paste("序列长度示例:", nchar(seqs[[1]]), "\n")) 
seqs_phy <- phyDat(seqs, type = "AA")
class(seqs_phy)
dm  <- dist.ml(seqs_phy)
treeUPGMA  <- upgma(dm)
plot(treeUPGMA, main="UPGMA")  
#treeNJ  <- NJ(dm) ##UPGMA
#plot(treeNJ, "unrooted", main="NJ")
tree_phylo <- as.phylo(treeUPGMA)


plot(treeUPGMA)
p <- get("last_plot.phylo", envir = .PlotPhyloEnv)
amp_order <- treeUPGMA$tip.label[order(p$yy)]
amp_order
write.table(
  amp_order,
  "C:/Users/taoch/Desktop/632751_clusters/Fig_3DE/R_code/generalist/AMP_plot_order.txt",
  row.names = FALSE,
  col.names = FALSE,
  quote = FALSE
)



# Niche of Representative
df_top40_niche <- read.csv("C:/Users/taoch/Desktop/632751_clusters/Fig_3DE/R_code/generalist/Top_40_generalist.csv")
amp_order <- read.table(
  "C:/Users/taoch/Desktop/632751_clusters/Fig_3DE/R_code/generalist/AMP_plot_order.txt",
  stringsAsFactors = FALSE
)[,1]

cluster_summary <- read.csv("C:/Users/taoch/Desktop/632751_clusters/Supplementary_data/Supplementary Data 4_632751_cluster_summary.csv")
cluster_summary_sel <-cluster_summary%>% 
  select(Cluster_name,Cluster_body_site,U18AMPdb_name)

df_top40_niche <- df_top40_niche%>% 
  left_join(cluster_summary_sel,
            by = "U18AMPdb_name")

df_top40_niche_order <- df_top40_niche %>%
  mutate(U18AMPdb_name = factor(U18AMPdb_name, levels = amp_order)) %>%  
  arrange(U18AMPdb_name)                                        

niche_colors <- c(
  "gut"   = "#a30543",  
  "skin"  = "#4DB6AC",  
  "oral"  = "#e66d50",  
  "nasal" = "#8ab07c",  
  "milk"  = "#16058b"   
)

p4 <- ggplot(df_top40_niche_order, aes(x = 1, y = U18AMPdb_name, fill = Cluster_body_site,alpha=0.5)) +
  geom_tile(color = "white", width = 0.4, height = 0.8) + 
  scale_fill_manual(values = niche_colors, name = "Niche") + 
  theme_minimal(base_size = 12) +
  theme(
    axis.text.x = element_blank(),      
    axis.ticks.x = element_blank(),     
    axis.title.x = element_blank(),     
    axis.title.y = element_blank(),     
    panel.grid = element_blank(),       
    legend.position = "right",          
    plot.margin = margin(5, 10, 5, 5) 
  ) +
  labs(title = "AMP Niche Distribution")

write.csv(df_top40_niche_order,"C:/Users/taoch/Desktop/632751_clusters/Fig_3DE/R_code/generalist/df_top40_niche_order.csv")

print(p4)



# proportion of niche
df_proportion_top_40 <- read.csv("C:/Users/taoch/Desktop/632751_clusters/Fig_3DE/R_code/generalist/df_top40_niche_order.csv")
##sample_n
df_proportion_40_true <-df_proportion_top_40%>%
  select(U18AMPdb_name, starts_with("prop_")) %>%
  pivot_longer(
    cols = -U18AMPdb_name,          
    names_to = "site_code",  
    values_to = "prop_samples" 
  ) %>%
  mutate(
    site = case_when(
      site_code == "prop_gut" ~ "Gut",
      site_code == "prop_breastmilk" ~ "Breastmilk",
      site_code == "prop_nasal" ~ "Nasal",
      site_code == "prop_oral" ~ "Oral",
      site_code == "prop_skin" ~ "Skin"
    ),
    site = factor(site, levels = rev(c("Breastmilk", "Nasal", "Oral", "Skin","Gut"))),
    U18AMPdb_name = factor(U18AMPdb_name, levels = amp_order)
  )

my_colors <- c(
  "Gut"   = "#a30543",  
  "Skin"  = "#4DB6AC", 
  "Oral"  = "#e66d50", 
  "Nasal" = "#8ab07c",  
  "Breastmilk"  = "#16058b"   
)


p1 <- ggplot(df_proportion_40_true, aes(x = prop_samples, y =U18AMPdb_name , fill = site)) +
  geom_bar(stat = "identity", position = "stack", width = 0.8, alpha = 0.6) +
  scale_fill_manual(values = my_colors) +
  theme_minimal(base_size = 10) +
  theme(
    panel.grid = element_blank(),
    axis.line = element_line(color = "black"), 
    axis.ticks.y =element_blank(),
    axis.ticks.x =element_line(color = "black"),
    axis.title.y = element_blank(),
    axis.text.y =  element_text(size = 10),
    legend.position = "top",
    legend.title = element_text(hjust = 0.5),
    legend.box.just = "center"
  )

print(p1)
write.csv(df_proportion_40_true,"C:/Users/taoch/Desktop/632751_clusters/Fig_3DE/R_code/generalist/df_proportion_40_true.csv",row.names = FALSE)



# Mean_abundance
df_abund_top40<- read.csv("C:/Users/taoch/Desktop/632751_clusters/Fig_3DE/R_code/generalist/df_top40_niche_order.csv")


df_abund_top40 <-df_abund_top40 %>%
  select(U18AMPdb_name, starts_with("log10_mean_abundance_")) %>%
  pivot_longer(
    cols = -U18AMPdb_name,        
    names_to = "site_code", 
    values_to = "log10_mean_abundance" 
  ) %>%
  mutate(
    site = case_when(
      site_code == "log10_mean_abundance_gut" ~ "Gut",
      site_code == "log10_mean_abundance_milk" ~ "Breastmilk",
      site_code == "log10_mean_abundance_nasal" ~ "Nasal",
      site_code == "log10_mean_abundance_oral" ~ "Oral",
      site_code == "log10_mean_abundance_skin" ~ "Skin"
    ),
    site = factor(site, levels = c("Breastmilk", "Nasal", "Oral", "Skin","Gut")),
    U18AMPdb_name = factor(U18AMPdb_name, levels = amp_order)
  )

p2 <- ggplot(df_abund_top40, aes(x = site, y = U18AMPdb_name,
                                 fill = log10_mean_abundance)) +
  geom_tile(color = "white", size = 0.1) +
  scale_fill_gradientn(
    colors = c("#2166ACFF","#4393c3ff","#92c5deff","#D1e5f0ff","#FDDBC7FF","#F4a582ff","#B83945","#D73027"),
    name = "Mean Abundance(log10(RPKM+1))",
    limits = c(0, 5),      
    breaks = seq(0, 5, by = 1))+
  theme_void() +
  theme(axis.text.x = 
          element_text(size = 10, angle = 45, hjust =1,vjust=1),
        axis.text.y = 
          element_text(size = 10),
        legend.title.position = "top",
        legend.title = element_text(vjust=0.5,hjust=0.5,color="black"),
        legend.position = "right")
print(p2)
write.csv(df_abund_top40,"C:/Users/taoch/Desktop/632751_clusters/Fig_3DE/R_code/generalist/df_abund_top40.csv",row.names = FALSE)




# prevalance_generalist
df_preval_top40 <- read.csv("C:/Users/taoch/Desktop/632751_clusters/Fig_3DE/R_code/generalist/df_top40_niche_order.csv")

my_colors <- c(
  "Gut"   = "#a30543",  
  "Skin"  = "#4DB6AC", 
  "Oral"  = "#e66d50", 
  "Nasal" = "#8ab07c",  
  "Breastmilk"  = "#16058b"  
)


##prevalance
df_preval_top40 <- df_preval_top40 %>%
  select(U18AMPdb_name, starts_with("prev_")) %>%
  pivot_longer(
    cols = -U18AMPdb_name,          
    names_to = "site_code",  
    values_to = "prevalence" 
  ) %>%
  mutate(
    site = case_when(
      site_code == "prev_gut" ~ "Gut",
      site_code == "prev_milk" ~ "Breastmilk",
      site_code == "prev_nasal" ~ "Nasal",
      site_code == "prev_oral" ~ "Oral",
      site_code == "prev_skin" ~ "Skin"
    ),
    site = factor(site, levels = c("Breastmilk", "Nasal", "Oral", "Skin","Gut")),
    U18AMPdb_name = factor(U18AMPdb_name, levels = amp_order)
  )

p3 <- ggplot(df_preval_top40, aes(x = prevalence*100, y = U18AMPdb_name, group = site)) +
  geom_line(aes(color = site), linewidth = 0.6, alpha = 0.4, orientation = "y") +
  geom_point(aes(color = site), size = 1,alpha = 0.4) +
  facet_wrap(~ site, ncol = 5, strip.position = "top") +
  scale_color_manual(values = my_colors) +
  scale_x_continuous(breaks = seq(0, 100, by = 20), limits = c(0, 100)) +
  theme_minimal(base_size = 10) +
  theme(
    panel.grid = element_blank(), 
    axis.line = element_line(color = "black"), 
    axis.ticks.x = element_line(color = "black"),
    axis.text.y =  element_text(size = 10), 
    axis.title.y = element_blank(),
    strip.background = element_rect(color = "black", fill = NA),
    strip.text = element_text(color = "black", face = "bold"),
    legend.position = "none",
  ) +
  labs(x = "Prevalence (100%)", y = "")
print(p3)
write.csv(df_abund_top40,"C:/Users/taoch/Desktop/632751_clusters/Fig_3DE/R_code/generalist/df_preval_top40.csv",row.names = FALSE)






# ============================================================
# Body-site specificity of AMP clusters in relation to bacterial community composition (Fig. S5C–E) 
# ============================================================

# partial Mantel test
library(data.table)
library(Matrix)
library(vegan)
library(ggplot2)

work_dir <- "/mnt/data/project/amp/Revised_article/partial_Mantel/partial_Mantel_11958sample_species_AMP_martix"
amp_file <- paste0(
  "/mnt/data/project/amp/coverM/all_U18AMPdb/coverm_result/new_632751/coverm_all_632751cluster_del0_11958sample_rename.tsv"
)
metadata_file <- paste0(
  "/mnt/data/project/amp/Revised_article/partial_Mantel/Sample_body_site.csv"
)
bacteria_files <- paste0(
  "/mnt/data/project/amp/metaphlan/metaphlan_v426/all_RA_5625species_11958samples.tsv"
)
output_dir <- file.path(work_dir, "partial_Mantel_6000sample_results")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

random_seed <- 123L
analysis_total_samples <- 6000L
amp_min_prevalence_fraction <- 0.05
amp_min_prevalence_n <- 3L
n_permutations <- 999L

set.seed(random_seed)


stratified_sample <- function(meta, total_samples, seed = 123L) {
  if (nrow(meta) <= total_samples) return(meta)
  set.seed(seed)
  groups <- split(seq_len(nrow(meta)), meta$Body_site)
  group_sizes <- lengths(groups)

  exact_target <- total_samples * group_sizes / sum(group_sizes)
  target <- floor(exact_target)
  remaining <- total_samples - sum(target)
  if (remaining > 0L) {
    remainder_order <- order(exact_target - target, decreasing = TRUE)
    target[remainder_order[seq_len(remaining)]] <-
      target[remainder_order[seq_len(remaining)]] + 1L
  }
  target <- pmin(target, group_sizes)

  quota_table <- data.table(
    Body_site = names(groups),
    Original_samples = as.integer(group_sizes),
    Original_fraction = as.numeric(group_sizes / sum(group_sizes)),
    Exact_quota = as.numeric(exact_target),
    Selected_samples = as.integer(target)
  )
  attr(meta, "sampling_quota") <- quota_table

  idx <- unlist(Map(function(x, n) x[sample.int(length(x), n)], groups, target), use.names = FALSE)
  result <- meta[sort(idx)]
  attr(result, "sampling_quota") <- quota_table
  result
}

read_bacterial_tables <- function(paths) {
  missing_files <- paths[!file.exists(paths)]

  pieces <- lapply(paths, function(path) {
    required <- c("Sample", "Species", "relative_abundance")
    columns <- names(fread(path, sep = "\t", header = TRUE, nrows = 0L,
                          check.names = FALSE, showProgress = FALSE))

    if (all(required %in% columns)) {
      return(fread(path, sep = "\t", header = TRUE, select = required,
                   na.strings = c("", "NA", "NaN"), showProgress = FALSE))
    }

    if (length(columns) > 1L &&
        tolower(trimws(columns[1L])) %in% c("species", "clade_name", "#clade_name")) {
      wide <- fread(path, sep = "\t", header = TRUE, check.names = FALSE,
                    na.strings = c("", "NA", "NaN"), showProgress = FALSE)
      species <- as.character(wide[[1L]])
      return(rbindlist(lapply(seq.int(2L, ncol(wide)), function(j) {
        ra <- suppressWarnings(as.numeric(wide[[j]]))
        keep <- which(is.finite(ra) & ra > 0)
        data.table(Sample = rep(columns[j], length(keep)),
                   Species = species[keep], relative_abundance = ra[keep])
      })))
    }
  })

  x <- rbindlist(pieces, use.names = TRUE)
  x[, Sample := trimws(as.character(Sample))]
  x[, Species := trimws(as.character(Species))]
  x[, relative_abundance := suppressWarnings(as.numeric(relative_abundance))]

  x <- x[
    Sample != "" & Species != "" &
      Species != "__NO_METAPHLAN_SPECIES__" &
      is.finite(relative_abundance) & relative_abundance > 0
  ]

  x[, .(relative_abundance = sum(relative_abundance)), by = .(Sample, Species)]
}

make_bacterial_matrix <- function(x, samples) {
  x <- x[Sample %chin% samples]
  species <- sort(unique(x$Species))
  i <- match(x$Sample, samples)
  j <- match(x$Species, species)

  sparseMatrix(
    i = i,
    j = j,
    x = x$relative_abundance,
    dims = c(length(samples), length(species)),
    dimnames = list(samples, species)
  )
}

save_plot <- function(plot_object, filename, width = 7.5, height = 6.2) {
  ggsave(
    file.path(output_dir, paste0(filename, ".png")),
    plot_object, width = width, height = height, dpi = 300
  )
  ggsave(
    file.path(output_dir, paste0(filename, ".pdf")),
    plot_object, width = width, height = height
  )
}

stream_filter_coverm <- function(input_file, output_file, samples, min_nonzero) {
  in_con <- file(input_file, "r", blocking = TRUE)
  out_con <- file(output_file, "w")
  on.exit({
    try(close(in_con), silent = TRUE)
    try(close(out_con), silent = TRUE)
  }, add = TRUE)

  header_line <- readLines(in_con, n = 1L, warn = FALSE)
  header <- strsplit(header_line, "\t", fixed = TRUE)[[1L]]
  header <- sub("\r$", "", header)
  sample_columns <- match(samples, header)
  writeLines(paste(c("contig", samples), collapse = "\t"), out_con)

  scanned <- 0L
  retained <- 0L
  repeat {
    lines <- readLines(in_con, n = 10L, warn = FALSE)
    if (!length(lines)) break
    output_lines <- character(0L)
    for (line in lines) {
      fields <- strsplit(line, "\t", fixed = TRUE)[[1L]]
      selected_text <- fields[sample_columns]
      selected_value <- suppressWarnings(as.numeric(selected_text))
      selected_value[!is.finite(selected_value)] <- 0
      if (sum(selected_value > 0) >= min_nonzero) {
        output_lines <- c(
          output_lines,
          paste(c(fields[1L], selected_text), collapse = "\t")
        )
      }
      scanned <- scanned + 1L
    }
    if (length(output_lines)) {
      writeLines(output_lines, out_con)
      retained <- retained + length(output_lines)
    }
  }
  close(in_con)
  close(out_con)
}


meta <- fread(metadata_file, na.strings = c("", "NA"))
required_meta <- c("Sample", "Body_site")
missing_meta <- setdiff(required_meta, names(meta))

meta <- unique(meta[, .(
  Sample = trimws(as.character(Sample)),
  Body_site = trimws(as.character(Body_site)),
  Study = trimws(as.character(Study))
)])

meta <- meta[!is.na(Sample) & nzchar(Sample) & !is.na(Body_site) & nzchar(Body_site)]
conflicts <- meta[, .(n_records = .N), by = Sample][n_records > 1L]

bacteria_long <- read_bacterial_tables(bacteria_files)


amp_header <- names(
  fread(amp_file, sep = "\t", nrows = 0L, check.names = FALSE)
)

common_samples <- Reduce(
  intersect,
  list(
    meta$Sample,
    unique(bacteria_long$Sample),
    setdiff(amp_header, "contig")
  )
)

meta <- meta[match(common_samples, Sample)]
meta <- stratified_sample(meta, analysis_total_samples, random_seed)
sampling_quota <- attr(meta, "sampling_quota")
selected_samples <- meta$Sample

fwrite(meta, file.path(output_dir, "selected_samples.csv"))
fwrite(meta[, .N, by = .(Body_site, Study)],
       file.path(output_dir, "sample_counts_by_site_study.csv"))

minimum_nonzero <- max(
  amp_min_prevalence_n,
  ceiling(length(selected_samples) * amp_min_prevalence_fraction)
)

stream_filter_coverm(
  amp_file,
  filtered_coverm_file,
  selected_samples,
  minimum_nonzero
)

amp_dt <- fread(
  filtered_coverm_file,
  sep = "\t",
  check.names = FALSE,
  showProgress = TRUE
)

amp_ids <- as.character(amp_dt$contig)
amp_dt[, contig := NULL]

amp_feature_sample <- as.matrix(amp_dt)
rm(amp_dt)
invisible(gc())

storage.mode(amp_feature_sample) <- "double"
amp_feature_sample[!is.finite(amp_feature_sample) | amp_feature_sample < 0] <- 0

amp_prevalence <- integer(nrow(amp_feature_sample))
for (j in seq_len(ncol(amp_feature_sample))) {
  amp_prevalence <- amp_prevalence + (amp_feature_sample[, j] > 0)
}

keep_amp <- amp_prevalence >= minimum_nonzero

amp_feature_sample <- amp_feature_sample[keep_amp, , drop = FALSE]
amp_ids <- amp_ids[keep_amp]
rm(amp_prevalence, keep_amp)
invisible(gc())

amp_matrix <- t(amp_feature_sample)
rm(amp_feature_sample)
invisible(gc())

rownames(amp_matrix) <- selected_samples
colnames(amp_matrix) <- make.unique(amp_ids)


bacteria_matrix <- make_bacterial_matrix(bacteria_long, selected_samples)
rm(bacteria_long)
invisible(gc())

valid <- rowSums(amp_matrix) > 0 & Matrix::rowSums(bacteria_matrix) > 0
amp_matrix <- amp_matrix[valid, , drop = FALSE]
bacteria_matrix <- bacteria_matrix[valid, , drop = FALSE]
meta <- meta[valid]

bacteria_matrix <- bacteria_matrix[
  , Matrix::colSums(bacteria_matrix) > 0, drop = FALSE
]
meta[, Body_site := droplevels(factor(Body_site))]
meta[, Study := droplevels(factor(Study))]

amp_relative <- decostand(amp_matrix, method = "total")

bacteria_dense <- as.matrix(bacteria_matrix)
bacteria_relative <- decostand(bacteria_dense, method = "total")


mantel_meta <- copy(meta)
fwrite(mantel_meta, file.path(output_dir, "mantel_selected_samples.csv"))
mantel_amp_distance <- vegdist(
  amp_relative,
  method = "bray"
)
mantel_bacteria_distance <- vegdist(
  bacteria_relative,
  method = "bray"
)

mantel_body_site_distance <- as.dist(
  outer(
    as.character(mantel_meta$Body_site),
    as.character(mantel_meta$Body_site),
    FUN = function(x, y) as.numeric(x != y)
  )
)

set.seed(random_seed)
mantel_result <- mantel.partial(
  xdis = mantel_amp_distance,
  ydis = mantel_body_site_distance,
  zdis = mantel_bacteria_distance,
  method = "spearman",
  permutations = n_permutations
)

mantel_table <- data.table(
  Samples = nrow(mantel_meta),
  AMP_clusters = ncol(amp_matrix),
  Statistic_rho = unname(mantel_result$statistic),
  P_value = mantel_result$signif,
  Permutations = n_permutations
)
fwrite(mantel_table, file.path(output_dir, "partial_Mantel_results.csv"))
capture.output(
  mantel_result,
  file = file.path(output_dir, "partial_Mantel_full_output.txt")
)

mantel_plot_data <- data.table(
  AMP_Bray = as.vector(mantel_amp_distance),
  Bacterial_Bray = as.vector(mantel_bacteria_distance),
  Body_site_pair = factor(
    ifelse(as.vector(mantel_body_site_distance) == 0, "Same", "Different"),
    levels = c("Same", "Different")
  )
)

if (nrow(mantel_plot_data) > 200000L) {
  set.seed(random_seed)
  mantel_plot_data <- mantel_plot_data[sample(.N, 200000L)]
}

p_mantel <- ggplot(
  mantel_plot_data,
  aes(Bacterial_Bray, AMP_Bray, color = Body_site_pair)
) +
  geom_point(alpha = 0.08, size = 0.45) +
  geom_smooth(method = "loess", se = FALSE, linewidth = 0.9) +
  scale_color_manual(values = c(Same = "#0072B2", Different = "#D55E00")) +
  theme_bw(base_size = 12) +
  labs(
    title = "AMP and bacterial community dissimilarity",
    subtitle = sprintf(
      "Partial Mantel rho = %.3f; permutation P = %.4g",
      mantel_result$statistic,
      mantel_result$signif
    ),
    x = "Bacterial Bray-Curtis distance",
    y = "AMP cluster Bray-Curtis distance",
    color = "Body-site pair"
  )

save_plot(p_mantel, "partial_Mantel_preview", 7.5, 6.0)





#Partial dbRDA
# ============================================================
# Primary outcome: log1p(CoverM abundance)
# Reduced model: y ~ bacterial PCs
# Full model:    y ~ Body_site + bacterial PCs
# Body-site effect size:
#   partial R2 = (RSS_reduced - RSS_full) / RSS_reduced
# Significance: nested-model partial F test, followed by BH correction
#
#   1. CoverM table
#   2. bacterial abundance tables
#   3. Sample_body_site.csv
# ============================================================
  library(data.table)
  library(Matrix)
  library(ggplot2)
# 路径
work_dir <- "/mnt/data/project/amp/Revised_article/partial_Mantel"
top40_file <- file.path(work_dir, "top40_specialist", "top40_specialist_cluster_summary.csv")
amp_file <- paste0(
  "/mnt/data/project/amp/coverM/all_U18AMPdb/coverm_result/new_632751/",
  "coverm_all_632751cluster_del0_11958sample_rename.tsv"
)
metadata_file <- file.path(work_dir, "Sample_body_site.csv")
bacteria_files <- file.path(work_dir, c(
  "step3-final_gut_metaphlan_RA_AMP_RPKM_total_metadata.csv",
  "step3-final_milk_metaphlan_RA_AMP_RPKM_total_metadata.csv",
  "step3-final_nasal_metaphlan_RA_AMP_RPKM_total_metadata.csv",
  "step3-final_oral_metaphlan_RA_AMP_RPKM_total_metadata.csv",
  "step3-final_skin_metaphlan_RA_AMP_RPKM_total_metadata.csv"
))
output_dir <- file.path(work_dir, "top40_specialist", "independent_body_site_effect")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

set.seed(123)
bacteria_variance_threshold <- 0.70
q_threshold <- 0.05
adjust_for_study <- FALSE

body_site_colors <- c(
  "Breast Milk" = "#16058b", "Milk" = "#16058b", "Nasal" = "#8ab07c",
  "Oral" = "#e66d50", "Skin" = "#4DB6AC", "Gut" = "#a30543"
)

# 作图时从上到下的顺序
u18_order <- c(
  "U18AMPdb_305559", "U18AMPdb_523551", "U18AMPdb_407609", "U18AMPdb_460014",
  "U18AMPdb_581203", "U18AMPdb_609762", "U18AMPdb_405401", "U18AMPdb_252916",
  "U18AMPdb_598158", "U18AMPdb_254008", "U18AMPdb_283456", "U18AMPdb_283132",
  "U18AMPdb_345575", "U18AMPdb_544754", "U18AMPdb_522610", "U18AMPdb_286799",
  "U18AMPdb_151997", "U18AMPdb_308980", "U18AMPdb_283476", "U18AMPdb_339613",
  "U18AMPdb_343003", "U18AMPdb_424179", "U18AMPdb_610157", "U18AMPdb_609496",
  "U18AMPdb_597957", "U18AMPdb_335473", "U18AMPdb_560252", "U18AMPdb_103735",
  "U18AMPdb_054456", "U18AMPdb_146591", "U18AMPdb_309192", "U18AMPdb_368565",
  "U18AMPdb_284870", "U18AMPdb_435577", "U18AMPdb_394631", "U18AMPdb_428427",
  "U18AMPdb_493131", "U18AMPdb_250850", "U18AMPdb_522026", "U18AMPdb_408524"
)

save_plot <- function(p, name, width, height) {
  ggsave(file.path(output_dir, paste0(name, ".png")), p, width = width, height = height, dpi = 300)
  ggsave(file.path(output_dir, paste0(name, ".pdf")), p, width = width, height = height)
}

extract_amp_rows <- function(input, output, amp_ids, samples) {
  con_in <- file(input, "r")
  con_out <- file(output, "w")
  on.exit({ close(con_in); close(con_out) }, add = TRUE)

  header <- strsplit(sub("\\r$", "", readLines(con_in, n = 1)), "\t", fixed = TRUE)[[1]]
  sample_cols <- match(samples, header)
  if (anyNA(sample_cols)) stop("CoverM表头缺少共有样本。")

  writeLines(paste(c("contig", samples), collapse = "\t"), con_out)
  found <- character()

  repeat {
    lines <- readLines(con_in, n = 5000, warn = FALSE)
    if (!length(lines)) break
    ids <- sub("\t.*$", "", lines)
    hit <- which(ids %chin% amp_ids)
    if (!length(hit)) next

    out <- vapply(hit, function(i) {
      fields <- strsplit(lines[i], "\t", fixed = TRUE)[[1]]
      paste(c(fields[1], fields[sample_cols]), collapse = "\t")
    }, character(1))
    writeLines(out, con_out)
    found <- c(found, ids[hit])
  }
  unique(found)
}

top40 <- fread(top40_file, select = c("Cluster_name", "U18AMPdb_name"))
top40[, `:=`(
  Cluster_name = trimws(as.character(Cluster_name)),
  U18AMPdb_name = trimws(as.character(U18AMPdb_name))
)]
top40 <- unique(top40[Cluster_name != "" & U18AMPdb_name != ""], by = "Cluster_name")

missing_order <- setdiff(u18_order, top40$U18AMPdb_name)
if (length(missing_order)) stop("Top40文件缺少：", paste(missing_order, collapse = ", "))
top40 <- top40[match(u18_order, U18AMPdb_name)]
top_amp_ids <- top40$Cluster_name
amp_label_map <- setNames(top40$U18AMPdb_name, top40$Cluster_name)

meta <- fread(metadata_file, na.strings = c("", "NA"))
if (!"Study" %in% names(meta)) meta[, Study := "unknown"]
meta <- unique(meta[, .(
  Sample = trimws(as.character(Sample)),
  Body_site = trimws(as.character(Body_site)),
  Study = trimws(as.character(Study))
)])[Sample != "" & Body_site != ""]

bacteria_long <- rbindlist(lapply(bacteria_files, function(f) {
  fread(f, select = c("Sample", "Species", "relative_abundance"), showProgress = FALSE)
}), use.names = TRUE)
bacteria_long[, `:=`(
  Sample = trimws(as.character(Sample)),
  Species = trimws(as.character(Species)),
  relative_abundance = as.numeric(relative_abundance)
)]
bacteria_long <- bacteria_long[
  Sample != "" & Species != "" & Species != "__NO_METAPHLAN_SPECIES__" &
    is.finite(relative_abundance) & relative_abundance > 0,
  .(relative_abundance = sum(relative_abundance)), by = .(Sample, Species)
]

amp_header <- names(fread(amp_file, sep = "\t", nrows = 0, check.names = FALSE))
coverm_samples <- setdiff(amp_header, "contig")
common_samples <- coverm_samples[
  coverm_samples %chin% meta$Sample & coverm_samples %chin% bacteria_long$Sample
]
if (length(common_samples) < 10) stop("共有样本少于10个。")
meta <- meta[match(common_samples, Sample)]

fwrite(meta, file.path(output_dir, "all_common_samples_metadata.csv"))
fwrite(meta[, .N, by = .(Body_site, Study)], file.path(output_dir, "sample_counts_by_site_study.csv"))

top_amp_file <- file.path(output_dir, "top40_coverm_all_common_samples.tsv")
found <- extract_amp_rows(amp_file, top_amp_file, top_amp_ids, common_samples)
missing_amp <- setdiff(top_amp_ids, found)


amp_dt <- fread(top_amp_file, sep = "\t", check.names = FALSE)
amp_ids <- amp_dt$contig
amp_dt[, contig := NULL]
amp_matrix <- t(as.matrix(amp_dt))
storage.mode(amp_matrix) <- "double"
amp_matrix[!is.finite(amp_matrix) | amp_matrix < 0] <- 0
colnames(amp_matrix) <- amp_ids
rownames(amp_matrix) <- common_samples
amp_matrix <- amp_matrix[, top_amp_ids, drop = FALSE]

b <- bacteria_long[Sample %chin% common_samples]
species <- sort(unique(b$Species))
bacteria_matrix <- sparseMatrix(
  i = match(b$Sample, common_samples),
  j = match(b$Species, species),
  x = b$relative_abundance,
  dims = c(length(common_samples), length(species)),
  dimnames = list(common_samples, species)
)
rm(b, bacteria_long)

valid <- Matrix::rowSums(bacteria_matrix) > 0
bacteria_matrix <- bacteria_matrix[valid, Matrix::colSums(bacteria_matrix) > 0, drop = FALSE]
amp_matrix <- amp_matrix[valid, , drop = FALSE]
meta <- meta[valid]
meta[, `:=`(Body_site = droplevels(factor(Body_site)), Study = droplevels(factor(Study)))]

bacteria_dense <- as.matrix(bacteria_matrix)
bacteria_relative <- bacteria_dense / rowSums(bacteria_dense)
pca <- prcomp(sqrt(bacteria_relative), center = TRUE, scale. = FALSE)
axis_fraction <- pca$sdev^2 / sum(pca$sdev^2)
axis_cumulative <- cumsum(axis_fraction)
k <- which(axis_cumulative >= bacteria_variance_threshold)[1]
max_k <- nrow(meta) - nlevels(meta$Body_site) - if (adjust_for_study) nlevels(meta$Study) else 0L
k <- min(k, max_k - 10L)

bacteria_scores <- as.data.frame(pca$x[, seq_len(k), drop = FALSE])
names(bacteria_scores) <- paste0("BacPC", seq_len(k))
rownames(bacteria_scores) <- meta$Sample
fwrite(data.table(Sample = rownames(bacteria_scores), bacteria_scores),
       file.path(output_dir, "bacterial_PCA_sample_scores.csv"))

model_data <- cbind(data.frame(Body_site = meta$Body_site, Study = meta$Study), bacteria_scores)
pcs <- paste(names(bacteria_scores), collapse = " + ")
if (adjust_for_study) {
  reduced_formula <- as.formula(paste("y ~ Study +", pcs))
  full_formula <- as.formula(paste("y ~ Study + Body_site +", pcs))
} else {
  reduced_formula <- as.formula(paste("y ~", pcs))
  full_formula <- as.formula(paste("y ~ Body_site +", pcs))
}

result_list <- vector("list", ncol(amp_matrix))
residual_list <- vector("list", ncol(amp_matrix))

for (j in seq_len(ncol(amp_matrix))) {
  cluster <- colnames(amp_matrix)[j]
  u18 <- unname(amp_label_map[cluster])
  raw <- amp_matrix[, j]
  y <- log1p(raw)
  reduced <- lm(reduced_formula, data = model_data)
  full <- lm(full_formula, data = model_data)
  comparison <- anova(reduced, full)
  rss0 <- deviance(reduced)
  rss1 <- deviance(full)

  residual_dt <- data.table(Body_site = meta$Body_site, Residual = residuals(reduced))[, .(
    Adjusted_residual_mean = mean(Residual),
    Adjusted_residual_SE = sd(Residual) / sqrt(.N),
    Samples = .N
  ), by = Body_site]

  result_list[[j]] <- data.table(
    AMP_cluster = cluster,
    U18AMPdb_name = u18,
    Samples = length(y),
    Nonzero_samples = sum(raw > 0),
    Prevalence = mean(raw > 0),
    Mean_raw_abundance = mean(raw),
    Body_site_df = comparison$Df[2],
    Partial_F = comparison$F[2],
    P_value = comparison$`Pr(>F)`[2],
    Partial_R2 = if (rss0 > 0) max(0, (rss0 - rss1) / rss0) else NA_real_,
    Full_model_R2 = summary(full)$r.squared,
    Full_model_adjusted_R2 = summary(full)$adj.r.squared,
    Residual_enriched_site = as.character(residual_dt$Body_site[which.max(residual_dt$Adjusted_residual_mean)]),
    Residual_mean_range = diff(range(residual_dt$Adjusted_residual_mean))
  )
  residual_dt[, `:=`(AMP_cluster = cluster, U18AMPdb_name = u18)]
  residual_list[[j]] <- residual_dt
}

results <- rbindlist(result_list)
results[, Q_value := p.adjust(P_value, method = "BH")]
results[, Significant_BH := is.finite(Q_value) & Q_value < q_threshold]
results[, AMP_order := match(U18AMPdb_name, u18_order)]
setorder(results, AMP_order)
residual_site <- rbindlist(residual_list)

fwrite(results, file.path(output_dir, "top40_independent_body_site_effect_results.csv"))
fwrite(residual_site, file.path(output_dir, "top40_bacteria_adjusted_residual_by_site.csv"))

# Partial R2图
plot_results <- copy(results)
plot_results[, U18AMPdb_name := factor(U18AMPdb_name, levels = rev(u18_order))]
plot_results[, Significance := factor(
  ifelse(Significant_BH, "FDR < 0.05", "FDR >= 0.05"),
  levels = c("FDR < 0.05", "FDR >= 0.05")
)]

p_effect <- ggplot(plot_results, aes(
  x = Partial_R2, y = U18AMPdb_name,
  color = Residual_enriched_site, shape = Significance
)) +
  geom_point(size = 3, stroke = 0.9) +
  scale_color_manual(values = body_site_colors, drop = FALSE) +
  scale_shape_manual(values = c("FDR < 0.05" = 16, "FDR >= 0.05" = 1)) +
  theme_bw(base_size = 11) +
  theme(panel.grid.major.y = element_blank(), legend.position = "right") +
  labs(
    title = "Independent body-site effects of specialist AMP clusters",
    subtitle = sprintf("Adjusted for %d bacterial PCs (%.1f%% cumulative bacterial variance)",
                       k, 100 * axis_cumulative[k]),
    x = expression("Body-site partial " * R^2), y = "U18AMPdb ID",
    color = "Residual enriched\nbody site", shape = NULL
  )
save_plot(p_effect, "top40_body_site_partial_R2", 8.5, 10.5)

heatmap_data <- copy(residual_site)
heatmap_data[, Residual_z := {
  s <- sd(Adjusted_residual_mean)
  if (is.finite(s) && s > 0) as.numeric(scale(Adjusted_residual_mean)) else rep(0, .N)
}, by = AMP_cluster]
heatmap_data[, U18AMPdb_name := factor(U18AMPdb_name, levels = rev(u18_order))]

site_order <- c("Breast Milk", "Milk", "Nasal", "Oral", "Skin", "Gut")
site_order <- site_order[site_order %in% heatmap_data$Body_site]
heatmap_data[, Body_site := factor(Body_site, levels = site_order)]

p_heatmap <- ggplot(heatmap_data, aes(
  x = Body_site, y = U18AMPdb_name, fill = Residual_z
)) +
  geom_tile(color = "white", linewidth = 0.25) +
  scale_fill_gradient2(low = "#3B6FB6", mid = "white", high = "#B2182B", midpoint = 0) +
  theme_bw(base_size = 11) +
  theme(panel.grid = element_blank(), axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(
    title = "Bacteria-adjusted body-site profiles of specialist AMP clusters",
    subtitle = "Within-AMP z scores of mean residual log1p abundance",
    x = "Body site", y = "U18AMPdb ID", fill = "Adjusted\nresidual z score"
  )
save_plot(p_heatmap, "top40_bacteria_adjusted_residual_heatmap", 7.2, 10.5)

summary_dt <- data.table(
  Total_CoverM_samples = length(coverm_samples),
  Initial_common_samples = length(common_samples),
  Final_samples = nrow(meta),
  Body_sites = nlevels(meta$Body_site),
  AMP_clusters = ncol(amp_matrix),
  Bacterial_PCs = k,
  Bacterial_variance_controlled = axis_cumulative[k],
  Adjusted_for_Study = adjust_for_study,
  BH_threshold = q_threshold,
  Significant_AMP_clusters = sum(results$Significant_BH, na.rm = TRUE)
)
fwrite(summary_dt, file.path(output_dir, "analysis_summary.csv"))

