# Clear the workspace by removing all objects
rm(list=ls())

# Load necessary libraries
library(dplyr)
library(stringr)
library(circlize)
library(ComplexHeatmap)
library(tidyr)
library(extrafont)
library(viridis)
library(tibble)

# Read ARG annotation results (based on contigs)
arg_anno_res <- read.csv("data/ARG_annotation_results.csv")

# Read ARG carrying contig (ACC) taxonomy data
acc_tax <- read.csv("data/ARG_carrying_contig_taxonomy.csv")

# Read ARG carrying contig quantification data (TPM)
acc_tpm <- read.csv("data/ARG_carrying_contig_TPM.csv")

# Read ARG and MGE carrying contig information
amcc_table <- read.csv("data/ARG_and_MGE_carrying_contig.csv")

# Read project metadata
project_metadata <- read.csv("data/Metadata_metagenome.csv")

stopifnot(identical(names(acc_tpm)[-1], project_metadata$Sample))

# Filter TPM data for ARG and MGE carrying contigs
amcc_tpm_df <- acc_tpm %>% filter(Contig %in% amcc_table$contig_name)

# Merge ARG annotation results with family taxonomy
arg_anno_res_s_family <- arg_anno_res %>% dplyr::select(contig_name, Type, Subtype) %>% 
  left_join(acc_tax %>% select(contig_name, Family), by = "contig_name") %>% 
  filter(!is.na(Family))

# Filter TPM data by type and calculate aggregated statistics
amcc_tpm_df_Type <- amcc_tpm_df %>% 
  inner_join(arg_anno_res_s_family %>% distinct(contig_name, Type), by = c("Contig" = "contig_name"))
amcc_tpm_df_Type_ag <- amcc_tpm_df_Type %>% select(-Type, -Contig) %>% aggregate(by = list(amcc_tpm_df_Type$Type), FUN = sum)

# Calculate frequency and abundance statistics
amcc_tpm_df_Type_stats <- data.frame(Name = amcc_tpm_df_Type_ag$Group.1,
                                      Frequency = ((amcc_tpm_df_Type_ag %>% select(-Group.1)) > 0) %>% rowMeans,
                                      Abundance = amcc_tpm_df_Type_ag %>% select(-Group.1) %>% rowMeans) %>% 
  arrange(desc(Frequency), desc(Abundance))

# Reorder data based on calculated statistics
amcc_tpm_df_Type_ag <- amcc_tpm_df_Type_ag[match(amcc_tpm_df_Type_stats$Name, amcc_tpm_df_Type_ag$Group.1), ]
rownames(amcc_tpm_df_Type_ag) <- amcc_tpm_df_Type_ag$Group.1 %>% tools::toTitleCase(.)
amcc_tpm_df_Type_ag <- amcc_tpm_df_Type_ag %>% select(-Group.1)

# Calculate mean TPM across all samples and count each contig once per ARG type
amcc_tpm_df_Family <- amcc_tpm_df %>% 
  mutate(total_abundance = rowMeans(across(all_of(project_metadata$Sample)))) %>% 
  select(Contig, total_abundance) %>% 
  inner_join(arg_anno_res_s_family, by = c("Contig" = "contig_name"))

amcc_tpm_df_Family_abun <- amcc_tpm_df_Family %>% 
  distinct(Contig, Type, Family, total_abundance) %>% 
  group_by(Type, Family) %>% 
  summarise(total_abundance = sum(total_abundance), .groups = "drop")

# Keep the ten most abundant families and group remaining families as Other
Family_order <- amcc_tpm_df_Family_abun %>% group_by(Family) %>% 
  summarise(sum = sum(total_abundance)) %>% arrange(desc(sum)) %>% head(10) %>% pull(Family)

amcc_tpm_df_Family_abun_ordered <- amcc_tpm_df_Family_abun %>% 
  mutate(Family = ifelse(Family %in% Family_order, Family, "Other")) %>% 
  aggregate(total_abundance ~ Family + Type, data = ., FUN = sum) %>% 
  arrange(Family) %>% 
  tidyr::pivot_wider(names_from = Family, values_from = total_abundance, values_fill = 0) %>% 
  mutate(Type = tools::toTitleCase(Type)) %>% 
  tibble::column_to_rownames("Type")
amcc_tpm_df_Family_abun_ordered <- amcc_tpm_df_Family_abun_ordered[rownames(amcc_tpm_df_Type_ag), ]

# Calculate total contig abundance and ARG subtype richness by family
amcc_tpm_df_Family <- amcc_tpm_df_Family %>% 
  mutate(Family = ifelse(Family %in% Family_order, Family, "Other"))
Family_abundance <- amcc_tpm_df_Family %>% distinct(Contig, Family, total_abundance) %>% 
  group_by(Family) %>% summarise(abundance = sum(total_abundance))
Family_richness <- amcc_tpm_df_Family %>% group_by(Family) %>% 
  summarise(richness = n_distinct(Subtype))

# Generate heatmap annotations
abundance_ticks <- pretty(c(0, Family_abundance$abundance), n = 3)
p_heatmap_annotation <- HeatmapAnnotation(`Normalized abundance` = anno_barplot(Family_abundance$abundance,
                                                                                gp = gpar(fill = "#d87e44", lwd = 0.5),
                                                                                height = unit(1.2, "cm"),
                                                                                outline = FALSE,
                                                                                axis = TRUE,
                                                                                ylim = range(abundance_ticks),
                                                                                axis_param = list(at = abundance_ticks),
                                                                                bar_width = 0.5),
                                          `Richness` = anno_barplot(Family_richness$richness,
                                                                    gp = gpar(fill = "#d87e44", lwd = 0.5),
                                                                    height = unit(1.2, "cm"),
                                                                    outline = FALSE,
                                                                    axis = T,
                                                                    ylim = c(0, 50),
                                                                    bar_width=0.5),
                                          show_annotation_name = T,
                                          show_legend = T,
                                          annotation_name_gp = gpar(fontsize = 10)
)

# Prepare data for heatmap plotting
plot_df <- amcc_tpm_df_Family_abun_ordered
plot_df[plot_df==0] <- 0.001
plot_df <- log10(plot_df)

column_tree <- as.dendrogram(hclust(dist(t(plot_df))))

# Create heatmap
p1 <- ComplexHeatmap::pheatmap(data.matrix(plot_df),
                               display_numbers = F,
                               cellwidth = 20,
                               cellheight = 16,
                               scale = "none",
                               angle_col = c("45"),
                               cluster_rows = F,
                               color = rocket(n=101, begin = 1, end = 0.15, direction = 1),
                               breaks = seq(-3, 2, length.out = 102),
                               treeheight_col = 20,
                               show_colnames = TRUE,
                               border_color = "grey20",
                               show_rownames = T,
                               legend =  T,
                               labels_row = sub("Macrolide-Lincosamide-Streptogramin", "MLS", rownames(plot_df)),
                               legend_breaks = c(-3, -2, -1, 0, 1, 2),
                               legend_labels = c("0", "0.01", "0.1", "1", "10", "100"),
                               name = "Abundance (tpm)",
                               top_annotation = p_heatmap_annotation,
                               cluster_cols = column_tree,
                               fontsize = 10
                               )

# Frequency annotation
col_anno_Fre <- rowAnnotation(Frequency = anno_barplot(amcc_tpm_df_Type_stats$Frequency,
                                                       gp = gpar(fill = c("steelblue")),
                                                       axis_param = list(side = "top"),
                                                       width = unit(10, "mm")), 
                              border = F,
                              show_annotation_name = TRUE,
                              annotation_name_gp = gpar(fontsize = 10),
                              annotation_name_side = "bottom",
                              annotation_name_rot = 45
)

# Abundance boxplot annotation
plot_abundance_sample <- amcc_tpm_df_Type_ag
zero_position <- log10(min(plot_abundance_sample[plot_abundance_sample > 0])) - 1
plot_abundance_sample_log10 <- log10(plot_abundance_sample)
plot_abundance_sample_log10[plot_abundance_sample == 0] <- zero_position
col_anno_Abun_box <- rowAnnotation(`Abundance (tpm)` = anno_boxplot(plot_abundance_sample_log10 %>% t %>% as.data.frame,
                                                                    outline = FALSE,
                                                                    gp = gpar(fill = c("grey")),
                                                                    ylim = range(plot_abundance_sample_log10), extend = 0.05,
                                                                    axis_param = list(side = "top",
                                                                                      at = c(zero_position, -3, 0, 3),
                                                                                      labels = c("0", "0.001", "1", "1000"),
                                                                                      labels_rot = 90, gp = gpar(fontsize = 7)),
                                                                    width = unit(10, "mm")), 
                                   border = F,
                                   show_annotation_name = TRUE,
                                   annotation_name_gp = gpar(fontsize = 10),
                                   annotation_name_side = "bottom",
                                   annotation_name_rot = 45
)

# Ratio plot annotation
df_agricultural <- amcc_tpm_df_Type_ag %>% t %>% as.data.frame %>% 
  mutate(Type = project_metadata$Agricultural) 
df_agricultural <- df_agricultural %>% aggregate(. ~ Type, data = ., FUN=mean)  %>%  
  column_to_rownames("Type") %>% t %>% as.data.frame
df_agricultural <- df_agricultural / rowSums(df_agricultural)

col_agi <- rowAnnotation("Agricultural/Non-agricultural" = anno_barplot(as.matrix(df_agricultural),
                                                                        gp = gpar(fill = c("#c02553","#f3c65e") ),
                                                                        axis_param = list(side = 'bottom',
                                                                                          direction = "normal",
                                                                                          at = c(0, 1),
                                                                                          labels = c("Agricultural", "Non-agricultural"),
                                                                                          labels_rot = 45,
                                                                                          gp = gpar(fontsize = 10))),
                         show_annotation_name = FALSE
)

# Combine all annotations and the heatmap
p_patch <- col_anno_Fre + col_anno_Abun_box + col_agi + p1

# Save the final plot to a PDF file
pdf("figures/Fig2g.pdf", family = "ArialMT", width=10)
draw(p_patch)
dev.off()
