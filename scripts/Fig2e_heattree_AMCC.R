# Load necessary libraries
library(dplyr)
library(stringr)
library(metacoder)
library(tidyr)

# Read ARG carrying contig (ACC) taxonomy data and exclude 'Strain' column
acc_tax <- read.csv("data/ARG_carrying_contig_taxonomy.csv")
acc_tax <- acc_tax %>% select(-Strain) %>% filter(Kingdom != "Eukaryota")

# Read project metadata
project_metadata <- read.csv("data/Metadata_metagenome.csv")

# Read ARG carrying contig quantification data (TPM)
acc_tpm <- read.csv("data/ARG_carrying_contig_TPM.csv")

# Read ARG and MGE carrying contig information
amcc_table <- read.csv("data/ARG_and_MGE_carrying_contig.csv")

# Filter taxonomy data for ARG and MGE carrying contigs
amcc_tax <- acc_tax %>% filter(contig_name %in% amcc_table$contig_name)

# Format taxonomy columns by appending prefixes
amcc_tax$Kingdom <- ifelse(is.na(amcc_tax$Kingdom), NA, paste0("k__", amcc_tax$Kingdom))
amcc_tax$Phylum  <- ifelse(is.na(amcc_tax$Phylum),  NA, paste0("p__", amcc_tax$Phylum))
amcc_tax$Class   <- ifelse(is.na(amcc_tax$Class),   NA, paste0("c__", amcc_tax$Class))
amcc_tax$Order   <- ifelse(is.na(amcc_tax$Order),   NA, paste0("o__", amcc_tax$Order))
amcc_tax$Family  <- ifelse(is.na(amcc_tax$Family),  NA, paste0("f__", amcc_tax$Family))
amcc_tax$Genus   <- ifelse(is.na(amcc_tax$Genus),   NA, paste0("g__", amcc_tax$Genus))
amcc_tax$Species <- ifelse(is.na(amcc_tax$Species), NA, paste0("s__", amcc_tax$Species))

# Concatenate taxonomy columns into a single string
tmp_dat <- amcc_tax %>% 
  unite("taxonomy", Kingdom:Species, sep = ";", na.rm = TRUE, remove = FALSE) %>% 
  select(contig_name, taxonomy)

# Merge taxonomy data with TPM data
dat2 <- left_join(tmp_dat, acc_tpm, by = c("contig_name" = "Contig"))

# Extract sample groups from metadata
groups <- project_metadata %>% mutate(Type = get("Agricultural"))

# Filter data to include only relevant samples
otu_filter <- dat2 %>% dplyr::select(contig_name, taxonomy, all_of(groups$Sample))

# Parse taxonomy data into a hierarchical structure
myobj <- parse_tax_data(otu_filter,
                        class_cols = "taxonomy",
                        class_sep = ";",
                        class_regex = "^(.+)__(.+)$",
                        class_key = c(
                          tax_rank = "taxon_rank",
                          tax_name = "taxon_name"))

# Filter to include only bacterial taxa
myobj <- metacoder::filter_taxa(myobj, taxon_names == "Bacteria", subtaxa = TRUE)

# Remove taxa with no reads across all samples
has_no_reads <- rowSums(myobj$data$tax_data[, groups$Sample]) == 0
myobj_d_tax <- metacoder::filter_obs(myobj, "tax_data", !has_no_reads, drop_taxa = TRUE)

# Keep bacterial taxa from kingdom to genus
obj_o <- myobj_d_tax %>%
  metacoder::filter_taxa(taxon_ranks %in% c("k", "p", "c", "o", "f", "g"))

# Calculate taxon abundance for each group
obj_o$data$tax_abund <- calc_taxon_abund(obj_o, "tax_data", cols = groups$Sample)

# Compare groups and calculate statistical differences
obj_o$data$diff_table <- compare_groups(obj_o, 
                                        data = "tax_abund",
                                        cols = groups$Sample,
                                        groups = groups$Type,
                                        func = function(abund_1, abund_2) {
                                          log_ratio_median <- log2(median(abund_1) / median(abund_2))
                                          if (is.nan(log_ratio_median)) {
                                            log_ratio_median <- 0
                                          }
                                          
                                          log_ratio_mean <- log2(mean(abund_1) / mean(abund_2))
                                          if (is.nan(log_ratio_mean)) {
                                            log_ratio_mean <- 0
                                          }
                                          list(log2_median_ratio = log_ratio_median,
                                               log2_mean_ratio = log_ratio_mean,
                                               median_diff = median(abund_1) - median(abund_2),
                                               mean_diff = mean(abund_1) - mean(abund_2),
                                               wilcox_p_value = wilcox.test(abund_1, abund_2)$p.value)
                                        })

# Adjust p-values for multiple comparisons
obj_o <- mutate_obs(obj_o, "diff_table", wilcox_p_value_adj = p.adjust(wilcox_p_value, method = "BH"))

# Limit the color scale and set insignificant log2 mean ratios to zero
obj_o$data$diff_table$display_mean_ratio <- pmax(-3, pmin(3, obj_o$data$diff_table$log2_mean_ratio))
obj_o$data$diff_table$display_mean_ratio[obj_o$data$diff_table$wilcox_p_value_adj > 0.05] <- 0

# Generate a heat tree visualization
set.seed(5)
ROW_COLOR = "#d79e2e"
COL_COLOR = "#c47673"
options(device = function(...) grDevices::pdf(file = NULL, ...))
p <- heat_tree_matrix(obj_o,
                 data = "diff_table",
                 node_size = n_obs,
                 node_size_range = c(0.018, 0.04),
                 margin_size = c(0.10, 0.10, 0.10, 0.10),
                 node_label_size_range = c(0.011, 0.017),
                 repel_force = 20, repel_iter = 10000,
                 node_label = taxon_names,
                 node_color = display_mean_ratio,
                 node_color_trans = "linear",
                 node_color_interval = c(-3, 3),
                 edge_color_interval = c(-3, 3),
                 node_size_axis_label = "Number of contigs",
                 node_color_axis_label = "Log2 ratio",
                 node_color_range = c(COL_COLOR, "#DDDDDD", ROW_COLOR),
                 row_label_color = ROW_COLOR,
                 col_label_color = COL_COLOR,
                 layout = "fruchterman-reingold",
                 make_node_legend = TRUE,
                 output_file = "figures/Fig2e.pdf")
