dir.create("figures", showWarnings=FALSE)
# Clear the workspace by removing all objects
rm(list=ls())

# Load necessary libraries
library(ggplot2)
library(dplyr)
library(ggthemes)
library(ggpubr)
library(agricolae)

# Read the data
data_s <- read.csv('./data/MAG_bigtable_w_Clusters.csv')

# Filter and select relevant columns
selected_data <- data_s %>%
  dplyr::select(ARG_count, MGE_count, VFG_count, Cluster = CR) %>%
  na.omit()  # Remove rows with missing values

# Transform data to long format
long_data <- tidyr::gather(selected_data, key = "variable", value = "value", -Cluster)

# Define a function to draw violin plots with significance annotations
draw_violin_plot <- function(data_subset, var_name) {
  # Pairwise two-sided Wilcoxon rank-sum tests
  cluster <- factor(data_subset$Cluster)
  tests <- pairwise.wilcox.test(data_subset$value, cluster, alternative = "two.sided",
                                exact = FALSE, p.adjust.method = "none")

  # Supply symmetric P values and order the letters by mean rank.
  p_values <- diag(nlevels(cluster))
  p_values[lower.tri(p_values)] <- tests$p.value[lower.tri(tests$p.value, diag = TRUE)]
  p_values[upper.tri(p_values)] <- t(p_values)[upper.tri(p_values)]
  mean_ranks <- tapply(rank(data_subset$value), cluster, mean)
  groups <- orderPvalue(levels(cluster), as.numeric(mean_ranks), 0.05, p_values, FALSE)
  groups$Cluster <- rownames(groups)
  groups$Cluster <- as.factor(groups$Cluster)

  # Create violin plot
  p <- ggplot(data_subset, aes(x = factor(Cluster), y = value, fill = factor(Cluster))) +
    geom_violin() +
    scale_y_continuous(expand=expansion(mult=c(.05,.13))) +
    scale_fill_manual(values = c("#E64B35", "#8491B4", "#00A087")) +
    theme_bw() +
    labs(y = var_name, x = ifelse(var_name == "VFG count", "Cluster", "")) +
    theme(legend.position = "none") +
    geom_text(data = groups, aes(x = Cluster, y = max(data_subset$value) * 1.18, label = groups), size = 4)

  return(p)
}

# Generate violin plots for each variable
plot_ARG_count <- draw_violin_plot(long_data %>% filter(variable == "ARG_count"), "ARG count")
plot_MGE_count <- draw_violin_plot(long_data %>% filter(variable == "MGE_count"), "MGE count")
plot_VFG_count <- draw_violin_plot(long_data %>% filter(variable == "VFG_count"), "VFG count")

pdf("figures/Fig4c.pdf",width=5,height=5)
ggarrange(plot_ARG_count, plot_MGE_count, plot_VFG_count, ncol=1, nrow=3)
dev.off()
