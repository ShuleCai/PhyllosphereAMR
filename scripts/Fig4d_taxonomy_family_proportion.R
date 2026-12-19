dir.create("figures", showWarnings=FALSE)
# Clear the workspace by removing all objects
rm(list=ls())

# Load necessary libraries
library(ggplot2)
library(dplyr)
library(ggthemes)

# Read the data
data_s <- read.csv('./data/MAG_bigtable_w_Clusters.csv')

# Calculate the percentage of each family within each cluster
percentage_data <- data_s %>%
  group_by(Cluster = CR, Family) %>%
  summarise(count = n(), .groups = "drop") %>%
  group_by(Cluster) %>%
  mutate(percentage = count / sum(count) * 100)

# Combine families with less than 2% into "Other" within each cluster
percentage_data_other <- percentage_data %>%
  mutate(Family = ifelse(percentage < 2, "Other", Family)) %>%
  group_by(Cluster, Family) %>%
  summarise(percentage = sum(percentage), .groups = "drop")
percentage_data_other$Cluster <- factor(percentage_data_other$Cluster, levels=c("Class C","Class B","Class A"))
stopifnot(all(abs(tapply(percentage_data_other$percentage, percentage_data_other$Cluster, sum)-100)<1e-8))
nature_colors <- c(Burkholderiaceae="#E64B35", Enterobacteriaceae="#91D1C2",
                   Moraxellaceae="#3C5488", Other="#F39B7F", Pseudomonadaceae="#8491B4",
                   Rhizobiaceae="#00A087", Xanthomonadaceae="#B09C85")
# Set plot resolution
pdf("./figures/Fig4d.pdf", family = "Helvetica", width = 6, height = 5)

# Create horizontal stacked bar plot
ggplot(percentage_data_other, aes(x = as.factor(Cluster), y = percentage, fill = Family)) +
  geom_bar(stat = "identity", position = position_fill(reverse=FALSE), width = 0.7) +
  coord_flip() +
  theme_par() +
  scale_fill_manual(values = nature_colors) +
  labs(x = "Cluster", y = "Family level", fill = "Family") +
  theme(
    text = element_text(size = 12),
    axis.text = element_text(color = "black"),
    legend.text = element_text(size = 10),
    legend.position = "bottom", legend.title=element_blank()
  ) + guides(fill=guide_legend(ncol=2))

dev.off()
