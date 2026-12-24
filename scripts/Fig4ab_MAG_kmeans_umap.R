if (!interactive()) options(device = function(...) grDevices::pdf(NULL))
dir.create("figures", showWarnings=FALSE)
library(dplyr)
library(ggplot2)
library(ggthemes)
library(GGally)
library(umap)

# Sum the unscaled counts in the original MAG row order.
origin_data_s <- read.csv("data/MAG_bigtable.csv", check.names = FALSE)
origin_data_s$ARG_count <- rowSums(dplyr::select(origin_data_s, Aminoglycoside:Tetracycline))
origin_data_s$MGE_count <- rowSums(dplyr::select(origin_data_s, `Integration/Excision`:Transfer))
origin_data_s$VFG_count <- rowSums(dplyr::select(origin_data_s, Adherence:`Stress Survival`))
selected_data <- origin_data_s %>%
  dplyr::select(ARG_count, MGE_count, VFG_count)

# Reconstruct the archived Fig. 4 partition. The original clustering seed is unknown.
# Supplementary_Fig_8.R evaluates 10,000 single-start fits per k for Supplementary Table 9.
set.seed(20261222, kind = "Mersenne-Twister", sample.kind = "Rejection")
fit <- stats::kmeans(selected_data, centers = 3, nstart = 1, algorithm = "Hartigan-Wong")
origin_data_s$Cluster <- paste("Class", LETTERS[fit$cluster])

# Perform UMAP dimensionality reduction
set.seed(123)
umap_result <- umap(selected_data)
umap_df <- as.data.frame(umap_result$layout) %>%
  mutate(Cluster = as.factor(origin_data_s$Cluster))

ggplot(umap_df, aes(x = V1, y = V2, color = Cluster)) +
  geom_point() +
  scale_color_manual(values=c("#F8766D","#619CFF","#00A087")) +
  labs(title = NULL, x = "UMAP 1", y = "UMAP 2") +
  theme_base() + theme(axis.text=element_blank(),axis.ticks=element_blank(),legend.position="inside",legend.position.inside=c(.78,.84))
ggsave(filename = "./figures/Fig4a.pdf", family = "Helvetica", width = 5.8, height = 5, units = "in")

# Generate parallel coordinate plots
pdf("./figures/Fig4b.pdf", family = "Helvetica", width = 6, height = 5)
ggparcoord(origin_data_s %>% mutate(Cluster = as.factor(Cluster)), columns = match(c("ARG_count","MGE_count","VFG_count"),names(origin_data_s)), groupColumn = "Cluster", scale = "uniminmax",
           showPoints = T, alphaLines = 0.6) +
  labs(x=NULL, y = "Normalized richness") +
  scale_color_manual(values = c("red", "#6f9af3", "#69b3a2")) +
  theme_bw() +
  scale_x_discrete(labels=c("ARG","MGE","VFG")) + theme(legend.position="none")
dev.off()
