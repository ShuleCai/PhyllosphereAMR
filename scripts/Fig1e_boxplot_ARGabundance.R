dir.create("figures", showWarnings=FALSE)
library(ggplot2)
library(dplyr)

# Read metadata for metagenome samples
bigtable <- read.csv("./data/Metadata_metagenome.csv")

# Read ARG abundance data
ARG_abun <- read.csv("./data/ARG_abundance_tpm.csv")

# Set row names as ARG identifiers
row.names(ARG_abun) <- ARG_abun$ARG

# Remove the ARG column from the abundance data
ARG_abun <- ARG_abun %>% dplyr::select(-ARG)

# Transpose the abundance data and convert to a data frame
ARG_abun_t <- ARG_abun %>% t() %>% as.data.frame()

# Calculate normalized abundance and detection count for each sample
ARG_abun_syth <- data.frame(Sample=rownames(ARG_abun_t),
                            ARG_normalized_abundance=rowSums(ARG_abun_t),
                            ARG_dection_count=(ARG_abun_t>0) %>% rowSums)

# Merge metadata with calculated abundance metrics
bigtable_w_ARG <- bigtable %>% left_join(ARG_abun_syth, by="Sample")

m <- bigtable_w_ARG %>%
  transmute(Group = Agricultural, ARG_richness = ARG_dection_count,
            ARG_abundance_TPM = ARG_normalized_abundance)
lev <- c('Agricultural','Non-agricultural')
m$Group <- factor(m$Group,levels=lev)
fills <- c(Agricultural='#D9534F',`Non-agricultural`='#F0AD4E')
edges <- c(Agricultural='#922927',`Non-agricultural`='#E29827')
# Use the original ggplot layers, sizes and group colors. Statistics stay
# Wilcoxon as specified in the current manuscript and verified previously.
# Fixed limits retain the coordinate ranges of the supplied reference.
plot_metric <- function(col,ylab,limits,breaks,bracket,seed) {
  df <- data.frame(Group=m$Group,Value=m[[col]])
  wt <- wilcox.test(df$Value[df$Group==lev[1]],df$Value[df$Group==lev[2]],paired=FALSE,alternative='two.sided',exact=FALSE,correct=TRUE)
  stopifnot(is.finite(wt$p.value),wt$p.value<0.001,all(df$Value>=limits[1]&df$Value<=limits[2]))
  p <- ggplot(df,aes(Group,Value,group=Group,colour=Group)) +
    geom_jitter(alpha=.3,size=2.5,shape=16,stroke=0,position=position_jitter(seed=seed)) +
    geom_boxplot(alpha=.5,linewidth=1.5,width=.7,fill=unname(fills),outlier.size=1.5) +
    scale_color_manual(limits=lev,values=edges) +
    stat_summary(fun=mean,geom='point',shape=23,size=3,colour='black') +
    geom_segment(data=data.frame(x=1,xend=2,y=bracket),aes(x=x,xend=xend,y=y,yend=y),
                 inherit.aes=FALSE,colour='black',linewidth=1,lineend='round') +
    geom_text(data=data.frame(x=1.5,y=bracket+.01*diff(limits),label='***'),aes(x=x,y=y,label=label),
              inherit.aes=FALSE,colour='black',size=5,vjust=.5) +
    scale_x_discrete(labels=paste0(lev,"\n(n = ",as.integer(table(m$Group)),")"), expand=expansion(add=.6)) +
    scale_y_continuous(breaks=breaks,limits=limits,expand=expansion(mult=0)) +
    labs(x=NULL,y=ylab) + theme_bw(base_size=11,base_family='sans') +
    theme(legend.position='none',plot.background=element_rect(fill='transparent',colour=NA),
          axis.title.y=element_text(size=12,colour='black'),
          axis.text=element_text(size=10,colour='black'),
          panel.border=element_rect(colour='#444444',linewidth=.65),
          axis.ticks=element_line(colour='#444444',linewidth=.4),
          panel.grid.major=element_line(colour='#EBEBEB',linewidth=.5),
          panel.grid.minor=element_line(colour='#EBEBEB',linewidth=.25),
          plot.margin=margin(t=22,r=5,b=12,l=18,unit='pt'))
  list(plot=p,p=wt$p.value,data=df)
}
e <- plot_metric('ARG_abundance_TPM','ARG abundance (tpm)',c(-240,4750),seq(0,4000,1000),4520,20261115)
pdf('figures/Fig1e.pdf',width=4,height=3.5,family='sans',bg='transparent')
print(e$plot)
dev.off()
