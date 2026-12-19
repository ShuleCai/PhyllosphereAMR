dir.create("figures", showWarnings=FALSE)
library(vegan)
library(dplyr)

# Read ARG abundance data and set ARG as row names
ARG_abun <- read.csv("./data/ARG_abundance_tpm.csv") %>% tibble::column_to_rownames("ARG")

# Read metadata for metagenome samples
bigtable <- read.csv("./data/Metadata_metagenome.csv")
stopifnot(!anyDuplicated(bigtable$Sample), setequal(colnames(ARG_abun), bigtable$Sample))

# Exclude samples with no detected ARGs before calculating dissimilarities
ARG_beta <- ARG_abun %>% t %>% data.frame() %>% filter(rowSums(.) > 0)

# Calculate Bray-Curtis dissimilarity matrix
ARG_dist <- vegdist(ARG_beta, method = "bray", binary = FALSE)

# Perform Principal Coordinates Analysis (PCoA)
ARG_pcoa <- cmdscale(ARG_dist, k=2, eig=TRUE)

# Convert PCoA results to a data frame
ARG_pcoa_points <- as.data.frame(ARG_pcoa$points)

# Calculate the percentage of variance explained by each axis
sum_eig <- sum(ARG_pcoa$eig)
eig_percent <- round(ARG_pcoa$eig/sum_eig*100,1)

# Rename PCoA axes
colnames(ARG_pcoa_points) <- paste0("PCoA", 1:2)

# Match the published axis orientation. Eigenvector signs can differ across R builds.
if (ARG_pcoa_points["Sample0001", "PCoA1"] > 0) ARG_pcoa_points$PCoA1 <- -ARG_pcoa_points$PCoA1
if (ARG_pcoa_points["Sample0001", "PCoA2"] < 0) ARG_pcoa_points$PCoA2 <- -ARG_pcoa_points$PCoA2

# Merge PCoA results with metadata
ARG_pcoa_result <- ARG_pcoa_points %>% mutate(Sample = rownames(.)) %>% left_join(bigtable, by = "Sample")

# Perform PERMANOVA to test differences between groups
set.seed(20261114)
ARG.div <- adonis2(ARG_beta ~ Agricultural, data = ARG_pcoa_result, permutations = 9999, method="bray")
print(ARG.div)

pc <- ARG_pcoa_result %>% mutate(Group = Agricultural)
lev <- c('Agricultural','Non-agricultural')
pc$Group <- factor(pc$Group,levels=lev)
group_fill <- c(Agricultural = "#B2182B", `Non-agricultural` = "#E69F00")
test <- function(df, col) {
  w <- wilcox.test(df[df$Group == lev[1], col], df[df$Group == lev[2], col], exact = FALSE, correct = TRUE,
    alternative = "two.sided")
  data.frame(metric = col, p = w$p.value, test = "two-sided Wilcoxon rank-sum, asymptotic with continuity correction")
}
tests <- rbind(test(pc, "PCoA1"), test(pc, "PCoA2"))
stats <- function(v) {
  q <- quantile(v, c(0.25, 0.5, 0.75), type = 7)
  iq <- q[3] - q[1]
  wh <- range(v[v >= q[1] - 1.5 * iq & v <= q[3] + 1.5 * iq])
  list(q = q, wh = wh, out = v[v < wh[1] | v > wh[2]])
}
letters_for <- function(df, col) {
  p <- tests$p[tests$metric == col]
  med <- tapply(df[[col]], df$Group, median)
  if (p >= 0.05)
    return(setNames(c("a", "a"), lev))
  setNames(ifelse(med == max(med), "a", "b"), names(med))
}
# Draw boxplots explicitly using ggplot2's type-7 quartile definition.
vbox <- function(v, x, fill, edge, width = 0.62, alpha = 0.5, lwd = 1.25, outliers = FALSE) {
  s <- stats(v)
  segments(x, s$wh[1], x, s$wh[2], col = edge, lwd = lwd)
  rect(x - width/2, s$q[1], x + width/2, s$q[3], col = adjustcolor(fill, alpha.f = alpha), border = edge,
    lwd = lwd)
  segments(x - width/2, s$q[2], x + width/2, s$q[2], col = edge, lwd = lwd * 2)
  if (outliers && length(s$out))
    points(rep(x, length(s$out)), s$out, pch = 16, cex = 0.37, col = edge)
}
hbox <- function(v, y, fill, edge, width = 0.64, lwd = 0.65) {
  s <- stats(v)
  segments(s$wh[1], y, s$wh[2], y, col = edge, lwd = lwd)
  rect(s$q[1], y - width/2, s$q[3], y + width/2, col = fill, border = edge, lwd = lwd)
  segments(s$q[2], y - width/2, s$q[2], y + width/2, col = edge, lwd = 2 * lwd)
  if (length(s$out))
    points(s$out, rep(y, length(s$out)), pch = 16, cex = 0.37, col = edge)
}

# Use the printed panel dimensions in points. Both marginal plots use the
# same coordinate limits as the scatter plot.
page <- c(136, 127)
pdf("figures/Fig1b.pdf", width=page[1]/72, height=page[2]/72, pointsize=8,
    family="Helvetica", bg="transparent")
par(mar=rep(0,4), oma=rep(0,4), lend="butt", xpd=NA)
plot.new()
plot.window(c(0,page[1]),c(0,page[2]),xaxs="i",yaxs="i")
text(5,113,"b",cex=1.5)
newplot <- function(fig,xlim,ylim) {
  par(fig=fig/rep(page,each=2), new=TRUE, mar=rep(0,4), xaxs="i", yaxs="i", xpd=FALSE)
  plot.new()
  plot.window(xlim=xlim,ylim=ylim)
}
# The zero lines and tick spacing match the revised Fig. 1b.
xl <- (c(18.590,107.674)-61.1936)/80.25124
yl <- (c(14.217,98.650)-50.6955)/90.60339
xa <- seq(-.5,.5,.25)
ya <- seq(-.25,.5,.25)
stopifnot(all(pc$PCoA1 >= xl[1] & pc$PCoA1 <= xl[2]),
          all(pc$PCoA2 >= yl[1] & pc$PCoA2 <= yl[2]))
edge <- "#303030"
grid_col <- "#EBEBEB"
# Top marginal boxplot
newplot(c(18.590,107.674,103.233,124.340),xl,c(.4,2.6))
abline(v=seq(-.375,.375,.25),col=grid_col,lwd=.19)
abline(v=xa,h=1:2,col=grid_col,lwd=.39)
la <- letters_for(pc,"PCoA1")
for(i in 1:2) {
  v <- pc$PCoA1[pc$Group==lev[i]]
  hbox(v,i,group_fill[i],edge,width=.75,lwd=.39)
  text(max(v)+.06,i,la[lev[i]],cex=.52)
}
box(lwd=.5)
axis(1,at=xa,labels=FALSE,tck=-.07,lwd=.5)
# Scatter plot, with the original 2.533 pt marker diameter and 0.195 pt stroke
newplot(c(18.590,107.674,14.217,98.650),xl,yl)
radius_in <- 2.533 / (2 * 72)
symbols(pc$PCoA1,pc$PCoA2,circles=rep(1,nrow(pc)),inches=radius_in,
        bg=adjustcolor(group_fill[pc$Group],alpha.f=.902),fg="#000000E6",lwd=.26,add=TRUE)
abline(h=0,v=0,lty="13",lwd=.39)
box(lwd=.5)
axis(1,at=xa,labels=FALSE,tck=-.015,lwd=.5)
axis(2,at=ya,labels=FALSE,tck=-.015,lwd=.5)
par(xpd=NA)
text(xa,yl[1]-.045,ifelse(xa==0,"0",sprintf("%.2f",xa)),cex=.52)
text(xl[1]-.019,ya,sprintf("%.2f",ya),adj=c(1,.5),cex=.52)
text(mean(xl),yl[1]-.113,sprintf("PCoA 1 (%.1f%%)",eig_percent[1]),cex=.59)
text(xl[1]-.162,mean(yl),sprintf("PCoA 2 (%.1f%%)",eig_percent[2]),srt=90,cex=.59)
pval <- ARG.div[["Pr(>F)"]][1]
ptext <- if(pval < .001) "p < 0.001" else paste("p =",format(pval,digits=3))
text(xl[1]+.028,yl[2]-.049,sprintf("R\u00b2 = %.2f",ARG.div$R2[1]),adj=c(0,.5),cex=.52)
text(xl[1]+.028,yl[2]-.109,ptext,adj=c(0,.5),cex=.52)
rect(-.124,-.352,.332,-.227,border="black",col="white",lwd=.14)
ly <- c(-.264,-.321)
symbols(rep(-.09,2),ly,circles=c(1,1),inches=radius_in,fg=NA,
        bg=adjustcolor(group_fill,alpha.f=.902),add=TRUE)
text(-.06,ly,lev,adj=c(0,.5),cex=.52)
# Right marginal boxplot
newplot(c(112.254,134.526,14.217,98.650),c(.4,2.6),yl)
abline(h=seq(-.375,.375,.25),col=grid_col,lwd=.19)
abline(v=1:2,h=ya,col=grid_col,lwd=.39)
la <- letters_for(pc,"PCoA2")
for(i in 1:2) {
  v <- pc$PCoA2[pc$Group==lev[i]]
  vbox(v,i,group_fill[i],edge,width=.75,alpha=1,lwd=.39,outliers=TRUE)
  text(i,max(v)+.041,la[lev[i]],cex=.52)
}
box(lwd=.5)
axis(2,at=ya,labels=FALSE,tck=-.07,lwd=.5)
dev.off()
