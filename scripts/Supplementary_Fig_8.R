# Supplementary Fig. 8 and Supplementary Table 9
# Use the unscaled counts and MAG order from Fig. 4a,b.
raw <- read.csv("data/MAG_bigtable.csv", check.names = FALSE)
X <- cbind(ARG_count = rowSums(raw[11:23]), MGE_count = rowSums(raw[24:28]),
           VFG_count = rowSums(raw[29:41]))
out <- "figures"
dir.create(out, showWarnings = FALSE)
d <- dist(X)
ks <- 3:12
seeds <- 1:10000
RNGkind("Mersenne-Twister", "Inversion", "Rejection")

fit_k <- function(k) {
  kmeans(X, centers = k, nstart = 1, iter.max = 10, algorithm = "Hartigan-Wong")
}

silhouette_width <- function(fit) mean(cluster::silhouette(fit$cluster, d)[, 3])

# Davies–Bouldin index with Euclidean distances and root-mean-square radii.
db_index <- function(fit) {
  radius <- sqrt(fit$withinss / fit$size)
  ratio <- outer(radius, radius, "+") / as.matrix(dist(fit$centers))
  diag(ratio) <- -Inf
  mean(apply(ratio, 1, max))
}

# Score the Fig. 4 partition separately from the initialization runs.
set.seed(20261222)
ref <- fit_k(3)
ref_sil <- silhouette_width(ref)
ref_db <- db_index(ref)
canonical <- function(g) match(g, unique(g))
reference <- canonical(ref$cluster)

one_run <- function(seed) {
  set.seed(seed)
  fits <- lapply(ks, fit_k)
  s <- vapply(fits, silhouette_width, numeric(1))
  b <- vapply(fits, db_index, numeric(1))
  c(same = identical(canonical(fits[[1]]$cluster), reference),
    best_s = ks[which.max(s)], best_d = ks[which.min(b)],
    setNames(s, paste0("sil_", ks)), setNames(b, paste0("db_", ks)))
}
runs <- t(vapply(seeds, one_run, numeric(3 + 2 * length(ks))))
write.csv(data.frame(seed = seeds, runs), file.path(out, "Supplementary_Fig_8_runs.csv"),
          row.names = FALSE)

summarise_scores <- function(m) {
  t(apply(m, 2, function(v) {
    c(avg = mean(v), lo = unname(quantile(v, 0.025)),
      hi = unname(quantile(v, 0.975)), med = median(v))
  }))
}
sil <- summarise_scores(runs[, paste0("sil_", ks)])
db <- summarise_scores(runs[, paste0("db_", ks)])
tab <- data.frame(k = ks, silhouette_mean = sil[, "avg"], DB_mean = db[, "avg"],
                  silhouette_p025 = sil[, "lo"], silhouette_p975 = sil[, "hi"],
                  DB_p025 = db[, "lo"], DB_p975 = db[, "hi"],
                  silhouette_median = sil[, "med"], DB_median = db[, "med"])
write.csv(tab, file.path(out, "Supplementary_Table_9.csv"), row.names = FALSE)
write.csv(data.frame(k = 3, silhouette = ref_sil, DB = ref_db,
                     A = ref$size[1], B = ref$size[2], C = ref$size[3]),
          file.path(out, "Fig4_scores.csv"), row.names = FALSE)
same <- runs[, "same"] == 1
both <- runs[, "best_s"] == 3 & runs[, "best_d"] == 3
matching <- data.frame(total_grids = nrow(runs), same_partition = sum(same),
                       both_favour_k3 = sum(both), same_and_both = sum(same & both))
write.csv(matching, file.path(out, "K3_sensitivity.csv"), row.names = FALSE)
print(matching)

# Plot the means and 2.5th–97.5th percentiles across single-start fits.
draw_figure <- function(sil, db) {
  ink <- "#14191D"
  line <- "#EB9000"
  dot <- "#CA7500"
  bar <- "#80919A"
  titles <- c("Mean silhouette score", "Davies\u2013Bouldin index")
  limits <- list(c(0.38, 0.69), c(0.49, 0.968))
  ticks <- list(seq(0.40, 0.65, 0.05), seq(0.50, 0.95, 0.05))
  par(mfrow = c(1, 2), cex = 0.83)
  par(mar = c(3.55, 3.72, 2.72, 1.12), xaxs = "i", yaxs = "i", fg = ink,
      col = ink, col.axis = ink, col.lab = ink, lend = "round", las = 1)
  for (j in 1:2) {
    a <- list(sil, db)[[j]]
    plot.new()
    plot.window(xlim = c(2.4, 12.6), ylim = limits[[j]])
    axis(1, at = ks, tcl = -0.29, mgp = c(2, 0.45, 0), cex.axis = 0.92, lwd = 0.92)
    axis(2, at = ticks[[j]], labels = sprintf("%.2f", ticks[[j]]), tcl = -0.29,
         mgp = c(2, 0.51, 0), cex.axis = 0.92, lwd = 0.92)
    box(lwd = 0.92)
    mtext("Number of clusters (k)", side = 1, line = 1.85, cex = 1.01)
    mtext(titles[j], side = 3, line = 0.80, cex = 1.09, font = 2)
    mtext(letters[j], side = 3, line = 0.77, at = 0.84, adj = 0, cex = 1.30, font = 2)
    segments(ks, a[, "lo"], ks, a[, "hi"], col = bar, lwd = 1.02)
    for (end in c("lo", "hi"))
      segments(ks - 0.135, a[,end], ks + 0.135, a[,end], col = bar, lwd = 1.02)
    lines(ks, a[, "avg"], col = line, lwd = 1.52)
    points(ks, a[, "avg"], pch = 16, col = dot, cex = 1.07)
    if (j == 1) {
      segments(7.00, 0.6705, 7.96, 0.6705, col = line, lwd = 1.52)
      points(7.48, 0.6705, pch = 16, col = dot, cex = 1.07)
      text(8.10, 0.6705, "Mean across runs", adj = c(0, 0.5), cex = 0.96)
      segments(7.48, 0.640, 7.48, 0.657, col = bar, lwd = 1.02)
      segments(7.34, c(0.640, 0.657), 7.62, c(0.640, 0.657), col = bar, lwd = 1.02)
      text(8.10, 0.6485, "2.5th\u201397.5th percentiles", adj = c(0, 0.5), cex = 0.96)
    }
  }
}

pdf(file.path(out, "Supplementary_Fig_8.pdf"), width = 7, height = 3.625,
    pointsize = 10, family = "Helvetica", useDingbats = FALSE,
    encoding = "WinAnsi.enc", bg = "white", title = "Supplementary Fig. 8")
draw_figure(sil, db)
invisible(dev.off())
