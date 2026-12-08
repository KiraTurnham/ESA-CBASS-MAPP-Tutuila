library(cluster)
library(vegan)
library(pvclust)
library(fpc)
library(tidyverse)

# 1. Compute exact Canberra distance matrix used in fit_cbb2
d_canberra <- vegdist(permanova_matrix_filtered2, method = "canberra")
my_hclust2 <- fit_cbb2$hclust

# 2. Evaluate Silhouette Width & Calinski-Harabasz across K = 2:10
k_range <- 2:10
k_metrics <- map_dfr(k_range, function(k) {
  cl <- cutree(my_hclust2, k = k)
  sil <- silhouette(cl, d_canberra)
  stats <- cluster.stats(d_canberra, cl)
  tibble(
    K              = k,
    Mean_Sil       = mean(sil[, "sil_width"]),
    Neg_Sil_Count  = sum(sil[, "sil_width"] < 0),
    CH_Index       = stats$ch,
    Dunn_Index     = stats$dunn,
    Min_Cluster_N  = min(table(cl))
  )
})

print(k_metrics)

# 3. Gap Statistic (Tibshirani 1-SE rule) using hierarchical ward.D2 on Canberra
hclust_canberra_fun <- function(x, k) {
  list(cluster = cutree(hclust(vegdist(x, method = "canberra"), method = "ward.D2"), k = k))
}
set.seed(123)
gap_stat <- clusGap(permanova_matrix_filtered2, FUN = hclust_canberra_fun, K.max = 10, B = 100)
print(gap_stat, method = "Tibs2001SEmax")
plot(gap_stat, main = "Gap Statistic (Ward.D2 + Canberra)")

# 4. Inspect pvclust AU bootstrap support on top splits of fit_cbb2
plot(fit_cbb2, hang = -1, labels = FALSE, main = "pvclust AU Support")
pvrect(fit_cbb2, alpha = 0.90, pv = "au", border = "red")

# 5. Bootstrap Jaccard stability for candidate Ks (e.g., K = 3 vs K = 4)
for (k_test in c(3, 4)) {
  cat("\n--- Cluster Stability (Jaccard) for K =", k_test, "---\n")
  set.seed(123)
  cb <- clusterboot(
    d_canberra,
    distances   = TRUE,
    B           = 200,
    bootmethod  = "boot",
    clustermethod = disthclustCBI,
    method      = "ward.D2",
    k           = k_test,
    count       = FALSE
  )
  print(round(cb$bootmean, 3))
}