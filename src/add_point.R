#!/usr/bin/Rscript

library("minfi")
library("GEOquery")
library("Rtsne")
library("umap")
library("RSpectra")
library("plotly")

source(file.path("modules", "MNPprocessIDAT_functions.R"), local = TRUE)
source(file.path("modules", "RSpectra_pca.R"), local = TRUE)
# }

args <- commandArgs()
new_point_id <- args[6]

gse <- getGEO(
  filename = file.path("assets/classes", "GSE109381_series_matrix.txt.gz"),
  GSEMatrix = TRUE,
  getGPL = FALSE
)

anno <- pData(gse)

# read raw data
channel_data <- read.metharray(new_point_id, verbose = TRUE)
channel_data@annotation <- c(array = "IlluminaHumanMethylationEPICv2",
                             annotation = "20a1.hg38")

# Illumina normalization
message("running normalization ...", Sys.time())
normalised_data <- mnp_preprocess_illumina(channel_data,
                                           normalize = "controls",
                                           bg.correct = FALSE)

rownames(normalised_data) <- sub("_.*", "", rownames(normalised_data))

# probe filtering
message("probe filtering ...", Sys.time())
amb_filter <- read.table(file.path("assets/filter",
                                   "amb_3965probes.vh20151030.txt"),
                         header = FALSE)
epic_filter <- read.table(file.path("assets/filter",
                                    "epicV1B2_32260probes.vh20160325.txt"),
                          header = FALSE)
snp_filter <- read.table(file.path("assets/filter",
                                   "snp_7998probes.vh20151030.txt"),
                         header = FALSE)
xy_filter <- read.table(file.path("assets/filter",
                                  "xy_11551probes.vh20151030.txt"),
                        header = FALSE)
rs_filter <- grep("rs", rownames(normalised_data))
ch_filter <- grep("ch", rownames(normalised_data))

# filter CpG probes
remove <- unique(c(match(amb_filter[, 1], rownames(normalised_data)),
                   match(epic_filter[, 1], rownames(normalised_data)),
                   match(snp_filter[, 1], rownames(normalised_data)),
                   match(xy_filter[, 1], rownames(normalised_data)),
                   rs_filter,
                   ch_filter))

normalised_data_filtered <- normalised_data[-remove[complete.cases(remove)], ]

#batch adjustment
message("performing batchadjustment ...", Sys.time())
methy <- getMeth(normalised_data_filtered)
unmethy <- getUnmeth(normalised_data_filtered)

# recalculate betas, illumina like
betas_test <- methy / (methy + unmethy + 100)
betas_test <- as.data.frame(t(betas_test))
message("preprocessing finished ...", Sys.time())

message("loading preprocessed data ...", Sys.time())
load(file.path("assets/beta_values", "betas.ba_2801.RData"))

# methylation classes
y <- as.factor(c(anno$`methylation class:ch1`, new_point_id))

# sd filtering to 32k probes
betas <- betas[, order(-apply(betas, 2, sd))[1:32000]]

common_cols <- intersect(colnames(betas), colnames(betas_test))

betas <- rbind(
  betas[, common_cols],
  betas_test[, common_cols]
)

# calculate first 94 PCs
pca <- prcomp_svds(betas, k = 94)

# calculate tSNE
res <- Rtsne(pca$x, pca = FALSE, max_iter = 2500, theta = 0, verbose = TRUE)

# 2D t-SNE
tsne <- data.frame(res$Y)
pdb <- cbind(tsne, y)
options(warn = -1)

# Distance computing (/!\ NOT A PREDICTION)
t_sne_distances <- sqrt(
  (pdb[2802, -3]$X1 - pdb[1:2801, -3]$X1) ** 2 +
    (pdb[2802, -3]$X2 - pdb[1:2801, -3]$X2) **2
)

t_sne_nearest_neighbors <- sort(t_sne_distances, index.return = TRUE)
t_sne_knn_predictors <- t_sne_nearest_neighbors$ix[1:5]
t_sne_knn_distances <- t_sne_nearest_neighbors$x[1:5]
t_sne_mean_distance <- mean(t_sne_knn_distances)
t_sne_knn_votes <- table(pdb$y[t_sne_knn_predictors])
t_sne_knn_votes <- t_sne_knn_votes[apply(t_sne_knn_votes != 0, 1, all)]

t_sne_knn <- c(t_sne_knn_distances,
               t_sne_mean_distance,
               names(t_sne_knn_votes),
               as.numeric(t_sne_knn_votes))

write.csv(t_sne_knn, paste(new_point_id, "_tsne_knn", ".csv", sep = ""))

classes <- levels(pdb[, 3])[seq_along(levels(y))]

centroids <- data.frame(
  CentroidX = double(),
  CentroidY = double(),
  Class_Name = character(),
  stringsAsFactors = FALSE
)

for (class in seq_along(classes)) {
  classes_points <- pdb[pdb[, 3] == classes[class], ]
  centroid_x <- mean(classes_points[[1]])
  centroid_2 <- mean(classes_points[[2]])
  class_name <- classes[class]
  centroids[nrow(centroids) + 1, ] <- c(centroid_x, centroid_2, class_name)
}

fig <- plot_ly()
fig <- fig %>% add_trace(
  data = pdb,
  x = pdb[which(pdb[, 3] != new_point_id), 1],
  y = pdb[which(pdb[, 3] != new_point_id), 2],
  type = "scatter",
  mode = "markers",
  marker = list(
    size = 8
  ),
  split = y[which(y != new_point_id)]
)

fig <- fig %>% add_trace(
  x = pdb[which(pdb[, 3] == new_point_id), ][[1]],
  y = pdb[which(pdb[, 3] == new_point_id), ][[2]],
  mode = "markers",
  marker = list(
    symbol = "x",
    size = 12
  ),
  type = "scatter",
  name = new_point_id,
  color = I("black")
)

fig <- fig %>% add_trace(
  data = centroids,
  x = centroids$CentroidX,
  y = centroids$CentroidY,
  text = centroids$Class_Name,
  marker = list(
    color = "#444444",
    symbol = "square",
    size = 1
  ),
  type = "scatter"
)

tsne_annotations <- list(
  x = centroids$CentroidX[which(centroids$Class_Name != new_point_id)],
  y = centroids$CentroidY[which(centroids$Class_Name != new_point_id)],
  text = centroids$Class_Name[which(centroids$Class_Name != new_point_id)],
  showarrow = TRUE,
  arrowhead = 7,
  ay = -17,
  ax = -12,
  font = list(color = "#000000",
    family = "sans serif",
    size = 8
  )
)

fig <- fig %>% layout(
  plot_bgcolor = "#e5ecf6",
  annotations = tsne_annotations
)

htmlwidgets::saveWidget(
  as_widget(fig),
  paste(new_point_id, "_tsne_2D.html", sep = "")
)


# 2D-UMAP
res_umap <- umap(pca$x, n_components = 2, random_state = 15)
layout <- res_umap[["layout"]]
layout <- data.frame(layout)
final <- cbind(layout, y)

umap_2dknn_distances <- sqrt(
  (final[2802, -3]$X1 - final[1:2801, -3]$X1) ** 2 +
    (final[2802, -3]$X2 - final[1:2801, -3]$X2) **2
)

umap_2d_nearest_neighbors <- sort(umap_2dknn_distances, index.return = TRUE)
umap_2d_knn_predictors <- c(umap_2d_nearest_neighbors$ix[1:21])
umap_2d_knn_distances <- c(umap_2d_nearest_neighbors$x[1:21])
umap_2d_mean_distance <- mean(umap_2d_knn_distances)
umap_2d_knn_votes <- table(final$y[umap_2d_knn_predictors])
umap_2d_knn_votes <- umap_2d_knn_votes[apply(umap_2d_knn_votes != 0, 1, all)]

umap_2d_knn <- c(umap_2d_knn_distances, umap_2d_mean_distance,
                 names(umap_2d_knn_votes),
                 as.numeric(umap_2d_knn_votes))

write.csv(umap_2d_knn, paste(new_point_id, "_umap_2d_knn", ".csv", sep = ""))

classes <- levels(final[, 3])[seq_along(levels(y))]

centroids <- data.frame(
  CentroidX = double(),
  CentroidY = double(),
  Class_Name = character(),
  stringsAsFactors = FALSE
)

fig2 <- plot_ly()
fig2 <- fig2 %>% add_trace(
  data = final,
  x = final[which(final[, 3] != new_point_id), 1],
  y = final[which(final[, 3] != new_point_id), 2],
  type = "scatter",
  mode = "markers",
  marker = list(
    size = 8
  ),
  split = y[which(y != new_point_id)]
)

fig2 <- fig2 %>% add_trace(
  x = final[which(final[, 3] == new_point_id), ][[1]],
  y = final[which(final[, 3] == new_point_id), ][[2]],
  mode = "markers",
  marker = list(
    symbol = "x",
    size = 12
  ),
  type = "scatter",
  name = new_point_id,
  color = I("black")
)

for (class in seq_along(classes)) {
  classes_points <- final[final[, 3] == classes[class], ]
  centroid_x <- mean(classes_points[[1]])
  centroid_2 <- mean(classes_points[[2]])
  class_name <- classes[class]
  centroids[nrow(centroids) + 1, ] <- c(centroid_x, centroid_2, class_name)
}

fig2 <- fig2 %>% add_trace(
  data = centroids,
  x = centroids$CentroidX,
  y = centroids$CentroidY,
  text = centroids$Class_Name,
  marker = list(
    color = "#444444",
    symbol = "square",
    size = 1
  ),
  type = "scatter"
)

umap_annotations <- list(
  x = centroids$CentroidX[which(centroids$Class_Name != new_point_id)],
  y = centroids$CentroidY[which(centroids$Class_Name != new_point_id)],
  text = centroids$Class_Name[which(centroids$Class_Name != new_point_id)],
  showarrow = TRUE,
  arrowhead = 7,
  ay = 0,
  ax = -12,
  font = list(color = "#000000",
    family = "sans serif",
    size = 8
  )
)

fig2 <- fig2 %>% layout(
  plot_bgcolor = "#e5ecf6",
  annotations = umap_annotations
)


htmlwidgets::saveWidget(
  as_widget(fig2),
  paste(new_point_id, "_umap_2D.html", sep = "")
)

res_umap <- umap(pca$x, n_components = 3, random_state = 15)
layout <- res_umap[["layout"]]
layout <- data.frame(layout)
final <- cbind(layout, y)

umap_3dknn_distances <- sqrt(
  (final[2802, -3]$X1 - final[1:2801, -3]$X1) ** 2 +
    (final[2802, -3]$X2 - final[1:2801, -3]$X2) ** 2 +
    (final[2802, -3]$X3 - final[1:2801, -3]$X3) ** 2
)

umap_3d_nearest_neighbors <- sort(umap_3dknn_distances, index.return = TRUE)
umap_3d_knn_predictors <- c(umap_3d_nearest_neighbors$ix[1:31])
umap_3d_knn_distances <- c(umap_3d_nearest_neighbors$x[1:31])
umap_3d_mean_distance <- mean(umap_3d_knn_distances)
umap_3d_knn_votes <- table(final$y[umap_3d_knn_predictors])
umap_3d_knn_votes <- umap_3d_knn_votes[apply(umap_3d_knn_votes != 0, 1, all)]

umap_3d_knn <- c(umap_3d_knn_distances,
                 umap_3d_mean_distance,
                 names(umap_3d_knn_votes),
                 as.numeric(umap_3d_knn_votes))

write.csv(umap_3d_knn, paste(new_point_id, "_umap_3d_knn", ".csv", sep = ""))

# 3D-UMAP
fig3 <- plot_ly()
fig3 <- fig3 %>% add_trace(
  final,
  x = final[which(final[, 4] != new_point_id), 1],
  y = final[which(final[, 4] != new_point_id), 2],
  z = final[which(final[, 4] != new_point_id), 3],
  mode = "markers",
  type = "scatter3d",
  color = y[which(y != new_point_id)]
)
fig3 <- fig3 %>% add_trace(
  x = final[which(final[, 4] == new_point_id), 1],
  y = final[which(final[, 4] == new_point_id), 2],
  z = final[which(final[, 4] == new_point_id), 3],
  mode = "markers",
  type = "scatter3d",
  marker = list(
    symbol = "x",
    size = 7
  ),
  name = new_point_id,
  color = I("black")
)

fig3 <- fig3 %>% layout(scene = list(xaxis = list(title = "0"),
                                     yaxis = list(title = "1"),
                                     zaxis = list(title = "2")))

htmlwidgets::saveWidget(as_widget(fig3),
                        paste(new_point_id, "umap_3D.html", sep = "_"))