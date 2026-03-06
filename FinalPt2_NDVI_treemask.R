library(lidR)
library(terra)

# ---- Load LAS and rasters ----
las_file <- readLAS("C:/Users/worle/OneDrive/Desktop/FORS491/Final/processed/ChipmunkMerge.laz")
chm_r    <- rast("C:/Users/worle/OneDrive/Desktop/FORS491/Final/outputs/CHM_Real.tif")
ndvi_r   <- rast("C:/Users/worle/OneDrive/Desktop/FORS491/Final/processed/ChipmunkNDVI_Clip6514.tif")

# ---- Extract LAS coordinates ----
las_coords <- cbind(las_file$X, las_file$Y)

# ---- Identify "tree points" using CHM ----
# Use the same min_tree_height or vegetation mask you used for treetops
chm_vals <- terra::extract(chm_r, las_coords)[[names(chm_r)]]
tree_mask <- chm_vals >= 2.5   # TRUE for points belonging to trees

# ---- Extract NDVI only for tree points ----
ndvi_vals <- rep(NA_real_, nrow(las_coords))
ndvi_vals[tree_mask] <- terra::extract(ndvi_r, las_coords[tree_mask, ])[[1]]

#plot(las_file, col = "NDVI")

# ---- Add as LAS extra attribute ----
las_file <- add_attribute(las_file, ndvi_vals, "NDVI")

# ---- Optional: add tree height from CHM for tree points ----
tree_height <- rep(NA_real_, nrow(las_coords))
tree_height[tree_mask] <- chm_vals[tree_mask]
las_file <- add_attribute(las_file, tree_height, "TreeHeight")

# ---- Save colored LAS ----
writeLAS(las_file, "C:/Users/worle/OneDrive/Desktop/FORS491/Final/outputs/colored_trees_only.las", index = FALSE)

cat("✔ LAS saved with NDVI and TreeHeight for tree points only.\n")
