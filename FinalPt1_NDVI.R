library(lidR)
library(terra)

base_dir <- "C:/Users/worle/OneDrive/Desktop/FORS491/Final/processed"

las_path <- "C:/Users/worle/OneDrive/Desktop/FORS491/Final/processed/ChipmunkMerge.laz"
chm_path <- "C:/Users/worle/OneDrive/Desktop/FORS491/Final/outputs/CHM_Real.tif"
naip_path <- file.path(base_dir, "ChipmunkPeak_Clip_6514.tif")

las <- readLAScatalog(las_path)
chm <- rast(chm_path)
naip_file <- rast(naip_path)
naip_file
# Catalog Options
opt_chunk_size(las) <- 500           # chunk size in meters
opt_chunk_buffer(las) <- 20          # buffer around each chunk to avoid edge artifacts
opt_output_files(las) <- ""          # keep outputs in memory
opt_progress(las) <- TRUE

# ----------------------
# Step 1: project everything. EPSG:6514
naip_proj <- project(naip_file, crs(chm))  
crs(chm) <- "EPSG:6514"
crs(las) <- "EPSG:6514"

# Step 2: crop extents
naip_crop <- crop(naip_proj, chm)

# Step 3: resample to match CHM resolution
naip_resampled <- resample(naip_crop, chm, method="bilinear")
naip <- naip_resampled

# ---------------------------
ndvi <- (naip[[4]] - naip[[1]]) / (naip[[4]] + naip[[1]])
plot(ndvi, main="NDVI")
writeRaster(ndvi, file.path(base_dir, "ChipmunkNDVI_Clip6514.tif"), overwrite = TRUE)
