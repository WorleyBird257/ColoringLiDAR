library(terra)        # raster handling
library(sf)           # vector handling
library(lidR)         # lidar

las_fp      <- "C:/Users/worle/OneDrive/Desktop/FORS491/Final/processed/ChipmunkMerge.laz"       # LAS file
out_dir     <- "C:/Users/worle/OneDrive/Desktop/FORS491/Final/outputs"

# Read LAS file: Open with LAScatalog
las <- readLAScatalog(las_fp)
opt_chunk_size(las) <- 500    # meters or cells depending on algorithm
opt_chunk_buffer(las) <- 10
opt_output_files(las) <- "C:/Users/worle/OneDrive/Desktop/FORS491/Final/outputs/ALS_Classified/chunk_{ID}"    # keep rasters in memory
opt_progress(las)     <- TRUE
opt_laz_compression(las) <- FALSE

# =============================  
# 1. CHM creation and ALS normalization
# =============================

# Classify ground
# --- Cloth Simulation Filter
mycsf <- csf(
  sloop_smooth     = TRUE,
  class_threshold  = 0.2,
  cloth_resolution = 0.25,
  rigidness        = 3,
  time_step        = 0.60
)

# ---- ALS classify ground 
las_csf <- classify_ground(las, mycsf)
?grid_terrain
# -------- merge tiles back into one file
files <- las_csf@data$filename

las_list <- lapply(files, readLAS)
las_all  <- do.call(rbind, las_list)

##sanity check
gnd <- filter_ground(las_all) 
plot(gnd, size = 3, bg = "white") 

writeLAS(las_all, file.path(out_dir, "ChipmunkPeak_Merge_C.las"), index = FALSE)





summary(las_all$Z)        # raw elevations
range(las_all$Z)
plot(las_all$Z) 



# ---- build Digital Terrain Model
dtm <- rasterize_terrain(las_all, res = 1, tin())
summary(values(dtm))

# ---- normalize point cloud
las_norm <- normalize_height(las_all, dtm)
summary(las_norm$Z)
writeLAS(las_norm, file.path(out_dir, "ChipmunkPeak_Merge_normC.las"), index = FALSE)

# ---- Produce Digital Surface Model
dsm <- rasterize_canopy(las_all, res=1, pitfree())
summary(values(dsm))
dsm <- resample(dsm, dtm, method = "bilinear")
dsm <- crop(dsm, dtm)
# ---- build Canopy Height Model
chm <- (dsm - dtm)

# - Sanity Checks
summary(values(chm)) 
hist(chm)
plot(chm)


las_norm <- normalize_height(las_all, dtm)
chm <- rasterize_canopy(las_norm, res = 1, algorithm = p2r())

# --- post-processing CHM
chm[chm < 0] <- 0 # floor tolerance #only needed because i never normalized las
chm[chm > 35] <- 35 # ceiling (m)


chm_filled <- focal(chm, w = matrix(1, 5, ,5), fun = mean, na.policy = "only")
chm_filled[is.na(chm_filled)] <- 0  # replace remaining NAs with 0

# - Sanity Checks
summary(values(chm_filled))
plot(chm_filled)

#chm_normalized <- normalize_height(chm_filled)
crs(chm_filled) <- "EPSG:6514" # Assign coordinate system to new raster

# Save outputs: to avoid reprocessing
writeRaster(dtm, file.path(out_dir, "Chipmunk_DTM.tif"))
writeRaster(dsm, file.path(out_dir, "Chipmunk_DSM.tif"))
writeRaster(chm_filled, file.path(out_dir, "Chipmunk_CHM.tif"))
writeRaster(chm_filled, file.path(out_dir,
                                  "CHM_Real.tif"),
            overwrite = TRUE)# **** NO NA vals