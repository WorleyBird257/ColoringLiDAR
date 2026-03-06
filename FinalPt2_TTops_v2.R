library(terra)        # raster handling
library(sf)           # vector handling
library(lidR)         # lidar
library(dplyr)
library(exactextractr) # robust zonal extraction (uses terra objects too)
library(data.table)
library(RANN)
# ----- File paths -----
chm_N_fp    <- "C:/Users/worle/OneDrive/Desktop/FORS491/Final/processed/Normalized_Classed_CHM.tif"        # canopy height model (m)
int_fp      <- "C:/Users/worle/OneDrive/Desktop/FORS491/Final/Raw_LAS_Files/missoula11042025/Intensity/Intensity.tif"  # intensity raster (from lidar processing)
naip_fp     <- "C:/Users/worle/OneDrive/Documents/ArcGIS/Projects/FinalProjectFORS491/Extract_ChipmunkNAIP.tif"   # optional for background mapping
las_fp      <- "C:/Users/worle/OneDrive/Desktop/FORS491/Final/processed/ChipmunkMerge.laz"       # LAS file
ndvi_fp     <- "C:/Users/worle/OneDrive/Desktop/FORS491/Final/processed/ChipmunkNDVI_Clip6514.tif"
chm_r_fp    <- "C:/Users/worle/OneDrive/Desktop/FORS491/Final/outputs/CHM_Real.tif"

out_dir     <- "C:/Users/worle/OneDrive/Desktop/FORS491/Final/outputs"
dir.create(out_dir, showWarnings = FALSE)
# --- Creat Objects in R
# ----- Load rasters and LAS 
chm_norm  <- rast(chm_N_fp) # CHM_Normalized for ground masking
int_r     <- rast(int_fp)   # Intensity
naip      <- rast(naip_fp)  # NAIP      
ndvi      <- rast(ndvi_fp)  # NDVI   
chm_real  <- rast(chm_r_fp) # CHM, real

# 1) --- process raster files
# match CRS exactly
# trim to CHM extent
# align 1m grid

#ndvi_fixed <- ndvi %>%         
#  project(chm_real) %>%
#  resample(chm_real, method="bilinear") %>%
#  crop(chm_real)
int_fixed <- int_r %>%
  project(chm_real) %>%                   
  crop(chm_real) %>%                      
  resample(chm_real, method="bilinear")  
naip_fixed <- naip %>%
  project(chm_real) %>%                  
  crop(chm_real) %>%                      
  resample(chm_real, method="bilinear")

# Sanity check : Summaries
# chm; ndvi_fixed; int_fixed; naip_fixed
if (!compareGeom(chm_real, naip_fixed, stopOnError = FALSE)) stop("CHM and NDVI geometry mismatch")
if (!compareGeom(chm_real, int_fixed, stopOnError = FALSE)) stop("CHM and Intensity geometry mismatch")

# Read LAS file: Open with LAScatalog
las <- readLAScatalog(las_fp)
  opt_chunk_size(las) <- 500    # meters or cells depending on algorithm
  opt_chunk_buffer(las) <- 10
  opt_output_files(las) <- ""    # keep rasters in memory
  opt_progress(las)     <- TRUE
  opt_laz_compression(las) <- FALSE

# =============================
#  PARAMETERS
# =============================
lmf_window      <- 5
min_height      <- 1.5
min_tree_height <- 2.5

search_radius <- 6   # meters around each tree to define crown
min_pts <- 30        # minimum LiDAR points to compute stable metrics


# =============================  
# TREETOP DETECTION FROM CHM
# 
# Find treetop candidates from CHM via local maxima
# Treetops are pixels equal to the focal max and above min_height
#==============================
ttops <- locate_trees(chm_norm, lmf(ws = lmf_window))
# ----  Create vegetation mask from normalized CHM raster
# --- prevents treetop picks over bare ground or low shrubs
veg_thresh              <- 1.0       
veg_mask                <- chm_norm > veg_thresh

tt_sf <- st_as_sf(ttops)
tt_sf$chm_ht <- terra::extract(chm_real, vect(tt_sf))[,2]
tt_sf$veg_ok <- terra::extract(veg_mask, vect(tt_sf))[,2]
tt_sf <- tt_sf[tt_sf$veg_ok == 1, ]
tt_sf <- tt_sf[tt_sf$chm_ht >= min_tree_height, ]

cat("Final treetop count:", nrow(tt_sf), "\n")


# --- Pre-extract coordinates and CHM heights ---
coords <- st_coordinates(tt_sf) #precompute coords
chm_hts <- tt_sf$chm_ht

las_df <- as.data.frame(las@data)  # safe because you only read attributes
coords_las <- cbind(las_df$X, las_df$Y)
# ============================
# PREPARE OUTPUT COLUMNS
# ============================
tt_sf$crown_radius <- NA_real_
tt_sf$int_mean     <- NA_real_
tt_sf$int_sd       <- NA_real_
tt_sf$int_max      <- NA_real_
tt_sf$int_med      <- NA_real_
tt_sf$int_p95      <- NA_real_
tt_sf$n_returns    <- NA_integer_

# ============================
# MAIN LOOP
# ============================
for (i in seq_len(nrow(tt_sf))) {
  
  tx = st_coordinates(tt_sf[i, ])  # treetop location
  
  # distance to ALL LAS points (fast but memory heavy; OK for your dataset)
  d <- sqrt((coords_las[,1] - tx[1])^2 + (coords_las[,2] - tx[2])^2)
  
  # choose points within search_radius
  idx <- which(d <= search_radius)
  
  if (length(idx) < min_pts) {
    # not enough points for metrics
    next
  }
  
  pts <- las_df[idx, ]
  
  # ============================
  # CROWN RADIUS ESTIMATE
  # ============================
  # use the top 20% of horizontal distances (outer points)
  dr <- d[idx]
  dr_sorted <- sort(dr)
  outer20 <- dr_sorted[round(0.8 * length(dr_sorted)) : length(dr_sorted)]
  
  tt_sf$crown_radius[i] <- mean(outer20)
  
  
  # ============================
  # INTENSITY METRICS
  # ============================
  ints <- pts$Intensity
  
  tt_sf$int_mean[i]  <- mean(ints)
  tt_sf$int_sd[i]    <- sd(ints)
  tt_sf$int_max[i]   <- max(ints)
  tt_sf$int_med[i]   <- median(ints)
  tt_sf$int_p95[i]   <- quantile(ints, 0.95)
  tt_sf$n_returns[i] <- length(ints)
  
}

# --- Parameters ---
# meters
n_trees <- nrow(tt_sf)
n_chunks <- ceiling(n_trees / chunk_size)
# --- Output file ---
tt_out_csv <- tt_sf %>%
  mutate(
    X = st_coordinates(.)[,1],
    Y = st_coordinates(.)[,2]
  ) %>%
  st_drop_geometry() %>%
  as.data.frame()

write.csv(
  tt_out_csv,
  file.path(out_dir, "treetop_refined.csv"),
  row.names = FALSE
)
if (file.exists(output_file)) file.remove(output_file)


maxZ_raster <- grid_metrics(las, ~max(Z), res = 1)
maxZ_raster <- rast(maxZ_raster)   # converts RasterLayer → SpatRaster
summary(values(maxZ_raster))
writeRaster(maxZ_raster, file.path(out_dir, "maxZ_rast.tif"))

radius_cells <- ceiling(refine_radius / res(maxZ_raster)[1])
w <- matrix(0, 2*radius_cells+1, 2*radius_cells+1)
center <- radius_cells + 1
for(i in 1:nrow(w)) for(j in 1:ncol(w))
  if(sqrt((i-center)^2 + (j-center)^2) <= radius_cells) w[i,j] <- 1

res <- terra::extract(refined_ht_raster, tt_sf) # sanity check for proper format
str(res)
#tt_sf$height_m <- terra::extract(maxZ_raster, tt_sf)[,2]
#tt_sf$height_m <- pmax(tt_sf$height_m, tt_sf$chm_ht)

# --------------------------
# extract the raster value for each treetop (vectorized) and combine with CHM height

# extract maxZ at treetop coordinates (vectorized)
maxz_vals <- terra::extract(maxZ_raster, tt_sf)[,2]

# assign and take the maximum between raster-derived top and CHM top
tt_sf$height_m <- pmax(tt_sf$chm_ht, maxz_vals, na.rm = TRUE)

# filter again by minimum height
tt_sf <- tt_sf %>% filter(height_m >= min_tree_height)

#recompute coords:
coords <- st_coordinates(tt_sf)
chm_hts <- tt_sf$chm_ht
n_trees <- nrow(tt_sf)
n_chunks <- ceiling(n_trees / chunk_size)
# =============================
# 3. CROWN RADIUS + POLYGONS
# =============================
crowns <- crown_metrics(
  las_seg,
  func = .stdtreemetrics,        # includes Zmax, crown area, etc.
  geom = "convhull"              # ensures 2D hull for area
)

# Convert crown area to radius (equivalent circle)
crowns$crown_radius_m <- sqrt(crowns$carea / pi)

tt_sf <- tt_sf %>%
  mutate(radius = pmin(pmax(height_m * radius_factor, min_radius), max_radius))

# Remove any NA radius trees
tt_sf <- tt_sf[!is.na(tt_sf$radius), ]

# Build crown polygons
crowns_sf <- st_buffer(tt_sf, dist = tt_sf$radius)

# Keep basic fields
crowns_sf <- crowns_sf %>% 
  select(treeID, height_m, radius, geometry)

# =============================
# 4. EXTRACT NDVI, INTENSITY, CHM MEAN
# =============================
intensity_mets <- cloud_metrics(
  las_seg,
  func = ~ list(
    intensity_mean = mean(Intensity, na.rm = TRUE),
    intensity_sd   = sd(Intensity, na.rm = TRUE),
    intensity_max  = max(Intensity, na.rm = TRUE)
  )
)

# exactextractr handles SpatRaster + sf nicely
crowns_sf$ndvi_mean <- exactextractr::exact_extract(
  ndvi, crowns_sf, fun="mean"
)

crowns_sf$int_mean <- exactextractr::exact_extract(
  int_fixed, crowns_sf, fun="mean"
)

crowns_sf$chm_mean <- exactextractr::exact_extract(
  chm_real, crowns_sf, fun="mean"
)


# =============================
# 5. TREE HEALTH INDEX
# =============================

# scale to 0–1 with clamping
scale01 <- function(x){
  if (all(is.na(x))) return(x)
  minv <- quantile(x, 0.01, na.rm=TRUE)
  maxv <- quantile(x, 0.99, na.rm=TRUE)
  x2 <- (x - minv) / (maxv - minv)
  pmax(pmin(x2, 1), 0)
}

crowns_sf$ndvi_s   <- scale01(crowns_sf$ndvi_mean)
crowns_sf$int_s    <- scale01(crowns_sf$int_mean)

crowns_sf$health_index <- crowns_sf$ndvi_s  # just scaled NDVI
crowns_sf$health_class <- cut(
  crowns_sf$health_index,
  breaks = c(-Inf, 0.35, 0.6, Inf),
  labels = c("Poor", "Moderate", "Good")
)

# ----- 6) Export results -----

# point table of treetops
tt_out <- tt_sf %>% select(treeID, height_m, chm_ht, geometry)
st_write(tt_out,
         file.path(out_dir, "tree_tops.shp"),
         delete_layer = TRUE)  # note: modern sf uses delete_layer
# crown polygons with attributes
st_write(crowns_sf, file.path(out_dir, "tree_crowns.shp"), delete_dsn = TRUE)

# CSV table
table_out <- crowns_sf %>%
  st_drop_geometry() %>%
  as.data.frame()
write.csv(table_out, file.path(out_dir, "tree_health_table.csv"), row.names = FALSE)

# quick summary
cat("Detected", nrow(crowns_sf), "trees.","\n", "Output written to", out_dir, "\n")


tt_sf$NDVI <- as.numeric(tt_sf$NDVI)

# Combine everything into one table
tree_health_table <- data.frame(
  treeID       = tt_sf$treeID,
  X            = coords[,1],
  Y            = coords[,2],
  chm_ht       = tt_sf$chm_ht,
  height_m     = tt_sf$height_m,
  NDVI         = tt_sf$NDVI
)

# Add scaled NDVI and health class
tree_health_table$NDVI_scaled <- (tree_health_table$NDVI - min(tree_health_table$NDVI, na.rm=TRUE)) /
  (max(tree_health_table$NDVI, na.rm=TRUE) - min(tree_health_table$NDVI, na.rm=TRUE))

tree_health_table$health_index <- tree_health_table$NDVI_scaled

tree_health_table$health_class <- cut(
  tree_health_table$health_index,
  breaks = c(-Inf, 0.35, 0.6, Inf),
  labels = c("Poor", "Moderate", "Good")
)

# Save as CSV
write.csv(tree_health_table, file.path(out_dir, "tree_health_table_with_coords.csv"), row.names = FALSE)


# ---- 7) Write  to LAS
library(data.table)
library(RANN)
library(grDevices)
tt <- fread("C:/Users/worle/OneDrive/Desktop/FORS491/Final/outputs/tree_health_table_with_coords.csv")
las_file <- readLAS("C:/Users/worle/OneDrive/Desktop/FORS491/Final/outputs/colored_cloud.las")

names(tt)
summary(tt$NDVI_scaled)
head(tt$NDVI_scaled)
nrow(tt)
# -- 
ref_coords <- as.matrix(tt[, .(X, Y)]) # treetop coords
las_coords <- cbind(las_file$X, las_file$Y)
#tmp <- terra::extract(NDVI_scaled, tt[,c("X","Y")])
#tt$NDVI <- tmp$Band_4
#summary(tt$NDVI)
#head(tt$NDVI)

nn <- nn2(ref_coords, las_coords, k = 1) # nearest number lookup
nearest_index <- nn$nn.idx[,1] # returns one value per point in LAS

las_ndvi  <- as.numeric(tt$NDVI[nearest_index])
las_h     <- as.numeric(tt$height_m[nearest_index])
#las_int2  <- as.numeric(tt$Intensity[nearest_index])

# - LAS Intensity MUST be integer 0–65535
# ------------------------------------------------------------
ndvi_scaled <- (las_ndvi - min(las_ndvi, na.rm=TRUE)) /
  (max(las_ndvi, na.rm=TRUE) - min(las_ndvi, na.rm=TRUE))


# add extrabytes
las_file <- add_attribute(las_file, ndvi_scaled, "NDVI")   # NDVI
las_file <- add_attribute(las_file, las_h, "TreeHeight")   # tree_height
projection(las_file) <- "EPSG:6514"
writeLAS(las_file, file.path(out_dir, "colored_cloud.las"), index = FALSE)
cat("✔ LAS saved with NDVI, TreeHeight", "\n", out_dir, "\n")

names(las_file) #Sanity check: are the added attributes in the file?
