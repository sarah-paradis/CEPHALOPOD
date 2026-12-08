#' =============================================================================
#' @name query_env
#' @description This function appends the query output with environmental values 
#' extracted from rasters at the sampling stations. It also updates the query object 
#' with cleaned data (removing duplicate stations, handling missing values) and 
#' filters samples based on a minimum sample size criterion.
#'
#' The function utilizes the terra library for raster extraction and spatial operations.
#' It ensures environmental data is correctly matched to the biological observations.
#' If necessary, the function retrieves environmental data from the nearest valid cell.
#'
#' @param FOLDER_NAME A character string indicating the folder containing the output.
#' @param SUBFOLDER_NAME A list of subfolders to parallelize the process on.
#'
#' @return A data frame (X) of environmental values at the sampling stations.
#' @return Updated data frames (Y and S) with duplicate stations removed.
#' @return The updated QUERY object saved to a QUERY.RData file.
#' @return An updated list of subfolders based on the minimum sample size criterion.
#'

query_env <- function(FOLDER_NAME = NULL, SUBFOLDER_NAME = NULL) {
  
  # --- 1. Initialize function
  set.seed(123)  # Set seed for reproducibility
  
  # --- 1.1. Start logging process
  sinkfile <- log_sink(FILE = file(paste0(project_wd, "/output/", FOLDER_NAME, "/", SUBFOLDER_NAME, "/log.txt"), open = "a"),
                       START = TRUE)
  message(paste(Sys.time(), "******************** START : query_env ********************"))
  
  # --- 1.2. Load metadata and previous query
  load(paste0(project_wd, "/output/", FOLDER_NAME, "/CALL.RData"))
  load(paste0(project_wd, "/output/", FOLDER_NAME, "/", SUBFOLDER_NAME, "/QUERY.RData"))
  
  # --- 1.3. Get environmental feature names
  CALL$ENV_DATA <- lapply(CALL$ENV_DATA, function(x) terra::rast(x)) # Unpack the rasters first
  features_name <- names(CALL$ENV_DATA[[1]])
  
  # --- 2. Re-grid sample to raster resolution and filter invalid rows
  res <- terra::res(CALL$ENV_DATA[[1]])[1]  # Resolution of raster
  digit <- nchar(sub('^0+','',sub('\\.','', res)))-1  # Calculate number of decimal places in the resolution
  sample <- QUERY$S %>%
    cbind(QUERY$Y) %>%
    mutate(
      decimallatitude = round(decimallatitude + 0.5 * res, digits = digit) - 0.5 * res,
      decimallongitude = round(decimallongitude + 0.5 * res, digits = digit) - 0.5 * res
    ) %>%
    dplyr::filter(!is.na(decimallatitude) & !is.na(decimallongitude) & !is.na(month))  # Remove rows with NA in lat, long, or month
  
  # --- 2.3. Early return if insufficient data
  if (nrow(sample) <= CALL$SAMPLE_SELECT$MIN_SAMPLE) {
    log_sink(FILE = sinkfile, START = FALSE)
    return(NULL)
  }
  
  # --- 3. Group by coordinates and month, aggregate duplicate samples
  S <- sample %>%
    dplyr::select(-names(QUERY$Y)) %>%
    group_by(decimallongitude, decimallatitude, month) %>%
    reframe(across(everything(), ~ str_flatten(unique(.x), collapse = ";"))) %>% 
    mutate(ID = row_number())  # Generate new row IDs
  
  # --- 4. Average biological measurement per group of identical coordinates and month
  Y <- sample %>%
    dplyr::select(decimallongitude, decimallatitude, month, names(QUERY$Y)) %>%
    group_by(decimallongitude, decimallatitude, month) %>%
    reframe(across(everything(), \(x) mean(x, na.rm = TRUE)), .groups = "drop") %>%
    dplyr::select(names(QUERY$Y))
  
  # --- 5. Extract environmental data for the sampling stations
  X <- matrix(NA, nrow = nrow(S), ncol = length(features_name))
  to_remove <- NULL
  
  for (j in seq_len(nrow(S))) {
    month <- as.numeric(S$month[j])
    features <- CALL$ENV_DATA[[month]]
    
    xy <- S[j, c("decimallongitude", "decimallatitude")] %>% as.data.frame()
    
    # Extract environmental data using terra::extract
    env_values <- terra::extract(features, xy)[-1]
    
    # If any NA values, find the nearest non-NA cell
    # [SP 2026-12-08] Search distance from run_init(NA_SEARCH_KM = ); 0 = drop the sample (500 before)
    max_km <- if (is.null(CALL$NA_SEARCH_KM)) 500 else CALL$NA_SEARCH_KM
    if (is.na(sum(env_values)) && max_km <= 0) {
      to_remove <- c(to_remove, j)  # Mark row for removal: no predictor data at the sample
    } else if (is.na(sum(env_values))) {
      # [SP 2026-12-08] Search only the cells that can lie within max_km of the sample, not the whole grid
      # (same nearest cell; ~10 s -> well under 1 s per sample on a 0.05 deg grid). The window spans 1.02 x
      # max_km (sphere, R = 6371 km; the margin covers the ellipsoid) plus 2 cells, and is split at the dateline.
      # (Before: terra::distance() over the whole grid, then cells > 500 km set to NA.)
      pt <- terra::vect(xy, geom = c("decimallongitude", "decimallatitude"), crs = "+proj=longlat +datum=WGS84")
      lon0 <- xy$decimallongitude; lat0 <- xy$decimallatitude
      ang <- 1.02 * max_km / 6371                                        # radians
      dlat <- ang * 180 / pi + 2 * res
      dlon <- if (sin(ang) >= cos((abs(lat0) + dlat) * pi / 180)) 180 else   # window reaches a pole
        asin(sin(ang) / cos((abs(lat0) + dlat) * pi / 180)) * 180 / pi + 2 * res
      fe <- as.vector(terra::ext(features))                             # xmin, xmax, ymin, ymax
      wins <- if (dlon >= 180) list(c(fe[["xmin"]], fe[["xmax"]])) else
        if (lon0 - dlon < fe[["xmin"]]) list(c(lon0 - dlon + 360, fe[["xmax"]]), c(fe[["xmin"]], lon0 + dlon)) else
          if (lon0 + dlon > fe[["xmax"]]) list(c(lon0 - dlon, fe[["xmax"]]), c(fe[["xmin"]], lon0 + dlon - 360)) else
            list(c(lon0 - dlon, lon0 + dlon))
      best <- NULL
      for (w in wins) {
        win <- terra::ext(max(w[1], fe[["xmin"]]), min(w[2], fe[["xmax"]]), max(lat0 - dlat, fe[["ymin"]]), min(lat0 + dlat, fe[["ymax"]]))
        f_win <- terra::crop(features[[1]], win, snap = "out")
        if (all(is.na(terra::values(f_win)))) next
        r_dist <- terra::distance(f_win, pt)                            # distance to the sample (m)
        r_dist[is.na(f_win)] <- NA                                      # exclude cells without data
        r_dist[r_dist > max_km * 1e3] <- NA
        if (all(is.na(terra::values(r_dist)))) next
        m <- terra::where.min(r_dist)                                   # first nearest cell of the window
        if (is.null(best) || m[1, 3] < best$d)
          best <- list(d = m[1, 3], cell = terra::cellFromXY(features, terra::xyFromCell(r_dist, m[1, 2])))
      }

      if (!is.null(best)) {
        env_values <- terra::extract(features, best$cell) # Extract from the nearest cell
      } else {
        to_remove <- c(to_remove, j)  # Mark row for removal if too far inland
      }
    } # End if NA
    
    X[j, ] <- unlist(env_values)
  } # End j nrow(S) loop
  
  X <- as.data.frame(X)
  colnames(X) <- features_name
  
  # --- 6. Remove rows without valid environmental data
  if (length(to_remove) > 0) {
    S <- S[-to_remove, ]
    Y <- Y[-to_remove, ]
    X <- X[-to_remove, ]
    message(paste("Removed", length(to_remove), "rows due to missing environmental data."))
  }
  
  # --- 7. Filter out rare species (only for proportion data)
  if (CALL$DATA_TYPE == "proportions") {
    target_filter <- apply(Y, 2, function(x) sum(!is.na(x)))
    valid_targets <- which(target_filter >= CALL$SAMPLE_SELECT$MIN_SAMPLE)
    
    sample_filter <- rowSums(!is.na(Y[, valid_targets]))
    valid_samples <- which(sample_filter > 0)
    
    Y <- Y[valid_samples, valid_targets]
    X <- X[valid_samples, ]
    S <- S[valid_samples, ]
    
    # Normalize proportions data
    Y <- t(apply(Y, 1, function(row) row / sum(row, na.rm = TRUE)))
    
    # Update species selection in CALL object
    CALL$SP_SELECT <- colnames(Y)
    CALL$ENV_DATA <- lapply(CALL$ENV_DATA, function(x) terra::wrap(x)) # Pack the rasters before saving
    
    save(CALL, file = paste0(project_wd, "/output/", FOLDER_NAME, "/CALL.RData"))
  }
  
  # --- 8. Save updated query data
  QUERY[["Y"]] <- Y
  QUERY[["S"]] <- S
  QUERY[["X"]] <- X
  
  if (nrow(Y) >= CALL$SAMPLE_SELECT$MIN_SAMPLE && (nrow(Y) / ncol(Y)) > 1) {
    QUERY[["eval"]][["SAMPLE_SIZE"]] <- TRUE
  } else {
    QUERY[["eval"]][["SAMPLE_SIZE"]] <- FALSE
  }
  
  save(QUERY, file = paste0(project_wd, "/output/", FOLDER_NAME, "/", SUBFOLDER_NAME, "/QUERY.RData"))
  
  # --- 9. End logging and return
  log_sink(FILE = sinkfile, START = FALSE)
  
  if (QUERY[["eval"]][["SAMPLE_SIZE"]]) {
    return(SUBFOLDER_NAME)
  } else {
    message(paste("Insufficient sample size or bad row/column ratio for proportions data in", SUBFOLDER_NAME))
    return(NA)
  }
  
} # END FUNCTION

