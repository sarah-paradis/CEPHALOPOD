#' =============================================================================
#' SPATIAL CROSS-VALIDATION FOR CEPHALOPOD: kNNDM folds in feature space
#' =============================================================================
#' Functions that make every cross-validation step of CEPHALOPOD use kNNDM
#' folds:
#'
#'   Linnenbrink, J., Mila, C., Ludwig, M., Meyer, H. (2024). kNNDM CV: k-fold
#'   nearest-neighbour distance matching cross-validation for map accuracy
#'   estimation. Geoscientific Model Development 17, 5897-5912.
#'   doi:10.5194/gmd-17-5897-2024
#'
#' kNNDM is run with CAST::knndm(dist_space = "feature"): the folds are chosen so
#' that the nearest-neighbour distances (in predictor space) between CV test and
#' training points match those between the prediction domain (the map) and the
#' training points. Note: CAST flags kNNDM in feature space as experimental.
#'
#' Where it is used                     | Function                | Hook
#' -------------------------------------|-------------------------|-------------------------------
#' settings, stored in CALL$KNNDM       | knndm_setup()           | master, right after run_init()
#' RFE feature selection (step 6)       | knndm_rfe_index()       | code/06_query_check.R
#' tuning + evaluation folds (step 7b)  | knndm_folds()           | master, right after folds()
#' nested CV (step 9, continuous data)  | knndm_nested_last_fit() | code/09b_model_continuous.R
#'
#' Without knndm_setup() the two hooks do nothing and CEPHALOPOD behaves
#' exactly as upstream.
#'
#' Requires the CAST package (install.packages("CAST")).
#' Written 2026-11-19 (SP). See CHANGES_SP.md.
#' =============================================================================


# --- 0. Internal helpers ------------------------------------------------------

#' Sample prediction points (feature values) from the prediction domain
#' @param ENV_STACK SpatRaster (or packed raster) with one layer per predictor;
#'   non-NA cells define the prediction domain (CEPHALOPOD's CALL$ENV_DATA[[1]])
#' @param FEATURES predictor names (layer names)
#' @param N number of prediction points to sample
#' @param SEED random seed
#' @return data.frame, one column per feature
.knndm_predpoints <- function(ENV_STACK, FEATURES, N, SEED){
  if(!inherits(ENV_STACK, "SpatRaster")) ENV_STACK <- terra::rast(ENV_STACK)
  missing_layers <- setdiff(FEATURES, names(ENV_STACK))
  if(length(missing_layers) > 0){
    stop("kNNDM: predictor(s) not found in the environmental stack: ", paste(missing_layers, collapse = ", "))
  }
  set.seed(SEED)
  pp <- terra::spatSample(terra::subset(ENV_STACK, FEATURES), size = N,
                          method = "random", na.rm = TRUE, as.df = TRUE)
  pp <- as.data.frame(pp)[, FEATURES, drop = FALSE]
  pp[stats::complete.cases(pp), , drop = FALSE]
}

#' Run CAST::knndm in feature space and add a fold id per training point
#' @param TPOINTS data.frame of training feature values (rows = samples)
#' @param PREDPOINTS data.frame of prediction-domain feature values
#' @param K number of folds
#' @param S settings list (MAXP, CLUSTERING, SEED)
#' @return the knndm object, plus $fold_id (integer fold per training row)
.knndm_run <- function(TPOINTS, PREDPOINTS, K, S){
  if(!requireNamespace("CAST", quietly = TRUE)){
    stop("kNNDM: package 'CAST' is not installed - install.packages('CAST')")
  }
  tp <- as.data.frame(TPOINTS)[, colnames(PREDPOINTS), drop = FALSE]
  if(anyNA(tp)) stop("kNNDM: the training feature table contains NA values")

  args <- list(tpoints = tp, predpoints = PREDPOINTS, k = K,
               maxp = S$MAXP, clustering = S$CLUSTERING)
  # CAST >= 1.1 uses 'dist_space', older versions 'space'
  if("dist_space" %in% names(formals(CAST::knndm))) args$dist_space <- "feature" else args$space <- "feature"

  set.seed(S$SEED)
  kn <- do.call(CAST::knndm, args)

  # Fold id per training row, rebuilt from the test indices of each fold
  fold_id <- integer(nrow(tp))
  for(j in seq_along(kn$indx_test)) fold_id[kn$indx_test[[j]]] <- j
  if(any(fold_id == 0)) stop("kNNDM: some training points were not assigned to a test fold")
  kn$fold_id <- fold_id
  kn
}

#' Turn a fold id vector into an rsample object of the same class CEPHALOPOD
#' already uses (group_vfold_cv). With v = number of groups, each kNNDM fold is
#' exactly one CV fold.
.knndm_rset <- function(DATA, FOLD_ID){
  DATA$knndm_fold <- FOLD_ID
  rsample::group_vfold_cv(DATA, group = knndm_fold, v = length(unique(FOLD_ID)))
}

#' Diagnostic PDF: kNNDM distance distributions (+ optional map of the folds)
.knndm_plot <- function(KN, PDF_PATH, TITLE, LON = NULL, LAT = NULL){
  tryCatch({
    grDevices::pdf(PDF_PATH, width = 8, height = 6)
    on.exit(grDevices::dev.off(), add = TRUE)
    p <- plot(KN)
    if(inherits(p, "ggplot")){
      p <- p + ggplot2::ggtitle(TITLE, subtitle = paste0("kNNDM in feature space - W = ", signif(KN$W, 3)))
    }
    print(p)
    if(!is.null(LON) && !is.null(LAT)){
      graphics::plot(LON, LAT, col = KN$fold_id, pch = 20, cex = 0.5,
                     xlab = "Longitude", ylab = "Latitude",
                     main = paste(TITLE, "- samples coloured by fold"))
      graphics::legend("bottomleft", legend = paste("Fold", sort(unique(KN$fold_id))),
                       col = sort(unique(KN$fold_id)), pch = 20, cex = 0.7, bg = "white")
    }
  }, error = function(e) message("--- kNNDM: diagnostic plot failed (", conditionMessage(e), ") - run continues"))
  invisible(NULL)
}


# --- 1. Settings: call once in the master, right after run_init() -------------

#' @param FOLDER_NAME run name (output/<FOLDER_NAME>/)
#' @param NESTED TRUE = nested CV in step 9: each outer fold is re-tuned on its
#'   own training part (inner kNNDM folds). About (NFOLD + 1) x the tuning time.
#' @param MAXP maximum fold size as a proportion of the samples (CAST default 0.5)
#' @param CLUSTERING "kmeans" (as in CAST's feature-space example) or "hierarchical"
#' @param N_PRED number of prediction-domain points sampled from the predictor grids
#' @param K_INNER number of inner folds for the nested CV (default: same as NFOLD)
#' @param SEED random seed (prediction-point sampling and clustering)
knndm_setup <- function(FOLDER_NAME, NESTED = TRUE, MAXP = 0.5, CLUSTERING = "kmeans",
                        N_PRED = 2000, K_INNER = NULL, SEED = 123){
  if(!requireNamespace("CAST", quietly = TRUE)){
    stop("kNNDM: package 'CAST' is not installed - install.packages('CAST')")
  }
  load(paste0(project_wd, "/output/", FOLDER_NAME, "/CALL.RData"))
  CALL[["KNNDM"]] <- list(DIST_SPACE = "feature",
                          NESTED = NESTED,
                          MAXP = MAXP,
                          CLUSTERING = CLUSTERING,
                          N_PRED = N_PRED,
                          K_INNER = if(is.null(K_INNER)) CALL$NFOLD else K_INNER,
                          SEED = SEED,
                          CAST_VERSION = as.character(utils::packageVersion("CAST")))
  save(CALL, file = paste0(project_wd, "/output/", FOLDER_NAME, "/CALL.RData"))
  message(paste0("--- kNNDM: enabled (feature space, k = ", CALL$NFOLD,
                 ", nested = ", NESTED, ", CAST ", CALL$KNNDM$CAST_VERSION, ")"))
  invisible(CALL$KNNDM)
}


# --- 2. RFE folds: called from code/06_query_check.R --------------------------

#' @return list(indx_train, indx_test) for caret::rfeControl(index, indexOut),
#'   built on the current QUERY rows and the features left after the univariate
#'   and correlation filters
knndm_rfe_index <- function(QUERY, CALL, PDF_PATH = NULL){
  S <- CALL$KNNDM
  features <- QUERY$SUBFOLDER_INFO$ENV_VAR
  pp <- .knndm_predpoints(CALL$ENV_DATA[[1]], features, S$N_PRED, S$SEED)
  kn <- .knndm_run(QUERY$X[, features, drop = FALSE], pp, CALL$NFOLD, S)
  message(paste("--- kNNDM (RFE):", length(kn$indx_test), "folds on", length(features),
                "features - W =", signif(kn$W, 3)))
  if(!is.null(PDF_PATH)){
    .knndm_plot(kn, PDF_PATH, "kNNDM folds used for the RFE",
                LON = QUERY$S$decimallongitude, LAT = QUERY$S$decimallatitude)
  }
  idx_train <- kn$indx_train
  idx_test <- kn$indx_test
  names(idx_train) <- names(idx_test) <- paste0("Fold", seq_along(idx_train))
  list(indx_train = idx_train, indx_test = idx_test)
}


# --- 3. Step 7b: replace CEPHALOPOD's folds -----------------------------------

#' Same interface as CEPHALOPOD's folds(): call with mcmapply() right after it.
#' Rebuilds QUERY$FOLDS (used for tuning in 09 and evaluation in 10) from kNNDM
#' folds computed on the final selected features, and stores the settings and
#' prediction points in QUERY$CV for the nested CV.
knndm_folds <- function(FOLDER_NAME = NULL, SUBFOLDER_NAME = NULL){
  # --- 3.1. Logs and data
  sinkfile <- log_sink(FILE = file(paste0(project_wd, "/output/", FOLDER_NAME, "/", SUBFOLDER_NAME, "/log.txt"), open = "a"),
                       START = TRUE)
  message(paste(Sys.time(), "******************** START : knndm_folds ********************"))
  load(paste0(project_wd, "/output/", FOLDER_NAME, "/CALL.RData"))
  load(paste0(project_wd, "/output/", FOLDER_NAME, "/", SUBFOLDER_NAME, "/QUERY.RData"))

  if(is.null(CALL$KNNDM)){
    message("--- kNNDM: not enabled (knndm_setup() was not called) - keeping CEPHALOPOD's folds")
    log_sink(FILE = sinkfile, START = FALSE)
    return(SUBFOLDER_NAME)
  }
  S <- CALL$KNNDM
  features <- QUERY$SUBFOLDER_INFO$ENV_VAR

  # Full table built by folds(): (transformed) target + features + sample info, same row order as QUERY
  dat <- QUERY$FOLDS$resample_split$splits[[1]]$data

  # --- 3.2. kNNDM on the selected features
  pp <- .knndm_predpoints(CALL$ENV_DATA[[1]], features, S$N_PRED, S$SEED)
  kn <- .knndm_run(dat[, features, drop = FALSE], pp, CALL$NFOLD, S)
  if(length(unique(kn$fold_id)) != CALL$NFOLD){
    stop("kNNDM returned ", length(unique(kn$fold_id)), " folds but NFOLD = ", CALL$NFOLD,
         " (CEPHALOPOD's evaluation expects exactly NFOLD folds)")
  }

  # --- 3.3. Rebuild QUERY$FOLDS exactly like code/07_folds.R does
  folds <- .knndm_rset(dat, kn$fold_id)
  QUERY$FOLDS <- list(resample_split = folds)
  for(i in 1:nrow(folds)){
    fold_name <- folds$id[i]
    QUERY$FOLDS[["resample_folds"]][[fold_name]][["assessment"]] <- folds$splits[[i]] %>% rsample::assessment()
    QUERY$FOLDS[["resample_folds"]][[fold_name]][["analysis"]] <- folds$splits[[i]] %>% rsample::analysis()
  }

  # --- 3.4. Settings for the nested CV and for the record
  QUERY$CV <- list(METHOD = "kNNDM", DIST_SPACE = "feature", FEATURES = features,
                   W = kn$W, FOLD_ID = kn$fold_id, PREDPOINTS = pp,
                   NESTED = S$NESTED, K_INNER = S$K_INNER, MAXP = S$MAXP,
                   CLUSTERING = S$CLUSTERING, SEED = S$SEED, CAST_VERSION = S$CAST_VERSION)

  message(paste("--- kNNDM: replaced the CV folds -", CALL$NFOLD, "folds on", length(features),
                "features - W =", signif(kn$W, 3), "- fold sizes:",
                paste(as.vector(table(kn$fold_id)), collapse = " / ")))
  if(isTRUE(S$NESTED)) message("--- kNNDM: nested CV enabled for model fitting (step 9)")

  .knndm_plot(kn, paste0(project_wd, "/output/", FOLDER_NAME, "/", SUBFOLDER_NAME, "/02c_knndm_folds.pdf"),
              "kNNDM folds used for tuning and evaluation",
              LON = dat$decimallongitude, LAT = dat$decimallatitude)

  # --- 3.5. Save and close logs
  save(QUERY, file = paste0(project_wd, "/output/", FOLDER_NAME, "/", SUBFOLDER_NAME, "/QUERY.RData"))
  log_sink(FILE = sinkfile, START = FALSE)
  return(SUBFOLDER_NAME)
}


# --- 4. Nested CV: called from code/09b_model_continuous.R --------------------

#' For each outer kNNDM fold: compute inner kNNDM folds on the outer training
#' part, tune the hyperparameters there only, then fit on the outer training
#' part and predict the outer test part. Returns the same structure as
#' CEPHALOPOD's final_fit (one last_fit() result per outer fold), so evaluation
#' (10b) is unchanged and now uses predictions from folds that never saw the
#' data used for tuning.
#' @param MODEL_WF the un-tuned workflow (model_wf in 09b)
#' @param MODEL_GRID the hyperparameter grid (NULL = nothing to tune, e.g. GLM)
#' @param QUERY the QUERY object (needs QUERY$CV from knndm_folds())
knndm_nested_last_fit <- function(MODEL_WF, MODEL_GRID, QUERY){
  S <- QUERY$CV
  outer <- QUERY$FOLDS$resample_split

  lapply(seq_along(outer$splits), function(x){
    split_x <- outer$splits[[x]]

    if(is.null(MODEL_GRID)){
      wf_x <- MODEL_WF
    } else {
      inner_dat <- rsample::analysis(split_x)
      kn <- .knndm_run(inner_dat[, S$FEATURES, drop = FALSE], S$PREDPOINTS, S$K_INNER, S)
      inner <- .knndm_rset(inner_dat, kn$fold_id)
      res <- tune::tune_grid(MODEL_WF, resamples = inner, grid = MODEL_GRID,
                             metrics = yardstick::metric_set(yardstick::rmse),
                             control = tune::control_grid(verbose = FALSE, allow_par = FALSE))
      best <- tune::select_best(res, metric = "rmse")
      par_names <- setdiff(names(best), ".config")
      message(paste0("--- NESTED CV: outer fold ", x, " - inner W = ", signif(kn$W, 3), " - best: ",
                     paste(par_names, signif(unlist(best[1, par_names]), 3), sep = " = ", collapse = ", ")))
      wf_x <- tune::finalize_workflow(MODEL_WF, best)
    }

    tune::last_fit(wf_x, split_x)
  })
}
