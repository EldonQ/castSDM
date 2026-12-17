#' Fit Species Distribution Models
#'
#' Trains one or more SDM algorithms on prepared data. Supported models:
#' Random Forest (RF), MaxEnt, Generalised Additive Models (GAM), Generalised
#' Linear Models with quadratic terms (GLM), and Boosted Regression Trees (GBM).
#'
#' Variable selection is driven by the `cast_select` object from
#' [cast_select()]. If no screen is provided, all environmental variables
#' detected in `data` are used.
#'
#' @param data A `data.frame` with `presence` column and predictor variables.
#' @param screen A `cast_select` object from [cast_select()], or `NULL`.
#' @param models Character vector. Models to fit: `"gam"`, `"maxent"`,
#'   `"glm"`, `"rf"`, `"gbm"`. Default `c("gam", "maxent", "glm", "rf", "gbm")`.
#' @param response Character. Response column name. Default `"presence"`.
#' @param rf_ntree Integer. Number of RF trees. Default `500`.
#' @param rf_mtry Integer. RF variables considered at each split. Default
#'   `NULL` (the ranger default, `floor(sqrt(p))`).
#' @param maxent_classes Character. MaxEnt feature classes as a single string
#'   of class letters, e.g. `"l"`, `"lq"`, `"lqh"`, `"lqhp"`. Default `NULL`
#'   (the maxnet default feature set). When `tune = TRUE`, a supplied value is
#'   held fixed while the regularisation multiplier is searched.
#' @param maxent_regmult Numeric. MaxEnt regularisation multiplier. Default
#'   `NULL` (i.e. `1`, the maxnet default). When `tune = TRUE`, a supplied
#'   value is held fixed while the feature classes are searched.
#' @param tune Logical. Run a small grid search per engine (RF `mtry`;
#'   MaxEnt feature classes x regularisation multiplier) and fit with the
#'   best-scoring combination. Default `FALSE`.
#'   See Details.
#' @param tune_folds Integer. Stratified folds used by the inner grid-search
#'   scoring (MaxEnt; RF scores out-of-bag). Default `3`.
#' @param prevalence_target Numeric in (0, 1), or `NULL`. When supplied,
#'   presence and background rows are weighted so that the *weighted*
#'   prevalence equals `prevalence_target` (weight = target/n per class),
#'   with `n_bg/n_pres` an equivalent relative presence weight at target 0.5.
#'   RF uses these weights for case sampling; GAM is fitted unweighted and
#'   shifted with the shared logit offset; MaxEnt has no row-weight
#'   interface and is always fitted unweighted. Default `NULL` (unweighted:
#'   outputs stay relative suitabilities under the sampled prevalence).
#'   The shift makes the weighted mean training score equal to the target;
#'   it does not calibrate ecological occurrence probabilities. Native and
#'   shifted OOF diagnostics are retained by [cast_cv()] and [cast_diagnose()].
#' @param gam_backend `"bam"` (default: mgcv discrete fREML) or
#'   `"gam"` (previous REML fit). The faster backend is a distinct, recorded
#'   fitting policy; it is not asserted to reproduce an existing fit exactly.
#' @param num_threads Integer. Threads for RF and the fast GAM backend. Default
#'   `1` (safe under fold-parallel cross-validation; raise for a single fit).
#' @param seed Integer or `NULL`. Base random seed.
#' @param verbose Logical. Default `TRUE`.
#'
#' @return A `cast_fit` object containing fitted models and metadata. Each
#'   entry of the `models` list additionally carries a `tune` component
#'   (grid, per-combination scores, best combination) when `tune = TRUE`.
#'
#' @details
#' ## Supported Models
#' - **RF**: [ranger::ranger()] with probability output.
#' - **MaxEnt**: [maxnet::maxnet()] with logistic output. The engine never
#'   clamps predictions internally; clamping to the training range is a
#'   package-level decision (see [cast_predict()], argument `clamp`).
#' - **GAM**: [mgcv::bam()] (default) or [mgcv::gam()] with cubic regression
#'   splines (`bs = "cr"`, automatic thin-plate fallback for tied covariates).
#' - **GLM**: [stats::glm()] binomial logit model with linear and quadratic terms
#'   (`x + I(x^2)` for continuous predictors).
#' - **GBM**: [gbm::gbm()] Bernoulli boosted regression trees (`n.trees = 300`,
#'   `interaction.depth = 3`, `shrinkage = 0.05`).
#'
#' ## Hyperparameter grids (`tune = TRUE`)
#' Small default grids, informed by the reference SDM toolkits (biomod2,
#' flexsdm) but trimmed for cost:
#' - **RF** searches `mtry` around `sqrt(p)` and is scored by out-of-bag TSS
#'   (no extra refits beyond the grid itself).
#' - **MaxEnt** searches feature classes x regularisation multiplier, scored
#'   by stratified random-fold TSS with the threshold selected on the
#'   training part of each fold.
#'
#' Combinations that fail to fit (e.g. very small folds) score `NA`; if no
#' combination scores, the fixed defaults are kept with a warning.
#' Explicit RF `mtry` and MaxEnt feature/regularisation values are held fixed.
#' Selecting hyperparameters on inner data and evaluating on outer folds is
#' the nested-selection principle of Cawley & Talbot (2010): pass
#' `tune = TRUE` to [cast_cv()] to run the grid inside every outer training
#' fold, so the held-out folds never influence the chosen hyperparameters.
#'
#' @references
#' Cawley, G. C. & Talbot, N. L. C. (2010). On over-fitting in model selection
#' and subsequent selection bias in performance evaluation. *Journal of
#' Machine Learning Research*, 11, 2079-2107.
#'
#' @seealso [cast_select()], [cast_evaluate()], [cast_predict()]
#'
#' @export
cast_fit <- function(data,
                     screen       = NULL,
                     models       = c("gam", "maxent", "glm", "rf", "gbm"),
                     response     = "presence",
                     rf_ntree     = 500L,
                     rf_mtry      = NULL,
                     maxent_classes = NULL,
                     maxent_regmult = NULL,
                     tune         = FALSE,
                     tune_folds   = 3L,
                     prevalence_target = NULL,
                     num_threads  = 1L,
                     seed         = NULL,
                     verbose      = TRUE, gam_backend = c("bam", "gam")) {
  gam_backend <- match.arg(gam_backend)
  # Without this guard a matrix/tibble/NULL input reached `data[[response]]`
  # and produced an opaque low-level error -- or, for NULL, passed the
  # response check silently and fit on nothing.
  if (!is.data.frame(data)) {
    cli::cli_abort(
      "{.arg data} must be a data.frame, not {.obj_type_friendly {data}}."
    )
  }
  if (!response %in% names(data)) {
    cli::cli_abort("{.arg data} is missing the response column {.val {response}}.")
  }
  models <- tolower(models)
  if (!length(models) || anyNA(models) || anyDuplicated(models)) {
    cli::cli_abort("{.arg models} must name at least one unique model.")
  }
  valid_models <- .cast_engine_names()
  bad <- setdiff(models, valid_models)
  if (length(bad) > 0) {
    cli::cli_abort(
      "Unknown model(s): {.val {bad}}. Use one or more of: {.val {valid_models}}."
    )
  }
  num_threads <- .cast_check_scalar(num_threads, "num_threads", lower = 1, integer = TRUE)
  rf_ntree <- .cast_check_scalar(rf_ntree, "rf_ntree", lower = 1, integer = TRUE)
  if (!is.null(rf_mtry)) {
    rf_mtry <- .cast_check_scalar(rf_mtry, "rf_mtry", lower = 1, integer = TRUE)
  }
  if (!is.null(maxent_classes) &&
      (!is.character(maxent_classes) || length(maxent_classes) != 1L ||
       !grepl("^[lqpht]+$", maxent_classes))) {
    cli::cli_abort(c(
      "{.arg maxent_classes} must be a single string of feature-class letters.",
      i = "Allowed letters: l (linear), q (quadratic), p (product), h (hinge), t (threshold); e.g. {.val \"lqh\"}."
    ))
  }
  if (!is.null(maxent_regmult) &&
      (!is.numeric(maxent_regmult) || length(maxent_regmult) != 1L ||
       !is.finite(maxent_regmult) || maxent_regmult <= 0)) {
    cli::cli_abort("{.arg maxent_regmult} must be a single positive number.")
  }
  tune_folds <- .cast_check_scalar(tune_folds, "tune_folds", lower = 2, integer = TRUE)
  if (!is.null(prevalence_target) &&
      (!is.numeric(prevalence_target) || length(prevalence_target) != 1L ||
       !is.finite(prevalence_target) ||
       prevalence_target <= 0 || prevalence_target >= 1)) {
    cli::cli_abort("{.arg prevalence_target} must be a single number in (0, 1), or NULL.")
  }

  # ---- Prepare X and Y ----------------------------------------------------
  coords_df <- if (all(c("lon", "lat") %in% names(data))) {
    c_df <- data[, c("lon", "lat"), drop = FALSE]
    if (all(is.numeric(c_df$lon)) && all(is.numeric(c_df$lat))) c_df else NULL
  } else {
    NULL
  }

  # ---- Determine variables ------------------------------------------------
  env_vars <- if (!is.null(screen)) {
    if (!length(screen$selected)) {
      cli::cli_abort(c(
        "The supplied {.arg screen} has an empty {.field selected} set.",
        i = "Refit {.fun cast_select} with {.code method = \"full\"}, or pass {.code screen = NULL} to use all predictors."
      ))
    }
    screen$selected
  } else {
    get_env_vars(data, response)
  }
  cast_vars <- env_vars
  if (!length(env_vars)) cli::cli_abort("No varying numeric environmental predictors are available for fitting.")

  .cast_check_response(data[[response]], response)
  Y <- as.integer(data[[response]])
  if (anyNA(Y) || !all(c(0L, 1L) %in% unique(Y))) {
    cli::cli_abort("Model fitting requires non-missing responses and both response classes.")
  }
  X_raw <- as.data.frame(data[, env_vars, drop = FALSE], check.names = FALSE)
  # Reject non-numeric / factor predictors explicitly: silently coercing a
  # factor with as.numeric() would model its level codes, not its values.
  .cast_check_numeric_predictors(X_raw, arg = "data")
  for (col in names(X_raw)) X_raw[[col]] <- as.numeric(X_raw[[col]])
  empty <- names(X_raw)[!vapply(X_raw, function(v) any(is.finite(v)), logical(1))]
  if (length(empty)) cli::cli_abort("Predictors with no finite training values: {.val {empty}}.")

  # -- Training-set median imputation, reused by evaluate/predict/CV --
  X_impute <- vapply(X_raw, function(v) {
    m <- stats::median(v[is.finite(v)])
    if (is.finite(m)) m else 0
  }, numeric(1))
  X_raw <- .cast_impute(X_raw, X_impute)
  # -- Standardize (stored for prediction) --
  X_means <- colMeans(X_raw, na.rm = TRUE)
  X_sds   <- apply(X_raw, 2, stats::sd, na.rm = TRUE)
  X_sds[!is.finite(X_sds) | X_sds == 0] <- 1

  # -- Prevalence-correcting case weights (W3) --------------------------------
  # Weight = target/n per class, so the weighted prevalence is exactly the
  # target regardless of the sampled presence:background ratio. Evaluation
  # metrics stay unweighted: only the fitting objective is re-prevalenced.
  case_weights <- NULL
  if (!is.null(prevalence_target)) {
    n1 <- sum(Y == 1L); n0 <- sum(Y == 0L)
    if (!n1 || !n0) {
      cli::cli_abort(
        "{.arg prevalence_target} needs both response classes in {.arg data}."
      )
    }
    case_weights <- ifelse(Y == 1L, prevalence_target / n1,
                           (1 - prevalence_target) / n0)
  }

  # ---- Fit each model -----------------------------------------------------
  fitted_models <- stats::setNames(lapply(models, function(mdl) {
    .cast_fit_single_engine(
      mdl = mdl, X_raw = X_raw, Y = Y, coords_df = coords_df,
      case_weights = case_weights, rf_ntree = rf_ntree, rf_mtry = rf_mtry,
      maxent_classes = maxent_classes, maxent_regmult = maxent_regmult,
      tune = tune, tune_folds = tune_folds, gam_backend = gam_backend,
      num_threads = num_threads, seed = seed, verbose = verbose
    )
  }), models)

  # ---- Weighted training score shift (fitted offsets) ---------------------
  # With a prevalence target, every engine is shifted on the logit scale so
  # the weighted mean training prediction equals the target. Engines fitted
  # with case weights land near zero shift on their own; maxnet has no row
  # weights. This is a score convention, not occurrence-probability
  # calibration or evidence of better calibration on independent data.
  # The offsets are applied inside
  # predict_single_model(), so CV folds, evaluation, projection, effects and
  # importance all consume the shifted scores.
  calibration <- NULL
  if (!is.null(prevalence_target)) {
    offsets <- stats::setNames(rep(0, length(fitted_models)),
                               names(fitted_models))
    for (mdl in names(fitted_models)) {
      info <- fitted_models[[mdl]]
      if (is.null(info$model)) next
      p_tr <- tryCatch(
        predict_single_model(info, X_raw, coords = coords_df),
        error = function(e) rep(NA_real_, nrow(X_raw))
      )
      b <- .cast_prevalence_offset(p_tr, case_weights, prevalence_target)
      info$offset <- b
      fitted_models[[mdl]] <- info
      offsets[[mdl]] <- b
    }
    calibration <- list(
      method = "logit_shift",
      interpretation = "weighted_training_score_shift_not_occurrence_probability",
      prevalence_target = prevalence_target,
      offsets = offsets
    )
    if (verbose) {
      shown <- paste0(names(offsets), " = ",
                      formatC(offsets, digits = 3, format = "f"),
                      collapse = ", ")
      cli::cli_inform("Weighted training score shift (target {prevalence_target}): {shown}.")
    }
  }

  new_cast_fit(
    models    = fitted_models,
    cast_vars = cast_vars,
    env_vars  = env_vars,
    scaling   = list(means = X_means, sds = X_sds, impute = X_impute,
                     reference = X_raw, coords = coords_df,
                     response = Y, response_name = response,
                     prevalence_target = prevalence_target),
    screen    = screen,
    calibration = calibration
  )
}

.cast_fit_single_engine <- function(mdl, X_raw, Y, coords_df, case_weights,
                                    rf_ntree, rf_mtry, maxent_classes,
                                    maxent_regmult, tune, tune_folds,
                                    gam_backend, num_threads, seed, verbose) {
  if (verbose) cli::cli_inform("Training {.val {mdl}}...")
  engine_started <- proc.time()[["elapsed"]]

  p_rf_mtry <- rf_mtry
  p_me_classes <- maxent_classes
  p_me_regmult <- maxent_regmult
  tune_info <- NULL
  if (isTRUE(tune) && mdl %in% c("rf", "maxent")) {
    tune_info <- tryCatch(
      .cast_tune(
        mdl, X_raw, Y,
        tune_folds = tune_folds,
        rf_ntree = rf_ntree,
        case_weights = case_weights,
        fixed = list(rf_mtry = rf_mtry, maxent_classes = maxent_classes,
                     maxent_regmult = maxent_regmult),
        seed = seed, num_threads = num_threads, verbose = verbose
      ),
      error = function(e) {
        cli::cli_warn(
          "Hyperparameter tuning failed for {.val {mdl}} ({e$message}); keeping fixed defaults."
        )
        NULL
      }
    )
    if (!is.null(tune_info)) {
      p_rf_mtry <- tune_info$best$mtry
      p_me_classes <- tune_info$best$classes %||% p_me_classes
      p_me_regmult <- tune_info$best$regmult %||% p_me_regmult
    }
  }

  engine_warnings <- character()
  res <- tryCatch(
    withCallingHandlers(
      fit_traditional(
        mdl, X_raw, Y, rf_ntree, seed, num_threads,
        maxent_classes = p_me_classes,
        maxent_regmult = p_me_regmult,
        rf_mtry = p_rf_mtry,
        case_weights = case_weights, gam_backend = gam_backend,
        coords = coords_df
      ),
      warning = function(w) {
        engine_warnings <<- unique(c(engine_warnings, conditionMessage(w)))
        invokeRestart("muffleWarning")
      }
    ),
    error = function(e) {
      cli::cli_abort(c(
        "Model {.val {mdl}} failed to fit.",
        "x" = "{e$message}",
        "i" = "Refit without this engine or inspect the training data."
      ))
    }
  )
  res$warnings <- engine_warnings
  if (verbose && length(engine_warnings)) cli::cli_warn("{mdl} fit: {paste(engine_warnings, collapse = '; ')}")
  res$fit_elapsed_s <- unname(proc.time()[["elapsed"]] - engine_started)
  if (verbose) cli::cli_inform("{mdl}: fitted in {round(res$fit_elapsed_s, 1)} s.")
  if (!is.null(tune_info)) res$tune <- tune_info
  res
}

#' Extract Tuned Hyperparameters from a cast_fit
#'
#' Returns the fitted configuration, including explicit settings, so full-data
#' refitting preserves the configuration used for evaluation.
#'
#' @keywords internal
#' @noRd
.cast_tuned_args <- function(fit) {
  # Ask the registry which cast_fit() formals each engine contributes, and
  # in which field of `tune$best` the tuned value lives. This used to be a
  # chain of `if (mdl == "rf")` branches, so a new tunable engine silently
  # refit at its default unless this function was also edited.
  eng <- .cast_engines()
  out <- list()
  for (spec in eng) {
    if (length(spec$tune_args)) out[unname(spec$tune_args)] <- list(NULL)
  }
  for (mdl in names(fit$models %||% list())) {
    info <- fit$models[[mdl]]
    if (mdl == "rf" && !is.null(info$model$mtry)) out$rf_mtry <- info$model$mtry
    t <- fit$models[[mdl]]$tune
    spec <- eng[[mdl]]$tune_args
    if (is.null(t) || is.null(t$best) || is.null(spec)) next
    for (src in names(spec)) {
      val <- t$best[[src]]
      if (!is.null(val)) out[[unname(spec[[src]])]] <- val
    }
  }
  out
}

#' Impute missing predictor values from stored training statistics
#'
#' Fills `NA`s in a predictor `data.frame` column-by-column using the
#' training-set imputation vector stored in `fit$scaling$impute` (median of
#' each predictor at fit time). Columns absent from `impute` fall back to `0`.
#' Centralizing this keeps train, hold-out, spatial-CV, prediction, and
#' sensitivity pathways on the same, statistically defensible fill.
#'
#' @keywords internal
#' @noRd
.cast_impute <- function(X, impute = NULL) {
  X <- as.data.frame(X)
  for (col in names(X)) {
    if (!is.numeric(X[[col]])) X[[col]] <- as.numeric(X[[col]])
    na <- !is.finite(X[[col]])
    if (any(na)) {
      fill <- if (!is.null(impute) && col %in% names(impute) &&
                  is.finite(impute[[col]])) impute[[col]] else 0
      X[[col]][na] <- fill
    }
  }
  X
}


# ========================================================================
# Internal: Fit Traditional SDM
# ========================================================================

#' @keywords internal
#' @noRd
fit_traditional <- function(name, X, Y, rf_ntree, seed,
                             num_threads = 1L,
                             maxent_classes = NULL,
                             maxent_regmult = NULL,
                             rf_mtry = NULL,
                             case_weights = NULL, gam_backend = "bam",
                             coords = NULL) {
  switch(name,
    "rf" = {
      check_suggested("ranger", "for Random Forest")
      # ranger takes its own seed; no global set.seed() side effect.
      m <- ranger::ranger(
        presence ~ .,
        data = cbind(presence = as.factor(Y), X),
        num.trees = rf_ntree, probability = TRUE, seed = seed %||% 42L,
        mtry = rf_mtry,  # NULL keeps the ranger default floor(sqrt(nvar))
        case.weights = case_weights,  # NULL -> unweighted
        num.threads = as.integer(num_threads), verbose = FALSE
      )
      list(type = "traditional", model = m, name = "rf", num_threads = as.integer(num_threads))
    },
    "maxent" = {
      m <- .fit_maxent(X, Y, classes = maxent_classes, regmult = maxent_regmult)
      list(type = "traditional", model = m, name = "maxent",
        n_features = length(m$penalty.factor), n_active_features = length(m$betas), num_threads = 1L)
    },
    "gam" = {
      check_suggested("mgcv", "for GAM")
      df <- cbind(presence = Y, X)
      # Backtick-quote names: non-syntactic predictor names (spaces, leading
      # digits) otherwise break formula parsing and the error was swallowed
      # by the caller's tryCatch, silently dropping GAM from every fold.
      qname <- function(nm) sprintf("`%s`", gsub("`", "", nm))
      pred_terms <- vapply(seq_len(ncol(X)), function(i) {
        v <- X[, i]
        nm <- qname(colnames(X)[i])
        if (is.numeric(v) && length(unique(v)) >= 8L) {
          knots_ok <- length(unique(stats::quantile(
            v, probs = seq(0, 1, length.out = 5L), na.rm = TRUE
          ))) >= 5L
          if (knots_ok) sprintf("s(%s, k = 5, bs = 'cr')", nm) else sprintf("s(%s, k = 5)", nm)
        } else nm
      }, character(1))
      f <- stats::as.formula(
        paste("presence ~", paste(pred_terms, collapse = " + ")),
        env = asNamespace("mgcv")
      )
      # The declared GAM policy is an unweighted binomial likelihood followed
      # by an optional weighted training-score shift. The shift changes the
      # score origin; it is not equivalent to a weighted GAM fit or evidence
      # of probability calibration. RF's weighted sampling is a separate rule.
      backend <- if (gam_backend == "bam") mgcv::bam else mgcv::gam
      fit_gam <- function(formula) {
        args <- list(formula = formula, data = df, family = stats::binomial(),
          method = if (gam_backend == "bam") "fREML" else "REML", select = TRUE)
        if (gam_backend == "bam") {
          args$discrete <- any(grepl("^s\\(", attr(stats::terms(formula), "term.labels")))
          args$nthreads <- as.integer(num_threads)
        } else args$control <- mgcv::gam.control(maxit = 100L)
        do.call(backend, args)
      }
      m <- fit_gam(f)
      if (!isTRUE(m$converged)) cli::cli_abort("GAM did not converge; no unconverged fit is accepted.")
      list(type = "traditional", model = m, name = "gam",
        fit_policy = paste("unweighted binomial", gam_backend,
          if (gam_backend == "bam") "discrete fREML" else "REML"),
        backend = gam_backend, fitted_formula = paste(deparse(f), collapse = " "),
        num_threads = if (gam_backend == "bam") as.integer(num_threads) else 1L)
    },
    "glm" = {
      df <- cbind(presence = Y, X)
      qname <- function(nm) sprintf("`%s`", gsub("`", "", nm))
      pred_terms <- vapply(seq_len(ncol(X)), function(i) {
        v <- X[, i]
        nm <- qname(colnames(X)[i])
        if (is.numeric(v) && length(unique(v)) >= 5L) {
          sprintf("%s + I(%s^2)", nm, nm)
        } else {
          nm
        }
      }, character(1))
      f <- stats::as.formula(paste("presence ~", paste(pred_terms, collapse = " + ")))
      glm_args <- list(formula = f, data = df, family = stats::binomial())
      if (!is.null(case_weights)) glm_args$weights <- case_weights
      m <- do.call(stats::glm, glm_args)
      list(
        type = "traditional", model = m, name = "glm",
        fitted_formula = paste(deparse(f), collapse = " "),
        num_threads = 1L
      )
    },
    "gbm" = {
      check_suggested("gbm", "for Boosted Regression Trees (GBM)")
      df <- cbind(presence = as.numeric(Y), X)
      min_node <- min(10L, max(2L, as.integer(floor(nrow(df) * 0.05))))
      gbm_args <- list(
        formula = presence ~ .,
        data = df,
        distribution = "bernoulli",
        n.trees = 300L,
        interaction.depth = 3L,
        shrinkage = 0.05,
        n.minobsinnode = min_node,
        bag.fraction = 0.75,
        n.cores = 1L,
        verbose = FALSE
      )
      if (!is.null(case_weights)) gbm_args$weights <- case_weights
      m <- .cast_with_seed(seed %||% 42L, do.call(gbm::gbm, gbm_args))
      list(
        type = "traditional", model = m, name = "gbm",
        n_trees = 300L, num_threads = 1L
      )
    }
  )
}

#' Fit a MaxEnt (maxnet) Model
#'
#' Single construction path shared by [cast_fit()] and the MaxEnt grid
#' search, so the single-predictor augmentation trick applies in both.
#'
#' @param X Predictor data.frame (imputed, raw units).
#' @param Y Binary 0/1 response.
#' @param classes Character feature-class string (e.g. `"lqh"`), or `NULL`
#'   for the maxnet default set.
#' @param regmult Numeric regularisation multiplier, or `NULL` for `1`.
#' @keywords internal
#' @noRd
.fit_maxent <- function(X, Y, classes = NULL, regmult = NULL) {
  check_suggested("maxnet", "for MaxEnt")
  f <- if (is.null(classes)) {
    maxnet::maxnet.formula(p = Y, data = X)
  } else {
    maxnet::maxnet.formula(p = Y, data = X, classes = classes)
  }
  single_predictor <- ncol(X) == 1L
  if (single_predictor) {
    # maxnet's background augmentation drops one-column data frames to vectors.
    pres <- X[Y == 1L, , drop = FALSE]
    add <- !pres[[1]] %in% X[[1]][Y == 0L]
    X <- rbind(X, pres[add, , drop = FALSE])
    Y <- c(Y, rep(0L, sum(add)))
    # glmnet requires two columns; its excluded constant leaves the feature set unchanged.
    if (ncol(stats::model.matrix(f, X)) == 1L) f <- stats::update(f, ~ . + 1)
  }
  maxnet::maxnet(
    p = Y, data = X, f = f,
    regmult = as.numeric(regmult %||% 1),
    addsamplestobackground = !single_predictor
  )
}

# ========================================================================
# Internal: Hyperparameter grid search (C1/C2)
# ========================================================================

#' TSS at the max-TSS threshold of the supplied predictions
#' @keywords internal
#' @noRd
.tss_score <- function(pred, obs) {
  ok <- is.finite(pred) & !is.na(obs)
  pred <- as.numeric(pred[ok]); obs <- as.integer(obs[ok])
  if (!length(pred) || !all(c(0L, 1L) %in% unique(obs))) return(NA_real_)
  thr <- tryCatch(cast_threshold(pred, obs, method = "max_tss"),
                  error = function(e) NA_real_)
  .cast_tss(pred, obs, thr)
}

#' Run the Per-Engine Hyperparameter Grid Search
#'
#' Grids (biomod2/flexsdm-informed, trimmed for cost):
#' - rf: `mtry` around `sqrt(p)`, scored by out-of-bag TSS.
#' - maxent: feature classes x regularisation multiplier (each dimension held
#'   fixed when supplied via `fixed`), scored by stratified random-fold TSS.
#'
#' Returns `NULL` (keeping fixed defaults) when no combination scores.
#'
#' @keywords internal
#' @noRd
.cast_tune <- function(name, X, Y, tune_folds = 3L,
                       rf_ntree = 500L,
                       case_weights = NULL,
                       fixed = list(), seed = NULL,
                       num_threads = 1L, verbose = TRUE) {
  p <- ncol(X)
  grid <- switch(name,
    rf = data.frame(
      mtry = fixed$rf_mtry %||% unique(pmax(1L, pmin(p,
        as.integer(round(sqrt(p) * c(0.5, 1, 2)))))),
      stringsAsFactors = FALSE
    ),
    maxent = {
      cls <- fixed$maxent_classes %||% c("l", "lq", "lqh", "lqhp")
      rms <- fixed$maxent_regmult %||% c(0.5, 1, 2)
      expand.grid(classes = cls, regmult = as.numeric(rms),
                  stringsAsFactors = FALSE)
    },
    cli::cli_abort("No tuning grid for engine {.val {name}}.")
  )

  scores <- switch(name,
    rf   = .tune_rf(X, Y, grid, rf_ntree = rf_ntree, seed = seed,
                    num_threads = num_threads, case_weights = case_weights),
    maxent = .tune_maxent(X, Y, grid, tune_folds = tune_folds, seed = seed)
  )
  names(scores) <- apply(grid, 1L, function(r) paste(names(r), r, sep = "=",
                                                     collapse = ", "))
  ok <- is.finite(scores)
  if (!any(ok)) {
    if (verbose) {
      cli::cli_warn("No hyperparameter combination scored for {.val {name}}; keeping fixed defaults.")
    }
    return(NULL)
  }
  best_i <- which.max(scores)  # which.max ignores NA; any(ok) is TRUE here
  best <- as.list(grid[best_i, , drop = FALSE])
  if (verbose) {
    cli::cli_inform(
      "Tuned {.val {name}}: {.val {names(scores)[best_i]}} (TSS = {round(scores[best_i], 3)})."
    )
  }
  metric <- switch(name, rf = "tss_oob", maxent = "tss_cv")
  list(
    engine = name, metric = metric, grid = grid, scores = scores,
    best = best, best_score = unname(scores[best_i])
  )
}

#' Grid-score RF by out-of-bag TSS (ranger probability forests carry OOB
#' predictions, so no extra evaluation splits are needed). Fitting honours
#' `case_weights`; the OOB TSS itself stays unweighted.
#' @keywords internal
#' @noRd
.tune_rf <- function(X, Y, grid, rf_ntree, seed, num_threads,
                     case_weights = NULL) {
  check_suggested("ranger", "for Random Forest tuning")
  vapply(seq_len(nrow(grid)), function(i) {
    tryCatch({
      m <- ranger::ranger(
        presence ~ ., data = cbind(presence = as.factor(Y), X),
        num.trees = rf_ntree, probability = TRUE, mtry = grid$mtry[i],
        seed = (seed %||% 42L) + grid$mtry[i],
        num.threads = as.integer(num_threads),
        case.weights = case_weights,  # NULL -> unweighted
        verbose = FALSE
      )
      .tss_score(m$predictions[, "1"], Y)
    }, error = function(e) NA_real_)
  }, numeric(1))
}

#' Stratified Inner Folds for the Grid Search
#'
#' Presence and background rows are split into `tune_folds` separately, so
#' every fold sees both classes. Used by the MaxEnt grid score.
#' @keywords internal
#' @noRd
.cast_tune_folds <- function(Y, tune_folds, seed) {
  .cast_with_seed(seed, {
    idx1 <- which(Y == 1L)
    idx0 <- which(Y == 0L)
    fold <- integer(length(Y))
    fold[idx1] <- sample(rep(seq_len(tune_folds), length.out = length(idx1)))
    fold[idx0] <- sample(rep(seq_len(tune_folds), length.out = length(idx0)))
    fold
  })
}


#' Grid-score MaxEnt by stratified random-fold TSS
#'
#' The threshold is selected on the training part of each fold and applied
#' to the held-out part.
#' @keywords internal
#' @noRd
.tune_maxent <- function(X, Y, grid, tune_folds, seed) {
  fold <- .cast_tune_folds(Y, tune_folds, seed)

  vapply(seq_len(nrow(grid)), function(i) {
    fold_scores <- vapply(seq_len(tune_folds), function(f) {
      tr <- which(fold != f); te <- which(fold == f)
      m <- tryCatch(
        .fit_maxent(X[tr, , drop = FALSE], Y[tr],
                    classes = grid$classes[i], regmult = grid$regmult[i]),
        error = function(e) NULL
      )
      if (is.null(m)) return(NA_real_)
      pred <- function(idx) tryCatch(
        as.numeric(stats::predict(m, X[idx, , drop = FALSE],
                                  type = "logistic", clamp = FALSE)),
        error = function(e) rep(NA_real_, length(idx))
      )
      p_tr <- pred(tr); p_te <- pred(te)
      thr <- tryCatch(cast_threshold(p_tr, Y[tr], method = "max_tss"),
                      error = function(e) NA_real_)
      .cast_tss(p_te, Y[te], thr)
    }, numeric(1))
    if (any(is.finite(fold_scores))) {
      mean(fold_scores[is.finite(fold_scores)])
    } else {
      NA_real_
    }
  }, numeric(1))
}

# One engine record used by training receipts and fold diagnostics.
.cast_fit_table <- function(fit) {
  do.call(rbind, lapply(names(fit$models), function(name) {
    info <- fit$models[[name]]
    data.frame(model = name, backend = info$backend %||% name,
      fit_elapsed_s = info$fit_elapsed_s %||% NA_real_,
      num_threads = info$num_threads %||% NA_integer_,
      n_predictors = length(fit$env_vars),
      n_features = info$n_features %||% NA_integer_,
      n_coefficients = if (name %in% c("gam", "glm")) length(stats::coef(info$model)) else NA_integer_,
      converged = if (name %in% c("gam", "glm")) isTRUE(info$model$converged) else NA,
      n_active_features = info$n_active_features %||% NA_integer_,
      warnings = paste(info$warnings, collapse = "; "), stringsAsFactors = FALSE)
  }))
}
