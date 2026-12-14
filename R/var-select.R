# General-purpose training-fold variable screening; no species presets or count targets.
# Implements preference-ordered collinearity pruning (Dormann et al. 2013; Benito 2024)
# alongside iterative VIF and conditional BIC screening.

#' Select Environmental Predictors
#'
#' General-purpose, training-fold predictor screening for species distribution
#' models. Supports preference-ordered correlation + VIF pruning (`"collinear"`),
#' two-stage decorrelation + conditional BIC (`"collinear_bic"`), conventional
#' iterative VIF (`"vif"`), forward conditional BIC (`"bic"`), or retaining all
#' eligible predictors (`"full"`). No species-specific rules or fixed variable
#' counts are assumed.
#'
#' @param data Predictor frame with a binary presence/background response.
#' @param response Binary response name, default `"presence"`.
#' @param method Screening strategy:
#'   - `"collinear"` (default): ranks predictors by univariate binomial BIC
#'     (linear + quadratic terms, optionally placing `preference_order` first),
#'     drops zero-signal variables worse than the null BIC (`min_signal = TRUE`),
#'     then sequentially admits predictors in preference order only when pairwise
#'     `|r| <= cor_threshold` and cumulative `VIF <= vif_threshold` against
#'     already admitted variables (Dormann et al. 2013; Benito 2024).
#'   - `"collinear_bic"`: runs `"collinear"` decorrelation first, followed by a
#'     forward pass of conditional binomial BIC in preference order for compact,
#'     low-concurvity models on high-dimensional predictor pools.
#'   - `"vif"`: conventional unsupervised iterative VIF elimination.
#'   - `"bic"`: forward conditional binomial BIC without prior decorrelation.
#'   - `"full"`: retain all eligible varying numeric predictors.
#' @param seed Optional seed for interface consistency; screening is deterministic.
#' @param verbose Print the screening result.
#' @param env_vars Optional predictor names, excluding coordinates and response.
#' @param roles Optional named role metadata: numeric, binary, ordinal,
#'   identifier, nominal or cyclic. Identifiers and unencoded codes are excluded.
#' @param var_id,category Optional aligned character metadata, recorded only.
#' @param vif_threshold Maximum retained VIF, default `5`.
#' @param cor_threshold Maximum pairwise Pearson `|r|` for `"collinear"` and
#'   `"collinear_bic"`, default `0.7` (Dormann et al. 2013).
#' @param preference_order Optional character vector of predictor names to
#'   prioritise ahead of remaining candidates during `"collinear"` /
#'   `"collinear_bic"` screening (ranked internally by univariate BIC so
#'   selection is invariant to list order). All retained predictors still
#'   strictly satisfy `|r| <= cor_threshold` and `VIF <= vif_threshold`.
#'   Default `NULL` (pure data-driven univariate ranking).
#' @param min_signal Logical. For `"collinear"` / `"collinear_bic"`, drop
#'   predictors whose univariate linear+quadratic binomial BIC does not improve
#'   over the intercept-only null model. Default `TRUE`.
#' @return A `cast_select` with qualification reasons, initial/final VIF,
#'   univariate/conditional BIC scores (where applicable), and diagnostics.
#'   No measurements are imputed.
#' @references
#' Dormann, C. F. et al. (2013). Collinearity: a review of methods to deal with
#' it and a simulation study evaluating their performance. *Ecography*, 36(1), 27-46.
#'
#' Benito, B. M. (2024). collinear: Seamless Multicollinearity Management.
#' R package.
#' @seealso [cast_vif()], [cast_cv()]
#' @export
cast_select <- function(data, response = "presence",
    method = c("collinear", "collinear_bic", "vif", "bic", "full"),
    seed = NULL, verbose = TRUE, env_vars = NULL, roles = NULL,
    var_id = NULL, category = NULL, vif_threshold = 5,
    cor_threshold = 0.7, preference_order = NULL, min_signal = TRUE) {
  method <- match.arg(method)
  vif_threshold <- .cast_check_scalar(vif_threshold, "vif_threshold", lower = 1)
  cor_threshold <- .cast_check_scalar(cor_threshold, "cor_threshold",
    lower = 0, upper = 1, min_inclusive = FALSE)
  if (!is.logical(min_signal) || length(min_signal) != 1L || is.na(min_signal))
    cli::cli_abort("{.arg min_signal} must be TRUE or FALSE.")
  if (!is.null(preference_order) && (!is.character(preference_order) || anyNA(preference_order)))
    cli::cli_abort("{.arg preference_order} must be NULL or a character vector of predictor names.")
  if (!is.null(seed)) seed <- .cast_check_scalar(seed, "seed", integer = TRUE)
  if (!is.data.frame(data) || !response %in% names(data))
    cli::cli_abort("Supply a predictor frame and binary response.")
  .cast_check_response(data[[response]], response)
  if (anyNA(data[[response]])) cli::cli_abort("The selection response must be complete.")
  vars <- env_vars %||% get_env_vars(data, response)
  if (!is.character(vars) || anyNA(vars) || anyDuplicated(vars) ||
      any(!vars %in% setdiff(names(data), c(response, "lon", "lat"))))
    cli::cli_abort("env_vars must name unique predictor columns, excluding coordinates and response.")
  qualification <- .cast_predictor_qualification(data, vars, roles)
  eligible <- qualification$variable[qualification$eligible]
  metadata <- function(x, name) {
    if (is.null(x)) return(rep(NA_character_, length(vars)))
    if (!is.character(x) || anyNA(x)) cli::cli_abort("{name} must be character predictor metadata.")
    if (!is.null(names(x))) x <- x[match(vars, names(x))]
    if (length(x) != length(vars) || anyNA(x)) cli::cli_abort("{name} must cover every predictor.")
    unname(x)
  }
  qualification$construct <- metadata(var_id, "var_id")
  qualification$category <- metadata(category, "category")
  qualification$selected <- FALSE
  qualification$initial_vif <- qualification$final_vif <- NA_real_
  diagnostics <- list(algorithm = method, status = "no_eligible_predictors",
    count_policy = "no prescribed predictor count or protected categories")
  if (!length(eligible)) return(new_cast_select(character(), qualification, method, diagnostics))
  x <- data[, eligible, drop = FALSE]
  .cast_check_numeric_predictors(x)
  if (any(!is.finite(as.matrix(x))))
    cli::cli_abort("Selection requires complete finite predictors; declare missing-data QC first. No measurements are imputed.")
  ix <- match(eligible, qualification$variable)

  if (method == "full") {
    selected <- eligible
    qualification$reason[qualification$eligible] <- "prespecified_full_set"
  } else if (method %in% c("collinear", "collinear_bic")) {
    result <- .cast_select_collinear(
      x, data[[response]],
      cor_threshold = cor_threshold, vif_threshold = vif_threshold,
      preference_order = preference_order, min_signal = min_signal,
      bic_prune = identical(method, "collinear_bic")
    )
    selected <- result$selected
    qualification$reason[ix] <- result$reason[eligible]
    qualification$univariate_bic <- qualification$conditional_bic <- NA_real_
    qualification$univariate_bic[ix] <- result$univariate[eligible]
    if (!is.null(result$conditional)) qualification$conditional_bic[ix] <- result$conditional[eligible]
    qualification$initial_vif[ix] <- unname(result$initial_vif[eligible])
    qualification$final_vif[ix] <- unname(result$final_vif[eligible])
    diagnostics$vif_threshold <- vif_threshold
    diagnostics$cor_threshold <- cor_threshold
    diagnostics$null_bic <- result$null
    if (!is.null(result$final)) diagnostics$final_bic <- result$final
    diagnostics$preference_order <- preference_order
    diagnostics$n_training_rows <- nrow(x)
  } else if (method == "bic") {
    result <- .cast_select_bic(x, data[[response]])
    selected <- result$selected
    qualification$reason[ix] <- result$reason[eligible]
    qualification$univariate_bic <- qualification$conditional_bic <- NA_real_
    qualification$univariate_bic[ix] <- result$univariate[eligible]
    qualification$conditional_bic[ix] <- result$conditional[eligible]
    diagnostics$null_bic <- result$null
    diagnostics$final_bic <- result$final
    diagnostics$n_training_rows <- nrow(x)
  } else {
    result <- cast_vif(x, threshold = vif_threshold, verbose = FALSE)
    selected <- result$selected
    qualification$initial_vif[ix] <- unname(result$initial_vif[eligible])
    qualification$final_vif[ix] <- unname(result$final_vif[eligible])
    qualification$reason[qualification$eligible] <- "vif_redundancy_removed"
    qualification$reason[qualification$variable %in% selected] <- "vif_at_or_below_threshold"
    diagnostics$vif_threshold <- vif_threshold
    diagnostics$vif_log <- result$vif_log
    diagnostics$n_training_rows <- nrow(x)
  }
  qualification$selected <- qualification$variable %in% selected
  diagnostics$status <- if (length(selected)) "selected" else "no_improvement_over_null"
  if (verbose) cli::cli_inform(switch(method,
    collinear = "Collinear screening: {length(eligible)} eligible -> {length(selected)} retained (|r| <= {cor_threshold}, VIF <= {vif_threshold}).",
    collinear_bic = "Collinear+BIC screening: {length(eligible)} eligible -> {length(selected)} retained (|r| <= {cor_threshold}, VIF <= {vif_threshold}).",
    vif = "VIF screening: {length(eligible)} eligible predictors -> {length(selected)} retained; VIF <= {vif_threshold}.",
    bic = "Binomial BIC screen: {length(eligible)} eligible predictors -> {length(selected)} retained.",
    full = "Full predictor set: {length(selected)} eligible predictors retained."
  ))
  new_cast_select(selected, qualification, method, diagnostics)
}

.cast_bic_score_factory <- function(response) {
  if (length(unique(response)) != 2L)
    cli::cli_abort("Response-guided screening needs both response classes.")
  n <- length(response)
  family <- stats::binomial()
  function(design) {
    if (ncol(design) >= n) return(Inf)
    fit <- suppressWarnings(stats::glm.fit(design, response, family = family))
    if (!isTRUE(fit$converged) || fit$rank < ncol(design) || !is.finite(fit$deviance)) return(Inf)
    fit$deviance + fit$rank * log(n)
  }
}

.cast_univariate_terms <- function(data) {
  lapply(data, function(x) {
    z <- as.numeric(scale(x))
    if (length(unique(x)) > 2L) cbind(z, z^2) else matrix(z, ncol = 1L)
  })
}

.cast_select_collinear <- function(data, response, cor_threshold = 0.7,
                                   vif_threshold = 5, preference_order = NULL,
                                   min_signal = TRUE, bic_prune = FALSE) {
  n <- nrow(data)
  vars <- colnames(data)
  score <- .cast_bic_score_factory(response)
  terms <- .cast_univariate_terms(data)
  d0 <- matrix(1, n, 1L)
  null_bic <- score(d0)
  univariate <- vapply(terms, function(term) score(cbind(d0, term)), numeric(1))
  names(univariate) <- vars

  C_all <- if (length(vars) > 1L) stats::cor(data) else matrix(1, 1L, 1L, dimnames = list(vars, vars))
  initial_vif <- stats::setNames(
    if (length(vars) > 1L) .cast_vif_values(C_all) else 1,
    vars
  )
  final_vif <- stats::setNames(rep(NA_real_, length(vars)), vars)
  reason <- stats::setNames(rep("below_univariate_signal", length(vars)), vars)

  # Step 1: Drop zero-signal predictors (worse than intercept-only BIC)
  if (isTRUE(min_signal)) {
    cand <- vars[is.finite(univariate) & univariate < null_bic]
    if (!length(cand)) {
      # Fallback: retain the best-ranked finite predictors if none beat null BIC
      fin <- vars[is.finite(univariate)]
      cand <- fin[order(univariate[fin], fin, method = "radix")]
      cand <- utils::head(cand, min(length(cand), 5L))
    }
  } else {
    cand <- vars[is.finite(univariate)]
  }

  # Preference tier: optional user preference_order first (ordered internally by
  # univariate BIC so selection is invariant to list order), followed by
  # remaining candidates ranked by univariate BIC.
  base_rank <- cand[order(univariate[cand], cand, method = "radix")]
  if (!is.null(preference_order) && length(preference_order)) {
    prio <- intersect(unique(preference_order), cand)
    prio <- prio[order(univariate[prio], prio, method = "radix")]
    pref <- c(prio, setdiff(base_rank, prio))
  } else {
    pref <- base_rank
  }

  # Step 2 + 3: Sequential forward preference-ordered correlation and VIF
  # admission. Checking cumulative VIF upon each admission ensures that a swarm
  # of moderately correlated lower-preference proxies can never linearly span
  # and evict an already-admitted top-ranked predictor.
  kept <- character()
  for (v in pref) {
    if (!length(kept)) {
      kept <- v
      next
    }
    if (max(abs(C_all[v, kept])) > cor_threshold) {
      reason[v] <- "collinear_cor_removed"
      next
    }
    cand_set <- c(kept, v)
    vifs <- .cast_vif_values(C_all[cand_set, cand_set, drop = FALSE])
    if (max(vifs) <= vif_threshold) {
      kept <- cand_set
    } else {
      reason[v] <- "collinear_vif_removed"
    }
  }

  # Step 4 (optional): Forward conditional BIC pass on decorrelated set
  conditional <- NULL
  final_bic <- NULL
  if (isTRUE(bic_prune) && length(kept) > 1L) {
    conditional <- stats::setNames(rep(NA_real_, length(vars)), vars)
    design <- d0
    best <- null_bic
    sel <- character()
    for (v in kept) {
      cand_design <- cbind(design, terms[[v]])
      sc <- score(cand_design)
      conditional[v] <- sc
      if (!is.finite(sc)) {
        reason[v] <- "bic_fit_unavailable"
      } else if (sc < best) {
        best <- sc
        design <- cand_design
        sel <- c(sel, v)
        reason[v] <- "collinear_bic_selected"
      } else {
        reason[v] <- "bic_did_not_improve"
      }
    }
    if (length(sel)) {
      kept <- sel
      final_bic <- best
    } else {
      reason[kept] <- "collinear_retained"
    }
  } else {
    reason[kept] <- "collinear_retained"
  }

  if (length(kept) == 1L) {
    final_vif[kept] <- 1
  } else if (length(kept) > 1L) {
    final_vif[kept] <- .cast_vif_values(C_all[kept, kept, drop = FALSE])
  }

  list(
    selected = kept, null = null_bic, final = final_bic,
    univariate = univariate, conditional = conditional,
    initial_vif = initial_vif, final_vif = final_vif, reason = reason
  )
}

.cast_select_bic <- function(data, response) {
  n <- nrow(data)
  score <- .cast_bic_score_factory(response)
  terms <- .cast_univariate_terms(data)
  design <- matrix(1, n, 1L)
  null <- score(design)
  univariate <- vapply(terms, function(term) score(cbind(design, term)), numeric(1))
  conditional <- stats::setNames(rep(NA_real_, length(terms)), names(terms))
  reason <- stats::setNames(rep("bic_did_not_improve", length(terms)), names(terms))
  selected <- character()
  best <- null
  for (i in order(univariate, names(univariate), method = "radix")) {
    variable <- names(terms)[i]
    candidate <- cbind(design, terms[[i]])
    conditional[i] <- score(candidate)
    if (!is.finite(conditional[i])) {
      reason[i] <- "bic_fit_unavailable"
    } else if (conditional[i] < best) {
      best <- conditional[i]
      design <- candidate
      selected <- c(selected, variable)
      reason[i] <- "bic_improved"
    }
  }
  list(selected = selected, null = null, final = best, reason = reason,
    univariate = univariate, conditional = conditional)
}

# ---- Merged from predictor-roles.R ----

# Qualification is a semantic contract, not a statistical top-k filter.
.cast_is_varying <- function(x) {
  x <- x[is.finite(x)]
  length(x) > 1L && any(x != x[1L])
}

.cast_predictor_roles <- function(vars, roles = NULL) {
  out <- stats::setNames(rep("numeric", length(vars)), vars)
  out[grepl("(^|_)id$", vars, ignore.case = TRUE)] <- "identifier"
  out[grepl("(^|_)(direction|aspect|azimuth)$", vars, ignore.case = TRUE)] <- "cyclic"
  if (!is.null(roles)) {
    allowed <- c("numeric", "binary", "ordinal", "identifier", "nominal", "cyclic")
    if (!is.character(roles) || is.null(names(roles)) || anyNA(roles) ||
        anyDuplicated(names(roles)) || any(!roles %in% allowed) || any(!vars %in% names(roles)))
      cli::cli_abort("roles must provide a unique named supported role for every candidate predictor.")
    out[] <- roles[vars]
  }
  out
}

.cast_predictor_qualification <- function(data, vars, roles = NULL) {
  role <- .cast_predictor_roles(vars, roles)
  eligible <- role %in% c("numeric", "binary", "ordinal")
  reason <- ifelse(eligible, "eligible", ifelse(role == "identifier", "identifier_not_environment",
    "requires_explicit_semantic_encoding"))
  numeric <- vapply(data[, vars, drop = FALSE], function(x) is.numeric(x) || is.logical(x), logical(1))
  reason[eligible & !numeric] <- "unsupported_non_numeric"
  eligible <- eligible & numeric
  varying <- vapply(vars, function(v) numeric[[v]] && .cast_is_varying(data[[v]]), logical(1))
  reason[eligible & !varying] <- "constant_or_all_missing"
  eligible <- eligible & varying
  data.frame(variable = vars, role = unname(role), eligible = unname(eligible),
    reason = unname(reason), stringsAsFactors = FALSE)
}
