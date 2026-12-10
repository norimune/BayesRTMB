#' @keywords internal
#' @noRd
dmvnorm_log <- function(x, mean, U) {
  if (is.vector(x)) {
    x <- matrix(x, nrow = 1)
  }
  k <- ncol(x)
  log_det <- 2 * sum(log(diag(U)))
  
  x_centered <- sweep(x, 2, mean, "-")
  y_t <- forwardsolve(t(U), t(x_centered))
  mahalanobis_dist <- colSums(y_t^2)
  
  -(k / 2) * log(2 * pi) - 0.5 * log_det - 0.5 * mahalanobis_dist
}

.bridge_relative_variance <- function(log_weights) {
  shift <- max(log_weights)
  if (!is.finite(shift)) return(Inf)
  # The scale factor cancels in the ratio of variance to squared mean.
  weights <- exp(log_weights - shift)
  var(weights) / mean(weights)^2
}

#' MCMC fit object
#'
#' An R6 class storing posterior samples and related information
#' from MCMC estimation.
#'
#' @param model An `RTMB_Model` object used for estimation.
#' @param fit Posterior draws for model parameters.
#' @param random_fit Posterior draws for random effects, if available.
#' @param transform_fit Posterior draws for transformed parameters, if available.
#' @param transform_dims Dimension information for transformed parameters.
#' @param generate_fit Posterior draws for generated quantities, if available.
#' @param generate_dims Dimension information for generated quantities.
#' @param eps Step size used by the sampler.
#' @param accept Acceptance statistics from sampling.
#' @param treedepth Tree depth used in HMC/NUTS sampling.
#' @param n_leapfrog Number of leapfrog steps for retained draws.
#' @param divergent Logical matrix indicating divergent transitions.
#' @param energy Hamiltonian energy for retained draws.
#' @param metric Per-chain inverse mass matrix used by NUTS.
#' @param metric_type Effective mass matrix adaptation type used by NUTS.
#' @param metric_requested Mass matrix adaptation type requested by the user.
#' @param metric_effective Effective mass matrix adaptation type by chain.
#' @param metric_auto Automatic metric selection details by chain, if used.
#' @param metric_init Initial metric source used by NUTS.
#' @param metric_adaptation Metric learning mode used during warmup.
#' @param nuts_variant NUTS proposal selection variant used for sampling.
#' @param warmup_diagnostics Per-chain warmup diagnostics.
#' @param laplace Logical; whether Laplace approximation was used.
#' @param posterior_mean Posterior mean estimates.
#' @param pars Names of parameters to extract or summarize.
#' @param chains Chains to include.
#' @param inc_random Logical; whether to include random effects.
#' @param inc_transform Logical; whether to include transformed parameters.
#' @param inc_generate Logical; whether to include generated quantities.
#' @param max_rows Maximum number of rows to print in summaries.
#' @param digits Number of digits to print.
#' @param method Method name.
#' @param seed Random seed.
#' @param tran_fn A function for transformed parameters.
#' @param gq_fn A function for generated quantities.
#' @param target Target variable(s) for rotation or relabeling.
#' @param type Rotation type.
#' @param linked_straight Linked variables transformed in the same direction.
#' @param linked_inverse Linked variables transformed in the opposite direction.
#' @param overwrite Logical; whether to overwrite stored draws.
#' @param linked Linked variables.
#' @param loadings Factor loading variables.
#' @param scores Factor score variables.
#' @param linked_loadings Linked loading variables.
#' @param ... Additional arguments.
#'
#' @field model An `RTMB_Model` object used for estimation.
#' @field fit Posterior draws for model parameters.
#' @field random_fit Posterior draws for random effects.
#' @field transform_fit Posterior draws for transformed parameters.
#' @field transform_dims Dimension information for transformed parameters.
#' @field generate_fit Posterior draws for generated quantities.
#' @field generate_dims Dimension information for generated quantities.
#' @field eps Step size used by the sampler.
#' @field accept Acceptance statistics from sampling.
#' @field treedepth Tree depth used in HMC/NUTS sampling.
#' @field n_leapfrog Number of leapfrog steps for retained draws.
#' @field divergent Logical matrix indicating divergent transitions.
#' @field energy Hamiltonian energy for retained draws.
#' @field metric Per-chain inverse mass matrix used by NUTS.
#' @field metric_type Effective mass matrix adaptation type used by NUTS.
#' @field metric_requested Mass matrix adaptation type requested by the user.
#' @field metric_effective Effective mass matrix adaptation type by chain.
#' @field metric_auto Automatic metric selection details by chain, if used.
#' @field metric_init Initial metric source used by NUTS.
#' @field metric_adaptation Metric learning mode used during warmup.
#' @field nuts_variant NUTS proposal selection variant used for sampling.
#' @field warmup_diagnostics Per-chain warmup diagnostics.
#' @field chain_state Final unconstrained sampler position for each chain.
#' @field sampler_config Sampling settings required to continue the chains.
#' @field laplace Logical; whether Laplace approximation was used.
#' @field posterior_mean Posterior mean estimates.
#' @field log_ml Numeric value storing the calculated log marginal likelihood from bridge sampling.
#' @field comparison_fit An \code{MCMC_Fit} object containing the fitted comparison model.
#' @field max_treedepth Maximum tree depth requested for NUTS/HMC.
#' @field pd_error_count Positive-definite/singularity errors treated as lp = -Inf by chain.
#'


#' @export
MCMC_Fit <- R6::R6Class(
  classname = "mcmc_fit",
  inherit = RTMB_Fit_Base,

  public = list(
    # --- Validation and aggregation of sampling results ---
    model          = NULL, # Reference to RTMB_Model instance
    fit            = NULL,
    random_fit     = NULL,
    transform_fit  = NULL, # Store transformed quantities
    generate_fit   = NULL, # Store generated quantities
    transform_dims = NULL, # Store dimension info for transformed quantities
    generate_dims  = NULL, # Store dimension info for generated quantities
    eps            = NULL,
    accept         = NULL,
    treedepth      = NULL,
    n_leapfrog     = NULL,
    divergent      = NULL,
    energy         = NULL,
    metric         = NULL,
    metric_type    = NULL,
    metric_requested = NULL,
    metric_effective = NULL,
    metric_auto    = NULL,
    metric_init    = NULL,
    metric_adaptation = NULL,
    nuts_variant   = NULL,
    warmup_diagnostics = NULL,
    chain_state    = NULL,
    sampler_config = NULL,
    laplace        = NULL,
    posterior_mean = NULL,
    log_ml          = NULL,
    comparison_fit = NULL,
    max_treedepth  = NULL,
    pd_error_count = NULL,

    # 1. Constructor
    #' @description Get point estimate for a target parameter.
    #' @param target Target parameter name.
    #' @param chains Numeric vector of chains to include. If NULL, all chains are used.
    #' @param best_chains Integer; number of best chains to retain based on mean log-posterior.
    #' @return Matrix, array, vector, or scalar point estimate.
    get_point_estimate = function(target, chains = NULL, best_chains = NULL) {
      target_draws <- self$draws(pars = target, chains = chains, best_chains = best_chains, inc_transform = TRUE, inc_generate = TRUE)
      if (dim(target_draws)[3] == 0) stop("Parameter not found: ", target)

      lp_draws <- self$draws(pars = "lp", chains = chains, best_chains = best_chains, inc_transform = FALSE, inc_generate = FALSE)
      if (all(is.na(lp_draws))) stop("Log-probability ('lp') contains only NAs.")
      max_idx <- which(lp_draws == max(lp_draws, na.rm = TRUE), arr.ind = TRUE)
      if (nrow(max_idx) == 0) stop("Failed to find the maximum log-probability.")
      best_iter <- max_idx[1, 1]
      best_chain <- max_idx[1, 2]

      t_info <- self$model$par_list[[target]]
      if (!is.null(t_info)) {
        t_dim <- t_info$dim
      } else if (!is.null(self$transform_dims[[target]])) {
        t_dim <- self$transform_dims[[target]]
      } else if (!is.null(self$generate_dims[[target]])) {
        t_dim <- self$generate_dims[[target]]
      } else {
        t_dim <- dim(target_draws)[3]
      }

      target_map_flat <- target_draws[best_iter, best_chain, ]
      target_map <- target_map_flat
      if (length(t_dim) > 1) dim(target_map) <- t_dim

      return(target_map)
    },


    #' @description Create a new `MCMC_Fit` object.
    #' @param model An `RTMB_Model` object used for estimation.
    #' @param fit Posterior draws for model parameters.
    #' @param random_fit Posterior draws for random effects, if available.
    #' @param eps Step size used by the sampler.
    #' @param accept Acceptance statistics from sampling.
    #' @param treedepth Tree depth used in HMC/NUTS sampling.
    #' @param laplace Logical; whether Laplace approximation was used.
    #' @param posterior_mean Posterior mean estimates.
    #' @param max_treedepth Maximum tree depth requested for NUTS/HMC.
    #' @param pd_error_count Positive-definite/singularity errors treated as `lp = -Inf` by chain.
    #' @param n_leapfrog Number of leapfrog steps for retained draws.
    #' @param divergent Logical matrix indicating divergent transitions.
    #' @param energy Hamiltonian energy for retained draws.
    #' @param metric Per-chain inverse mass matrix used by NUTS.
    #' @param metric_type Effective mass matrix adaptation type used by NUTS.
    #' @param metric_requested Mass matrix adaptation type requested by the user.
    #' @param metric_effective Effective mass matrix adaptation type by chain.
    #' @param metric_auto Automatic metric selection details by chain, if used.
    #' @param metric_init Initial metric source used by NUTS.
    #' @param metric_adaptation Metric learning mode used during warmup.
    #' @param nuts_variant NUTS proposal selection variant used for sampling.
    #' @param warmup_diagnostics Per-chain warmup diagnostics.
    #' @param chain_state Final unconstrained sampler position for each chain.
    #' @param sampler_config Sampling settings required to continue the chains.
    initialize = function(model, fit, random_fit, eps, accept, treedepth, laplace,
                          posterior_mean, max_treedepth = NULL, pd_error_count = NULL,
                          n_leapfrog = NULL, divergent = NULL, energy = NULL,
                          metric = NULL, metric_type = NULL, metric_init = NULL,
                          metric_requested = NULL, metric_effective = NULL,
                          metric_auto = NULL, metric_adaptation = NULL,
                          nuts_variant = NULL,
                          warmup_diagnostics = NULL,
                          chain_state = NULL, sampler_config = NULL) {
      self$model <- model
      self$fit <- fit
      self$random_fit <- random_fit
      self$eps <- eps
      self$accept <- accept
      self$treedepth <- treedepth
      self$n_leapfrog <- n_leapfrog
      self$divergent <- divergent
      self$energy <- energy
      self$metric <- metric
      self$metric_type <- metric_type
      self$metric_requested <- metric_requested %||% metric_type
      self$metric_effective <- metric_effective
      self$metric_auto <- metric_auto
      self$metric_init <- metric_init
      self$metric_adaptation <- metric_adaptation
      self$nuts_variant <- nuts_variant
      self$warmup_diagnostics <- warmup_diagnostics
      self$chain_state <- chain_state
      self$sampler_config <- sampler_config
      self$laplace <- laplace
      self$posterior_mean <- posterior_mean
      self$max_treedepth <- max_treedepth
      self$pd_error_count <- pd_error_count
      self$transform_fit <- NULL
      self$transform_dims <- list()
      self$generate_fit <- NULL
      self$generate_dims <- list()
      # Ensure S3 dispatch works for base class methods
      class(self) <- c(class(self), "RTMB_Fit_Base")
    },

    #' @description Print a brief summary of the fitted object.
    #' @return The object itself, invisibly.
    print = function(...) {
      print(self$summary(...))
      invisible(self)
    },

    #' @description Continue all NUTS chains from their saved final states.
    #'
    #' The adapted mass matrix and step size from each chain are reused, so no
    #' additional warmup is performed. New posterior draws and diagnostics are
    #' appended along the iteration dimension.
    #'
    #' @param sampling Positive integer; number of additional post-warmup NUTS
    #'   transitions per chain before thinning. Default is 1000.
    #' @param thin Optional positive integer thinning interval. `NULL` reuses
    #'   the interval from the original sampling run.
    #' @param seed Integer random seed.
    #' @param max_treedepth Optional positive integer maximum tree depth. `NULL`
    #'   reuses the value from the original sampling run.
    #' @param parallel Logical; whether to continue chains in parallel.
    #' @param inplace Logical; if `TRUE`, append draws to this object. If
    #'   `FALSE`, return an independently cloned and extended object.
    #' @param globals Logical; if `TRUE`, let `future` discover globals when
    #'   `parallel = TRUE`.
    #' @param progress Progress reporting style: `"auto"`, `"none"`, `"bar"`,
    #'   or `"message"`.
    #' @return The extended `MCMC_Fit` object, invisibly when `inplace = TRUE`.
    continue_sampling = function(sampling = 1000, thin = NULL,
                                 seed = sample.int(1e6, 1),
                                 max_treedepth = NULL,
                                 parallel = FALSE, inplace = TRUE,
                                 globals = FALSE,
                                 progress = c("auto", "none", "bar", "message")) {
      .continue_mcmc_sampling(
        self,
        sampling = sampling,
        thin = thin,
        seed = seed,
        max_treedepth = max_treedepth,
        parallel = parallel,
        inplace = inplace,
        globals = globals,
        progress = progress
      )
    },

    #' @description Extract posterior draws for selected parameters.
    #' @param pars Character or numeric vector specifying the names or indices of parameters to extract. If NULL, all available parameters are extracted.
    #' @param chains Numeric vector specifying the chains to extract. If NULL, draws from all chains are returned.
    #' @param best_chains Integer; number of best chains to retain based on mean log-posterior (lp).
    #' @param inc_random Logical; whether to include random effects in the output. Default is FALSE.
    #' @param inc_transform Logical; whether to include transformed parameters in the output. Default is TRUE.
    #' @param inc_generate Logical; whether to include generated quantities in the output. Default is TRUE.
    #' @return Posterior draws.
    draws = function(pars = NULL, chains = NULL, best_chains = NULL,
                     inc_random = FALSE, inc_transform = TRUE, inc_generate = TRUE) {

      # 1. Determine chains to use
      total_chains <- dim(self$fit)[2]
      available_chains <- 1:total_chains

      if (!is.null(chains)) {
        available_chains <- intersect(available_chains, chains)
        if (length(available_chains) == 0) {
          stop("The specified chains were not found.", call. = FALSE)
        }
      }

      if (!is.null(best_chains)) {
        lp_idx <- which(dimnames(self$fit)[[3]] == "lp")
        if (length(lp_idx) == 0) lp_idx <- 1

        # Calculate mean of lp for available_chains
        lp_means <- apply(self$fit[, available_chains, lp_idx, drop = FALSE], 2, mean, na.rm = TRUE)
        n_best <- min(best_chains, length(available_chains))
        ordered_idx <- order(lp_means, decreasing = TRUE)
        selected_rel_idx <- ordered_idx[1:n_best]
        available_chains <- available_chains[selected_rel_idx]
      }

      available_chains <- sort(available_chains)

      # 2. Extract and bind arrays
      out_array <- self$fit[, available_chains, , drop = FALSE]

      if (inc_random && !is.null(self$random_fit)) {
        P1 <- dim(out_array)[3]; P2 <- dim(self$random_fit)[3]
        I <- dim(out_array)[1]; C <- length(available_chains)
        new_out <- array(NA, dim = c(I, C, P1 + P2))
        new_out[,,1:P1] <- out_array
        new_out[,,(P1+1):(P1+P2)] <- self$random_fit[, available_chains, , drop = FALSE]
        dimnames(new_out) <- list(
          iteration = dimnames(out_array)[[1]],
          chain = dimnames(out_array)[[2]],
          variable = c(dimnames(out_array)[[3]], dimnames(self$random_fit)[[3]])
        )
        out_array <- new_out
      }

      if (inc_transform && !is.null(self$transform_fit)) {
        P1 <- dim(out_array)[3]; P2 <- dim(self$transform_fit)[3]
        I <- dim(out_array)[1]; C <- length(available_chains)
        new_out <- array(NA, dim = c(I, C, P1 + P2))
        new_out[,,1:P1] <- out_array
        new_out[,,(P1+1):(P1+P2)] <- self$transform_fit[, available_chains, , drop = FALSE]
        dimnames(new_out) <- list(
          iteration = dimnames(out_array)[[1]],
          chain = dimnames(out_array)[[2]],
          variable = c(dimnames(out_array)[[3]], dimnames(self$transform_fit)[[3]])
        )
        out_array <- new_out
      }

      if (inc_generate && !is.null(self$generate_fit)) {
        P1 <- dim(out_array)[3]; P2 <- dim(self$generate_fit)[3]
        I <- dim(out_array)[1]; C <- length(available_chains)
        new_out <- array(NA, dim = c(I, C, P1 + P2))
        new_out[,,1:P1] <- out_array
        new_out[,,(P1+1):(P1+P2)] <- self$generate_fit[, available_chains, , drop = FALSE]
        dimnames(new_out) <- list(
          iteration = dimnames(out_array)[[1]],
          chain = dimnames(out_array)[[2]],
          variable = c(dimnames(out_array)[[3]], dimnames(self$generate_fit)[[3]])
        )
        out_array <- new_out
      }

      P <- dim(out_array)[3]
      param_names <- dimnames(out_array)[[3]]
      if (is.null(param_names)) param_names <- paste0("V", 1:P)

      target_idx <- 1:P

      if (!is.null(pars)) {
        if (is.numeric(pars)) {
          # Support both positive and negative numeric indexing
          # In R, array[,,pars] just works for both!
          # But we want to validate if possible
          target_idx <- tryCatch(seq_along(param_names)[pars], error = function(e) NULL)
          if (is.null(target_idx) || length(target_idx) == 0) {
            stop("The index specified in 'pars' was not found or is invalid.", call. = FALSE)
          }
        } else if (is.character(pars)) {
          base_names <- gsub("\\[.*\\]$", "", param_names)
          
          # Check for exclusion (e.g., "-theta")
          if (any(grepl("^-", pars))) {
            exclude_names <- gsub("^-", "", pars)
            target_idx <- which(!(param_names %in% exclude_names | base_names %in% exclude_names))
          } else {
            ordered_idx <- integer(0)
            for (p in pars) {
              match_idx <- which(param_names == p | base_names == p)
              ordered_idx <- c(ordered_idx, match_idx)
            }
            target_idx <- unique(ordered_idx)
          }
          
          if (length(target_idx) == 0) {
            stop("The variable name specified in 'pars' was not found.", call. = FALSE)
          }
        } else {
          stop("'pars' must be either numeric or character.", call. = FALSE)
        }
      }

      return(out_array[, , target_idx, drop = FALSE])
    },

    #' @description Summarize posterior draws.
    #' @param pars Character or numeric vector specifying the names or indices of parameters to summarize. If NULL, all available parameters are summarized.
    #' @param chains Numeric vector specifying the chains to extract. If NULL, draws from all chains are used.
    #' @param best_chains Integer; number of best chains to retain based on mean log-posterior (lp).
    #' @param max_rows Integer; maximum number of rows to print in the summary table. Default is 10.
    #' @param digits Integer; number of decimal places to print. Default is 2.
    #' @param inc_random Logical; whether to include random effects in the summary. Default is FALSE.
    #' @param inc_transform Logical; whether to include transformed parameters in the summary. Default is TRUE.
    #' @param inc_generate Logical; whether to include generated quantities in the summary. Default is TRUE.
    #' @return A summary object.
    summary = function(pars = NULL, chains = NULL, best_chains = NULL,
                       max_rows = 10, digits = 2,
                       inc_random = FALSE, inc_transform = TRUE, inc_generate = TRUE){
      draws_array <- self$draws(pars = pars,
                                chains = chains,
                                best_chains = best_chains,
                                inc_random = inc_random,
                                inc_transform = inc_transform,
                                inc_generate = inc_generate)

      P <- dim(draws_array)[3]
      param_names <- dimnames(draws_array)[[3]]

      target_idx <- 1:P

      # --- Priority sorting by lp and model$view ---
      if (length(target_idx) > 0 && is.null(pars)) {
        current_names <- param_names[target_idx]
        base_names <- gsub("\\[.*\\]$", "", current_names)

        # Always prioritize lp
        target_views <- c("lp")
        if (!is.null(self$model$view)) {
          target_views <- c(target_views, self$model$view)
        }

        priority_sub_idx <- integer(0)
        for (v in target_views) {
          match_idx <- which(current_names == v | base_names == v)
          priority_sub_idx <- c(priority_sub_idx, match_idx)
        }
        priority_sub_idx <- unique(priority_sub_idx)
        other_sub_idx <- setdiff(seq_along(current_names), priority_sub_idx)
        target_idx <- target_idx[c(priority_sub_idx, other_sub_idx)]
      }

      if (!is.null(max_rows)) {
        limit <- min(length(target_idx), as.integer(max_rows))
        target_idx <- target_idx[1:limit]
      }

      res_list_sum <- vector("list", length(target_idx))

      for (i in seq_along(target_idx)) {
        p <- target_idx[i]
        mat_p <- as.matrix(draws_array[, , p])
        vec_p <- as.vector(mat_p)
        valid_vec <- vec_p[is.finite(vec_p)]

        if (length(valid_vec) == 0) {
          res_list_sum[[i]] <-
            data.frame(
              variable = param_names[p],
              mean = NA,
              sd = NA,
              map = NA,
              q2.5 = NA,
              q97.5 = NA,
              ess_bulk = NA,
              ess_tail = NA,
              rhat = NA,
              stringsAsFactors = FALSE
            )
          next
        }

        sd_val <- sd(valid_vec)
        if (is.na(sd_val) || sd_val < 1e-10) {
          map_val <- valid_vec[1]; q95 <- c(valid_vec[1], valid_vec[1])
          rhat_val <- NA; ebulk_val <- NA; etail_val <- NA
        } else {
          map_val   <- map_est(valid_vec)
          q95       <- quantile95(valid_vec)
          rhat_val  <- r_hat(mat_p)
          ebulk_val <- ess_bulk(mat_p)
          etail_val <- ess_tail95(mat_p)
        }

        res_list_sum[[i]] <- data.frame(
          variable = param_names[p],
          mean     = mean(valid_vec),
          sd       = sd_val,
          map      = map_val,
          q2.5     = unname(q95[1]),
          q97.5    = unname(q95[2]),
          ess_bulk = ebulk_val,
          ess_tail = etail_val,
          rhat     = rhat_val,
          stringsAsFactors = FALSE
        )
      }
      res_df <- do.call(rbind, res_list_sum)
      # Replace extremely small values close to zero with exact 0 in numeric columns of the dataframe
      num_cols <- sapply(res_df, is.numeric)
      res_df[num_cols] <- lapply(res_df[num_cols], function(x) {
        x[abs(x) < 1e-12 & !is.na(x)] <- 0
        return(x)
      })
      class(res_df) <- c("summary_BayesRTMB", "data.frame")
      attr(res_df, "digits") <- digits
      return(res_df)
    },

    #' @description Summarize R-hat values.
    #' @param pars Character or numeric vector specifying parameters to include.
    #' @param chains Numeric vector specifying chains to include.
    #' @param best_chains Integer; number of best chains to retain based on mean log-posterior.
    #' @param inc_random Logical; whether to include random effects. Default is FALSE.
    #' @param inc_transform Logical; whether to include transformed parameters. Default is TRUE.
    #' @param inc_generate Logical; whether to include generated quantities. Default is FALSE.
    #' @param finite Logical; whether to drop non-finite or missing R-hat values. Default is TRUE.
    #' @param ... Additional arguments.
    #' @return A numeric vector of R-hat values with class \code{"rhat_summary"}.
    rhat_summary = function(pars = NULL,
                            chains = NULL,
                            best_chains = NULL,
                            inc_random = FALSE,
                            inc_transform = TRUE,
                            inc_generate = FALSE,
                            finite = TRUE, ...) {
      rhat_summary(
        self,
        pars = pars,
        chains = chains,
        best_chains = best_chains,
        inc_random = inc_random,
        inc_transform = inc_transform,
        inc_generate = inc_generate,
        finite = finite,
        ...
      )
    },

    #' @description Transform posterior draws to the unconstrained scale.
    #' @return Posterior draws on the unconstrained scale.
    unconstrain_draws = function() {
      I <- dim(self$fit)[1]
      C <- dim(self$fit)[2]
      orig_pl <- self$model$par_list
      random_flags <- vapply(orig_pl, function(x) isTRUE(x$random), logical(1))

      target_par_list <- if (self$laplace && any(random_flags)) orig_pl[!random_flags] else orig_pl
      draws_ob <- self$fit[, , -1, drop = FALSE]

      map_list <- self$sampler_config$map %||% self$model$map
      Q <- sum(vapply(names(target_par_list), function(name) {
        param_map <- map_list[[name]]
        if (is.null(param_map)) return(target_par_list[[name]]$unc_length)
        length(unique(param_map[!is.na(param_map)]))
      }, numeric(1)))
      if (Q == 0L) return(matrix(numeric(0), nrow = I * C, ncol = 0L))

      draws_uc <- array(NA, dim = c(I, C, Q))

      for (i in 1:I) {
        for (j in 1:C) {
          con_vec <- draws_ob[i, j, ]
          con_list <- constrained_vector_to_list(con_vec, target_par_list)
          unc_list <- to_unconstrained(con_list, target_par_list)

          if (!is.null(map_list)) {
            unc_list <- lapply(names(target_par_list), function(name) {
              .rtmb_mcmc_map_values(unc_list[[name]], map_list[[name]])
            })
          }
          draws_uc[i, j, ] <- unlist(unc_list, use.names = FALSE)
        }
      }
      return(matrix(draws_uc, nrow = I * C, ncol = Q))
    },

    #' @description Evaluate log-probability values.
    #' @param safe Logical; whether to wrap the evaluation in a tryCatch block. Default is FALSE for speed.
    #' @return Numeric vector of log-probability values.
    log_prob = function(safe = FALSE) {
      map <- self$sampler_config$map %||% self$model$map
      init <- self$posterior_mean
      if (length(map) && any(vapply(map, anyNA, logical(1)))) {
        # Averaging constrained draws need not preserve a fixed unconstrained coordinate.
        saved <- stats::setNames(as.numeric(self$fit[1, 1, -1]),
                                 dimnames(self$fit)[[3]][-1])
        if (!is.null(self$random_fit)) {
          saved <- c(saved, stats::setNames(as.numeric(self$random_fit[1, 1, ]),
                                           dimnames(self$random_fit)[[3]]))
        }
        keep <- names(init) %in% names(saved)
        init[keep] <- saved[names(init)[keep]]
      }
      ad_setup <- self$model$build_ad_obj(init = init, laplace = self$laplace,
                                          jacobian_target = "all", map = map)
      ad_obj <- ad_setup$ad_obj

      if (safe) {
        fn <- function(q) {
          val <- tryCatch({ -ad_obj$fn(q) }, error = function(e) -Inf)
          if (is.na(val) || is.nan(val)) return(-Inf)
          return(val)
        }
      } else {
        fn <- function(q) {
          val <- -ad_obj$fn(q)
          if (is.na(val) || is.nan(val)) return(-Inf)
          return(val)
        }
      }
      return(fn)
    },

    #' @description Estimate the marginal likelihood by bridge sampling.
    #' @param method Character; the method to use for bridge sampling ("normal" or "warp3"). Default is "normal".
    #' @param use_neff Logical; whether to use the effective sample size (ESS) to adjust for autocorrelation. Default is TRUE.
    #' @param seed Integer; random seed for reproducibility. Default is NULL.
    #' @param max_iter Integer; maximum number of iterations for the estimation algorithm. Default is 100.
    #' @return Log marginal likelihood with error and ESS attributes. An error is
    #'   raised and no new result is cached if bridge sampling does not converge.
    bridgesampling = function(method = "normal", use_neff = TRUE, seed = NULL, max_iter = 100) {
      if (length(method) != 1L || !method %in% c("normal", "warp3")) {
        stop("The 'method' argument must be either 'normal' or 'warp3'.", call. = FALSE)
      }
      if (!is.numeric(max_iter) || length(max_iter) != 1L || !is.finite(max_iter) ||
          max_iter < 1 || max_iter != floor(max_iter)) {
        stop("'max_iter' must be a positive integer.", call. = FALSE)
      }
      if (!is.null(seed)) set.seed(seed)

      draws_uc <- self$unconstrain_draws()
      log_prob_fn <- self$log_prob()

      N_total <- nrow(draws_uc)
      Q <- ncol(draws_uc)

      # Handle models with no free parameters
      if (Q == 0) {
        logml.bs <- log_prob_fn(numeric(0))
        if (!is.finite(logml.bs)) {
          stop("Bridge sampling requires a finite log density at the fixed point.", call. = FALSE)
        }
        
        correction <- self$model$prior_correction
        if (!is.null(correction) && correction != 0) {
          logml.bs <- logml.bs - correction
        }
        
        cat(sprintf("Bridge Sampling Converged (Fixed Point): LogML = %.3f\n", logml.bs))
        res <- logml.bs
        attr(res, "error") <- 0
        attr(res, "ess") <- N_total
        self$log_ml <- res
        return(invisible(res))
      }

      if (N_total < 4L) {
        stop("Bridge sampling requires at least four retained posterior draws.", call. = FALSE)
      }
      if (any(!is.finite(draws_uc))) {
        stop("Bridge sampling requires finite unconstrained posterior draws.", call. = FALSE)
      }

      index1 <- seq(1, N_total - 1, by = 2)
      index2 <- seq(2, N_total, by = 2)
      z_post <- draws_uc[index1, , drop = FALSE]
      z_fit  <- draws_uc[index2, , drop = FALSE]

      M1 <- nrow(z_post)
      M2 <- nrow(z_fit)
      meanz <- colMeans(z_fit)
      covz <- cov(z_fit)
      if (any(!is.finite(covz))) {
        stop("The bridge proposal covariance is not finite.", call. = FALSE)
      }
      if (method == "normal") {
        U <- tryCatch(chol(covz), error = function(e) NULL)
        if (is.null(U)) {
          stop("The bridge proposal covariance is singular or not positive definite. ",
               "Use more independent posterior draws or try method = 'warp3'.", call. = FALSE)
        }
      }

      lp_post <- apply(z_post, 1, log_prob_fn)
      if (any(!is.finite(lp_post))) {
        stop("Bridge sampling found a non-finite log density at a posterior draw.", call. = FALSE)
      }

      if (isTRUE(use_neff)) {
        n_eff <- tryCatch({
          ess_basic(lp_post)
        }, error = function(e) M1)
        if (!is.finite(n_eff) || n_eff <= 0) n_eff <- M1
      } else {
        n_eff <- M1
      }

      # Optimal weights based on Meng & Wong
      S1 <- n_eff / (n_eff + M2)
      S2 <- M2 / (n_eff + M2)

      if (method == "normal") {
        z_propose <- sweep(matrix(rnorm(M2 * Q), nrow = M2) %*% U, 2, meanz, "+")
        log_propose <- function(z) dmvnorm_log(z, meanz, U)

        # Reuse pre-calculated lp_post
        log_L1 <- lp_post - log_propose(z_post)
        log_L2 <- apply(z_propose, 1, log_prob_fn) - log_propose(z_propose)
      } else {
        L_chol <- t(chol(covz + diag(0.0001, Q)))
        log_det_L <- sum(log(diag(L_chol)))

        z_centered <- sweep(z_post, 2, meanz, "-")
        eta_post <- t(solve(L_chol, t(z_centered)))
        eta_prop <- matrix(rnorm(M2 * Q), nrow = M2, ncol = Q)

        log_propose_std <- function(eta) {
          sum(dnorm(eta, mean = 0, sd = 1, log = TRUE))
        }

        log_target_warp3 <- function(lp_plus, lp_minus) {
          hi <- pmax(lp_plus, lp_minus)
          lo <- pmin(lp_plus, lp_minus)
          ok <- is.finite(hi)
          hi[ok] <- hi[ok] + log1p(exp(lo[ok] - hi[ok]))
          hi - log(2) + log_det_L
        }

        # The positive branch maps back to z_post, whose density is already known.
        z_reflected <- sweep(-z_centered, 2, meanz, "+")
        lp_reflected <- apply(z_reflected, 1, log_prob_fn)
        lp_proposed <- apply(eta_prop, 1, function(eta) {
          offset <- as.vector(L_chol %*% eta)
          log_target_warp3(log_prob_fn(meanz + offset), log_prob_fn(meanz - offset))
        })
        log_L1 <- log_target_warp3(lp_post, lp_reflected) - apply(eta_post, 1, log_propose_std)
        log_L2 <- lp_proposed - apply(eta_prop, 1, log_propose_std)
      }

      if (any(!is.finite(log_L1)) || anyNA(log_L2) || any(log_L2 == Inf)) {
        stop("Bridge sampling encountered invalid log density ratios.", call. = FALSE)
      }
      if (!any(is.finite(log_L2))) {
        stop("No bridge proposal draws had a finite target log density.", call. = FALSE)
      }
      log_Lm <- median(log_L1)
      log_L1 <- log_L1 - log_Lm
      log_L2 <- log_L2 - log_Lm
      log_S1 <- log(S1)
      log_S2 <- log(S2)
      log_denom <- function(log_L, log_ml) {
        a <- log_S1 + log_L
        b <- log_S2 + log_ml
        pmax(a, b) + log1p(exp(-abs(a - b)))
      }

      # Iterate on the log scale, centered at the median posterior density ratio.
      log_ml <- 0
      converged <- FALSE
      for (iter in seq_len(max_iter)) {
        f1 <- log_ml - log_denom(log_L1, log_ml)
        f2 <- log_L2 - log_denom(log_L2, log_ml)
        change <- log_sum_exp(f2) - log(M2) - (log_sum_exp(f1) - log(M1))
        log_ml <- log_ml + change
        if (!is.finite(log_ml)) {
          stop("Bridge sampling produced a non-finite marginal likelihood.", call. = FALSE)
        }
        if (abs(change) < 1e-6) {
          converged <- TRUE
          break
        }
      }
      if (!converged) {
        stop(sprintf("Bridge sampling did not converge after %s iterations. ", max_iter),
             "Try increasing 'max_iter', using more posterior draws, or changing 'method'.",
             call. = FALSE)
      }

      logml.bs <- as.numeric(log_ml + log_Lm)

      correction <- self$model$prior_correction
      if (!is.null(correction) && correction != 0) {
        logml.bs <- logml.bs - correction
      }

      # 2. Calculation of approximate standard error
      res <- logml.bs

      if (method == "normal") {
        log_f1 <- log_ml - log_denom(log_L1, log_ml)
        log_f2 <- log_L2 - log_denom(log_L2, log_ml)
        re2 <- .bridge_relative_variance(log_f1) / n_eff +
          .bridge_relative_variance(log_f2) / M2
        error_logml <- sqrt(re2)

        cat(sprintf("Bridge Sampling Converged: LogML = %.3f (Error = %.4f, ESS = %.1f)\n", logml.bs, error_logml, n_eff))
        attr(res, "error") <- error_logml

      } else {
        # Return NA if error approximation is difficult, such as in warp3
        cat(sprintf("Bridge Sampling Converged: LogML = %.3f (ESS = %.1f)\n", logml.bs, n_eff))
        attr(res, "error") <- NA_real_
      }

      attr(res, "ess") <- n_eff
      self$log_ml <- res

      return(invisible(res))
    },

    #' @description Compute WAIC from pointwise generated log likelihood.
    #' @param ... Additional arguments passed to `draws()`, such as `chains` or `best_chains`.
    #' @return A `waic_BayesRTMB` object.
    WAIC = function(...) {
      .waic_from_fit_draws(self, ...)
    },

    #' @description Run basic diagnostics for the MCMC fit.
    #' @param ... Additional arguments passed to `diagnose_mcmc_fit()`.
    #' @return A `diagnose_BayesRTMB` object.
    diagnose = function(...) {
      diagnose_mcmc_fit(self, ...)
    },

    #' @description Calculate the Bayes factor by marginal-likelihood model comparison.
    #'
    #' @details
    #' Bayes factors are computed as ratios of marginal likelihoods estimated
    #' by bridge sampling. The comparison model can be constructed by fixing
    #' parameters with `fixed = list(...)`, or supplied as an already fitted
    #' `MCMC_Fit` object via `comparison_fit`.
    #' Bayes factors are computed only by marginal-likelihood model comparison.
    #'
    #' @param fixed Named list of parameter values used to construct the comparison model.
    #'   For example, \code{fixed = list(delta = 0)} or
    #'   \code{fixed = list("b[x]" = 0)}.
    #' @param comparison_fit Optional `MCMC_Fit` object for an already fitted comparison model.
    #' @param bs_method Character; the method to use for bridge sampling ("normal" or "warp3").
    #' @param error_threshold Numeric; threshold for the approximate error warning.
    #' @param ... Additional arguments passed to `sample()` when fitting the comparison model (e.g., \code{chains = 4}, \code{sampling = 4000}).
    #' @return A list of class \code{bayes_factor_rtmb} containing Bayes factor results.
    bayes_factor = function(
      fixed = NULL,
      comparison_fit = NULL,
      bs_method = "normal",
      error_threshold = 0.2,
      ...
    ) {
      fixed_supplied <- !is.null(fixed)
      fit_supplied <- !is.null(comparison_fit)

      if (identical(fixed_supplied, fit_supplied)) {
        stop(
          "Specify exactly one of `fixed` or `comparison_fit`.",
          call. = FALSE
        )
      }

      if (fixed_supplied) {
        if (!is.list(fixed) || is.null(names(fixed)) || any(names(fixed) == "")) {
          stop(
            "`fixed` must be a named list, e.g. `fixed = list(delta = 0)` ",
            "or `fixed = list(\"b[x]\" = 0)`.",
            call. = FALSE
          )
        }
      }

      if (fit_supplied) {
        if (!(inherits(comparison_fit, "R6") && "bridgesampling" %in% names(comparison_fit))) {
          stop(
            "`comparison_fit` must be an MCMC_Fit-like object with a `bridgesampling()` method.",
            call. = FALSE
          )
        }
      }

      # 1. Full model marginal likelihood
      if (is.null(self$log_ml)) {
        cat("Calculating marginal likelihood for the full model...\n")
        self$log_ml <- self$bridgesampling(method = bs_method)
      }
      log_ml1 <- self$log_ml

      # 2. Comparison model marginal likelihood
      if (fixed_supplied) {
        mdl_comp <- self$model$fixed_model(fixed = fixed)

        sample_args <- list(...)

        if (is.null(sample_args$sampling)) {
          sample_args$sampling <- dim(self$fit)[1]
        }
        if (is.null(sample_args$chains)) {
          sample_args$chains <- dim(self$fit)[2]
        }

        cat("\n--- Sampling from the comparison model ---\n")
        fit_comp <- do.call(mdl_comp$sample, sample_args)

        cat("\n--- Calculating marginal likelihood for the comparison model ---\n")
        fit_comp$log_ml <- fit_comp$bridgesampling(method = bs_method)

        log_ml2 <- fit_comp$log_ml
        self$comparison_fit <- fit_comp

      } else {
        if (is.null(comparison_fit$log_ml)) {
          cat("Calculating marginal likelihood for the comparison model...\n")
          comparison_fit$log_ml <- comparison_fit$bridgesampling(method = bs_method)
        }

        log_ml2 <- comparison_fit$log_ml
        self$comparison_fit <- comparison_fit
      }

      # 3. Bayes factor
      val1 <- as.numeric(log_ml1)
      val2 <- as.numeric(log_ml2)

      log_bf <- val1 - val2
      bf <- exp(log_bf)

      err1 <- attr(log_ml1, "error")
      err2 <- attr(log_ml2, "error")
      has_error <- !is.null(err1) && !is.null(err2) && !is.na(err1) && !is.na(err2)

      if (has_error) {
        log_bf_err <- sqrt(err1^2 + err2^2)

        if (log_bf_err > error_threshold) {
          warning(
            sprintf(
              "The estimation error of the log Bayes factor (%.3f) exceeds the threshold (%g). ",
              log_bf_err,
              error_threshold
            ),
            "Consider increasing the number of MCMC samples or ESS.",
            call. = FALSE,
            immediate. = TRUE
          )
        }
      } else {
        log_bf_err <- NA_real_
      }

      if (is.na(bf) || is.nan(bf)) {
        evidence <- "Indeterminate"
      } else if (bf > 100) {
        evidence <- "Decisive evidence for Model 1"
      } else if (bf > 10) {
        evidence <- "Strong evidence for Model 1"
      } else if (bf > 3) {
        evidence <- "Substantial evidence for Model 1"
      } else if (bf > 1) {
        evidence <- "Anecdotal evidence for Model 1"
      } else if (bf == 1) {
        evidence <- "No evidence"
      } else if (bf >= 1 / 3) {
        evidence <- "Anecdotal evidence for Model 2"
      } else if (bf >= 1 / 10) {
        evidence <- "Substantial evidence for Model 2"
      } else if (bf >= 1 / 100) {
        evidence <- "Strong evidence for Model 2"
      } else {
        evidence <- "Decisive evidence for Model 2"
      }

      res <- list(
        BF12 = bf,
        log_BF12 = log_bf,
        log_ml_model1 = val1,
        log_ml_model2 = val2,
        log_BF_error = log_bf_err,
        evidence = evidence,
        fixed = fixed,
        comparison_fit = self$comparison_fit
      )

      class(res) <- "bayes_factor_rtmb"
      res
    },


    #' @description Compute transformed parameters from posterior draws.
    #' @param progress Progress reporting style: `"auto"`, `"none"`, `"bar"`,
    #'   or `"message"`. `"auto"` and `"bar"` use line-based messages.
    #' @param tape Derived-quantity evaluation mode. `"auto"` tries RTMB tape
    #'   evaluation and falls back to R evaluation on error; `"none"` always uses
    #'   R evaluation; `"force"` requires tape evaluation and errors if it fails.
    #' @return Transformed parameter draws.
    transformed_draws = function(tran_fn = NULL, progress = c("auto", "none", "bar", "message"),
                                 tape = c("auto", "none", "force")) {
      progress_mode <- .rtmb_resolve_progress(progress)
      tape_mode <- .rtmb_resolve_tape(tape)
      all_draws <- self$draws(
        inc_random = TRUE,
        inc_transform = FALSE,
        inc_generate = FALSE
      )

      iter   <- dim(all_draws)[1]
      chains <- dim(all_draws)[2]

      if (is.null(tran_fn)) tran_fn <- self$model$transform

      wrapper_tran_fn <- function(dat, param) {
        res <- list()

        if (!is.null(tran_fn)) {
          user_res <- tran_fn(dat, param)

          if (is.null(user_res)) {
            user_res <- list()
          } else if (!is.list(user_res)) {
            stop("'transformed_parameters' must return a list.", call. = FALSE)
          }

          dup_names <- intersect(names(res), names(user_res))
          if (length(dup_names) > 0) {
            stop(
              sprintf(
                "Transformed parameter names are duplicated: %s",
                paste(dup_names, collapse = ", ")
              ),
              call. = FALSE
            )
          }

          res <- c(res, user_res)
        }

        return(res)
      }

      test_para <- constrained_vector_to_list(all_draws[1, 1, -1], self$model$par_list)
      test_tran <- wrapper_tran_fn(self$model$data, test_para)

      if (length(test_tran) == 0) return(invisible(self))

      taped_tran <- .rtmb_try_make_taped_derived(
        data = self$model$data,
        par_template = test_para,
        derived_fn = wrapper_tran_fn,
        block = "transform",
        tape = tape_mode,
        progress = progress_mode
      )
      use_tape <- !is.null(taped_tran)
      tape_fallback_error <- NULL

      tran_names <- character(0)
      self$transform_dims <- list()

      for (name in names(test_tran)) {
        val <- test_tran[[name]]
        len <- length(val)
        dim_val <- dim(val)
        if (is.null(dim_val)) dim_val <- len
        self$transform_dims[[name]] <- dim_val

        names_def <- self$model$par_names[[name]]
        flat_nms <- generate_flat_names(name, dim_val, names_def)
        tran_names <- c(tran_names, flat_nms)
      }

      tran_array <- array(NA, dim = c(iter, chains, length(tran_names)))
      dimnames(tran_array) <- list(
        iteration = NULL,
        chain = paste0("chain", seq_len(chains)),
        variable = tran_names
      )

      .rtmb_progress_line("Calculating transformed parameters...", progress_mode)

      total_steps <- iter * chains
      meter <- .rtmb_progress_meter(total_steps, progress_mode, label = "transformed parameters")
      on.exit(meter$finish(), add = TRUE)

      for (c in seq_len(chains)) {
        for (i in seq_len(iter)) {
          p_list <- constrained_vector_to_list(all_draws[i, c, -1], self$model$par_list)
          if (isTRUE(use_tape)) {
            res <- tryCatch(
              taped_tran$report(p_list),
              error = function(e) {
                if (identical(tape_mode, "force")) stop(e)
                tape_fallback_error <<- e
                use_tape <<- FALSE
                wrapper_tran_fn(self$model$data, p_list)
              }
            )
          } else {
            res <- wrapper_tran_fn(self$model$data, p_list)
          }
          tran_array[i, c, ] <- unlist(res, use.names = FALSE)

          meter$advance(1)
        }
      }
      meter$finish()
      .rtmb_tape_fallback_message("transformed parameters", tape_fallback_error, progress_mode)

      self$transform_fit <- tran_array
      return(invisible(self))
    },

    #' @description Compute generated quantities from posterior draws.
    #' @param code An `rtmb_code(\{ ... \})` or `\{ ... \}` block containing the logic
    #' to be calculated using posterior samples.
    #' @param progress Progress reporting style: `"auto"`, `"none"`, `"bar"`,
    #'   or `"message"`. `"auto"` and `"bar"` use line-based messages.
    #' @param tape Derived-quantity evaluation mode. `"auto"` tries RTMB tape
    #'   evaluation and falls back to R evaluation on error; `"none"` always uses
    #'   R evaluation; `"force"` requires tape evaluation and errors if it fails.
    #' @return The `MCMC_Fit` object itself (invisibly).
    #' Results are added to the `generate_fit` field. Existing generated
    #' quantities with the same name are replaced.
    generated_quantities = function(code, progress = c("auto", "none", "bar", "message"),
                                    tape = c("auto", "none", "force")) {
      progress_mode <- .rtmb_resolve_progress(progress)
      tape_mode <- .rtmb_resolve_tape(tape)
      raw_code <- substitute(code)

      if (is.name(raw_code)) {
        evaluated <- tryCatch(eval(raw_code, envir = parent.frame()), error = function(e) NULL)
        if (is.language(evaluated) || is.call(evaluated)) {
          code <- evaluated
          raw_code <- evaluated
        }
      }

      if (is.call(raw_code) && identical(raw_code[[1]], as.name("rtmb_code"))) {
        parsed_code <- eval(raw_code, envir = parent.frame())
        if (!"generate" %in% names(parsed_code)) {
          stop("There is no 'generate' block in rtmb_code().")
        }
        gen_ast <- parsed_code$generate
      } else if (is.call(raw_code) && identical(raw_code[[1]], as.name("{"))) {
        gen_ast <- raw_code
      } else if (is.call(code) && identical(code[[1]], as.name("{"))) {
        gen_ast <- code
      } else if (is.list(code) && "generate" %in% names(code)) {
        gen_ast <- code$generate
      } else {
        stop("'code' must be specified in the format rtmb_code(generate = { ... }) or { ... }.")
      }

      .rtmb_progress_line("Running generated_quantities...", progress_mode)

      gen_fn <- eval(bquote(transform_code(.(gen_ast))))
      environment(gen_fn) <- parent.env(globalenv())

      all_draws <- self$draws(
        inc_random = TRUE,
        inc_transform = TRUE,
        inc_generate = FALSE
      )

      iter   <- dim(all_draws)[1]
      chains <- dim(all_draws)[2]

      test_p_list <- constrained_vector_to_list(all_draws[1, 1, -1], self$model$par_list)
      if (!is.null(self$model$transform)) {
        test_tran <- self$model$transform(self$model$data, test_p_list)
        if (is.list(test_tran)) test_p_list <- c(test_p_list, test_tran)
      }

      existing_generate_dims <- self$generate_dims
      if (is.null(existing_generate_dims)) existing_generate_dims <- list()

      if (!is.null(self$generate_fit)) {
        existing_gq <- dimnames(self$generate_fit)[[3]]
        for (g_name in names(existing_generate_dims)) {
          g_dim <- existing_generate_dims[[g_name]]
          flat_nms <- generate_flat_names(g_name, g_dim, self$model$par_names[[g_name]])
          if (all(flat_nms %in% existing_gq)) {
            val <- self$generate_fit[1, 1, flat_nms]
            if (length(g_dim) > 1) dim(val) <- g_dim
            test_p_list[[g_name]] <- val
          }
        }
      }

      test_gq <- tryCatch(
        gen_fn(self$model$data, test_p_list),
        error = function(e) e
      )
      if (inherits(test_gq, "error")) {
        .rtmb_skip_generate_error(test_gq, progress_mode)
        return(invisible(self))
      }

      if (is.null(test_gq) || length(test_gq) == 0) {
        .rtmb_progress_line("No generated quantities returned.", progress_mode)
        return(invisible(self))
      }

      gq_names <- character(0)
      if (is.null(self$generate_dims)) self$generate_dims <- list()

      for (name in names(test_gq)) {
        val <- test_gq[[name]]
        dim_val <- dim(val)
        if (is.null(dim_val)) dim_val <- length(val)
        self$generate_dims[[name]] <- dim_val

        names_def <- self$model$par_names[[name]]
        flat_nms <- generate_flat_names(name, dim_val, names_def)
        gq_names <- c(gq_names, flat_nms)
      }

      existing_gq_list <- function(i, c) {
        if (is.null(self$generate_fit)) return(list())
        existing_gq <- dimnames(self$generate_fit)[[3]]
        out <- list()
        for (g_name in names(existing_generate_dims)) {
          g_dim <- existing_generate_dims[[g_name]]
          flat_nms <- generate_flat_names(g_name, g_dim, self$model$par_names[[g_name]])
          if (all(flat_nms %in% existing_gq)) {
            val <- self$generate_fit[i, c, flat_nms]
            if (length(g_dim) > 1) dim(val) <- g_dim
            out[[g_name]] <- val
          }
        }
        out
      }

      taped_gq <- .rtmb_try_make_taped_derived(
        data = self$model$data,
        par_template = constrained_vector_to_list(all_draws[1, 1, -1], self$model$par_list),
        derived_fn = gen_fn,
        transform_fn = self$model$transform,
        extra_template = existing_gq_list(1, 1),
        block = "generate",
        tape = tape_mode,
        progress = progress_mode
      )
      use_tape <- !is.null(taped_gq)
      tape_fallback_error <- NULL

      # (Omitted)
      new_gq_array <- array(NA, dim = c(iter, chains, length(gq_names)))
      dimnames(new_gq_array) <- list(
        iteration = NULL,
        chain = paste0("chain", seq_len(chains)),
        variable = gq_names
      )

      total_steps <- iter * chains
      meter <- .rtmb_progress_meter(total_steps, progress_mode, label = "generated quantities")
      on.exit(meter$finish(), add = TRUE)

      generate_error <- NULL
      tryCatch({
        for (c in seq_len(chains)) {
          for (i in seq_len(iter)) {
            p_list <- constrained_vector_to_list(all_draws[i, c, -1], self$model$par_list)
            extra_gq <- existing_gq_list(i, c)
            if (isTRUE(use_tape)) {
              res <- tryCatch(
                taped_gq$report(p_list, extra_gq),
                error = function(e) {
                  if (identical(tape_mode, "force")) stop(e)
                  tape_fallback_error <<- e
                  use_tape <<- FALSE
                  p_r <- p_list
                  if (!is.null(self$model$transform)) {
                    tran_res <- self$model$transform(self$model$data, p_r)
                    if (is.list(tran_res)) p_r <- c(p_r, tran_res)
                  }
                  if (length(extra_gq) > 0L) p_r <- c(p_r, extra_gq)
                  gen_fn(self$model$data, p_r)
                }
              )
            } else {
              if (!is.null(self$model$transform)) {
                tran_res <- self$model$transform(self$model$data, p_list)
                if (is.list(tran_res)) p_list <- c(p_list, tran_res)
              }
              if (length(extra_gq) > 0L) p_list <- c(p_list, extra_gq)
              res <- gen_fn(self$model$data, p_list)
            }
            new_gq_array[i, c, ] <- unlist(res, use.names = FALSE)

            meter$advance(1)
          }
        }
      }, error = function(e) {
        generate_error <<- e
        NULL
      })
      if (!is.null(generate_error)) {
        if (identical(tape_mode, "force")) stop(generate_error)
        meter$finish()
        .rtmb_skip_generate_error(generate_error, progress_mode)
        return(invisible(self))
      }
      meter$finish()
      .rtmb_tape_fallback_message("generated quantities", tape_fallback_error, progress_mode)

      self$generate_fit <- .rtmb_merge_generated_draws(
        self$generate_fit,
        new_gq_array,
        names(test_gq)
      )

      .rtmb_progress_line("Generated quantities added or updated in samples.", progress_mode)
      invisible(self)
    },

    #' @description Resolve label switching in posterior draws.
    #' @param target Character string specifying the target variable to base the relabeling on.
    #' @param linked Character vector of variable names to be relabeled in the same order as the target. Default is NULL.
    #' @param overwrite Logical; whether to overwrite the stored draws in the current object. Default is TRUE.
    #' @param scalar_fns A named list of functions to apply to scalar variables for relabeling. Default is an empty list.
    #' @return Relabeled draws or updated object.
    resolve_switching = function(target, linked = NULL, overwrite = TRUE, scalar_fns = list()) {
      cat(sprintf("Resolving label switching based on '%s'...\n", target))

      obj <- if (isTRUE(overwrite)) self else self$clone(deep = TRUE)

      f_arr <- obj$fit
      r_arr <- obj$random_fit
      t_arr <- obj$transform_fit
      g_arr <- obj$generate_fit

      v_names_f <- dimnames(f_arr)[[3]]
      v_names_r <- if (!is.null(r_arr)) dimnames(r_arr)[[3]] else character(0)
      v_names_t <- if (!is.null(t_arr)) dimnames(t_arr)[[3]] else character(0)
      v_names_g <- if (!is.null(g_arr)) dimnames(g_arr)[[3]] else character(0)

      get_var_info <- function(vname) {
        pattern <- paste0("^", vname, "\\[")

        idx_f <- grep(pattern, v_names_f)
        if (length(idx_f) > 0) return(list(loc = "fixed", idx = idx_f, dim = obj$model$par_list[[vname]]$dim))
        idx_r <- grep(pattern, v_names_r)
        if (length(idx_r) > 0) return(list(loc = "random", idx = idx_r, dim = obj$model$par_list[[vname]]$dim))
        idx_t <- grep(pattern, v_names_t)
        if (length(idx_t) > 0) return(list(loc = "tran", idx = idx_t, dim = obj$transform_dims[[vname]]))
        idx_g <- grep(pattern, v_names_g)
        if (length(idx_g) > 0) return(list(loc = "gq", idx = idx_g, dim = obj$generate_dims[[vname]]))

        idx_f0 <- which(v_names_f == vname)
        if (length(idx_f0) == 1) return(list(loc = "fixed_scalar", idx = idx_f0, dim = 1))
        idx_r0 <- which(v_names_r == vname)
        if (length(idx_r0) == 1) return(list(loc = "random_scalar", idx = idx_r0, dim = 1))
        idx_t0 <- which(v_names_t == vname)
        if (length(idx_t0) == 1) return(list(loc = "tran_scalar", idx = idx_t0, dim = 1))
        idx_g0 <- which(v_names_g == vname)
        if (length(idx_g0) == 1) return(list(loc = "gq_scalar", idx = idx_g0, dim = 1))

        stop(paste0("Label switching failed: Variable '", vname, "' not found."))
      }

      t_info <- get_var_info(target)

      if (grepl("scalar", t_info$loc)) stop(paste0("Target variable '", target, "' must be a vector, not a scalar."))
      if (length(t_info$dim) != 1) stop(paste0("Target variable '", target, "' must be a vector."))

      K <- t_info$dim[1]
      if (length(t_info$idx) != K) stop(paste0("Target variable '", target, "' has inconsistent dimension information."))

      linked_info_list <- list()
      if (!is.null(linked)) {
        for (lvar in linked) {
          l_info <- get_var_info(lvar)

          if (grepl("scalar", l_info$loc)) {
            linked_info_list[[lvar]] <- l_info
          } else {
            if (length(l_info$dim) != 1) {
              warning(sprintf("Variable '%s' is not a vector. Skipping.", lvar))
            } else if (l_info$dim[1] != K) {
              warning(sprintf("Length of '%s' (%d) != target '%s' (%d). Skipping.", lvar, l_info$dim[1], target, K))
            } else {
              linked_info_list[[lvar]] <- l_info
            }
          }
        }
      }

      iter_total   <- dim(f_arr)[1]
      chains_total <- dim(f_arr)[2]

      get_values <- function(arr, i, c, idx) { arr[i, c, idx] }
      set_values <- function(arr, i, c, idx, value) {
        arr[i, c, idx] <- value
        arr
      }

      for (c in seq_len(chains_total)) {
        for (i in seq_len(iter_total)) {

          if (t_info$loc == "fixed") t_vals <- get_values(f_arr, i, c, t_info$idx)
          else if (t_info$loc == "random") t_vals <- get_values(r_arr, i, c, t_info$idx)
          else if (t_info$loc == "tran") t_vals <- get_values(t_arr, i, c, t_info$idx)
          else if (t_info$loc == "gq") t_vals <- get_values(g_arr, i, c, t_info$idx)
          else stop("Target must be a vector variable.")

          ord <- order(t_vals)

          if (any(ord != seq_len(K))) {
            if (t_info$loc == "fixed") f_arr <- set_values(f_arr, i, c, t_info$idx, t_vals[ord])
            else if (t_info$loc == "random") r_arr <- set_values(r_arr, i, c, t_info$idx, t_vals[ord])
            else if (t_info$loc == "tran") t_arr <- set_values(t_arr, i, c, t_info$idx, t_vals[ord])
            else if (t_info$loc == "gq") g_arr <- set_values(g_arr, i, c, t_info$idx, t_vals[ord])

            for (lvar in names(linked_info_list)) {
              l_info <- linked_info_list[[lvar]]

              if (l_info$loc == "fixed") f_arr <- set_values(f_arr, i, c, l_info$idx, f_arr[i, c, l_info$idx][ord])
              else if (l_info$loc == "random") r_arr <- set_values(r_arr, i, c, l_info$idx, r_arr[i, c, l_info$idx][ord])
              else if (l_info$loc == "tran") t_arr <- set_values(t_arr, i, c, l_info$idx, t_arr[i, c, l_info$idx][ord])
              else if (l_info$loc == "gq") g_arr <- set_values(g_arr, i, c, l_info$idx, g_arr[i, c, l_info$idx][ord])
              else if (K == 2) {
                s_fn <- function(x) 1 - x
                if (!is.null(scalar_fns) && lvar %in% names(scalar_fns)) {
                  s_fn <- scalar_fns[[lvar]]
                }

                if (l_info$loc == "fixed_scalar") f_arr[i, c, l_info$idx] <- s_fn(f_arr[i, c, l_info$idx])
                else if (l_info$loc == "random_scalar") r_arr[i, c, l_info$idx] <- s_fn(r_arr[i, c, l_info$idx])
                else if (l_info$loc == "tran_scalar") t_arr[i, c, l_info$idx] <- s_fn(t_arr[i, c, l_info$idx])
                else if (l_info$loc == "gq_scalar") g_arr[i, c, l_info$idx] <- s_fn(g_arr[i, c, l_info$idx])
              }
            }
          }
        }
      }

      obj$fit <- f_arr
      obj$random_fit <- r_arr
      obj$transform_fit <- t_arr
      obj$generate_fit <- g_arr

      fixed_mean_new <- apply(obj$fit[, , -1, drop = FALSE], 3, mean)
      new_posterior_mean <- obj$posterior_mean
      new_posterior_mean[names(fixed_mean_new)] <- fixed_mean_new

      if (!is.null(obj$random_fit)) {
        random_mean_new <- apply(obj$random_fit, 3, mean)
        new_posterior_mean[names(random_mean_new)] <- random_mean_new
      }

      obj$posterior_mean <- new_posterior_mean

      if (isTRUE(overwrite)) invisible(self) else obj
    }

  )
)
