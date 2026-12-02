# ============================================================================
# S3 dispatch methods for the mizerReef class
#
# These replace the old setRateFunction() calls in newReefParams(). By using
# project*.mizerReef methods with NextMethod(), multiple extension packages
# can all modify the same rate without silently overwriting each other.
#
# Refuge/vulnerability modifies encounter and predation mortality
# multiplicatively for "blocked_pred" species rather than adding a term on
# top, so a single NextMethod() call cannot express the modification (unlike
# mizerShelf's purely additive detritus contribution). Both methods below
# therefore call NextMethod() twice: once with unmodified inputs to get the
# standard result, and once more with a formal argument reassigned to compute
# the vulnerability-adjusted correction for "blocked_pred" predators. Because
# a bare NextMethod() forwards the *current* values of the formals as bound in
# this frame (not the values the generic was originally called with), doing
# `n <- vulnerable * n` (or zeroing rows of `pred_rate`) before the second
# bare call sends the modified input down the full extension chain -- so both
# the standard result and the correction pick up any lower extension's
# contribution, and full composability is preserved.
#
# NB: the reassign-then-bare-NextMethod() pattern is essential. NextMethod()
# passes on the arguments the caller gave, untagged if they were given by
# position, and a named override such as NextMethod(n = vulnerable * n) does
# not replace a positional `n`: it adds a second one, so the original binds
# to the next free argument (confirmed by testing dim(n_pp) coming out wrong)
# or ends up in `...`. mizer calls the project*() generics with every
# argument, so the methods here only ever call NextMethod() bare.
#
# The one exception is an argument the caller left out entirely, which a
# bare NextMethod() doesn't pass on at all. A blank positional slot, as in
# f(params, , n_pp), does count as passed: a bare call fills it with the
# current value. getEncounterByPrey.mizerReef(), a generic that users call
# directly, names `n` only when the call has no slot for it: `n` not given
# and either no blank argument, counted with nargs(), which also sees blanks
# passed on through a wrapper's `...`, or only blanks that are other
# arguments', as in f(params, n_pp = ), which has_n_slot() reads from the
# call. No positional argument can clash with it then.
# ============================================================================

#' @method projectEncounter mizerReef
#' @export
projectEncounter.mizerReef <- function(params, n, n_pp, n_other, t = 0, ...) {
    blocked_pred <- blocked_predators(params)
    if (!any(blocked_pred)) {
        return(NextMethod())
    }

    vulnerable <- reefVulnerable(params, n, n_pp, n_other, t,
        new_rd = reefDegrade(params, n, n_pp, n_other, t, ...)
    )

    # Standard encounter (used as-is for predators unaffected by refuge)
    encounter <- NextMethod()
    # Encounter recomputed with vulnerability-reduced prey abundance (used for
    # predators whose foraging is blocked by refuge). Reassigning the formal
    # `n` and then calling NextMethod() bare sends the reduced prey abundance
    # down the full extension chain, so this correction stays composable too.
    n <- vulnerable * n
    encounter_vul <- NextMethod()
    encounter[blocked_pred, ] <- encounter_vul[blocked_pred, ]
    encounter
}

#' @method projectFeedingLevel mizerReef
#' @export
projectFeedingLevel.mizerReef <- function(params, n, n_pp, n_other, t = 0,
                                          encounter, ...) {
    # Predators without a satiation response have unlimited intake capacity
    params@intake_max[params@species_params$satiation == FALSE] <- Inf
    fl <- NextMethod()
    fl[is.na(fl)] <- 0
    fl
}

#' @method projectPredMort mizerReef
#' @export
projectPredMort.mizerReef <- function(params, n, n_pp, n_other, t = 0,
                                      pred_rate, ...) {
    blocked_pred <- blocked_predators(params)
    if (!any(blocked_pred)) {
        return(NextMethod())
    }

    vulnerable <- reefVulnerable(params, n, n_pp, n_other, t,
        new_rd = reefDegrade(params, n, n_pp, n_other, t, ...)
    )

    # Standard predation mortality from all predators
    pm <- NextMethod()
    # Predation mortality from refuge-blocked predators only. Zeroing the
    # pred_rate rows of unblocked predators leaves their contribution out of
    # the (pred_rate-linear) predMort calculation; reassigning the formal
    # `pred_rate` and calling NextMethod() bare runs this recomputation
    # through the full extension chain, so the correction stays composable.
    pred_rate[!blocked_pred, ] <- 0
    pm_blocked <- NextMethod()
    # Prey vulnerability only discounts the contribution of blocked predators
    pm + (vulnerable - 1) * pm_blocked
}

#' @method projectMort mizerReef
#' @export
projectMort.mizerReef <- function(params, n, n_pp, n_other, t = 0,
                                  f_mort, pred_mort, ...) {
    mort <- NextMethod()
    if (isTRUE(params@other_params$include_sen_mort)) {
        mort <- mort + reefSenMort(params, ...)
    }
    mort
}

# ============================================================================

#' Get all rates needed to project a mizerReef model
#'
#' Calls other rate functions in sequence and collects the results in a list.
#'
#' By default this function returns a list with the following components:
#'
#'  \itemize{
#'      \item predation vulnerability from [reefVulnerable()]
#'      \item encounter from [reefEncounter()]
#'      \item feeding level from [reefFeedingLevel()]
#'      \item e from [mizerEReproAndGrowth()]
#'      \item e_repro from [mizerERepro()]
#'      \item e_growth from [mizerEGrowth()]
#'      \item pred_rate from [mizerPredRate()]
#'      \item pred_mort from [reefPredMort()]
#'      \item sen_mort from [reefSenMort()]
#'      \item f_mort from [mizerFMort()]
#'      \item mort from [reefMort()]
#'      \item rdi from [mizerRDI()]
#'      \item rdd from [BevertonHoltRDD()]
#'      \item resource_mort from [mizerResourceMort()]
#'   }
#'
#' However you can replace any of these rate functions by overriding the
#' relevant `project*.mizerReef` S3 method (e.g. `projectEncounter.mizerReef`),
#' following the `NextMethod()`-based composition pattern used throughout
#' this file so that other extension packages keep working.
#'
#' @param params A [MizerParams] object
#'
#' @param n A matrix of species abundances (species x size).
#'
#' @param n_pp A vector of the resource abundance by size
#'
#' @param n_other   A list of abundances for other dynamical components of the
#'                  ecosystem
#'
#' @param t The time for which to do the calculation (Not used by standard
#'          mizer rate functions but useful for extensions with time-dependent
#'          parameters.)
#'
#' @param effort The effort for each fishing gear
#'
#' @param rates_fns Named list of the functions to call to calculate the rates.
#'                  Note that this list holds the functions themselves, not
#'                  their names.
#'
#' @param ... Unused
#' @return List of rates.
#' @export
#' @concept refugeRates
#' @family mizer rate functions
reefRates <- function(params, n, n_pp, n_other, t = 0, effort, rates_fns, ...) {
    # Create empty list to store rates
    r <- list()
    # Pull time step size from parameters
    # Calculate the current time

    ## Degradation -----
    # Implement degradation in projections
    r$degrade <- reefDegrade(
        params,
        n = n, n_pp = n_pp, n_other = n_other, t = t, ...
    )

    ## Vulnerability ----
    # Calculate vulnerability of fish based on complexity
    r$vulnerable <- reefVulnerable(
        params,
        n = n, n_pp = n_pp, n_other = n_other, t = t,
        new_rd = r$degrade, ...
    )

    ## Growth ----
    # Calculate rate E_{e,i}(w) of encountered food
    r$encounter <- reefEncounter(
        # rates_fns$Encounter(
        params,
        n = n, n_pp = n_pp, n_other = n_other,
        vulnerable = r$vulnerable, t = t, ...
    )
    # Calculate feeding level f_i(w)
    r$feeding_level <- reefFeedingLevel(
        # rates_fns$FeedingLevel(
        params,
        n = n, n_pp = n_pp, n_other = n_other,
        encounter = r$encounter, t = t, ...
    )
    # Calculate the energy available for reproduction and growth
    r$e <- rates_fns$EReproAndGrowth(
        params,
        n = n, n_pp = n_pp, n_other = n_other,
        encounter = r$encounter, feeding_level = r$feeding_level, t = t, ...
    )
    # Calculate the energy for reproduction
    r$e_repro <- rates_fns$ERepro(
        params,
        n = n, n_pp = n_pp, n_other = n_other,
        e = r$e, t = t, ...
    )
    # Calculate the growth rate g_i(w)
    r$e_growth <- rates_fns$EGrowth(
        params,
        n = n, n_pp = n_pp, n_other = n_other,
        e_repro = r$e_repro, e = r$e, t = t, ...
    )

    ## Mortality ----
    # Calculate the predation rate
    r$pred_rate <- rates_fns$PredRate(
        params,
        n = n, n_pp = n_pp, n_other = n_other,
        feeding_level = r$feeding_level, vulnerable = r$vulnerable,
        t = t, ...
    )
    # Calculate predation mortality on fish \mu_{p,i}(w)
    r$pred_mort <- reefPredMort(
        # rates_fns$PredMort(
        params,
        n = n, n_pp = n_pp, n_other = n_other,
        pred_rate = r$pred_rate, t = t, ...
    )
    # Calculate fishing mortality
    r$f_mort <- rates_fns$FMort(
        params,
        n = n, n_pp = n_pp, n_other = n_other,
        effort = effort, t = t,
        e_growth = r$e_growth, pred_mort = r$pred_mort, ...
    )
    # Calculate total mortality \mu_i(w)
    r$mort <- reefMort(
        # rates_fns$Mort(
        params,
        n = n, n_pp = n_pp, n_other = n_other,
        f_mort = r$f_mort, pred_mort = r$pred_mort, t = t, ...
    )

    ## Reproduction ----
    # R_di
    r$rdi <- rates_fns$RDI(
        params,
        n = n, n_pp = n_pp, n_other = n_other,
        e_growth = r$e_growth,
        mort = r$mort,
        e_repro = r$e_repro, t = t, ...
    )
    # R_dd
    r$rdd <- rates_fns$RDD(
        rdi = r$rdi, species_params = params@species_params, ...
    )

    ## Resource ----
    # Calculate mortality on the resource spectrum
    r$resource_mort <- rates_fns$ResourceMort(
        params,
        n = n, n_pp = n_pp, n_other = n_other,
        pred_rate = r$pred_rate, t = t, ...
    )

    return(r)
}

#' Scales the refuge density by a given value at set times
#'
#' Allows for the gradual degradation of habitat structure following an
#' acute disturbance by decreasing the availability of refuge over time.
#'
#' The degradation is controlled by a scaling matrix `deg_scale` where:
#' \itemize{
#'   \item Column 1 represents the bleaching year (initial impact)
#'   \item Columns 2+ represent years 1, 2, 3... post-bleaching
#' }
#'
#' At each timestep, the scaling factors are multiplied by the previous
#' timestep's refuge density. [setDegradation()] can also configure an
#' independent, optional post-bleaching algae growth/capacity boost (see
#' [getAlgaeBoost()]); that boost is unrelated to refuge density and is not
#' computed by this function.
#'
#' @inheritParams reefRates
#' @param ... Unused
#'
#' @return A numeric vector of scaled refuge densities for each size bin
#' @concept degradation
#' @export
#' @family mizer rate functions
reefDegrade <- function(params, n, n_pp, n_other, t, ...) {
    method_params <- params@other_params$refuge_params$method_params
    degrade <- params@other_params$refuge_params$degrade # true/false for whether to degrade
    method <- params@other_params$refuge_params$method

    # Only competitive method has refuge_density and supports degradation
    if (method != "competitive") {
        return(NULL)
    }

    # Always get the current refuge density
    rd <- method_params$refuge_density

    # Only apply degradation logic for competitive method and degrade == TRUE
    if (isTRUE(degrade)) {
        # Pull times (years) for bleaching & scaling parameters
        t_bleach <- params@other_params$refuge_params$t_bleach # year for bleaching to occur
        deg_scale <- params@other_params$refuge_params$deg_scale # matrix of refuge scaling parameters

        # If before bleaching, return old method parameters
        time <- t
        if (time < t_bleach) {
            return(rd)
        }

        old_rd <- reefDegrade(params, n, n_pp, n_other, t = t - 1)
        # Bleaching time - at bleach year
        if (time == t_bleach) {
            # Pull initial bleaching impact from first column of deg_scale
            scale_bin <- deg_scale[, 1]
            new_rd <- scale_bin * old_rd

            params@time_modified <- lubridate::now()
            return(new_rd)
        }

        if (time > t_bleach) {
            # Calculate number of years post bleaching
            years_post <- time - t_bleach

            # Check if we have a deg_scale column for this post-bleaching year
            # Column 1 is bleaching year, so years_post maps to column years_post + 1
            deg_duration <- ncol(deg_scale)
            if ((years_post + 1) <= deg_duration) {
                # Get refuge density scaling from deg_scale
                scale_bin <- deg_scale[, years_post + 1]
                # multiply bins by scaling values
                new_rd <- scale_bin * old_rd
                return(new_rd)
            }
            return(old_rd)
        }
    }
    # For competitive method with degrade == FALSE, just return the current refuge density
    return(rd)
}

#' Find the proportion of fish vulnerable to being encountered by predators
#' at each time step
#'
#' This function calculates the proportion of fish that are not hidden in
#' predation refuge and thus vulnerable to being encountered by predators.
#'
#' @inheritSection setRefuge Setting the refuge profile
#' @inheritParams reefRates
#' @param new_rd Optional numeric vector of refuge densities for each size bin,
#'   as returned by [reefDegrade()]. If NULL (the default), the refuge density
#'   is taken from the current competitive method parameters (no degradation)
#'   or computed via [reefDegrade()] when degradation is active.
#' @param ... Unused
#'
#' @return Array (species x size) with the proportion of individuals that are
#'          not protected from predation by refuge
#'
#' @export
#' @concept refugeRates
#' @family mizer rate functions
#'
reefVulnerable <- function(params, n, n_pp, n_other, t, new_rd = NULL, ...) {
    # Extract relevant data from params
    method_params <- params@other_params$refuge_params$method_params
    degrade <- isTRUE(params@other_params$refuge_params$degrade)

    # If degradation is being implemented, calculate new refuge density
    if (isTRUE(degrade)) {
        if (is.null(new_rd)) {
            new_rd <- reefDegrade(params, n, n_pp, n_other, t, ...)
            method_params$refuge_density <- new_rd
        }
    } else {
        new_rd <- method_params$refuge_density
    }

    # Set parameters used with all methods
    max_protect <- params@other_params$refuge_params$max_protect
    tau <- params@other_params$refuge_params$tau

    # Pull no of species and size bins
    no_w <- length(params@w)
    no_sp <- dim(params@interaction)[1]

    # Store which functional groups use refuge
    refuge_user <- params@species_params$refuge_user

    # Static methods -----------------------------------------------------------
    static <- c("sigmoidal", "binned", "noncomplex")

    if (params@other_params$refuge_params$method %in% static) {
        refuge <- params@other_params$refuge_params$refuge
        vulnerable <- 1 - refuge

        # Competitive method -------------------------------------------------------
    } else if (params@other_params$refuge_params$method == "competitive") {
        # Determine bin.id structure
        bin_id_list <- params@other_params$refuge_params$bin.id
        bin_names <- names(bin_id_list)
        # Missing/NULL use_dummy_fish_bins must default to dummy (TRUE), the
        # same way getRefuge() defaults it via isFALSE() -- a plain isTRUE()
        # here would instead default a missing value to the species-specific
        # branch below, silently mismatching bin.id's actual structure
        # whenever it was built (or bundled) under the dummy convention.
        use_dummy_fish_bins <- !isFALSE(params@other_params$refuge_params$use_dummy_fish_bins)

        # Initialize storage for the array of refuge proportions
        refuge <- matrix(0, nrow = no_sp, ncol = no_w)
        rownames(refuge) <- rownames(params@initial_n)
        colnames(refuge) <- colnames(params@initial_n)

        if (!use_dummy_fish_bins) {
            # Handle species-specific bins
            competitor_density <- numeric(length(bin_id_list))
            bin_keys <- bin_names
            if (is.null(bin_keys)) {
                bin_keys <- seq_along(bin_id_list)
            }
            matched_any <- FALSE
            for (idx in seq_along(bin_keys)) {
                key <- bin_keys[idx]
                # Parse species and bin from key
                sp_match <- regmatches(key, regexec("sp([0-9]+)_bin([0-9]+)", key))[[1]]
                if (length(sp_match) == 3) {
                    matched_any <- TRUE
                    i <- as.integer(sp_match[2])
                    k <- as.integer(sp_match[3])
                    bin.id <- bin_id_list[[key]]
                    # Create logical vector and use to get abundances in size bin
                    bin_fish <- 1:no_w %in% bin.id
                    bin_fish <- sweep(n, 2, bin_fish, "*")
                    # Calculate number of competitors from all refuge users in bin k
                    refuge_user_idx <- which(params@species_params$refuge_user == TRUE)
                    competitors <- bin_fish[refuge_user_idx, , drop = FALSE] %*% params@dw
                    competitor_density[idx] <- sum(competitors)
                    # Set vulnerability for fish in size bin for this species
                    refuge[i, bin.id] <- ifelse(competitor_density[idx] == 0,
                        max_protect,
                        tau * new_rd[k] / competitor_density[idx]
                    )
                }
            }
            if (!matched_any) {
                warning("use_dummy_fish_bins is FALSE but bin.id has no \"sp<i>_bin<k>\"-",
                    "named entries to match against -- no predation refuge is being ",
                    "applied. This usually means bin.id was built with use_dummy_fish_bins ",
                    "= TRUE (or by a version of getRefuge() that predates this parameter); ",
                    "re-run getRefuge() with the same use_dummy_fish_bins value stored in ",
                    "params@other_params$refuge_params.",
                    call. = FALSE
                )
            }
        } else if (use_dummy_fish_bins) {
            # Handle non-species-specific bins
            competitor_density <- numeric(length(new_rd))
            for (k in seq_along(new_rd)) {
                # Get indices of fish in size bin k
                bin.id <- bin_id_list[[k]]

                # Create logical vector of whether fish is in bin
                # and use it to get abundance of fish in that in size bin
                bin_fish <- 1:no_w %in% bin.id
                bin_fish <- sweep(n, 2, bin_fish, "*")

                # Calculate number of competitors from each species group in bin k
                competitors <- bin_fish %*% params@dw

                # Remove species that don't use refuge
                sp <- params@species_params$species
                sp <- sp[params@species_params$refuge_user == TRUE]
                competitors <- competitors[sp, ]

                # sum competitors from all species groups for refuge bin k
                competitor_density[k] <- sum(competitors)

                # Set vulnerability for fish in size bin based on the number of
                # available refuges and the number of competitors
                refuge[, bin.id] <- ifelse(competitor_density[k] == 0,
                    max_protect,
                    tau * new_rd[k] / competitor_density[k]
                )
            }
        }
        # Make sure none of the values are higher than max_protect
        refuge[refuge > max_protect] <- max_protect
        # Account for vulnerability of species that don't utilize refuge
        vulnerable <- 1 - (refuge_user * refuge)
    }

    return(vulnerable)
}

#' Get encounter rate needed to project a mizerReef model
#'
#' Calculates the rate \eqn{E_i(w)} at which a predator from group \eqn{i} and
#' weight \eqn{w} encounters food (grams/year). You would not usually call this
#' function directly but instead use [getEncounter()]. The model computes its
#' encounter rate with mizer's encounter rate and mizerReef's refuge method,
#' not with this function, which [reefRates()] uses. The two agree unless
#' another extension or a custom rate function changes the encounter rate:
#' this function doesn't include such changes.
#'
#' @section Predation encounter:
#'
#'  The encounter rate \eqn{E_i(w)} at which a predator of species \eqn{i}
#'  and weight \eqn{w} encounters food has contributions from the encounter
#'  of fish prey and of resources. This is determined by summing over all
#'  prey species and the resource spectrum and then integrating over all
#'  prey sizes \eqn{w_p}, weighted by predation kernel \eqn{\phi(w,w_p)}:
#'
#'   \deqn{
#'  E_i(w) = \gamma_i(w) \int
#'  \left( \theta_{ip} N_R(w_p) + \sum_{j} \theta_{ij}
#'  V_{ji}(w_p) N_j(w_p) \right)
#'  \phi_i(w,w_p) w_p \, dw_p.
#'  }{\gamma_i(w) \int
#'  ( \theta_{ip} N_R(w_p) + \sum_{j} \theta_{ij} V_{ji}(w_p) N_j(w_p) )
#'  \phi_i(w,w_p) w_p dw_p.}
#
#'  Here \eqn{N_j(w)} is the abundance density of species \eqn{j} and
#'  \eqn{N_R(w)} is the abundance density of resource. The overall
#'  prefactor \eqn{\gamma_i(w)} determines the predation power of the
#'  predator. It could be interpreted as a search volume and is set with
#'  the [setSearchVolume()] function.
#'
#'  The predation kernel \eqn{\phi(w,w_p)}is set with the [setPredKernel()]
#'  function.
#'
#'  The vulnerability to predation, \eqn{V_{ji}(w)} accounts for protective
#'  behavior of the prey. The parameters that control this are set with the
#'  [setRefuge()] function.
#'
#'  The species interaction matrix \eqn{\theta_{ij}} is set with
#'  [setInteraction()] and the resource interaction vector \eqn{\theta_{ip}}
#'  is taken from the `interaction_resource`column in
#'  `params@species_params`.
#'
#' @section Details:
#' The encounter rate is multiplied by \eqn{1-f_0} to obtain the consumption
#' rate, where \eqn{f_0} is the feeding level calculated with
#' [getFeedingLevel()]. This is used by the [project()] function for performing
#' simulations.
#'
#' The function returns values also for sizes outside the size-range of the
#' species. These values should not be used, as they are meaningless.
#'
#' If your model contains additional components that you added with
#' [setComponent()] and for which you specified an `encounter_fun` function then
#' the encounters of these components will be included in the returned value.
#' As in the model, predators blocked by refuge (`blocked_pred = TRUE`) get
#' these encounters evaluated with the prey outside refuge, which matters for
#' components whose encounter depends on the fish abundances. The external
#' encounter rate (see [mizer::ext_encounter()]) is added too, so for a model
#' without other encounter-changing extensions the result equals
#' [getEncounter()].
#'
#' @inheritParams reefRates
#' @param vulnerable A two dimensional array (prey species x prey size) with
#'      the proportion of prey vulnerable to being encountered.
#' @param ... Unused
#'
#' @return A named two dimensional array (predator species x predator size) with
#'   the encounter rates.
#' @export
#' @concept refugeRates
#' @family mizer rate functions
reefEncounter <- function(params, n, n_pp, n_other, t = 0,
                          vulnerable = NULL, ...) {
    # Lazily compute default vulnerability to avoid '...' in default args
    if (is.null(vulnerable)) {
        vulnerable <- reefVulnerable(
            params, n, n_pp, n_other, t,
            new_rd = reefDegrade(params, n, n_pp, n_other, t, ...)
        )
    }

    # Pull values from params
    no_sp <- dim(params@interaction)[1]
    no_w <- length(params@w)
    no_w_full <- length(params@w_full)

    # idx_sp are the index values of params@w_full such that
    # params@w_full[idx_sp] = params@w
    idx_sp <- (no_w_full - no_w + 1):no_w_full

    # Initialize encounter matrix
    enc <- matrix(0, no_sp, no_w)

    # Find indices of predator species impacted by refuge
    blocked <- blocked_predators(params)
    blocked_pred <- which(blocked)
    good_pred <- which(!blocked)

    # Calculate n_vulnerable, number at each size vulnerable to being
    # encountered
    n_vul <- vulnerable * n

    # If the the user has set a custom pred_kernel we can not use fft.
    # In this case we use the code from mizer version 0.3
    if (!is.null(comment(params@pred_kernel))) {
        # n_eff_prey is the total prey abundance by size exposed to each
        # predator (prey not broken into species - here we are just working out
        # how much a predator eats - not which species are being eaten - that is
        # in the mortality calculation
        # \sum_j \theta_{ij} N_j(w_p) w_p dw_p

        # First deal with encounter rate for predators unaffected by refuge
        n_eff_prey <- sweep(params@interaction %*% n, 2,
            params@w * params@dw, "*",
            check.margin = FALSE
        )
        # pred_kernel is predator species x predator size x prey size
        # So multiply 3rd dimension of pred_kernel by the prey biomass density
        # Then sum over 3rd dimension to get consumption rate of each predator
        # by predator size
        # This line is a bottle neck
        phi_prey_species <- rowSums(sweep(
            params@pred_kernel[, , idx_sp, drop = FALSE],
            c(1, 3), n_eff_prey, "*",
            check.margin = FALSE
        ), dims = 2)
        # Eating the background
        # This line is a bottle neck
        phi_prey_background <- params@species_params$interaction_resource *
            rowSums(sweep(
                params@pred_kernel, 3, params@dw_full * params@w_full * n_pp,
                "*",
                check.margin = FALSE
            ), dims = 2)

        good_encounter <- params@search_vol * (phi_prey_species +
            phi_prey_background)
        enc[good_pred, ] <- good_encounter[good_pred, ]

        # Now deal with predators who are affected by refuge
        v_n_eff_prey <- sweep(params@interaction %*% n_vul, 2,
            params@w * params@dw, "*",
            check.margin = FALSE
        )

        v_phi_prey_species <- rowSums(sweep(
            params@pred_kernel[, , idx_sp, drop = FALSE],
            c(1, 3), v_n_eff_prey, "*",
            check.margin = FALSE
        ), dims = 2)

        bad_encounter <- params@search_vol * (v_phi_prey_species +
            phi_prey_background)

        enc[blocked_pred, ] <- bad_encounter[blocked_pred, ]

        encounter <- enc
    } else {
        # First deal with predators that are not affected by refuge
        prey <- outer(params@species_params$interaction_resource, n_pp)
        prey[, idx_sp] <- prey[, idx_sp] + params@interaction %*% n
        # The vector prey equals everything inside integral (3.4)
        # except the feeding kernel phi_i(w_p/w).
        prey <- sweep(prey, 2, params@w_full * params@dw_full, "*")
        # Eq (3.4) is then a convolution integral in terms of prey[w_p]
        # and phi[w_p/w]. mizer's convolve_pred_kernel() evaluates it by
        # fast Fourier transform on the grid of the model's defaults
        # edition, and returns the values at fish sizes only.
        avail_energy <- convolve_pred_kernel(params, prey)
        # Due to numerical errors we might get negative or very small entries
        # that should be 0
        avail_energy[avail_energy < 1e-18] <- 0

        good_enc <- params@search_vol * avail_energy
        enc[good_pred, ] <- good_enc[good_pred, ]

        # Now deal with predators who are affected by refuge
        v_prey <- outer(params@species_params$interaction_resource, n_pp)
        v_prey[, idx_sp] <- v_prey[, idx_sp] + params@interaction %*% n_vul
        # The vector prey equals everything inside integral (3.4)
        # except the feeding kernel phi_i(w_p/w).
        v_prey <- sweep(v_prey, 2, params@w_full * params@dw_full, "*")

        v_avail_energy <- convolve_pred_kernel(params, v_prey)
        # Due to numerical errors we might get negative or very small entries
        # that should be 0
        v_avail_energy[v_avail_energy < 1e-18] <- 0

        bad_enc <- params@search_vol * v_avail_energy
        enc[blocked_pred, ] <- bad_enc[blocked_pred, ]

        encounter <- enc
    }

    # Add contributions from other components, with the same arguments mizer
    # gives them, `t` included. As in the model (projectEncounter.mizerReef()),
    # blocked predators get each one evaluated with the prey outside refuge.
    # That matters for components whose encounter depends on `n`.
    for (i in seq_along(params@other_encounter)) {
        args <- list(
            params = params, n_pp = n_pp, n_other = n_other, t = t,
            component = names(params@other_encounter)[[i]], ...
        )
        other <- do.call(params@other_encounter[[i]], c(list(n = n), args))
        if (length(blocked_pred) > 0) {
            other_vul <- do.call(params@other_encounter[[i]],
                                 c(list(n = n_vul), args))
            # mizer adds each result to the encounter (`encounter + other`),
            # which recycles a scalar and stops on a wrong shape. Do the
            # same before picking rows.
            zero <- array(0, dim = dim(encounter))
            other <- zero + other
            other_vul <- zero + other_vul
            other[blocked_pred, ] <- other_vul[blocked_pred, ]
        }
        encounter <- encounter + other
    }

    # mizer's encounter rate includes the external encounter too
    return(encounter + params@ext_encounter)
}

#' Reef feeding level
#'
#' This function replaces the usual [mizerFeedingLevel()] function and returns
#' the a feeding level of 0 for piscivores.
#'
#' @inheritParams reefEncounter
#' @param encounter A two dimensional array (predator species x predator size)
#'                  with the encounter rate.
#'
#' @return A two dimensional array (predator species x predator size) with the
#'          feeding level.
#'
#' @family mizer rate functions
#' @concept extmort
#' @export
reefFeedingLevel <- function(params, n, n_pp, n_other, t, encounter, ...) {
    # Set predator max intake to Inf
    params@intake_max[params@species_params$satiation == FALSE] <- Inf

    # Find mizer feeding level and set to 0 for any NAs (if use wants to set h)
    fl <- mizerFeedingLevel(params, n, n_pp, n_other, t, encounter, ...)

    fl[is.na(fl)] <- 0

    return(fl)
}

#' Get total predation mortality rate needed to project mizer reef model
#'
#' Calculates the total predation mortality rate \eqn{\mu_{p,i}(w_p)} (in units
#' of 1/year) on each prey species by prey size:
#'
#' \deqn{\mu_{p.i}(w_p) = \sum_j {\tt pred\_rate}_j(w_p)\, V_{ji}(w_p)\, \theta_{ji}.}{
#'   \mu_{p.i}(w_p) = \sum_j pred_rate_j(w_p) V_{ji}(w_p) \theta_{ji}.}
#'
#' You would not usually call this function directly but instead use
#' [getPredMort()]. The model computes its predation mortality with mizer's
#' and mizerReef's refuge method, not with this function, which [reefRates()]
#' uses. The two agree unless another extension or a custom rate function
#' changes the predation mortality: this function doesn't include such
#' changes.
#'
#' @inheritParams reefRates
#' @param vulnerable Array (species x size) with the proportion of individuals
#'                   that are not protected from predation by refuge
#' @param pred_rate A two dimensional array (predator species x predator size)
#'                  with the predation rate
#'
#' @return A two dimensional array (prey species x prey size) with the
#'          predation mortality
#' @family mizer rate functions
#' @concept refugeRates
#' @export
reefPredMort <- function(params, n, n_pp, n_other, t = 0, pred_rate,
                         vulnerable = NULL, ...) {
    # Lazily compute default vulnerability
    if (is.null(vulnerable)) {
        vulnerable <- reefVulnerable(
            params, n, n_pp, n_other, t,
            new_rd = reefDegrade(params, n, n_pp, n_other, t, ...)
        )
    }

    # Number of species, number of bins in resource spectrum and full
    # size spectrum
    no_sp <- nrow(params@species_params)

    # Get index of species that have grown out of the resource spectrum
    idx_sp <- (length(params@w_full) -
        length(params@w) + 1):length(params@w_full)
    pr <- pred_rate[, idx_sp, drop = FALSE]
    int <- params@interaction

    # Find indices of predator species whose foraging is hindered by refuge
    blocked <- blocked_predators(params)
    blocked_pred <- which(blocked)
    good_pred <- which(!blocked)

    # Create list of vulnerabilities for each predator
    vul <- vector("list", no_sp)
    vul[blocked_pred] <- list(vulnerable)
    vul[good_pred] <- list(matrix(1, nrow = no_sp, ncol = ncol(vulnerable)))

    # Loop through predator species to calculate predation mortality on
    # each prey species & size by all predators
    pm <- matrix(0, no_sp, length(params@w))
    dimnames(pm) <- dimnames(vulnerable)

    for (i in 1:no_sp) {
        # Vulnerability rate of all prey, including resource
        # (species by size) to predator i
        v <- vul[[i]]
        # Predation rate of predator species i on all prey species (by size)
        pr_i <- pr[i, ]
        # Predation rate of predator species i (prey species x prey size)
        pr_i <- matrix(rep(pr_i, each = nrow(v)),
            nrow = nrow(v), ncol = ncol(v)
        )
        # Interaction of predator species i with all prey
        int_i <- int[i, ]
        # Predation rate predator species i * interaction of predator species i
        pr_int <- pr_i * int_i
        # vul*pr_i predation mortality on prey (species by size) by
        # predator i, adding to pm to sum over all predators
        pm <- pm + v * pr_int
    }

    pred_mort <- pm

    return(pred_mort)
}


#' Expanding external mortality rate to include senescence
#'
#' Senescence mortality represents mortality caused by background sources
#' such as illness or age, in addition to residual natural mortality (see
#' [setExtMortParams()]'s "Residual natural mortality" section), which
#' represents all other mortality that is not due to fishing or predation
#' by predators included in the model.
#'
#' @inheritSection setExtMortParams Senescence mortality
#'
#' @details Users can change `sen_prop`/`sen_curve` via [setExtMortParams()].
#'
#' @param params A MizerParams object
#' @param ... Unused
#'
#' @return  A named two dimensional array (species x size) with the senescence
#'          mortality rates.
#' @concept extmort
#' @export
reefSenMort <- function(params, ...) {
    # Pull number of species and weight classes from params
    no_sp <- dim(params@interaction)[1]
    no_w <- length(params@w)

    # Get user set senescence mortality parameters
    mort_params <- params@other_params[["ext_mort_params"]]
    sen_prop <- mort_params$sen_prop
    sen_curve <- mort_params$sen_curve

    # Initialize storage for each mortality rates
    sen_mort <- matrix(0, nrow = no_sp, ncol = no_w)

    # # Convert length to weight to get senesence weight for each species
    # sen_weight <- params@species_params[["a"]] *
    #     sen_length ^ params@species_params[["b"]]

    # Or could use max size?
    sen_weight <- params@species_params[["w_max"]]
    log_sw <- log10(sen_weight)
    log_w <- log10(params@w)

    # Loop through species
    for (i in seq_along(sen_weight)) {
        ratio <- log_w / log_sw[i]
        ratio[ratio < 0] <- 0
        sen_mort[i, ] <- sen_prop * ratio^sen_curve
    }
    return(sen_mort)
}

#' Total mortality rate in the reef ecosystem model
#'
#' This function replaces the usual [mizerMort()] function and returns the
#' sum of the usual mortality and size-based external/ senescence mortality
#'
#' @param params A MizerParams object
#' @param n A matrix of species abundances (species x size).
#' @param n_pp A vector of the resource abundance by size
#' @param n_other A list of abundances for other dynamical components of the
#'   ecosystem
#' @param t The time for which to do the calculation (Not used by standard
#'   mizer rate functions but useful for extensions with time-dependent
#'   parameters.)
#' @param f_mort A two dimensional array (species x size) with the fishing
#'   mortality
#' @param pred_mort A two dimensional array (species x size) with the predation
#'   mortality
#' @param ... Unused
#'
#' @return A named two dimensional array (species x size) with the total
#'   mortality rates.
#' @family mizer rate functions
#' @concept extmort
#' @export
reefMort <- function(params, n, n_pp, n_other, t, f_mort, pred_mort, ...) {
    include_sen_mort <- params@other_params$include_sen_mort

    if (include_sen_mort == TRUE) {
        mizerMort(params, n, n_pp, n_other, t, f_mort, pred_mort, ...) +
            reefSenMort(params, ...)
    } else {
        mizerMort(params, n, n_pp, n_other, t, f_mort, pred_mort, ...)
    }
}
