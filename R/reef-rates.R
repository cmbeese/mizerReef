#' Get vulnerability level at in time range t
#'
#' Returns the proportion of fish at size \eqn{w} that are not hidden in
#' predation refuge and thus vulnerable to being encountered by predators.
#'
#' This function uses [reefVulnerable()] to calculate the vulnerability to
#' predation.
#'
#' @inherit reefVulnerable
#'
#' @param object A `MizerParams` object or a `MizerSim` object
#'
#' @inheritParams reefRates
#'
#' @inheritParams mizer::get_time_elements
#'
#' @param drop  If `TRUE` then any dimension of length 1 will be removed
#'              from the returned array.
#'
#' @return  If a `MizerParams` object is passed in, the function returns a
#'          numeric vector of the refuge density for each size bin.
#'
#'          If a `MizerSim` object is passed in, the function returns a two
#'          dimensional array (time step x refuge size bin) with the refuge
#'          density calculated at every time step in the simulation. If
#'          \code{drop = TRUE} then the dimension of length 1 will be
#'          removed from the returned array.
#'
#' @export
#' @concept degradation
#' @family rate functions
getDegrade <- function(object, n, n_pp, n_other,
                       time_range, drop = TRUE, ...) {
    if (inherits(object, "MizerParams")) {
        # params -----
        params <- mizer::validParams(object)
        if (missing(time_range)) time_range <- 0
        t <- min(time_range)
        if (missing(n)) n <- params@initial_n
        if (missing(n_pp)) n_pp <- params@initial_n_pp
        if (missing(n_other)) n_other <- params@initial_n_other

        # calculate vulnerability
        degrade <- reefDegrade(params,
            n = n, n_pp = n_pp,
            n_other = n_other, t = t
        )

        return(degrade)
    } else {
        # sim ----
        sim <- object
        if (missing(time_range)) {
            time_range <- dimnames(sim@n)$time
        }
        time_elements <- mizer::get_time_elements(sim, time_range)
        deg_time <- plyr::aaply(which(time_elements), 1, function(x) {
            # Necessary as we only want single time step but may only have 1
            # species which makes using drop impossible
            n <- array(sim@n[x, , ], dim = dim(sim@n)[2:3])
            dimnames(n) <- dimnames(sim@n)[2:3]
            n_other <- sim@n_other[x, ]
            names(n_other) <- dimnames(sim@n_other)$component
            t <- as.numeric(dimnames(sim@n)$time[[x]])
            deg <- getDegrade(sim@params,
                n = n, n_pp = sim@n_pp[x, ],
                n_other = n_other, time_range = t
            )
            return(deg)
        }, .drop = FALSE)
        # Before we drop dimensions we want to set the time dimname
        names(dimnames(deg_time))[[1]] <- "time"
        # reefDegrade() returns a 1D vector (refuge density by size bin), so
        # aaply()-ing it over time steps gives a 2D [time, size bin] array,
        # not 3D - indexing with a third comma here always errored before
        # this was caught (no test previously exercised this MizerSim path).
        degrade <- deg_time[, , drop = drop]
        return(degrade)
    }
}


#' Get vulnerability level at in time range t
#'
#' Returns the proportion of fish at size \eqn{w} that are not hidden in
#' predation refuge and thus vulnerable to being encountered by predators.
#'
#' This function uses [reefVulnerable()] to calculate the vulnerability to
#' predation.
#'
#' @inherit reefVulnerable
#'
#' @param object A `MizerParams` object or a `MizerSim` object
#'
#' @inheritParams reefRates
#'
#' @inheritParams mizer::get_time_elements
#'
#' @param drop  If `TRUE` then any dimension of length 1 will be removed
#'              from the returned array.
#'
#' @return  If a `MizerParams` object is passed in, the function returns a two
#'          dimensional array (prey species x prey size) based on the
#'          abundances also passed in.
#'
#'          If a `MizerSim` object is passed in, the function returns a three
#'          dimensional array (time step x prey species x prey size)
#'          with the vulnerability calculated at every time step in the
#'          simulation. If \code{drop = TRUE} then the dimension of length 1
#'          will be removed from the returned array.
#'
#' @export
#' @concept refugeRates
#' @family rate functions
getVulnerable <- function(object, n, n_pp, n_other,
                          time_range, drop = TRUE, ...) {
    if (inherits(object, "MizerParams")) {
        # params -----
        params <- mizer::validParams(object)
        if (missing(time_range)) time_range <- 0
        t <- min(time_range)
        if (missing(n)) n <- params@initial_n
        if (missing(n_pp)) n_pp <- params@initial_n_pp
        if (missing(n_other)) n_other <- params@initial_n_other

        new_rd <- getDegrade(params,
            n = n, n_pp = n_pp,
            n_other = n_other, time_range = t
        )

        # calculate vulnerability
        vulnerable <- reefVulnerable(params,
            n = n, n_pp = n_pp,
            n_other = n_other, t = t,
            new_rd = new_rd
        )
        dimnames(vulnerable) <- dimnames(params@metab)
        return(vulnerable)
    } else {
        # sim ----
        sim <- object
        if (missing(time_range)) {
            time_range <- dimnames(sim@n)$time
        }
        time_elements <- mizer::get_time_elements(sim, time_range)
        vul_time <- plyr::aaply(which(time_elements), 1, function(x) {
            # Necessary as we only want single time step but may only have 1
            # species which makes using drop impossible
            n <- array(sim@n[x, , ], dim = dim(sim@n)[2:3])
            dimnames(n) <- dimnames(sim@n)[2:3]
            n_other <- sim@n_other[x, ]
            names(n_other) <- dimnames(sim@n_other)$component
            t <- as.numeric(dimnames(sim@n)$time[[x]])
            new_rd <- getDegrade(sim@params,
                n = n,
                n_pp = sim@n_pp[x, ],
                n_other = n_other, time_range = t
            )
            vul <- getVulnerable(sim@params,
                n = n,
                n_pp = sim@n_pp[x, ],
                n_other = n_other,
                time_range = t,
                new_rd = new_rd
            )
            return(vul)
        }, .drop = FALSE)
        # Before we drop dimensions we want to set the time dimname
        names(dimnames(vul_time))[[1]] <- "time"
        vulnerable <- vul_time[, , , drop = drop]
        return(vulnerable)
    }
}


#' Get the size specific senescence mortality rate
#'
#' Returns the rate of senescence mortality at each size by functional group.
#'
#' @inherit reefSenMort
#'
#' @inheritParams reefRates
#'
#' @export
#' @concept extmort
#' @family rate functions
getSenMort <- function(params, n = initialN(params),
                       n_pp = params@initial_n_pp,
                       n_other = initialNOther(params),
                       t = 0, ...) {
    params <- validParams(params)
    assert_that(
        is.array(n),
        is.numeric(n_pp),
        is.list(n_other),
        is.number(t),
        identical(dim(n), dim(params@initial_n)),
        identical(length(n_pp), length(params@initial_n_pp)),
        identical(length(n_other), length(params@initial_n_other))
    )

    sen_mort <- reefSenMort(params,
        n = n, n_pp = n_pp,
        n_other = n_other, t = t
    )
    sen_mort
}


#' Get energy rate available for growth through time
#'
#' Calculates the energy rate \eqn{g_i(w)} (grams/year) available by
#' species and size for growth after metabolism, movement and
#' reproduction have been accounted for.
#'
#' @param object A `MizerParams` object or a `MizerSim` object
#'
#' @param drop If \code{drop = TRUE} then the dimension of length 1 will be
#'      removed from the returned array.
#'
#' @inheritParams reefRates
#'
#' @inheritParams mizer::get_time_elements
#'
#' @return If a `MizerParams` object is passed in, the function returns a two
#'   dimensional array (predator species x predator size) based on the
#'   abundances also passed in.
#'   If a `MizerSim` object is passed in, the function returns a three
#'   dimensional array (time step x predator species x predator size) with the
#'   energy for growth calculated at every time step in the simulation.
#'   If \code{drop = TRUE} then the dimension of length 1 will be removed from
#'   the returned array.
#'
#' @export
#' @concept summary
#' @seealso [getProductivity()]
getEGrowthTime <- function(object, n, n_pp, n_other,
                           time_range,
                           drop = FALSE, ...) {
    if (inherits(object, "MizerParams")) {
        params <- object
        params <- validParams(params)
        f <- get(params@rates_funcs$EGrowth)

        # Get any missing arguments
        if (missing(time_range)) time_range <- 0
        t <- min(time_range)
        if (missing(n)) n <- params@initial_n
        if (missing(n_pp)) n_pp <- params@initial_n_pp
        if (missing(n_other)) n_other <- params@initial_n_other

        # Calculate growth
        g <- f(params,
            n = n, n_pp = n_pp, n_other = n_other, t = t,
            e_repro = getERepro(params,
                n = n, n_pp = n_pp,
                n_other = n_other, t = t
            ),
            e = getEReproAndGrowth(params,
                n = n, n_pp = n_pp,
                n_other = n_other, t = t
            )
        )
        dimnames(g) <- dimnames(params@metab)

        return(g)
    } else {
        sim <- object
        if (missing(time_range)) {
            time_range <- dimnames(sim@n)$time
        }
        time_elements <- mizer::get_time_elements(sim, time_range)
        grow_time <- plyr::aaply(which(time_elements), 1, function(x) {
            # Necessary as we only want single time step but may only have 1
            # species which makes using drop impossible
            n <- array(sim@n[x, , ], dim = dim(sim@n)[2:3])
            dimnames(n) <- dimnames(sim@n)[2:3]
            n_other <- sim@n_other[x, ]
            names(n_other) <- dimnames(sim@n_other)$component
            t <- as.numeric(dimnames(sim@n)$time[[x]])
            grow <- getEGrowthTime(sim@params,
                n = n,
                n_pp = sim@n_pp[x, ],
                n_other = n_other,
                time_range = t
            )
            return(grow)
        }, .drop = FALSE)

        # Before we drop dimensions we want to set the time dimname
        names(dimnames(grow_time))[[1]] <- "time"
        grow_time <- grow_time[, , , drop = drop]
        return(grow_time)
    }
}


#' Encounter rate by food source in a mizerReef model
#'
#' Extends [mizer::getEncounterByPrey()] with the predation refuge, so that
#' the encounter rate is split between food sources the way mizerReef
#' computes it when it projects the model. Predators blocked by refuge
#' (`blocked_pred = TRUE`) only encounter the prey that are not hidden in
#' refuge, `getVulnerable() * n`, as in the model's encounter rate. Summed
#' over food sources, the result equals [getEncounter()], unless another
#' extension or a custom rate function changes the encounter rate.
#'
#' You would not usually call this function yourself. mizer's
#' [getDiet()], [plotDiet()] and [getTrophicLevel()] use it to work out how
#' much each food source contributes, so with this method their diets
#' include the refuge: blocked predators eat only prey outside refuge.
#'
#' Predators that are not blocked by refuge encounter the whole prey
#' population, as in mizer. For blocked predators, every food source is
#' evaluated with the prey outside refuge, including other components
#' whose encounter depends on the fish abundances, as in the model.
#'
#' @param params A `mizerReef` params object.
#' @param n A matrix of species abundances (species x size). Defaults to the
#'   initial abundances.
#' @param n_pp A vector of the resource abundance by size. Defaults to the
#'   initial resource abundance.
#' @param n_other A list of abundances for other dynamical components, such
#'   as algae and detritus. Defaults to the initial values.
#' @param t The time (a single year) at which the refuge is calculated. It
#'   matters when refuge degradation is switched on (see [setDegradation()]).
#'   Give the time as `t`: a `time_range` argument is an error, as in
#'   [getDiet.mizerReef()], rather than being ignored.
#' @param ... Passed on to [mizer::getEncounterByPrey()].
#'
#' @return An array (predator species x predator size x food source), as
#'   returned by [mizer::getEncounterByPrey()].
#'
#' @seealso [getVulnerable()], [mizer::getDiet()]
#' @method getEncounterByPrey mizerReef
#' @export
#' @examples
#' params <- caribbean_3_model
#' by_prey <- getEncounterByPrey(params)
#' # Summed over food sources, this is the model's encounter rate
#' all.equal(rowSums(by_prey, dims = 2), unclass(getEncounter(params)),
#'           check.attributes = FALSE)
#' # getDiet() uses it, so the diet includes the refuge
#' diet <- getDiet(params)
#' diet["predators", 100, ]
getEncounterByPrey.mizerReef <- function(params, n = initialN(params),
                                         n_pp = initialNResource(params),
                                         n_other = initialNOther(params),
                                         t = 0, ...) {
    stop_on_time_range("getEncounterByPrey", ...names())
    # How `n` reaches the next method depends on the call (see below), so
    # look at it before any argument is changed: missing() isn't reliable
    # after that. nargs() counts arguments left blank, also when they come
    # through a wrapper's `...`; missing() counts them as not given.
    n_given <- !missing(n)
    n_blank <- nargs() - ...length() -
        sum(!missing(params), n_given, !missing(n_pp), !missing(n_other),
            !missing(t))
    # Whether the call has a slot for `n`, given or blank. A blank may also
    # be another argument's, as in getEncounterByPrey(params, n_pp = ), so
    # then read the call.
    n_slot <- n_given ||
        (n_blank > 0 && has_n_slot(sys.call(), sys.function(), parent.frame()))
    assert_that(is.number(t))
    # Upgrade an object saved with an older mizerReef before reading its
    # refuge data. mizer's getDiet() has done this already, but users can
    # call this generic directly. NextMethod() passes on the upgraded object.
    params <- validParams(params)
    blocked_pred <- blocked_predators(params)
    if (!any(blocked_pred)) {
        return(NextMethod())
    }

    vulnerable <- reefVulnerable(params, n, n_pp, n_other, t,
        new_rd = reefDegrade(params, n, n_pp, n_other, t, ...)
    )
    # Nothing hidden in refuge: the second pass below would repeat the first
    if (isTRUE(all(vulnerable == 1))) {
        return(NextMethod())
    }

    # The same refuge change as projectEncounter.mizerReef(): blocked
    # predators take every food source from the prey outside refuge.
    # A bare NextMethod() passes on every argument slot of the call, given
    # or left blank, with its current value here, so reassigning `n` reaches
    # the next method. But users call this generic, unlike the project*()
    # ones, and may leave `n` out entirely. A bare call then doesn't pass `n`
    # at all, so name it. That is safe only when the call has no slot for
    # `n`, given or blank: naming it would otherwise move the positional
    # arguments after it (see the note at the top of reef-project_methods.R).
    # Without a slot for `n`, no argument after it can have been given by
    # position, as it would have filled `n`.
    by_prey <- NextMethod()
    if (n_slot) {
        n <- vulnerable * n
        by_prey_vul <- NextMethod()
    } else {
        by_prey_vul <- NextMethod(n = vulnerable * n)
    }
    by_prey[blocked_pred, , ] <- by_prey_vul[blocked_pred, , , drop = FALSE]
    by_prey
}

#' Diet and trophic level of a mizerReef model at one time
#'
#' mizer's [getDiet()], [getTrophicLevel()] and [getTrophicLevelBySpecies()]
#' include the predation refuge on mizerReef models through
#' [getEncounterByPrey.mizerReef()]. These methods only check the time
#' argument and then call mizer's methods.
#'
#' The trophic level is not yet right on reef models, in two ways. mizer
#' gives algae and detritus trophic level 0, so herbivores and large
#' invertebrates come out near 1 instead of 2. And for predators blocked by
#' refuge, it averages each prey species' trophic level over all its sizes,
#' including those hidden in refuge.
#'
#' For a params object, give the time as `t`, a single year. It matters when
#' refuge degradation is switched on (see [setDegradation()]). mizer's methods
#' would take a `time_range` argument into `...` and silently return the
#' result at `t = 0`, so these methods stop instead. `time_range` selects the
#' saved times of a simulation: use it with `getDiet(sim)`.
#'
#' @param object,params A `mizerReef` params object.
#' @param proportion,n,n_pp,n_other,w_R,beta_R,t,... Passed on to mizer's
#'   method. See [mizer::getDiet()], [mizer::getTrophicLevel()] and
#'   [mizer::getTrophicLevelBySpecies()].
#'
#' @return As returned by mizer's method.
#'
#' @seealso [getEncounterByPrey.mizerReef()]
#' @method getDiet mizerReef
#' @export
#' @examples
#' params <- setDegradation(caribbean_3_model, deg_scale = rubble_scale,
#'                          bleach_time = 1, degrade = TRUE)
#' # The diet after bleaching
#' diet <- getDiet(params, t = 3)
#' # Not like this: time_range is for simulations
#' try(getDiet(params, time_range = 3))
getDiet.mizerReef <- function(object, proportion = TRUE, ...) {
    stop_on_time_range("getDiet", ...names())
    NextMethod()
}

#' @rdname getDiet.mizerReef
#' @method getTrophicLevel mizerReef
#' @export
getTrophicLevel.mizerReef <- function(params, n = initialN(params),
                                      n_pp = initialNResource(params),
                                      n_other = initialNOther(params),
                                      w_R = 1e-10, beta_R = 1000, t = 0, ...) {
    stop_on_time_range("getTrophicLevel", ...names())
    NextMethod()
}

#' @rdname getDiet.mizerReef
#' @method getTrophicLevelBySpecies mizerReef
#' @export
getTrophicLevelBySpecies.mizerReef <- function(params, n = initialN(params),
                                               n_pp = initialNResource(params),
                                               n_other = initialNOther(params),
                                               w_R = 1e-10, beta_R = 1000,
                                               t = 0, ...) {
    # mizer's method doesn't pass `...` on to getTrophicLevel(), so the
    # check there would not see `time_range`
    stop_on_time_range("getTrophicLevelBySpecies", ...names())
    NextMethod()
}

# For the methods above. A bare NextMethod() after this passes every argument
# on exactly as the caller gave it.
stop_on_time_range <- function(fun, dot_names) {
    if (!("time_range" %in% dot_names)) {
        return(invisible())
    }
    # Only getDiet() has a method for simulations in mizer
    hint <- if (fun == "getDiet") {
        paste("`time_range` selects the saved times of a simulation, as in",
              "`getDiet(sim, time_range = 3)`.")
    } else {
        paste("For a saved time of a simulation, pass that time's `n`,",
              "`n_pp` and `n_other` with `t`.")
    }
    stop("For a params object, ", fun, "() takes a single time as `t`. ",
         hint, call. = FALSE)
}

# For getEncounterByPrey.mizerReef(), when `n` is missing and some argument
# is blank: does the call `call` to the method `fun` have a slot for `n`,
# as in f(params, , n_pp) or f(params, n = ), or is the blank another
# argument's, as in f(params, n_pp = )? nargs() can't tell. match.call()
# drops blanks written in the call itself, so mark them first. It keeps
# blanks passed on through a wrapper's `...` (as `..1` and so on) when it
# fills in the `...` from `env`, the frame that called the generic.
has_n_slot <- function(call, fun, env) {
    args <- as.list(call)
    for (i in seq_along(args)[-1]) {
        if (identical(args[[i]], quote(expr = ))) {
            args[[i]] <- quote(blank)
        }
    }
    "n" %in% names(match.call(fun, as.call(args), envir = env))
}
