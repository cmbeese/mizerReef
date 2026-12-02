# The refuge enters the diet through getEncounterByPrey.mizerReef(): mizer's
# getDiet() splits the encounter rate between food sources with
# getEncounterByPrey(), and mizer's own method for that ignores the refuge.
# getDiet.mizerReef() and the trophic-level methods only check the time
# argument before calling mizer's methods.
mizer_by_prey <- utils::getS3method("getEncounterByPrey", "MizerParams")

# The model state at one saved time of a simulation
sim_state <- function(sim, i) {
    n <- array(sim@n[i, , ], dim = dim(sim@n)[2:3])
    dimnames(n) <- dimnames(sim@n)[2:3]
    n_other <- sim@n_other[i, ]
    names(n_other) <- dimnames(sim@n_other)$component
    list(n = n, n_pp = sim@n_pp[i, ], n_other = n_other,
         t = as.numeric(dimnames(sim@n)$time[[i]]))
}

initial_state <- function(params) {
    list(n = initialN(params), n_pp = initialNResource(params),
         n_other = initialNOther(params), t = 0)
}

# For each fish prey, the biomass all predators consume and the biomass that
# prey loses to predation. These must agree.
prey_balance <- function(params, diet, s = initial_state(params)) {
    pred_mort <- getPredMort(params, n = s$n, n_pp = s$n_pp,
                             n_other = s$n_other, time_range = s$t)
    dw <- rep(params@dw, each = nrow(s$n))
    sapply(params@species_params$species, function(prey) c(
        consumed = sum(diet[, , prey] * s$n * dw),
        lost = sum(pred_mort[prey, ] * s$n[prey, ] * params@w * params@dw)
    ))
}

# Total consumption equals encounter x (1 - feeding level), wherever fish exist
expected_total <- function(params, s = initial_state(params)) {
    # getEncounter() takes the time as `t`; the others take `time_range`
    encounter <- getEncounter(params, n = s$n, n_pp = s$n_pp,
                              n_other = s$n_other, t = s$t)
    feeding_level <- getFeedingLevel(params, n = s$n, n_pp = s$n_pp,
                                     n_other = s$n_other, time_range = s$t)
    total <- encounter * (1 - feeding_level)
    total[s$n <= 0] <- 0
    total
}

# Largest relative difference of any element. expect_equal() averages the
# difference over all elements, which can hide a single wrong size.
expect_each_equal <- function(actual, expected, info = NULL) {
    actual <- as.vector(actual)
    expected <- as.vector(expected)
    scale <- pmax(abs(expected), 1e-14 * max(abs(expected)))
    expect_lt(max(abs(actual - expected) / scale), 1e-8, label = info)
}

# The diet mizer's getDiet() builds from an encounter split by food source
diet_from_by_prey <- function(params, by_prey, s = initial_state(params)) {
    feeding_level <- getFeedingLevel(params, n = s$n, n_pp = s$n_pp,
                                     n_other = s$n_other, time_range = s$t)
    sweep(by_prey, c(1, 2), (1 - feeding_level) * (s$n > 0), "*")
}

expect_diet_consistent <- function(params, diet, s = initial_state(params),
                                   info = NULL) {
    bal <- prey_balance(params, diet, s)
    expect_each_equal(bal["consumed", ], bal["lost", ], info = info)
    expect_each_equal(rowSums(diet, dims = 2), expected_total(params, s),
                      info = info)
}

test_that("getEncounterByPrey() sums to the model's encounter rate", {
    data(caribbean_3_model, caribbean_10_model)
    for (params in list(caribbean_3_model, caribbean_10_model)) {
        expect_each_equal(rowSums(getEncounterByPrey(params), dims = 2),
                          getEncounter(params))
    }

    # Default, named and positional arguments, away from the initial state
    params <- caribbean_3_model
    sim <- project(params, t_max = 2, t_save = 1, progress_bar = FALSE)
    s <- sim_state(sim, 3)
    expect_false(isTRUE(all.equal(s$n, initialN(params))))
    expected <- getEncounter(params, n = s$n, n_pp = s$n_pp,
                             n_other = s$n_other)
    named <- getEncounterByPrey(params, n = s$n, n_pp = s$n_pp,
                                n_other = s$n_other, t = 0)
    expect_each_equal(rowSums(named, dims = 2), expected)
    expect_equal(getEncounterByPrey(params, s$n, s$n_pp, s$n_other), named)
    expect_equal(getEncounterByPrey(params, s$n, s$n_pp, s$n_other, 0), named)
    expect_equal(getEncounterByPrey(params, n = initialN(params)),
                 getEncounterByPrey(params))
})

test_that("getEncounterByPrey() passes components' encounter functions nothing extra", {
    data(caribbean_3_model)
    # An encounter function with an optional argument before `...` would
    # pick up any stray positional argument passed on to it
    assign("test_scale_encounter", function(params, n, n_pp, n_other, t,
                                            component, scale = 1, ...) {
        stopifnot(is.numeric(scale), length(scale) == 1)
        matrix(scale * 1e-3, nrow = nrow(n), ncol = ncol(n))
    }, envir = .GlobalEnv)
    withr::defer(rm("test_scale_encounter", envir = .GlobalEnv))
    params <- setComponent(caribbean_3_model, "scaled", initial_value = 1,
                           dynamics_fun = "constant_dynamics",
                           encounter_fun = "test_scale_encounter")
    s <- initial_state(params)
    expected <- getEncounter(params)
    calls <- list(
        positional_n = getEncounterByPrey(params, s$n),
        positional_all = getEncounterByPrey(params, s$n, s$n_pp, s$n_other, 0),
        mixed = getEncounterByPrey(params, s$n, n_other = s$n_other),
        named_later = getEncounterByPrey(params, n_pp = s$n_pp, t = 0),
        blank_n = getEncounterByPrey(params, , s$n_pp, s$n_other, 0),
        blank_all = getEncounterByPrey(params, , , , 0)
    )
    for (call in names(calls)) {
        expect_each_equal(rowSums(calls[[call]], dims = 2), expected,
                          info = call)
    }
})

test_that("getDiet() and getTrophicLevel() split the encounter without rescaling", {
    data(caribbean_3_model)
    params <- caribbean_3_model
    withr::local_options(mizer_info_level = 3)
    # With mizerReef's method the split is exact, so mizer has nothing to say
    expect_no_message(getDiet(params))
    expect_no_message(getTrophicLevel(params))
    # Without it, mizer's split ignores the refuge, doesn't add up to the
    # encounter rate, and mizer says it has rescaled it
    local_mocked_s3_method("getEncounterByPrey", "mizerReef",
                           function(params, ...) mizer_by_prey(params, ...))
    expect_message(getDiet(params), "does not say how the change is shared")
})

test_that("getDiet() matches the model's consumption in both bundled models", {
    data(caribbean_3_model, caribbean_10_model)
    for (params in list(caribbean_3_model, caribbean_10_model)) {
        expect_diet_consistent(params, getDiet(params, proportion = FALSE))
    }
})

test_that("mizer's own split of the encounter overstates prey that use refuge", {
    data(caribbean_3_model)
    params <- caribbean_3_model
    diet <- diet_from_by_prey(params, mizer_by_prey(params))
    bal <- prey_balance(params, diet)
    # predators use refuge, inverts don't
    expect_gt(bal["consumed", "predators"], 1.1 * bal["lost", "predators"])
    expect_equal(bal["consumed", "inverts"], bal["lost", "inverts"],
                 tolerance = 1e-8)
})

test_that("getDiet() matches the model at every time of a degrading simulation", {
    data(caribbean_3_model, rubble_scale)
    params <- setDegradation(caribbean_3_model, deg_scale = rubble_scale,
                             bleach_time = 1, degrade = TRUE)
    sim <- project(params, t_max = 3, progress_bar = FALSE)
    diet_time <- getDiet(sim, proportion = FALSE)
    times <- as.numeric(dimnames(sim@n)$time)
    expect_equal(dim(diet_time)[1], length(times))
    expect_identical(names(dimnames(diet_time))[1], "time")
    for (i in seq_along(times)) {
        expect_diet_consistent(sim@params, diet_time[i, , , ],
                               sim_state(sim, i),
                               info = paste("time =", times[i]))
    }

    # After bleaching the refuge has changed, so the time matters
    s <- sim_state(sim, length(times))
    at_t0 <- getDiet(sim@params, proportion = FALSE, n = s$n, n_pp = s$n_pp,
                     n_other = s$n_other, t = 0)
    expect_false(isTRUE(all.equal(diet_time[length(times), , , ], at_t0,
                                  ignore_attr = TRUE)))
})

test_that("getDiet() uses the given algae and detritus for the feeding level", {
    data(caribbean_3_model)
    params <- caribbean_3_model
    s <- initial_state(params)
    s$n_other <- lapply(s$n_other, function(x) 3 * x)
    diet <- getDiet(params, proportion = FALSE, n_other = s$n_other)
    expect_diet_consistent(params, diet, s)
})

test_that("getEncounterByPrey() takes other components from the prey outside refuge for blocked predators", {
    data(caribbean_3_model)
    # A component whose encounter depends on the fish abundances. For blocked
    # predators the model evaluates it with the prey outside refuge.
    assign("test_n_encounter", function(params, n, ...) {
        matrix(1e-3 * colSums(n * params@w), nrow = nrow(n), ncol = ncol(n),
               byrow = TRUE)
    }, envir = .GlobalEnv)
    assign("test_n_dynamics", function(params, n_other, component, ...) {
        n_other[[component]]
    }, envir = .GlobalEnv)
    withr::defer(rm("test_n_encounter", "test_n_dynamics", envir = .GlobalEnv))
    params <- setComponent(caribbean_3_model, "fish_dependent",
                           initial_value = 1,
                           dynamics_fun = "test_n_dynamics",
                           encounter_fun = "test_n_encounter")
    expect_each_equal(rowSums(getEncounterByPrey(params), dims = 2),
                      getEncounter(params))
    expect_diet_consistent(params, getDiet(params, proportion = FALSE))
})

test_that("getEncounterByPrey() leaves predators not blocked by refuge unchanged", {
    data(caribbean_10_model)
    params <- caribbean_10_model
    open <- !params@species_params$blocked_pred
    expect_true(any(open) && any(!open))
    expect_equal(getEncounterByPrey(params)[open, , ],
                 mizer_by_prey(params)[open, , ])
})

test_that("getEncounterByPrey() equals mizer's method when no predator is blocked", {
    data(caribbean_3_model)
    params <- caribbean_3_model
    sp <- species_params(params)
    sp$blocked_pred <- FALSE
    species_params(params) <- sp
    expect_equal(getEncounterByPrey(params), mizer_by_prey(params))
})

test_that("getEncounterByPrey() equals mizer's method when nothing hides in refuge", {
    data(caribbean_3_model)
    params <- newRefuge(caribbean_3_model, new_method = "noncomplex")
    expect_true(all(getVulnerable(params) == 1))
    expect_equal(getEncounterByPrey(params), mizer_by_prey(params))
})

test_that("getDiet() applies the refuge with default, named and positional arguments", {
    data(caribbean_3_model)
    params <- caribbean_3_model
    explicit <- getDiet(params, proportion = TRUE, n = initialN(params),
                        n_pp = initialNResource(params),
                        n_other = initialNOther(params), t = 0)
    expect_equal(getDiet(params), explicit)
    expect_equal(getDiet(params, FALSE), getDiet(params, proportion = FALSE))
    unaware <- diet_from_by_prey(params, mizer_by_prey(params))
    expect_false(isTRUE(all.equal(getDiet(params, proportion = FALSE),
                                  unaware, ignore_attr = TRUE)))

    # Positional abundances that differ from the defaults must be used
    sim <- project(params, t_max = 2, t_save = 1, progress_bar = FALSE)
    s <- sim_state(sim, 3)
    expect_false(isTRUE(all.equal(s$n, initialN(params))))
    positional <- getDiet(params, FALSE, s$n, s$n_pp, s$n_other)
    expect_diet_consistent(params, positional, s)
    expect_equal(positional,
                 getDiet(params, proportion = FALSE, n = s$n, n_pp = s$n_pp,
                         n_other = s$n_other))
})

test_that("getEncounterByPrey() runs an extension stacked above mizerReef once", {
    data(caribbean_3_model)
    params <- caribbean_3_model
    # Defined here, S3 dispatch finds it without registering it globally
    getEncounterByPrey.testStackedExt <- function(params, ...) {
        2 * NextMethod()
    }
    stacked <- params
    class(stacked) <- c("testStackedExt", class(params))
    expect_equal(getEncounterByPrey(stacked), 2 * getEncounterByPrey(params))
    expect_equal(getEncounterByPrey(stacked, n = initialN(params),
                                    n_pp = initialNResource(params),
                                    n_other = initialNOther(params)),
                 2 * getEncounterByPrey(params))
})

test_that("getEncounterByPrey() keeps t when an extension above passes it on", {
    data(caribbean_3_model, rubble_scale)
    params <- setDegradation(caribbean_3_model, deg_scale = rubble_scale,
                             bleach_time = 1, degrade = TRUE)
    # The refuge changes at t = 1, so a wrong t would show
    at_t1 <- getEncounterByPrey(params, t = 1)
    expect_false(isTRUE(all.equal(getEncounterByPrey(params), at_t1)))
    expect_each_equal(rowSums(at_t1, dims = 2), getEncounter(params, t = 1))
    expect_equal(getEncounterByPrey(params, initialN(params),
                                    initialNResource(params),
                                    initialNOther(params), 1), at_t1)

    # An extension above with a bare NextMethod(), called positionally
    getEncounterByPrey.testBareExt <- function(params, ...) NextMethod()
    bare <- params
    class(bare) <- c("testBareExt", class(params))
    expect_equal(getEncounterByPrey(bare, initialN(params),
                                    initialNResource(params),
                                    initialNOther(params), 1), at_t1)

    # An extension above that names every argument to NextMethod(), with a
    # positional `n` from its caller
    getEncounterByPrey.testNamedExt <- function(params,
                                                n = initialN(params),
                                                n_pp = initialNResource(params),
                                                n_other = initialNOther(params),
                                                t = 0, ...) {
        NextMethod(n = n, n_pp = n_pp, n_other = n_other, t = t)
    }
    named <- params
    class(named) <- c("testNamedExt", class(params))
    expect_equal(getEncounterByPrey(named, initialN(params)),
                 getEncounterByPrey(params))
    expect_equal(getEncounterByPrey(named, initialN(params), t = 1), at_t1)
})

test_that("getEncounterByPrey() upgrades an object saved with an older mizerReef", {
    data(caribbean_3_model)
    params <- caribbean_3_model
    # The refuge data in its old place, and an older version stamp, so that
    # validParams() runs upgrade.mizerReef()
    old <- params
    old$refuge_params <- old@other_params$refuge_params
    old@other_params$refuge_params <- NULL
    old@extensions$mizerReef[["version"]] <- "2.0.0"
    expect_equal(getEncounterByPrey(old), getEncounterByPrey(params))
})

test_that("every refuge calculation stops on a missing blocked_pred", {
    data(caribbean_3_model)
    params <- caribbean_3_model
    s <- initial_state(params)
    pred_rate <- getPredRate(params)
    params@species_params$blocked_pred[1] <- NA
    msg <- "must be TRUE or FALSE for every species"
    # The diet and the model's own rates agree: none of them guesses
    expect_error(getEncounterByPrey(params), msg)
    expect_error(getDiet(params), msg)
    expect_error(getEncounter(params), msg)
    expect_error(projectPredMort(params, s$n, s$n_pp, s$n_other, t = 0,
                                 pred_rate = pred_rate), msg)
    expect_error(reefEncounter(params, s$n, s$n_pp, s$n_other, t = 0), msg)
    expect_error(reefPredMort(params, s$n, s$n_pp, s$n_other, t = 0,
                              pred_rate = pred_rate), msg)

    # 1/0 and "TRUE"/"FALSE" work. Anything else names the species and value.
    params <- caribbean_3_model
    expected <- getEncounterByPrey(params)
    blocked <- params@species_params$blocked_pred
    params@species_params$blocked_pred <- as.numeric(blocked)
    expect_equal(getEncounterByPrey(params), expected)
    params@species_params$blocked_pred <- as.character(blocked)
    expect_equal(getEncounterByPrey(params), expected)
    params@species_params$blocked_pred <- ifelse(blocked, "yes", "no")
    expect_error(getEncounterByPrey(params),
                 'not TRUE or FALSE for: predators \\("yes"\\)')
    expect_error(getEncounter(params), "not TRUE or FALSE")
    # as.logical(2) would be TRUE, and `2 == TRUE` was FALSE
    params@species_params$blocked_pred <- ifelse(blocked, 2, 0)
    expect_error(getEncounterByPrey(params),
                 'not TRUE or FALSE for: predators \\("2"\\)\\.$')
    # Text other than "TRUE"/"FALSE" also used to count as FALSE
    # (`"true" == TRUE` is FALSE), so it is an error, not a silent change
    for (value in c("true", "T", "1")) {
        params@species_params$blocked_pred <- ifelse(blocked, value, "FALSE")
        expect_error(getEncounterByPrey(params), "not TRUE or FALSE for",
                     info = value)
    }
    params@species_params$blocked_pred <- factor(as.character(blocked))
    expect_equal(getEncounterByPrey(params), expected)

    # Without the column, no predator is blocked
    params@species_params$blocked_pred <- NULL
    expect_identical(blocked_predators(params),
                     rep(FALSE, nrow(params@species_params)))
    expect_equal(getEncounterByPrey(params), mizer_by_prey(params))
})

test_that("getEncounterByPrey() fills blank arguments as mizer does", {
    data(caribbean_3_model, rubble_scale)
    params <- setDegradation(caribbean_3_model, deg_scale = rubble_scale,
                             bleach_time = 1, degrade = TRUE)
    sim <- project(params, t_max = 2, t_save = 1, progress_bar = FALSE)
    s <- sim_state(sim, 3)
    expect_false(isTRUE(all.equal(s$n_pp, initialNResource(params))))
    with_n_pp <- getEncounterByPrey(params, n_pp = s$n_pp)
    expect_equal(getEncounterByPrey(params, , s$n_pp), with_n_pp)
    expect_each_equal(rowSums(with_n_pp, dims = 2),
                      getEncounter(params, n_pp = s$n_pp))
    # The refuge changes at t = 1, so a lost t would show
    at_t1 <- getEncounterByPrey(params, t = 1)
    expect_false(isTRUE(all.equal(at_t1, getEncounterByPrey(params))))
    expect_equal(getEncounterByPrey(params, , , , 1), at_t1)
    expect_equal(getEncounterByPrey(params, , s$n_pp, , 1),
                 getEncounterByPrey(params, n_pp = s$n_pp, t = 1))
    expect_equal(getEncounterByPrey(n_pp = s$n_pp, params, , , 1),
                 getEncounterByPrey(params, n_pp = s$n_pp, t = 1))
    # A blank given by name: the call has no slot for `n` unless the blank
    # is `n`'s own, so the refuge-reduced `n` must be named
    expect_equal(getEncounterByPrey(params, n_pp = , t = 1), at_t1)
    expect_equal(getEncounterByPrey(params, n_other = , n_pp = s$n_pp, t = 1),
                 getEncounterByPrey(params, n_pp = s$n_pp, t = 1))
    expect_equal(getEncounterByPrey(params, n = , t = 1), at_t1)
    expect_false(isTRUE(all.equal(getEncounterByPrey(params, n_pp = , t = 1),
                                  mizer_by_prey(params, t = 1))))

    # Through an extension above with a bare NextMethod()
    getEncounterByPrey.testBlankExt <- function(params, ...) NextMethod()
    ext <- params
    class(ext) <- c("testBlankExt", class(params))
    expect_equal(getEncounterByPrey(ext, , s$n_pp, , 1),
                 getEncounterByPrey(params, n_pp = s$n_pp, t = 1))
    expect_equal(getEncounterByPrey(ext, n_pp = , t = 1), at_t1)

    # Through a wrapper's `...`, where the call shows `...`, not the blanks
    wrapper <- function(params, ...) getEncounterByPrey(params, ...)
    expect_equal(wrapper(params, , s$n_pp, , 1),
                 getEncounterByPrey(params, n_pp = s$n_pp, t = 1))
    expect_equal(wrapper(params, , n_pp = s$n_pp), with_n_pp)
    expect_equal(wrapper(params, n_pp = , t = 1), at_t1)
    expect_equal(wrapper(params, n = , n_pp = s$n_pp), with_n_pp)
    wrapper2 <- function(...) wrapper(...)
    expect_equal(wrapper2(params, , s$n_pp, , 1),
                 getEncounterByPrey(params, n_pp = s$n_pp, t = 1))
    expect_equal(wrapper2(params, n_pp = , t = 1), at_t1)
    # A component that reads the params object, here its initial abundances,
    # sees the model as it is, whichever way `n` is passed
    assign("test_initial_n_encounter", function(params, n, n_pp, n_other, t,
                                                component, ...) {
        matrix(1e-2 * sum(params@initial_n * params@w), nrow(n), ncol(n))
    }, envir = .GlobalEnv)
    withr::defer(rm("test_initial_n_encounter", envir = .GlobalEnv))
    with_comp <- setComponent(params, "reads_initial_n", initial_value = 1,
                              dynamics_fun = "constant_dynamics",
                              encounter_fun = "test_initial_n_encounter")
    expected <- getEncounter(with_comp, t = 1)
    calls <- list(
        omitted = getEncounterByPrey(with_comp, t = 1),
        blank = getEncounterByPrey(with_comp, , , , 1),
        wrapper_blank = wrapper(with_comp, , , , 1),
        given = getEncounterByPrey(with_comp, initialN(with_comp), t = 1)
    )
    for (call in names(calls)) {
        expect_each_equal(rowSums(calls[[call]], dims = 2), expected,
                          info = call)
    }

    # A positional `n` still gets the refuge
    expect_equal(wrapper(params, s$n, , , 1),
                 getEncounterByPrey(params, n = s$n, t = 1))
    expect_false(isTRUE(all.equal(wrapper(params, s$n, , , 1),
                                  mizer_by_prey(params, n = s$n, t = 1))))
})

test_that("getDiet() and getTrophicLevel() on a params object take the time as t", {
    data(caribbean_3_model, rubble_scale)
    params <- setDegradation(caribbean_3_model, deg_scale = rubble_scale,
                             bleach_time = 1, degrade = TRUE)
    # mizer's methods would silently return t = 0
    expect_error(getDiet(params, time_range = 3), "single time as `t`")
    expect_error(getTrophicLevel(params, time_range = 3), "single time as `t`")
    # t still reaches mizer's methods: by t = 3 the refuge has changed
    expect_false(isTRUE(all.equal(getDiet(params, t = 3), getDiet(params))))
    expect_false(isTRUE(all.equal(getTrophicLevel(params, t = 3),
                                  getTrophicLevel(params))))
    expect_equal(getTrophicLevel(params, initialN(params),
                                 initialNResource(params),
                                 initialNOther(params), t = 3),
                 getTrophicLevel(params, t = 3))
    # A simulation still takes time_range
    sim <- project(params, t_max = 2, t_save = 1, progress_bar = FALSE)
    expect_equal(dim(getDiet(sim, time_range = c(1, 2)))[1], 2)
})

test_that("getEncounterByPrey() and getTrophicLevelBySpecies() on a params object take the time as t", {
    data(caribbean_3_model, rubble_scale)
    params <- setDegradation(caribbean_3_model, deg_scale = rubble_scale,
                             bleach_time = 1, degrade = TRUE)
    # Both would silently return t = 0: mizer's getTrophicLevelBySpecies()
    # doesn't pass `...` on to getTrophicLevel()
    expect_error(getEncounterByPrey(params, time_range = 3),
                 "getEncounterByPrey\\(\\) takes a single time as `t`")
    expect_error(getTrophicLevelBySpecies(params, time_range = 3),
                 "getTrophicLevelBySpecies\\(\\) takes a single time as `t`")
    # Only getDiet() has a method for simulations, so only it points there
    expect_error(getDiet(params, time_range = 3),
                 "getDiet(sim, time_range = 3)", fixed = TRUE)
    for (fun in list(getEncounterByPrey, getTrophicLevel,
                     getTrophicLevelBySpecies)) {
        expect_error(fun(params, time_range = 3),
                     "pass that time's `n`, `n_pp` and `n_other` with `t`")
    }
    # t still reaches mizer's method: by t = 3 the refuge has changed
    expect_false(isTRUE(all.equal(getTrophicLevelBySpecies(params, t = 3),
                                  getTrophicLevelBySpecies(params))))
    mizer_tl_by_sp <- utils::getS3method("getTrophicLevelBySpecies",
                                         "MizerParams")
    expect_equal(getTrophicLevelBySpecies(params, t = 3),
                 mizer_tl_by_sp(params, t = 3))
})

test_that("getEncounterByPrey() asks for a single time", {
    data(caribbean_3_model)
    expect_error(getEncounterByPrey(caribbean_3_model, t = c(0, 5)),
                 "not a number")
})

test_that("getEncounterByPrey() and getDiet() work with NaN abundances, as mizer's methods do", {
    # Only a model that has already gone wrong has NaN abundances, but its
    # diet should still be there to look at
    data(caribbean_3_model)
    params <- caribbean_3_model
    n <- initialN(params)
    n["herbivores", 50:60] <- NaN
    expect_no_error(mizer_by_prey(params, n = n))
    expect_no_error(getEncounterByPrey(params, n = n))

    # mizer 3.4.0's getDiet() returned a diet here, but since mizer#644 it
    # stops on any NaN abundance, for any model, in matched_encounter_by_prey().
    # Skip until mizer handles NaN again; the test then runs by itself.
    diet <- tryCatch(getDiet(params, n = n), error = identity)
    if (inherits(diet, "error") &&
        grepl("missing value where TRUE/FALSE needed", conditionMessage(diet))) {
        skip("mizer's getDiet() stops on NaN abundances (since mizer#644)")
    }
    expect_identical(dim(diet), dim(getDiet(params)))
    expect_no_error(getDiet(params, proportion = FALSE, n = n))
})

test_that("getDiet() proportions sum to 1 wherever fish eat", {
    data(caribbean_3_model)
    params <- caribbean_3_model
    total <- rowSums(getDiet(params), dims = 2)
    eats <- rowSums(getDiet(params, proportion = FALSE), dims = 2) > 0
    expect_equal(total[eats], rep(1, sum(eats)), ignore_attr = TRUE)
})

test_that("getDiet() keeps the diet of predator sizes that refuge hides completely", {
    data(caribbean_3_model)
    params <- caribbean_3_model
    params@other_params$refuge_params$max_protect <- 1
    vul <- getVulnerable(params)
    hidden <- params@initial_n["predators", ] > 0 & vul["predators", ] == 0
    expect_true(any(hidden))
    expect_diet_consistent(params, getDiet(params, proportion = FALSE))

    # Also for abundances so small that hiding them underflows
    tiny <- which(hidden)[1]
    params@initial_n["predators", tiny] <- 1e-306
    diet <- getDiet(params, proportion = FALSE)
    expect_each_equal(rowSums(diet, dims = 2), expected_total(params))
})

test_that("getDiet() uses the model's feeding level for satiating blocked predators", {
    data(caribbean_3_model)
    params <- caribbean_3_model
    sp <- species_params(params)
    sp$satiation[sp$species == "predators"] <- TRUE
    species_params(params) <- sp
    expect_true(any(getFeedingLevel(params)["predators", ] > 0.01))
    expect_diet_consistent(params, getDiet(params, proportion = FALSE))
})

test_that("plotDiet() shows the refuge-aware diet", {
    data(caribbean_3_model)
    params <- caribbean_3_model
    plot_data <- plotDiet(params, species = "predators", return_data = TRUE)
    diet <- getDiet(params)
    # A 100 g predator: its preferred prey (~1 g) use refuge
    pred_rows <- plot_data[plot_data$Prey == "predators", ]
    row <- pred_rows[which.min(abs(log(pred_rows$w / 100))), ]
    wi <- which.min(abs(params@w - row$w))
    expect_equal(row$Proportion, diet["predators", wi, "predators"],
                 tolerance = 1e-8, ignore_attr = TRUE)
    # Without the refuge there would be more cannibalism. Compare amounts,
    # not proportions: refuge hides herbivores too, so the share of
    # cannibalism can rise while the amount eaten falls.
    unaware <- diet_from_by_prey(params, mizer_by_prey(params))
    expect_lt(getDiet(params, proportion = FALSE)["predators", wi, "predators"],
              unaware["predators", wi, "predators"])

    sim <- project(params, t_max = 1, progress_bar = FALSE)
    expect_s3_class(plotDiet(sim), "ggplot")
})

test_that("getEncounterByPrey() makes one pass when nothing is hidden in refuge", {
    data(caribbean_3_model)
    params <- caribbean_3_model
    params@other_params$refuge_params$max_protect <- 0
    expect_true(any(blocked_predators(params)))
    expect_true(all(getVulnerable(params) == 1))
    passes <- 0
    local_mocked_s3_method("getEncounterByPrey", "MizerParams",
                           function(params, ...) {
                               passes <<- passes + 1
                               mizer_by_prey(params, ...)
                           })
    by_prey <- getEncounterByPrey(params)
    expect_equal(passes, 1)
    expect_equal(by_prey, mizer_by_prey(params))
    # With refuge, blocked predators need the second pass
    passes <- 0
    getEncounterByPrey(caribbean_3_model)
    expect_equal(passes, 2)
})
