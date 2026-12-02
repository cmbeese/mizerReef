test_that("reefEncounter reduces to mizerEncounter() when no species is blocked_pred", {
    data(caribbean_3_model)
    params <- caribbean_3_model
    params@species_params$blocked_pred <- FALSE
    n <- params@initial_n
    n_pp <- params@initial_n_pp
    n_other <- params@initial_n_other

    result <- reefEncounter(params, n, n_pp, n_other, t = 0)
    expected <- mizer::mizerEncounter(params, n, n_pp, n_other, t = 0)
    expect_equal(unname(result), unname(expected))
})

test_that("reefEncounter's unblocked-predator rows match standard mizerEncounter() even when other species are blocked", {
    data(caribbean_3_model)
    params <- caribbean_3_model
    expect_true(any(params@species_params$blocked_pred))
    n <- params@initial_n
    n_pp <- params@initial_n_pp
    n_other <- params@initial_n_other

    result <- reefEncounter(params, n, n_pp, n_other, t = 0)
    standard <- mizer::mizerEncounter(params, n, n_pp, n_other, t = 0)
    good_pred <- which(params@species_params$blocked_pred == FALSE)
    expect_equal(unname(result[good_pred, ]), unname(standard[good_pred, ]))
})

test_that("reefEncounter's blocked-predator rows match mizerEncounter() computed with vulnerability-reduced prey abundance", {
    data(caribbean_3_model)
    params <- caribbean_3_model
    n <- params@initial_n
    n_pp <- params@initial_n_pp
    n_other <- params@initial_n_other
    vulnerable <- reefVulnerable(params, n = n, n_pp = n_pp, n_other = n_other, t = 0)

    result <- reefEncounter(params, n, n_pp, n_other, t = 0)
    standard_with_vul_n <- mizer::mizerEncounter(params, n = vulnerable * n, n_pp = n_pp, n_other = n_other, t = 0)
    blocked_pred <- which(params@species_params$blocked_pred == TRUE)
    expect_equal(unname(result[blocked_pred, ]), unname(standard_with_vul_n[blocked_pred, ]))
})

test_that("projectEncounter.mizerReef dispatch matches reefEncounter called directly", {
    data(caribbean_3_model)
    params <- caribbean_3_model
    n <- params@initial_n
    n_pp <- params@initial_n_pp
    n_other <- params@initial_n_other

    via_dispatch <- projectEncounter(params, n, n_pp, n_other, t = 0)
    via_direct <- reefEncounter(params, n, n_pp, n_other, t = 0)
    expect_equal(unname(via_dispatch), unname(via_direct))
})

test_that("reefEncounter works with the zero-padded kernels of defaults edition 3", {
    # In edition 3 the Fourier-transformed kernels are longer than w_full, so
    # a hand-rolled FFT fails with "non-conformable arrays"
    data(caribbean_3_model)
    params <- caribbean_3_model
    defaults_edition(params) <- 3
    params <- suppressMessages(setPredKernel(params))
    expect_gt(ncol(params@ft_pred_kernel_e), length(params@w_full))
    n <- params@initial_n
    n_pp <- params@initial_n_pp
    n_other <- params@initial_n_other

    result <- reefEncounter(params, n, n_pp, n_other, t = 0)
    expect_equal(result, getEncounter(params), ignore_attr = TRUE)
})

test_that("reefEncounter() equals getEncounter() with components that use n and t, and an external encounter", {
    data(caribbean_3_model)
    # A component whose encounter depends on the fish abundances and on time.
    # For blocked predators the model evaluates it with the prey outside
    # refuge, and mizer always passes it `t`.
    assign("test_nt_encounter", function(params, n, n_pp, n_other, t,
                                         component, ...) {
        matrix(1e-3 * (1 + t) * colSums(n * params@w), nrow = nrow(n),
               ncol = ncol(n), byrow = TRUE)
    }, envir = .GlobalEnv)
    assign("test_nt_dynamics", function(params, n_other, component, ...) {
        n_other[[component]]
    }, envir = .GlobalEnv)
    withr::defer(rm("test_nt_encounter", "test_nt_dynamics",
                    envir = .GlobalEnv))
    params <- setComponent(caribbean_3_model, "fish_and_time",
                           initial_value = 1,
                           dynamics_fun = "test_nt_dynamics",
                           encounter_fun = "test_nt_encounter")
    ext_encounter(params) <- params@search_vol * 1e-4
    expect_true(any(params@ext_encounter > 0))
    expect_true(any(blocked_predators(params)))
    n <- params@initial_n
    n_pp <- params@initial_n_pp
    n_other <- params@initial_n_other

    for (t in c(0, 2)) {
        result <- reefEncounter(params, n, n_pp, n_other, t = t)
        expect_equal(result, getEncounter(params, t = t), ignore_attr = TRUE,
                     tolerance = 1e-12, info = paste("t =", t))
    }
})

test_that("reefEncounter() and reefPredMort() default to t = 0, as mizer's rate functions do", {
    data(caribbean_3_model)
    params <- caribbean_3_model
    n <- params@initial_n
    n_pp <- params@initial_n_pp
    n_other <- params@initial_n_other
    at_t0 <- reefEncounter(params, n, n_pp, n_other, t = 0)
    expect_equal(reefEncounter(params, n, n_pp, n_other), at_t0)
    vulnerable <- reefVulnerable(params, n, n_pp, n_other, t = 0)
    expect_equal(reefEncounter(params, n, n_pp, n_other,
                               vulnerable = vulnerable), at_t0)
    pred_rate <- getPredRate(params)
    expect_equal(reefPredMort(params, n, n_pp, n_other, pred_rate = pred_rate),
                 reefPredMort(params, n, n_pp, n_other, t = 0,
                              pred_rate = pred_rate))
})

test_that("reefEncounter() recycles a scalar from a component, as mizer does", {
    data(caribbean_3_model)
    # A dormant component whose encounter function returns a single 0
    assign("test_scalar_encounter", function(params, n, n_pp, n_other, t,
                                             component, ...) {
        0
    }, envir = .GlobalEnv)
    withr::defer(rm("test_scalar_encounter", envir = .GlobalEnv))
    params <- setComponent(caribbean_3_model, "dormant", initial_value = 1,
                           dynamics_fun = "constant_dynamics",
                           encounter_fun = "test_scalar_encounter")
    expect_true(any(blocked_predators(params)))
    n <- params@initial_n
    n_pp <- params@initial_n_pp
    n_other <- params@initial_n_other
    expect_equal(reefEncounter(params, n, n_pp, n_other),
                 reefEncounter(caribbean_3_model, n, n_pp,
                               caribbean_3_model@initial_n_other))
    expect_equal(reefEncounter(params, n, n_pp, n_other), getEncounter(params),
                 ignore_attr = TRUE, tolerance = 1e-12)

    # A result of the wrong shape is an error, as in mizer, not reshaped
    assign("test_wide_encounter", function(params, n, n_pp, n_other, t,
                                           component, ...) {
        matrix(1e-3, nrow = nrow(n), ncol = length(params@w_full))
    }, envir = .GlobalEnv)
    withr::defer(rm("test_wide_encounter", envir = .GlobalEnv))
    params <- setComponent(caribbean_3_model, "wide", initial_value = 1,
                           dynamics_fun = "constant_dynamics",
                           encounter_fun = "test_wide_encounter")
    expect_error(getEncounter(params), "non-conformable")
    expect_error(reefEncounter(params, n, n_pp, params@initial_n_other),
                 "non-conformable")
})
