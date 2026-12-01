test_that("setURcapacity sets capacities to multiples of the current biomasses", {
    data(caribbean_3_model)
    params <- caribbean_3_model
    ba <- algae_biomass(params)
    bd <- detritus_biomass(params)

    result <- setURcapacity(params, cap = 2, detritus_cap = 3)

    expect_equal(result@other_params$algae$capacity, 2 * ba)
    expect_equal(result@other_params$detritus$capacity, 3 * bd)
})

test_that("setURcapacity defaults to cap = 4 for algae and 1.5 for detritus", {
    data(caribbean_3_model)
    params <- caribbean_3_model
    ba <- algae_biomass(params)
    bd <- detritus_biomass(params)

    result <- setURcapacity(params)
    expect_equal(result@other_params$algae$capacity, 4 * ba)
    expect_equal(result@other_params$detritus$capacity, 1.5 * bd)
})

test_that("detritus_cap = Inf leaves detritus without a capacity", {
    params <- linear_caribbean_3()
    result <- setURcapacity(params, detritus_cap = Inf)
    expect_identical(result@other_params$detritus$capacity, Inf)
    # With no capacity, the detritus dynamics are the linear ones
    n_other <- initialNOther(result)
    rates <- getRates(result)
    expect_equal(
        detritus_dynamics_cc(result, n = initialN(result), n_other = n_other,
                             rates = rates, dt = 0.1),
        detritus_dynamics(result, n = initialN(result), n_other = n_other,
                          rates = rates, dt = 0.1))
})

test_that("with grazing unchanged, the algae capacity ends up 1 + cap times the standing algae", {
    # The documented basis of the default: cap = 4 gives a capacity 5 times
    # the standing algae, the factor by which algal biomass rises when
    # herbivores are lost
    params <- linear_caribbean_3()
    a0 <- algae_biomass(params)
    result <- setURcapacity(params, cap = 4)
    # Run the algae alone to their new steady state, with the fish held fixed
    a_star <- algae_dynamics_cc(result, n = initialN(result),
                                n_other = initialNOther(result),
                                rates = getRates(result), dt = 1000)
    expect_equal(a_star, 4 / 5 * a0)
    expect_equal(result@other_params$algae$capacity / a_star, 5)
})

test_that("setURcapacity rejects capacities that aren't positive numbers", {
    params <- linear_caribbean_3()
    expect_error(setURcapacity(params, cap = 0))
    expect_error(setURcapacity(params, cap = c(1, 2)))
    expect_error(setURcapacity(params, detritus_cap = -1))
})

test_that("setURcapacity switches on carrying-capacity dynamics and the use_UR_cc flag", {
    params <- linear_caribbean_3()
    expect_false(isTRUE(params@other_params$use_UR_cc))

    result <- setURcapacity(params)
    expect_true(result@other_params$use_UR_cc)
    expect_equal(result@other_dynamics$algae, "algae_dynamics_cc")
    expect_equal(result@other_dynamics$detritus, "detritus_dynamics_cc")
})
