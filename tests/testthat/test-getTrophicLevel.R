test_that("getTrophicLevel() splits a reef model's encounter exactly", {
    data(caribbean_3_model, rubble_scale)
    params <- caribbean_3_model
    withr::local_options(mizer_info_level = 3)
    # mizer would say so if getEncounterByPrey() didn't add up to the
    # model's encounter rate (see test-getDiet.R)
    expect_no_message(tl <- getTrophicLevel(params))
    exists <- initialN(params) > 0
    expect_true(all(is.finite(tl[exists])))
    expect_true(all(tl[exists] >= 1))
    # Before getEncounterByPrey(), the numerator counted the prey hidden in
    # refuge but the denominator didn't, and predators reached 11.9
    expect_lt(max(tl["predators", exists["predators", ]]), 6)

    # Also at a time when degradation has changed the refuge
    degrading <- setDegradation(params, deg_scale = rubble_scale,
                                bleach_time = 1, degrade = TRUE)
    expect_no_message(tl_t1 <- getTrophicLevel(degrading, t = 1))
    expect_false(isTRUE(all.equal(tl_t1, getTrophicLevel(degrading))))
})
