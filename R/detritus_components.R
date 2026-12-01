#' Detritus Biomass
#'
#' The detrital resource pool represents any consumed wastes, including
#' decomposing dead organisms and feces. Similar to algae, the detritus
#' resource is not size structured because herbivores of any size feed on
#' detritus on coral reefs.
#'
#' @param params MizerParams
#' @return The detritus biomass in grams
#' @concept detritus
#' @export
detritus_biomass <- function(params) {
    params@initial_n_other$detritus
}

#' Detritus dynamics with carrying capacity
#'
#' Calculates the detritus biomass at the next time step from the current
#' detritus biomass
#'
#' The time evolution of the detritus biomass \eqn{B} is described by
#'
#'  \deqn{ \frac{dB_D}{dt} = P_D\left( 1 -
#'                          \frac{B_D}{K_D} \right) - c_D \, B_D }{
#'                 dB_D/dt = P_D * (1 - B_D/ K_D) - c_D * B_D}
#'
#' where \eqn{K_D} is the system's carrying capacity for detritus (a biomass, in grams per m^2),
#' \eqn{c_D} is the mass-specific rate of consumption calculated with
#' `detritus_consumption()` and \eqn{P_D} is the rate at which detritus
#' is produced calculated with `getDetritusProduction()`.
#'
#' The dynamical equation is solved analytically to
#'
#'   \deqn{B_D(t + dt) = B_D(t) \cdot e^{-\frac{dt}{K_D}(P_D+ K_D \, c_D)}
#'                        + \frac{K_D \, P_D}{P_D+ K_D \, c_D} \left(1-
#'                        e^{-\frac{dt}{K_D}(P_D+ K_D \, c_D)}\right) }{
#'         B_D(t + dt) = B_D(t) exp^(-dt/K_D * (P_D+ K_D*c_D)) +
#'                        (K_D*P_D) / (P_D + K_D*c_D) *(1 - e^(-dt/K_D *
#'                        (P_D + K_D*c_D)) }
#'
#' @param params A [MizerParams] object
#' @param n A matrix of current species abundances (species x size)
#' @param n_other Other dynamic components.
#' @param rates A list of rates as returned by [getRates()]
#' @param dt Time step size
#' @param ... Unused
#'
#' @return A single number giving the detritus biomass at next time step
#' @seealso [detritus_dynamics()], [detritus_consumption()],
#'          [getDetritusConsumption()], [getDetritusProduction()]
#' @concept detritus
#' @export
detritus_dynamics_cc <- function(params, n, n_other, rates, dt, ...) {
    consumption <- detritus_consumption(params, n, rates)
    production <- sum(getDetritusProduction(params))
    kd <- params@other_params$detritus$capacity

    # An infinite capacity is no capacity: the limit of the dynamics below as
    # kd -> Inf is the linear detritus_dynamics(), which avoids the Inf/Inf
    # here. This lets a model use a carrying capacity for algae but not
    # detritus.
    if (is.infinite(kd)) {
        return(detritus_dynamics(params, n, n_other, rates, dt, ...))
    }

    if (is.nan(consumption)) {
        warning("The detritus consumption function is producing NaNs.")
    }


    # If consumption is non-zero, return analytic solution
    if (consumption) {
        et <- exp(-dt / kd * (production + kd * consumption))
        frac <- (kd * production) / (production + kd * consumption)
        fracet <- frac * (1 - et)
        return(n_other$detritus * et + fracet)
    }
    # Special-cased only to avoid the 0/0 that `frac` above would hit when
    # consumption == 0 (the general formula's limit as consumption -> 0 is
    # frac -> kd, not 0): still relaxes toward the carrying capacity kd, not
    # toward zero, whenever production is nonzero.
    et <- exp(-dt / kd * (production))
    return(n_other$detritus * et + kd * (1 - et))
}

#' Detritus dynamics
#'
#' Calculates the detritus biomass at the next time step based on the
#' current detritus biomass.
#'
#' The time evolution of the detritus biomass \eqn{B} is described by
#'
#' \deqn{dB_D/dt = P_D - c_D \cdot B_D }{
#'       dB_D/dt = P_D - c_D * B_D }
#'
#' where \eqn{c_D} is the mass-specific rate of consumption, calculated
#' with `detritus_consumption()`and \eqn{P_D} is the rate at which the
#' rest of the system produces detritus biomass, calculate with
#' `getDetritusProduction()`.
#'
#' The dynamical equation is solved analytically to
#'
#' \deqn{B_D(t+dt) = B(t)\exp(-c_D \cdot dt)
#'               + \frac{P_D}{c_D}
#'                 (1-\exp(-c_D \cdot dt)).}{
#'       B_D(t+dt) = B(t) exp(-c_D * dt)
#'               + P_D/c_D * (1 - exp(-c_D * dt)).}
#'
#' This avoids the stability problems that would arise if we used the Euler
#' method to solve the equation numerically.
#'
#' `B_D(t+dt)` above is a convex combination of `B_D(t)` and `P_D/c_D`, and
#' is therefore guaranteed non-negative only when `P_D >= 0`. `P_D` (from
#' [getDetritusProduction()]) is `feces + decomp + external`: `feces` and
#' `decomp` scale with current fish abundance and mortality, but `external`
#' is a fixed constant, tuned once at fixed abundances by
#' [tuneUR()]/[tuneUR_cc()] and never updated again. In a live, non-frozen
#' simulation (e.g. a multi-year [mizer::project()] call with fishing),
#' `feces + decomp` can shrink enough that the fixed `external` term drives
#' total production negative, breaking the non-negativity guarantee above
#' and eventually producing negative/`NaN` detritus biomass. Production is
#' therefore floored at zero (`production <- max(production, 0)`) before it
#' enters the analytic update above. This has no effect at any steady state
#' tuned by `tuneUR()`/`tuneUR_cc()` (there, production equals consumption,
#' which is non-negative by construction) -- it only ever engages once a
#' live simulation has moved away from that steady state, which is exactly
#' the situation where an unbounded negative production would otherwise be
#' unphysical: `external` represents net exchange with the surrounding
#' system (see the "flux of external detritus is negative" warning in
#' [tuneUR()]/[tuneUR_cc()], documented there as detritus flowing off the
#' reef), and the true floor on a net production/export rate is zero
#' (nothing can be produced from, or exported past, an empty pool) rather
#' than an unboundedly negative constant.
#'
#' @param params A [MizerParams] object
#' @param n A matrix of current species abundances (species x size)
#' @param n_other Other dynamic components.
#' @param rates A list of rates as returned by [getRates()]
#' @param dt Time step size
#' @param ... Unused
#'
#' @return A vector giving the detritus spectrum at the next time step.
#' @seealso [algae_dynamics()], [detritus_consumption()],
#'          [getDetritusConsumption()], [getDetritusProduction()]
#' @concept detritus
#' @export
detritus_dynamics <- function(params, n, n_other, rates, dt, ...) {
    consumption <- detritus_consumption(params, n, rates)
    # Floored at zero: the analytic update below is only guaranteed
    # non-negative when production is non-negative (see Details).
    production <- max(sum(getDetritusProduction(params, n, rates)), 0)

    if (is.nan(consumption)) {
        warning("The detritus consumption function is producing NaNs.")
    }

    if (consumption) {
        et <- exp(-consumption * dt)
        return(n_other$detritus * et + production / consumption * (1 - et))
    }
    return(n_other$detritus + production * dt)
}

#' Mass-specific detritus consumption rate
#'
#' This mass-specific consumption rate is used in `detritus_dynamics()` to
#' calculate the detritus biomass at the next time step. To get the
#' non-mass-specific consumption rate, use `getDetritusConsumption()`.
#'
#' The rho parameter for each functional group is stored in
#' `other_params(params)$detritus$rho`
#'
#' @inheritSection getDetritusConsumption Detritus consumption
#'
#' @param params MizerParams
#' @param n A matrix of current species abundances (species x size)
#' @param rates A list of rates as returned by [getRates()]
#'
#' @return The mass-specific consumption rate of detritus in grams per year.
#' @concept detritus
#' @examples
#' data(caribbean_3_model)
#' detritus_consumption(caribbean_3_model)
#' @export
detritus_consumption <- function(params,
                                 n = params@initial_n,
                                 rates = getRates(params)) {
    sum((params@other_params$detritus$rho * n *
        (1 - rates$feeding_level)) %*% params@dw)
}


#' Get detritus consumption rates
#'
#' This function returns a named vector with one component for each species
#' giving the rate in grams/year at which that species consumes detritus
#'
#' @section Detritus consumption:
#'
#'  The rate at which detritivorous consumer groups encounter detrital
#'  biomass \eqn{E_{i.D}(w)} is controlled by the parameter
#'  \eqn{\rho_{D.i}}. It scales with the size of the consumer raised to
#'  an allometric exponent \eqn{m_{det}} which is taken to be the same as
#'  the scaling exponent of the maximum intake rate for fish consumers.
#'
#'  \deqn{E_{i.D}(w)=\rho_{i.D}\, w^{m_{det}}\,B_D }{
#'        E_{i.D}(w)=\rho_{i.D}\, w^{m_{det}}\,B_D}
#'
#'  The mass specific consumption rate then accounts for the preference of
#'  functional group $i$ for detritus, \eqn{\theta_{i.D}} and the feeding
#'  level \eqn{f_i(w)}. This gives the mass-specific detritus consumption
#'  rate:
#'
#'  \deqn{c_D = \sum_i\int\rho_{i.D}\, w^{m_{det}}
#'              N_i(w) \left(1-f_i(w)\right) \theta_{i.D}\,dw}{
#'        c_D = \sum_i\int\rho_{i.D}\, w^{m_{det}}
#'              N_i(w) \left(1-f_i(w)\right) \theta_{i.D}\,dw}
#'
#'
#' @param params MizerParams
#' @return A named vector with the consumption rates from herbivores
#' @seealso [getAlgaeProduction()], [algae_dynamics()], [getDetritusConsumption()]
#'
#' @concept detritus
#' @export
getDetritusConsumption <- function(params) {
    # With feeding level
    feeding_level <- getFeedingLevel(params)
    consumption <- (params@other_params$detritus$rho * params@initial_n *
        (1 - feeding_level)) %*% params@dw

    # Convert from mass specific rate to total rates
    consumption <- consumption * params@initial_n_other$detritus

    names(consumption) <- params@species_params$species

    return(consumption)
}


#' Plot detritus consumption rates by species
#'
#' @param params MizerParams
#' @return A pie chart.
#' @concept detritus
#' @examples
#' data(caribbean_3_model)
#' plotDetritusConsumption(caribbean_3_model)
#' @export
plotDetritusConsumption <- function(params) {
    consumption <- getDetritusConsumption(params)
    total <- sum(consumption)
    consumption <- consumption[consumption > total / 100]
    # Defensive: ensure names(consumption) is never NULL and matches length(consumption)
    cons_names <- names(consumption)
    if (is.null(cons_names)) cons_names <- character(length(consumption))
    if (length(consumption) == 0) {
        # Return an empty ggplot with a message
        return(ggplot() +
            labs(
                title = "No detritus consumers with >1% of total consumption",
                x = NULL, y = NULL
            ) +
            theme_void()
        )
    }
    df <- data.frame(
        Consumer = cons_names,
        Rate = as.numeric(consumption),
        stringsAsFactors = FALSE
    )
    ggplot(df, aes(x = "", y = Rate, fill = Consumer)) +
        geom_bar(stat = "identity", width = 1) +
        coord_polar("y", start = 0) +
        labs(
            title = "Detritus consumption rate [g/year]",
            x = "", y = ""
        )
}


#' Detritus production rate
#'
#' Gives a named vector with the rates at which different components of the
#' ecosystem produce detritus:
#'
#' \enumerate{
#'      \item consumed biomass not assimilated by predators ("feces"),
#'      \item decomposing dead organisms ("decomp"),
#'      \item the pelagic zone ("external").
#'  }
#'
#' This function returns a vector with the individual contributions for each
#' source. These can be summed with `sum()` to get the total detritus
#' production rate.
#'
#' @section Detritus production:
#'
#'  The rate \eqn{p_D} at which detritus biomass is produced by the
#'  ecosystem has contributions from three sources:
#'
#'  \deqn{p_D = p_{D.f} + p_{D.d} + p_{D.ext}}{
#'        p_D = p_{D.f} + p_{D.d} + p_{D.ext}}
#'
#'  \eqn{p_{D.f}} comes from the biomass that is consumed but not
#'  assimilated (faeces), of which a proportion `feces_decomp` reaches the
#'  reef and becomes detritus (see [setDetritusParams()]):
#'
#'  \deqn{p_{D.f} = \mathtt{feces\_decomp}\,\sum_i(1-\alpha_i)\int
#'        (1-f_i(w))\,E_i(w)\,N_i(w)\,dw}{
#'        p_{D.f} = feces_decomp * \sum_i(1-\alpha_i)\int
#'        (1-f_i(w))\,E_i(w)\,N_i(w)\,dw}
#'
#'  where \eqn{f_i(w)} is the feeding level (see [algae_consumption()]'s
#'  "Algae consumption" section for how `satiation` controls it), so that
#'  \eqn{(1-f_i(w))\,E_i(w)} is the biomass actually consumed (as opposed to
#'  merely encountered) -- unlike algae consumption, which deliberately
#'  ignores feeding level (see [algae_consumption()]), detritus's egestion
#'  term uses the same feeding-level-adjusted consumption rate as
#'  [getDetritusConsumption()] and [detritus_consumption()].
#'
#'  \eqn{p_{D.d}} comes from the biomass of fish that die, combining two
#'  mortality sources that each decompose to detritus at their own rate:
#'  senescence mortality (see [getSenMort()]) and external mortality, i.e.
#'  local deaths that lead directly to detritus as well as deaths due to
#'  predation by species that are not explicitly modelled, for example
#'  transient predators, mammals, or sea birds. Only a proportion of each
#'  source's dead biomass decomposes to detritus, set independently by
#'  `sen_decomp` (senescence, default 0.8) and `ext_decomp` (external
#'  mortality, default 0.2; see [setDetritusParams()]). The detritus
#'  production from decomposing dead organisms is given by:
#'
#'  \deqn{p_{D.d} = \mathtt{sen\_decomp}\,
#'                  \sum_i\int\mu_{sen}(w)N_i(w)w\,dw +
#'                  \mathtt{ext\_decomp}\,
#'                  \sum_i\int\mu_{nat.i}(w)N_i(w)w\,dw}{
#'      p_{D.d} = sen_decomp * \sum_i\int\mu_{sen}(w)N_i(w)w\,dw +
#'                  ext_decomp *
#'                  \sum_i\int\mu_{nat.i}(w)N_i(w)w\,dw}
#'
#'  \eqn{p_{D.ext}} is the rate at which detritus enters the system from
#'  unmodelled or external sources. For coral reefs, this includes detritus
#'  produced by sponges and coral mucous as well as waste material that
#'  sinks in from the pelagic zone. This rate is a model parameter
#'  independent of any other model component. It is set so that production
#'  and consumption are equal for the chosen steady state abundances.
#'
#' @param params MizerParams
#' @param n A matrix of current species abundances (species x size)
#' @param rates A list of rates as returned by [getRates()]
#'
#' @return A vector with named entries "feces", "decomp", and "external",
#' giving the rates at which detritus biomass is produced by each of these
#' sources in grams per year.
#' @concept detritus
#' @examples
#' data(caribbean_3_model)
#' getDetritusProduction(caribbean_3_model)
#' @export
getDetritusProduction <- function(params, n = params@initial_n,
                                  rates = getRates(params)) {
    # Feces
    # With feeding level
    consumption <- sweep((1 - rates$feeding_level) * rates$encounter * n, 2,
        params@dw, "*",
        check.margin = FALSE
    )

    feces <- sweep(consumption, 1, (1 - params@species_params$alpha), "*",
        check.margin = FALSE
    )

    # Decomposition of dead organisms
    ex_mort <- sum((params@mu_b * n) %*% (params@w * params@dw))
    # reefSenMort(), not getSenMort(): this runs at every time step and
    # getSenMort() validates the whole params object first, which took
    # about half of a projection's time
    sen_mort <- reefSenMort(params)
    sen_mort <- sum((sen_mort * n) %*% (params@w * params@dw))

    # Get proportions of decomposition
    sen_decomp <- params@other_params$detritus$sen_decomp
    ext_decomp <- params@other_params$detritus$ext_decomp
    # Models built before feces_decomp existed sent all faeces to detritus
    feces_decomp <- params@other_params$detritus$feces_decomp
    if (is.null(feces_decomp)) feces_decomp <- 1

    # Return vector
    c(
        feces = feces_decomp * sum(feces),
        decomp = (ext_decomp * ex_mort) + (sen_decomp * sen_mort),
        external = params@other_params$detritus$external
    )
}


#' Plot detritus production rates from each source
#'
#' @param params MizerParams
#' @return A pie chart.
#' @concept detritus
#' @export
plotDetritusProduction <- function(params) {
    production <- getDetritusProduction(params)
    df <- data.frame(
        Source = names(production),
        Rate = production
    )
    ggplot(df, aes(x = "", y = Rate, fill = Source)) +
        geom_bar(stat = "identity", width = 1) +
        coord_polar("y", start = 0) +
        labs(
            title = "Detritus production rate [g/year]",
            x = "", y = ""
        )
}


#' Expected detritus lifetime
#'
#' The expected detritus lifetime is defined as the inverse of the
#' mass-specific detritus consumption rate.
#'
#' @param params A MizerParams object
#' @return The number giving the expected lifetime in years.
#' @concept detritus
#' @export
detritus_lifetime <- function(params) {
    1 / detritus_consumption(params,
        n = params@initial_n,
        rates = getRates(params)
    )
}

#' @rdname detritus_lifetime
#' @param params A MizerParams object
#' @param value A number with the new value for the expected lifetime in years
#'
#' Assigning a new value to the detritus lifetime rescales the detritus
#' abundance while keeping the total consumption of detritus the same (by
#' adjusting the interaction strength of species with detritus).
#'
#' @concept detritus
#' @export
`detritus_lifetime<-` <- function(params, value) {
    rescale_detritus(params, value / detritus_lifetime(params))
}

#' Rescale detritus biomass without changing anything else
#'
#' This multiplies the detritus biomass by a factor and divides the
#' interaction between all species and the detritus by the same
#' factor, so as to keep the total consumption of detritus unchanged.
#' @param params A MizerParams object
#' @param factor A number
#'
#' @return An updated MizerParams object
#'
#' @concept detritus
#' @export
rescale_detritus <- function(params, factor) {
    params@initial_n_other[["detritus"]] <-
        params@initial_n_other[["detritus"]] * factor
    sp <- mizer::species_params(params)
    sp$rho_detritus <- sp$rho_detritus / factor
    mizer::species_params(params, recalculate = FALSE) <- sp
    params@other_params$detritus$rho <-
        params@other_params$detritus$rho / factor
    params
}
