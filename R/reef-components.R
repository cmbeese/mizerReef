#' Contribution of unstructured components to the encounter rate
#'
#' The encounter rate \eqn{E_i(w)} for an unstructured resource like algae or
#' detritus is proportional to the total biomass \eqn{B} with a coefficient
#' \eqn{\rho_i(w)} that depends on the species \eqn{i} and the size of
#' the consumer:
#'
#' \deqn{E_i(w) = \rho_i(w) B.}
#'
#' The coefficient \eqn{\rho_i(w)} is stored as a matrix (species x size) in
#' the `rho` parameter of the component. It has units 1/year.
#'
#' @param params MizerParams
#' @param n_other Biomasses of unstructured components
#' @param component Name of component whose contribution is requested
#' @param ... Unused
#'
#' @return Array (species x size) with the encounter rate in g/year.
#' @export
#' @concept Uresources
encounter_contribution <- function(params, n_other, component, ...) {
    params@other_params[[component]]$rho * n_other[[component]]
}

#' Rescale algae and detritus biomass without changing anything else
#'
#' This multiplies the algae & detritus biomass by a factor and divides the
#' interaction between all groups and unstructured resource by the same
#' factor, so as to keep the total consumption of these resources unchanged.
#'
#' @param params A MizerParams object
#' @param algae_factor A number to scale algae by
#' @param detritus_factor A number to scale detritus by
#' @return An updated MizerParams object
#' @concept Uresources
#' @export
rescaleComponents <- function(params, algae_factor = 1, detritus_factor = 1) {
    rescale_algae(
        rescale_detritus(params, detritus_factor),
        algae_factor
    )
}

#' Tune unstructured resources with carrying capacities
#' (algae and detritus) to steady state
#'
#' For models that use unstructured resources with carrying capacities,
#' this function sets the algae biomass and the production rate of detritus
#' so that each is at steady state.
#'
#' With a carrying capacity, the time evolution of the algae biomass
#' \eqn{B_A(t)} is described by
#'
#'  \deqn{ \frac{dB_A}{dt} = P_A\left( 1 -
#'                          \frac{B_A}{K_A} \right) - c_A \, B_A }{
#'                 dB_A/dt = P_A * (1 - B_A/ K_A) - c_A * B_A}
#'
#' where \eqn{K_A} is the system's carrying capacity for algae (a biomass, in grams per m^2),
#' \eqn{c_A} is the mass-specific rate of consumption calculated with
#' `algae_consumption()` and \eqn{P_A} is the rate at which algae
#' grows, calculated with `getAlgaeProduction()`.
#'
#' Unlike detritus, algal production on a reef is primary production and is
#' not driven by consumer demand: it is a property of the algae itself (see
#' `getAlgaeProduction()`), left unchanged by this function. Instead, this
#' tuning function solves the above steady-state condition for the algae
#' biomass, setting it to
#' \eqn{B_A = (K_A \cdot P_A)/(P_A + K_A \cdot c_A)} grams per meter squared,
#' so that production equals consumption for the given, fixed production
#' rate. This means that, all else equal, a *decrease* in grazing pressure
#' (lower \eqn{c_A}) increases the tuned algae biomass rather than reducing
#' \eqn{P_A} to compensate.
#'
#' The time evolution of the detritus biomass \eqn{B_D(t)} is
#' described by
#'
#'  \deqn{ \frac{dB_D}{dt} = P_D\left( 1 -
#'                          \frac{B_D}{K_D} \right) - c_D \, B_D }{
#'                 dB_D/dt = P_D * (1 - B_D/ K_D) - c_D * B_D}
#'
#' where \eqn{K_D} is the system's carrying capacity for detritus (a biomass, in grams per m^2),
#' \eqn{c_D} is the mass-specific rate of consumption calculated with
#' `detritus_consumption()` and \eqn{P_D} is the rate at which detritus
#' is produced calculated with `getDetritusProduction()`. Total detritus
#' production is given with
#'
#'  \deqn{p_D = p_{D.f} + p_{D.d} + p_{D.ext}}{
#'        p_D = p_{D.f} + p_{D.d} + p_{D.ext}}
#'
#' In this tuning function, the external production of detritus is set to
#' \eqn{(c_D \cdot B_D)/(1-\frac{B_D}{K_D}) - P_{D.f} - P_{D.d}} grams per meter
#' squared per year so that production equals consumption at steady state.
#' Unlike algae, detritus production genuinely is driven by the rest of the
#' system (fish egestion, senescence) plus an external flux, so tuning the
#' (external) production rate to match a chosen biomass remains appropriate.
#'
#' @param params A MizerParams object
#' @param ... unused
#' @param info_level How much mizer should say about the choices it makes
#'   here. Level 1 keeps only the reports that tell you something went
#'   differently from how you asked; 0 is silence. See
#'   [mizer::default_info_level()].
#' @return An updated MizerParams object
#' @concept Uresources
#' @seealso [reefSteady()], [algae_dynamics_cc()], [detritus_dynamics_cc()]
#' @export
tuneUR_cc <- function(params, info_level = mizer::default_info_level(),
                      ...) {
    mizer::with_info_level(info_level = info_level, {
    # algae
    # algae_growth (P_A) is a fixed, literature-informed production rate
    # (see getAlgaeProduction()) and is deliberately NOT retuned here -- real
    # algal production is not driven by grazer demand. Instead we solve the
    # steady-state condition P_A * (1 - B_A/K_A) = c_A * B_A for B_A. Uses
    # algae_consumption() (mass-specific, no feeding-level factor) to match
    # exactly what algae_dynamics_cc() itself uses, so the result is an exact
    # fixed point of the dynamics.
    ka <- params@other_params$algae$capacity
    pa <- sum(getAlgaeProduction(params))
    ca <- algae_consumption(params)
    if (is.finite(ka)) {
        params@initial_n_other$algae <- (ka * pa) / (pa + ka * ca)
    } else if (ca > 0) {
        # An infinite capacity is no capacity: the limit as ka -> Inf is
        # tuneUR()'s B_A = P_A / c_A.
        params@initial_n_other$algae <- pa / ca
    } else {
        mizer::signal_info(
            "algae_biomass",
            paste("Algae consumption is zero, so algae has no finite",
                  "steady-state biomass at the current algae growth rate.",
                  "Leaving algae biomass unchanged."),
            level = 1, severity = "warning", unhandled = "show")
    }

    # detritus
    # Same reasoning: getDetritusConsumption() already returns c_D * B_D.
    params@other_params$detritus$external <- 0
    bd <- detritus_biomass(params)
    kd <- params@other_params$detritus$capacity
    din <- sum(getDetritusProduction(params))
    dout <- sum(getDetritusConsumption(params))
    if (din > dout) {
        # Not an error: a negative external flux is a valid steady state,
        # interpreted as detritus flowing off the reef (e.g. to deeper
        # water) rather than flowing in from external sources.
        mizer::signal_info(
            "detritus_external",
            "The flux of external detritus is negative.",
            level = 1, severity = "warning", unhandled = "show")
    }
    params@other_params$detritus$external <- (dout / (1 - bd / kd)) - din

    params
    })
}

#' Tune unstructured resources (algae and detritus) to steady state
#'
#' This first sets the algae biomass so that, for the given abundances and
#' the algae's fixed production rate (see `getAlgaeProduction()`), algae is
#' at steady state. It then sets the rate at which detritus flows in from
#' external sources (e.g. the pelagic zone) so that for the given abundances
#' the detritus is at steady state.
#'
#' The time evolution of the algae biomass \eqn{B_A(t)} is described by
#' \eqn{dB_A/dt = P_A - c_A \cdot B_A}, where \eqn{c_A} is the mass-specific
#' consumption rate from `algae_consumption()` and \eqn{P_A} is the algae
#' production rate from `getAlgaeProduction()`. Unlike detritus, algal
#' production on a reef is primary production, not driven by consumer
#' demand: \eqn{P_A} is a fixed property of the algae, left unchanged by
#' this function. Instead, this tuning function solves \eqn{dB_A/dt = 0} for
#' the algae biomass, setting it to \eqn{B_A = P_A / c_A}. This means that,
#' all else equal, a *decrease* in grazing pressure (lower \eqn{c_A})
#' increases the tuned algae biomass rather than reducing \eqn{P_A} to
#' compensate. If \eqn{c_A = 0} (no consumers), no finite steady-state
#' biomass exists and the algae biomass is left unchanged, with a warning.
#'
#' @param params A MizerParams object
#' @param ... unused
#' @param info_level How much mizer should say about the choices it makes
#'   here. Level 1 keeps only the reports that tell you something went
#'   differently from how you asked; 0 is silence. See
#'   [mizer::default_info_level()].
#' @return An updated MizerParams object
#' @concept Uresources
#' @seealso [reefSteady()], [algae_dynamics()], [detritus_dynamics()]
#' @examples
#' data(caribbean_3_model)
#' params <- tuneUR(caribbean_3_model)
#' @export
tuneUR <- function(params, info_level = mizer::default_info_level(),
                   ...) {
    mizer::with_info_level(info_level = info_level, {
    # algae
    # algae_growth (P_A) is a fixed, literature-informed production rate
    # (see getAlgaeProduction()) and is deliberately NOT retuned here -- real
    # algal production is not driven by grazer demand. Instead we solve
    # dB_A/dt = P_A - c_A * B_A = 0 for B_A. Uses algae_consumption()
    # (mass-specific, no feeding-level factor) to match exactly what
    # algae_dynamics() itself uses, so the result is an exact fixed point.
    pa <- sum(getAlgaeProduction(params))
    ca <- algae_consumption(params)
    if (ca > 0) {
        params@initial_n_other$algae <- pa / ca
    } else {
        mizer::signal_info(
            "algae_biomass",
            paste("Algae consumption is zero, so algae has no finite",
                  "steady-state biomass at the current algae growth rate.",
                  "Leaving algae biomass unchanged."),
            level = 1, severity = "warning", unhandled = "show")
    }

    # detritus
    params@other_params$detritus$external <- 0
    din <- sum(getDetritusProduction(params))
    dout <- sum(getDetritusConsumption(params))
    if (din > dout) {
        # Not an error: a negative external flux is a valid steady state,
        # interpreted as detritus flowing off the reef (e.g. to deeper
        # water) rather than flowing in from external sources.
        mizer::signal_info(
            "detritus_external",
            "The flux of external detritus is negative.",
            level = 1, severity = "warning", unhandled = "show")
    }
    params@other_params$detritus$external <- dout - din

    params
    })
}

#' Scale reef abundances
#'
#' Multiplies the abundances of all or of selected species by given factors and
#' then retunes the reproductive efficiency accordingly.
#'
#' @details
#' Does not run the system to steady state. For that you should call
#' [reefSteady()] explicitly afterwards.
#'
#' @param params A mizer params object
#' @param factor The factor by which the abundance of each species is multiplied.
#'   This can be specified in two ways:
#'   \itemize{
#'   \item A named numeric vector where the name indicates the species and the
#'     value gives the factor for that species. Only the named species are
#'     affected.
#'   \item  A number that gives the factor for all foreground species.
#'   }
#'
#' @return An object of type [MizerParams]
#' @concept calibration
#' @export
scaleReefAbundance <- function(params, factor) {
    params <- validParams(params)
    assert_that(
        is.numeric(factor),
        all(factor > 0)
    )
    is_foreground <- !is.na(params@A)
    no_sp <- sum(is_foreground)
    if (length(factor) == 1 && length(names(factor)) == 0) {
        factor <- rep(factor, no_sp)
        names(factor) <- params@species_params$species[is_foreground]
    }
    to_rescale <- names(factor)
    wrong <- setdiff(to_rescale, params@species_params$species)
    if (length(wrong) > 0) {
        stop(
            paste(wrong, collapse = ", "),
            " do not exist."
        )
    }
    assert_that(length(to_rescale) == length(factor))

    params@initial_n[to_rescale, ] <-
        params@initial_n[to_rescale, ] * factor

    return(setBevertonHolt(params, reproduction_level = 1 / 2))
}

#' Scale model parameters
#'
#' This function scales various model parameters by a given factor.
#'
#' The fish abundances, the plankton and the algae and detritus biomasses are
#' multiplied by `factor`, and the search volume and the algae and detritus
#' encounter coefficients `rho` are divided by it, so every encounter rate is
#' unchanged at first. The external detritus flux is multiplied by `factor`.
#'
#' Two things are properties of the reef, not of the fish, and are
#' deliberately not scaled. The algae production rate is a literature value,
#' so algae biomass then settles to whatever level the new grazing pressure
#' allows. The refuge density of the competitive refuge method comes from
#' data, so scaling the fish abundance changes how many fish find a refuge.
#' The algae and detritus carrying capacities (with `use_UR_cc = TRUE`) are
#' not scaled either.
#'
#' On a mizerReef model, mizer's own [mizer::scaleModel()] does exactly the
#' same as `scaleReefModel()`. So mizer and mizerExperimental functions that
#' rescale a model through `scaleModel()`, such as [mizer::calibrateBiomass()]
#' and [mizerExperimental::scaleDownBackground()], scale algae and detritus in
#' the same way.
#'
#' @param params a mizer model object
#' @param factor a numeric value by which to scale the model
#' @param ... Unused
#'
#' @return a mizer model object with scaled parameters
#' @seealso [scaleDownPlankton()]
#' @concept calibration
#' @export
scaleReefModel <- function(params, factor) {
    # A mizerReef object dispatches to scaleModel.mizerReef(), which scales
    # the algae and detritus parameters itself -- scaling them here as well
    # would scale them twice.
    if (inherits(params, "mizerReef")) {
        return(mizer::scaleModel(params, factor))
    }
    mizer::scaleModel(scale_reef_components(params, factor), factor)
}

#' @rdname scaleReefModel
#' @method scaleModel mizerReef
#' @export
scaleModel.mizerReef <- function(params, factor, ...) {
    # validParams() first, so that an object still waiting for
    # upgrade.mizerReef() has its rho arrays where scale_reef_components()
    # looks for them.
    params <- validParams(params)
    params <- scale_reef_components(params, factor)
    NextMethod()
}

# Scales the algae and detritus parameters that mizer's own scaleModel() does
# not know about. Without this, scaleModel() multiplies the algae and detritus
# biomasses by `factor` but leaves their encounter coefficients `rho`
# unchanged, so the encounter rate `rho * biomass` changes by `factor`.
scale_reef_components <- function(params, factor) {
    # Algae and detritus. `recalculate = FALSE` because the rho arrays in
    # other_params are scaled by the same factor right here, so there is
    # nothing to rebuild -- but the scaled scalars are recorded as given, so
    # a later recalculation cannot quietly restore the unscaled values.
    sp <- mizer::species_params(params)

    if (!is.null(params@other_params$algae$rho)) {
        params@other_params$algae$rho <- params@other_params$algae$rho / factor
    }
    if ("rho_algae" %in% names(sp)) {
        sp$rho_algae <- sp$rho_algae / factor
    }

    # algae$growth is a fixed, literature-informed production rate (see
    # setAlgaeParams()), deliberately NOT rescaled here -- unlike everything
    # else in this function, it doesn't track fish abundance. See NEWS.md
    # (2.0.1) for why this used to be scaled and what that broke.

    # Detritus. Unlike algae$growth above, detritus$external genuinely is
    # scaled here: detritus production (unlike algae's) is actively retuned
    # by tuneUR()/tuneUR_cc() around the model's current fish abundances, so
    # scaling it to match keeps the same relative starting point for that
    # retuning. It's also the value reefSteady(new_refuge = TRUE) freezes
    # resources at instead of retuning them -- deliberately, to simulate a
    # reef that has just been suddenly decimated and hasn't had time to
    # respond -- so keeping it proportional to the (also scaled) fish
    # abundance here is what makes that frozen snapshot self-consistent.
    if (!is.null(params@other_params$detritus$rho)) {
        params@other_params$detritus$rho <- params@other_params$detritus$rho / factor
    }
    if ("rho_detritus" %in% names(sp)) {
        sp$rho_detritus <- sp$rho_detritus / factor
    }
    if (!is.null(params@other_params$detritus$external)) {
        params@other_params$detritus$external <- params@other_params$detritus$external * factor
    }

    mizer::species_params(params, recalculate = FALSE) <- sp

    params
}

#' Scale down the plankton resource by a factor
#'
#' Reduces the abundance of the size-structured plankton resource by `factor`
#' relative to the fish, algae and detritus. Every species then encounters
#' `factor` times as much fish prey relative to plankton, which shifts
#' predators' diets away from plankton and towards fish during calibration.
#'
#' The plankton abundance, its carrying capacity and `kappa` are divided by
#' `factor`, and every species' search volume and `gamma` are multiplied by
#' `factor`. So at first each species encounters as much plankton as before,
#' and `factor` times as much fish prey. Algae and detritus are left
#' completely unchanged, so herbivores and invertebrates still encounter as
#' much of them as before.
#'
#' The fish then graze the plankton `factor` times harder, though. Once the
#' model is run back to steady state, the plankton settles below 1/`factor`
#' of its former abundance wherever grazing is strong compared with the
#' plankton's regrowth rate, so the eventual shift towards fish prey is
#' larger than `factor` alone suggests.
#'
#' Background species (`is_background = TRUE`) count as background food, as
#' in [mizerExperimental::scaleDownBackground()], and are scaled down with the
#' plankton. Size-structured resources added by other extensions are not
#' scaled.
#'
#' If the model uses Beverton-Holt recruitment, each species keeps its
#' reproduction level: `erepro` and `R_max` are retuned with
#' [mizer::setBevertonHolt()]. Any other recruitment function is left as it
#' is.
#'
#' This changes the model's rates, so the model is no longer at steady state.
#' Follow it with [reefSteady()] and then re-match biomasses and growth, for
#' example with [mizer::matchBiomasses()] and [matchReefGrowth()].
#'
#' [mizerExperimental::scaleDownBackground()] also scales down the plankton,
#' but it resets every species' reproduction level to 1/4, and it divides the
#' algae and detritus biomasses by `factor`. It multiplies their encounter
#' coefficients `rho` by `factor` to make up for that, which leaves the
#' encounter rates unchanged but makes algae and detritus turn over `factor`
#' times faster. It also divides the external detritus flux by `factor`, so
#' the detritus budget no longer balances until [reefSteady()] retunes it.
#'
#' @param params A MizerParams object
#' @param factor A number greater than 0 giving the factor by which the
#'   plankton abundance is reduced
#' @return An updated MizerParams object
#' @seealso [scaleReefModel()]
#' @concept calibration
#' @examples
#' data(caribbean_3_model)
#' params <- scaleDownPlankton(caribbean_3_model, factor = 2)
#' @export
scaleDownPlankton <- function(params, factor) {
    params <- validParams(params)
    assert_that(is.number(factor), factor > 0)
    # Only Beverton-Holt recruitment has a reproduction level to keep.
    beverton_holt <- identical(params@rates_funcs$RDD, "BevertonHoltRDD")
    if (beverton_holt) {
        reproduction_level <- getReproductionLevel(params)
    }

    # Less plankton, and fewer background species...
    params@cc_pp <- params@cc_pp / factor
    params@resource_params$kappa <- params@resource_params$kappa / factor
    initialNResource(params) <- params@initial_n_pp / factor
    background <- which(params@species_params$is_background %in% TRUE)
    if (length(background) > 0) {
        params@initial_n[background, ] <- params@initial_n[background, ] / factor
    }

    # ...searched for with a proportionally larger search volume, so the
    # plankton and background encounter rates are unchanged at first while
    # the encounter rate with fish prey goes up by `factor`. Algae and
    # detritus encounter goes through `rho`, not the search volume, so it is
    # not affected.
    params@search_vol <- params@search_vol * factor
    sp <- mizer::species_params(params)
    if ("gamma" %in% names(sp)) {
        sp$gamma <- sp$gamma * factor
    }
    mizer::species_params(params, recalculate = FALSE) <- sp

    if (beverton_holt) {
        params <- setBevertonHolt(params, reproduction_level = reproduction_level)
    }
    params@time_modified <- lubridate::now()
    params
}

#' Scale background down by a factor
#'
#' `r lifecycle::badge("superseded")` Use [scaleDownPlankton()] instead, which
#' leaves algae and detritus completely unchanged and keeps each species'
#' reproduction level.
#'
#' Multiplies the fish abundances by `factor` with [scaleReefAbundance()],
#' which resets every species' reproduction level to 1/2, and then scales the
#' whole model by `1 / factor` with [mizer::scaleModel()]. Algae and detritus
#' biomasses end up divided by `factor`, and their encounter coefficients
#' `rho` multiplied by `factor`.
#'
#' @param params a mizer model object
#' @param factor A number giving the factor by which the background abundance
#'   will be reduced
#' @export
#' @concept Uresources
scaleReefBackground <- function(params, factor) {
    scaleReefAbundance(params, factor = factor) %>%
        scaleModel(factor = 1 / factor)
}


#' Calibrate the scale of a mizerReef model to match total observed biomass
#'
#' This function replaces mizer's calibrateBiomass function to include
#' unstructured resources. Given a Mizer Params object, it returns an updated
#' MizerParams object which is rescaled with [scaleReefModel()] so that the
#' total biomass in the model agrees with the total observed biomass.
#'
#' Biomass observations usually only include individuals above a certain size.
#' This size should be specified in a biomass_cutoff column of the species
#' parameter data frame. If this is missing, it is assumed that all sizes are
#' included in the observed biomass, i.e., it includes larval biomass.
#'
#' After using this function the total biomass in the model will match the
#' total biomass, summed over all species. However the biomasses of the
#' individual species will not match observations yet, with some species
#' having biomasses that are too high and others too low. So after this
#' function use the mizer function [mizer::matchBiomasses()] to match the
#' biomasses for each group.
#'
#' @param params A MizerParams object
#' @return A MizerParams object
#' @concept calibration
#' @examples
#' data(caribbean_3_model)
#' params <- calibrateReefBiomass(caribbean_3_model)
#' @export
calibrateReefBiomass <- function(params) {
    if ((!("biomass_observed" %in% names(params@species_params))) ||
        all(is.na(params@species_params$biomass_observed))) {
        return(params)
    }
    no_sp <- nrow(params@species_params)
    cutoff <- params@species_params$biomass_cutoff
    # When no cutoff known, set it to 0
    if (is.null(cutoff)) cutoff <- rep(0, no_sp)
    cutoff[is.na(cutoff)] <- 0
    observed <- params@species_params$biomass_observed
    observed_total <- sum(observed, na.rm = TRUE)
    sp_observed <- which(!is.na(observed))
    model_total <- 0
    for (sp_idx in sp_observed) {
        model_total <-
            model_total +
            sum((params@initial_n[sp_idx, ] * params@w * params@dw)
            [params@w >= cutoff[[sp_idx]]])
    }
    scaleReefModel(params, factor = observed_total / model_total)
}

# The following is a copy of the code for `calibrateBiomass()` just with
# the text replacements "Biomass" -> "Number" and "biomass" to "number" and
# the removal of the `params@w` factor in the calculations.

#' Calibrate the model scale to match total observed number
#'
#' Replaces mizer's [mizer::calibrateNumber()] function. Given a MizerParams
#' object `params` for which number observations are available for at least
#' some species via the `number_observed` column in the species_params data
#' frame, this function returns an updated MizerParams object which is
#' rescaled with [scaleReefModel()] so that the total number in
#' the model agrees with the total observed number.
#'
#' Number observations usually only include individuals above a certain size.
#' This size should be specified in a number_cutoff column of the species
#' parameter data frame. If this is missing, it is assumed that all sizes are
#' included in the observed number, i.e., it includes larval number.
#'
#' After using this function the total number in the model will match the
#' total number, summed over all species. However the numbers of the
#' individual species will not match observations yet, with some species
#' having numbers that are too high and others too low. So after this
#' function you may want to use [matchNumbers()]. This is described in the
#' blog post at https://bit.ly/2YqXESV.
#'
#' If you have observations of the yearly yield instead of numbers, mizer's
#' `calibrateYield()` was removed in mizer 3.3 and has no replacement. Use
#' [calibrateReefBiomass()] with observed biomasses to set the scale of the
#' model, and [mizerExperimental::matchYield()] to bring the individual
#' yields into line by adjusting catchability.
#'
#' @param params A MizerParams object
#' @return A MizerParams object
#' @concept calibration
#' @export
calibrateReefNumber <- function(params) {
    if ((!("number_observed" %in% names(params@species_params))) ||
        all(is.na(params@species_params$number_observed))) {
        return(params)
    }
    no_sp <- nrow(params@species_params)
    cutoff <- params@species_params$number_cutoff
    # When no cutoff known, set it to 0
    if (is.null(cutoff)) cutoff <- rep(0, no_sp)
    cutoff[is.na(cutoff)] <- 0
    observed <- params@species_params$number_observed
    observed_total <- sum(observed, na.rm = TRUE)
    sp_observed <- which(!is.na(observed))
    model_total <- 0
    for (sp_idx in sp_observed) {
        model_total <-
            model_total +
            sum((params@initial_n[sp_idx, ] * params@dw)
            [params@w >= cutoff[[sp_idx]]])
    }
    scaleReefModel(params, factor = observed_total / model_total)
}


#' Hold resource dynamics constant
#'
#' @param params MizerParams object
#' @param n_other Biomasses of unstructured components
#' @param component Name of component to view dynamics for
#' @param ... Unused
#' @concept Uresources
#' @export
constant_dynamics <- function(params, n_other, component, ...) {
    n_other[[component]]
}

#' Match observed growth rates
#'
#' This does the same as `mizer::matchGrowth()` but in addition also rescales
#' the consumption rates of algae and detritus.
#'
#' @param params A MizerParams object
#' @param species The species to be affected. Optional. By default all species
#'   for which growth information is available will be affected. A vector of
#'   species names, or a numeric vector with the species indices, or a logical
#'   vector indicating for each species whether it is to be affected (TRUE) or
#'   not.
#' @param keep A string determining which quantity is to be kept constant. The
#'   choices are "egg" which keeps the egg density constant, "biomass" which
#'   keeps the total biomass of the species constant and "number" which keeps
#'   the total number of individuals constant.
#' @return A modified MizerParams object with rescaled rates and rescaled
#'   species parameters `gamma`,`h`, `ks` and `k`.
#' @concept calibration
#' @export
matchReefGrowth <- function(params, species = NULL,
                            keep = c("egg", "biomass", "number")) {
    assert_that(inherits(params, "MizerParams"))
    sel <- valid_species_arg(params,
        species = species,
        return.logical = TRUE
    )
    sp <- params@species_params
    keep <- match.arg(keep)

    biomass <- getBiomass(params)
    number <- getN(params)

    sp <- set_species_param_default(sp, "age_mat", NA)
    # If age at maturity is not specified, calculate it from von Bertalanffy
    if (all(c("k_vb", "w_inf") %in% names(sp))) {
        age_mat_vB <- age_mat_vB(params)
        sp <- mizer::set_species_param_default(sp, "age_mat", age_mat_vB)
    }

    # Error check: age_mat must not be zero for any species
    if (any(sp$age_mat == 0, na.rm = TRUE)) {
        bad_species <- which(sp$age_mat == 0)
        stop(paste0("Error: age_mat is zero for species ", paste(names(bad_species), collapse = ", "), ", age_mat must be non-zero."))
    }

    # Don't affect species where no age at maturity is available
    sel <- sel & !is.na(sp$age_mat)

    factor <- age_mat(params)[sel] / sp$age_mat[sel]

    params@search_vol[sel, ] <- params@search_vol[sel, ] * factor
    params@intake_max[sel, ] <- params@intake_max[sel, ] * factor
    params@metab[sel, ] <- params@metab[sel, ] * factor
    sp_new <- mizer::species_params(params)
    sp_new$gamma[sel] <- sp$gamma[sel] * factor
    sp_new[sel, "h"] <- sp[sel, "h"] * factor
    if ("ks" %in% names(sp)) {
        sp_new$ks[sel] <- sp$ks[sel] * factor
    }
    if ("k" %in% names(sp)) {
        sp_new[sel, "k"] <- sp[sel, "k"] * factor
    }

    # rescale consumption of algae and detritus
    params@other_params$algae$rho[sel, ] <- params@other_params$algae$rho[sel, ] * factor
    sp_new$rho_algae[sel] <- sp_new$rho_algae[sel] * factor

    params@other_params$detritus$rho[sel, ] <- params@other_params$detritus$rho[sel, ] * factor
    sp_new$rho_detritus[sel] <- sp_new$rho_detritus[sel] * factor

    # As in mizer's own matchGrowth(): `recalculate = FALSE` records the
    # scaled parameters, so that a later recalculation does not undo the
    # match, without recalculating the rates -- they have already been scaled
    # by the same factor above. Writing them into the `@species_params` slot
    # instead, as this used to, left `species_params()` disagreeing with
    # `given_species_params()`: the next call that triggered a recalculation
    # silently restored the unscaled `ks` and moved the metabolic rate with
    # it, undoing the growth match.
    mizer::species_params(params, recalculate = FALSE) <- sp_new

    params <- steadySingleSpecies(params, species = sel)

    if (keep == "biomass") {
        factor <- biomass / getBiomass(params)
        params@initial_n <- params@initial_n * factor
    }
    if (keep == "number") {
        factor <- number / getN(params)
        params@initial_n <- params@initial_n * factor
    }

    setBevertonHolt(params)
}
