#' Remove some species from the model
#'
#' This extends mizer's [removeSpecies()] to also remove the relevant
#' row from the detritus and algae consumption arrays `rho`.
#' @param params A `mizerReef` object
#' @param species The species to be removed. A vector of species names, or a
#'   numeric vector of species indices, or a logical vector indicating for each
#'   species whether it is to be removed (TRUE) or not.
#' @param ... Unused
#' @return A `mizerReef` object with fewer species.
#' @method removeSpecies mizerReef
#' @export
#' @concept helper
removeSpecies.mizerReef <- function(params, species, ...) {
    keep <- !valid_species_arg(params, species, return.logical = TRUE)

    p <- NextMethod()

    # Remove algae rho values for species
    p@other_params$algae$rho <-
        p@other_params$algae$rho[keep, , drop = FALSE]

    # Remove detritus rho values for species
    p@other_params$detritus$rho <-
        p@other_params$detritus$rho[keep, , drop = FALSE]

    p
}

# Which predators refuge blocks: a logical vector with one value per species.
# Every refuge calculation uses this (projectEncounter.mizerReef(),
# projectPredMort.mizerReef(), getEncounterByPrey.mizerReef(),
# reefEncounter() and reefPredMort()), so they all agree on it. Without the
# column no predator is blocked. A missing or unreadable value is an error:
# `NA == TRUE` stops the projection, while `NA %in% TRUE` would quietly
# treat the predator as not blocked, and there is no safe default.
blocked_predators <- function(params) {
    sp <- params@species_params
    if (!("blocked_pred" %in% names(sp))) {
        return(rep(FALSE, nrow(sp)))
    }
    value <- sp$blocked_pred
    # TRUE/FALSE, 1/0 or exactly the text "TRUE"/"FALSE", which mean what
    # they did under the old `blocked_pred == TRUE`. Anything else is an
    # error, rather than changing meaning silently: 2, "true", "T" and "1"
    # all used to count as FALSE, while as.logical() makes them TRUE or NA.
    blocked <- if (is.logical(value)) {
        value
    } else if (is.numeric(value)) {
        ifelse(value %in% c(0, 1), value == 1, NA)
    } else {
        value <- as.character(value)
        ifelse(value %in% c("TRUE", "FALSE"), value == "TRUE", NA)
    }
    missing_value <- is.na(value)
    invalid <- !missing_value & is.na(blocked)
    if (any(missing_value) || any(invalid)) {
        problems <- c(
            if (any(missing_value)) {
                paste0("It is missing for: ",
                       paste(sp$species[missing_value], collapse = ", "), ".")
            },
            if (any(invalid)) {
                paste0("It is not TRUE or FALSE for: ",
                       paste0(sp$species[invalid], " (\"", value[invalid],
                              "\")", collapse = ", "), ".")
            }
        )
        stop("`blocked_pred` in the species parameters must be TRUE or ",
             "FALSE for every species. ", paste(problems, collapse = " "),
             call. = FALSE)
    }
    blocked
}

#' Check whether two objects are different
#'
#' Check whether two objects are numerically different, ignoring all attributes.
#'
#' We use this helper function in particular to see if a new value for a slot
#' in MizerParams is different from the existing value in order to give the
#' appropriate messages.
#'
#' @param a First object
#' @param b Second object
#'
#' @return TRUE or FALSE
#' @concept helper
#' @keywords internal
different <- function(a, b) {
    !isTRUE(all.equal(a, b,
        check.attributes = FALSE, scale = 1,
        tolerance = 10 * .Machine$double.eps
    ))
}
