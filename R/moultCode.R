##' Define a protocol-specific moult code dictionary
##'
##' Describe original feather codes according to the supplied
##' IBERMUDA (2019) and Programa MUDA (2009) manuals.
##' The dictionary preserves distinctions between feather state,
##' generation and moult period without assigning binary moult
##' outcomes or continuous growth scores.
##'
##' @param protocol Character. "ibermuda" for Arizaga (2019),
##' or "muda2009" for Programa MUDA (2009).
##'
##' @return A data frame with one row per code and columns:
##' protocol, code (character original code), state, generation,
##' period, growthBand, defined, description and source.
##'
##' @details
##' The state field distinguishes retained feathers, shed or
##' sheathed feathers, growing feathers, identified generations,
##' unknown generations and codes without an explicit definition.
##' A growing feather is not assigned to a season solely from its
##' code. The period field describes the documented generation,
##' not necessarily the period of moult being studied.
##'
##' The generation "olderSummer" precedes the reference summer
##' generation. The generation "winter" does not distinguish early
##' from late winter. Code 9 explicitly denotes unknown generation
##' or status; it is not a non-moulted feather. Code 1 in IBERMUDA
##' does not mean anatomical absence.
##'
##' Growth bands are qualitative, not exact numerical estimates.
##' The undefined codes are included for transparency and cannot
##' be interpreted as documented biological outcomes. A dash in
##' IBERMUDA examples is likewise not given an anatomical meaning.
##'
##' Sources: Arizaga, J. (2019), La muda en paseriformes ibericos,
##' pp. 7-11; Programa MUDA, SEO/BirdLife (2009), pp. 8-10, 13.
##'
##' @seealso \code{moultMap()}
##' @export
moultCode <- function(protocol = c("ibermuda", "muda2009")) {

    protocol <- match.arg(protocol)

    if (protocol == "ibermuda") {

        code <- c(as.character(0:9), "-")

        state <- c("retained", "shedOrSheathed",
                   "growing", "growing", "growing",
                   "generation", "generation",
                   "undefined", "undefined", "unknown", "undefined")

        generation <- c("old", rep(NA_character_, 4),
                        "summer", "winter", rep(NA_character_, 4))

        period <- c(rep(NA_character_, 5), "summer", "winter",
                    rep(NA_character_, 4))

        growthBand <- c(NA_character_, NA_character_,
                        "lessThanThird", "middleThird", "greaterThanTwoThirds",
                        rep(NA_character_, 6))

        description <- c(
            "Old feather not replaced in the reference moult.",
            "Feather missing or still in its sheath during moult.",
            "Growing feather shorter than one third of full length.",
            "Growing feather between one and two thirds of full length.",
            "Growing feather longer than two thirds of full length.",
            "New feather from the last postbreeding or postjuvenile moult.",
            "New feather from the winter or prebreeding moult.",
            "No definition provided in this protocol.",
            "No definition provided in this protocol.",
            "Feather status or generation unknown.",
            "Dash in example cards; precise meaning not defined."
        )

        source <- c(rep("Arizaga (2019), p. 7", 10),
                    "Arizaga (2019), pp. 9-11")

    } else {

        code <- as.character(0:9)

        state <- c("undefined", "generation", "generation",
                   "undefined", "growing", "generation",
                   "generation", "generation", "generation", "unknown")

        generation <- c(NA_character_, "juvenile", "olderSummer",
                        NA_character_, NA_character_, "summer",
                        "winter", "earlyWinter", "lateWinter", NA_character_)

        period <- c(NA_character_, NA_character_, "summer",
                    NA_character_, NA_character_, "summer",
                    "winter", "earlyWinter", "lateWinter", NA_character_)

        growthBand <- rep(NA_character_, length(code))

        description <- c(
            "The original form mentions code 0; no operational definition is provided.",
            "Juvenile feather.",
            "Summer feather older than the reference summer generation (code 5).",
            "No operational definition provided in the supplied manual.",
            "Growing feather; no quantitative growth band specified.",
            "Feather grown during the reference summer.",
            "Winter feather without a distinction between early and late winter.",
            "Feather grown in early winter.",
            "Feather grown in late winter.",
            "Feather generation unknown."
        )

        source <- c("Programa MUDA (2009), p. 8, Fig. 3",
                    rep("Programa MUDA (2009), p. 8", 5),
                    "Programa MUDA (2009), pp. 9-10",
                    rep("Programa MUDA (2009), p. 10", 2),
                    "Programa MUDA (2009), p. 13")
    }

    data.frame(
        protocol = protocol,
        code = code,
        state = state,
        generation = generation,
        period = period,
        growthBand = growthBand,
        defined = state != "undefined",
        description = description,
        source = source,
        stringsAsFactors = FALSE
    )
}
