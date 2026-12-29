##' Validate a moult code dictionary
##'
##' @param dict Data frame of protocol-specific code definitions.
##'
##' @return Standardised dictionary with unique protocol/code keys.
##' @keywords internal
chkMoultCode <- function(dict) {

    req <- c("protocol", "code", "state", "generation",
             "period", "growthBand", "defined")

    if (!is.data.frame(dict) || !nrow(dict) ||
        anyDuplicated(names(dict)) || !all(req %in% names(dict))) {
        stop("dict must be a non-empty data frame containing: ",
             paste(req, collapse = ", "), ".", call. = FALSE)
    }

    ok <- vapply(dict[req], function(z) {
        is.atomic(z) && is.null(dim(z)) && length(z) == nrow(dict)
    }, logical(1))

    if (!all(ok)) {
        stop("Dictionary fields must be atomic vectors.", call. = FALSE)
    }

    for (nm in setdiff(req, "defined")) {
        dict[[nm]] <- trimws(as.character(dict[[nm]]))
    }

    dict$protocol <- tolower(dict$protocol)

    for (nm in c("protocol", "code", "state")) {
        z <- dict[[nm]]
        if (anyNA(z) || any(!nzchar(z))) {
            stop(nm, " must be non-empty in dict.", call. = FALSE)
        }
    }

    ## Proportion and percentage scales are numerical measurements,
    ## not categorical dictionaries.
    if (any(dict$protocol %in% c("prop", "pct"))) {
        stop("prop and pct are reserved numerical scales, not code dictionaries.",
             call. = FALSE)
    }

    states <- c("retained", "shedOrSheathed", "growing", "generation",
                "unknown", "undefined")

    if (any(!(dict$state %in% states))) {
        stop("Invalid dictionary state.", call. = FALSE)
    }

    for (nm in c("generation", "period", "growthBand")) {
        z <- dict[[nm]]
        z[!is.na(z) & !nzchar(z)] <- NA_character_
        dict[[nm]] <- z
    }

    periods <- c("summer", "winter", "earlyWinter", "lateWinter")

    if (any(!is.na(dict$period) & !(dict$period %in% periods))) {
        stop("Invalid dictionary period.", call. = FALSE)
    }

    if (!is.logical(dict$defined) || anyNA(dict$defined) ||
        any(dict$defined != (dict$state != "undefined"))) {
        stop("defined must be logical and consistent with dictionary state.",
             call. = FALSE)
    }

    if (anyDuplicated(dict[c("protocol", "code")])) {
        stop("Each protocol/code pair must be unique.", call. = FALSE)
    }

    dict
}


##' Identify observed feathers undergoing replacement
##'
##' @param sc Decoded categorical feather observations.
##' @return Logical vector indicating an observed, decoded growing,
##' shed or sheathed feather, independently of reference period.
##' @keywords internal
moultGrowing <- function(sc) {
    sc$status %in% "observed" & sc$decodeStatus %in% "decoded" &
        sc$state %in% c("growing", "shedOrSheathed")
}


##' Classify replacement relative to a reference moult
##'
##' @param state Character vector of decoded feather states.
##' @param generation Character vector of decoded feather generations.
##' @param codePeriod Character vector of periods associated with
##' decoded feather generations.
##' @param refPeriod Character vector of reference periods on the
##' corresponding capture cards.
##'
##' @return Data frame with logical started and completed outcomes,
##' and a character extentStatus indicating the result of classification.
##'
##' @details
##' This classification refers only to the reference moult episode
##' on the capture card. It cannot reconstruct earlier episodes
##' that may have been obscured by a later replacement.
##' @keywords internal
moultClass <- function(state, generation, codePeriod, refPeriod) {

    n <- length(state)

    started <- rep(NA, n)
    completed <- rep(NA, n)
    extentStatus <- rep("unresolvedGeneration", n)

    known <- !is.na(refPeriod)
    extentStatus[!known] <- "missingPeriod"

    ## Code explicitly denotes a retained feather or an older
    ## generation (relative to the reference episode).
    retained <- known & (
        state %in% "retained" |
        (state %in% "generation" &
         generation %in% c("old", "juvenile", "olderSummer"))
    )

    started[retained] <- FALSE
    completed[retained] <- FALSE
    extentStatus[retained] <- "classified"

    ## Replacement initiated, but feather not fully grown.
    growing <- known & state %in% c("shedOrSheathed", "growing")

    started[growing] <- TRUE
    completed[growing] <- FALSE
    extentStatus[growing] <- "classified"

    ## Identified generations not already known to be older.
    gen <- known & state %in% "generation" & !retained

    winter <- c("winter", "earlyWinter", "lateWinter")

    ## Custom dictionaries may explicitly identify a completed
    ## feather of the reference generation.
    renewed <- gen & (
        generation %in% "reference" |
        (!is.na(codePeriod) & codePeriod == refPeriod) |
        (refPeriod %in% "winter" & codePeriod %in% winter)
    )

    started[renewed] <- TRUE
    completed[renewed] <- TRUE
    extentStatus[renewed] <- "classified"

    ## Documented seasonal generations older than the reference
    ## episode. A summer card may retain a winter-generation feather;
    ## a winter card may retain a summer-generation feather.
    earlier <- gen & !renewed & (
        (refPeriod %in% "summer" & codePeriod %in% winter) |
        (refPeriod %in% winter & codePeriod %in% "summer") |
        (refPeriod %in% "lateWinter" & codePeriod %in% "earlyWinter")
    )

    started[earlier] <- FALSE
    completed[earlier] <- FALSE
    extentStatus[earlier] <- "classified"

    ## A winter code without a finer period cannot be assigned
    ## to an early- or late-winter episode. A late-winter code on
    ## an early-winter card is left unresolved without cycle dates.
    ambiguous <- gen & !renewed & !earlier & (
        (refPeriod %in% c("earlyWinter", "lateWinter") &
         codePeriod %in% "winter") |
        (refPeriod %in% "earlyWinter" & codePeriod %in% "lateWinter")
    )

    extentStatus[ambiguous] <- "ambiguousPeriod"

    data.frame(started = started,
               completed = completed,
               extentStatus = extentStatus,
               stringsAsFactors = FALSE)
}


##' Decode protocol-specific feather observations
##'
##' Match the original categorical feather codes to biological
##' states, and classify replacement relative to the reference
##' moult period recorded on each capture card.
##'
##' @param x Object of class moult, as created by formatMoult().
##' Capture periods and card activity may be standardised first
##' with moultMeta().
##' @param dict Optional code dictionary with the same required
##' columns as moultCode(). If NULL, use both built-in dictionaries.
##' A supplied dictionary replaces the defaults; additional
##' dictionaries can be combined explicitly using rbind().
##' @param assumeNonActive Logical. For the 2009 protocol only,
##' interpret cards with unknown activity as non-active cards.
##' Explicitly active 2009 cards remain unsupported by the
##' supplied non-active code dictionary.
##'
##' @return A moult object with additional decoded observation
##' columns and a decode element containing the dictionary,
##' settings, generated fields and diagnostic counts. Original
##' scores and capture metadata remain unchanged.
##'
##' @details
##' A dictionary is selected by the observation's scale field:
##' e.g. ibermuda or muda2009. Numeric proportions and percentages
##' are not interpreted as categorical feather states. The code
##' key is trimmed, and numeric spellings such as 5.0 are accepted
##' for the built-in numeric coding systems without modifying raw.
##'
##' Decoded fields are codeKey, state, generation, codePeriod,
##' growthBand and decodeStatus. refPeriod is the capture card's
##' standardised period. The started and completed fields are
##' logical outcomes relative to refPeriod, with extentStatus
##' recording the result of classification. A growing or shed
##' feather has started replacement but has not completed it.
##'
##' Code states can be decoded without a reference period, but
##' both replacement outcomes remain NA when that period is
##' missing. The winter reference includes early and late winter,
##' whereas an unspecified winter generation cannot be assigned
##' to either specific winter sub-period. A late-winter generation
##' on an early-winter card is also left ambiguous without
##' information on the calendar cycle.
##'
##' The Programa MUDA 2009 manual defines the supported dictionary
##' for non-active cards. Its active-card scheme is not fully
##' specified in the supplied manual. For non-active cards the
##' manual nevertheless permits growing feathers (code 4).
##'
##' Unknown, undefined, missing and unsupported observations are
##' not converted to FALSE. A specific season of capture is not
##' inferred from date or feather growth.
##'
##' A custom dictionary may use state "retained" for a known
##' non-replaced feather of the reference episode, or state
##' "generation" with generation "reference" for a known fully
##' replaced feather of that episode. No exact continuous growth
##' scores are assigned to qualitative growth bands.
##'
##' @seealso \code{moultCode()}, \code{moultMeta()}
##' @export
moultDecode <- function(x, dict = NULL, assumeNonActive = FALSE) {

    checkMoult(x, fail = TRUE)

    if (!is.logical(assumeNonActive) || length(assumeNonActive) != 1L ||
        is.na(assumeNonActive)) {
        stop("assumeNonActive must be TRUE or FALSE.", call. = FALSE)
    }

    if (is.null(dict)) {
        dict <- rbind(moultCode("ibermuda"), moultCode("muda2009"))
    }

    dict <- chkMoultCode(dict)

    rec <- x$rec
    sc <- x$scores
    n <- nrow(sc)
    j <- match(sc$recID, rec$recID)

    ## Use standardised capture-level metadata, not dates.
    ref <- rep(NA_character_, nrow(rec))

    if ("period" %in% names(rec)) {

        ref <- rec$period

        if ((!is.character(ref) && !(is.logical(ref) && all(is.na(ref)))) ||
            !is.null(dim(ref)) || length(ref) != nrow(rec) ||
            any(!is.na(ref) &
                !(ref %in% c("summer", "winter", "earlyWinter", "lateWinter")))) {
            stop("rec$period must contain standardised moult periods. ",
                 "Use moultMeta() first.", call. = FALSE)
        }

        ref <- as.character(ref)
    }

    active <- rep(NA, nrow(rec))

    if ("active" %in% names(rec)) {

        active <- rec$active

        if (!is.logical(active) || !is.null(dim(active)) ||
            length(active) != nrow(rec)) {
            stop("rec$active must be logical. Use moultMeta() first.",
                 call. = FALSE)
        }
    }

    out <- data.frame(
        codeKey = trimws(sc$raw),
        state = rep(NA_character_, n),
        generation = rep(NA_character_, n),
        codePeriod = rep(NA_character_, n),
        growthBand = rep(NA_character_, n),
        decodeStatus = rep("notObserved", n),
        refPeriod = ref[j],
        stringsAsFactors = FALSE
    )

    observed <- sc$status %in% "observed"

    out$decodeStatus[observed] <- "noDictionary"
    out$decodeStatus[observed & sc$scale %in% c("prop", "pct")] <- "notCode"

    eligible <- observed & sc$scale %in% dict$protocol

    ## The documented 2009 generation codes apply to non-active
    ## cards, not the separate active-moult scoring scheme.
    mu <- eligible & sc$scale %in% "muda2009"
    activeScore <- active[j]

    activeCard <- mu & activeScore %in% TRUE
    unknownCard <- mu & is.na(activeScore) & !assumeNonActive

    out$decodeStatus[activeCard] <- "unsupportedActiveCard"
    out$decodeStatus[unknownCard] <- "unknownCardType"

    eligible <- eligible & !activeCard & !unknownCard

    for (pr in unique(dict$protocol)) {

        ii <- which(eligible & sc$scale == pr)

        if (!length(ii)) next

        d <- dict[dict$protocol == pr, , drop = FALSE]
        key <- out$codeKey[ii]

        ## Normalise only numeric spellings of the built-in codes.
        ## Other alphanumeric codes remain unchanged.
        if (pr %in% c("ibermuda", "muda2009")) {

            numericKey <- grepl("^[0-9]+([.]0+)?$", key)
            val <- suppressWarnings(as.numeric(key[numericKey]))
            pos <- which(numericKey)
            ok <- !is.na(val) & is.finite(val) & val >= 0 & val <= 9

            key[pos[ok]] <- as.character(as.integer(val[ok]))
            out$codeKey[ii] <- key
        }

        k <- match(key, d$code)

        out$decodeStatus[ii] <- "unrecognised"

        hit <- !is.na(k)
        rows <- ii[hit]
        k <- k[hit]

        out$state[rows] <- d$state[k]
        out$generation[rows] <- d$generation[k]
        out$codePeriod[rows] <- d$period[k]
        out$growthBand[rows] <- d$growthBand[k]

        out$decodeStatus[rows] <- "decoded"
        out$decodeStatus[rows[!d$defined[k]]] <- "undefined"
        out$decodeStatus[rows[d$state[k] == "unknown"]] <- "unknown"
    }

    out$started <- rep(NA, n)
    out$completed <- rep(NA, n)
    out$extentStatus <- rep("notDecoded", n)

    ii <- which(out$decodeStatus == "decoded")

    if (length(ii)) {

        cl <- moultClass(out$state[ii], out$generation[ii],
                         out$codePeriod[ii], out$refPeriod[ii])

        out$started[ii] <- cl$started
        out$completed[ii] <- cl$completed
        out$extentStatus[ii] <- cl$extentStatus
    }

    ## Only overwrite derived fields from a previous decode.
    prev <- if (is.list(x$decode)) x$decode$generated else character()
    clash <- setdiff(intersect(names(sc), names(out)), prev)

    if (length(clash)) {
        stop("Decoded fields would overwrite original observation columns: ",
             paste(clash, collapse = ", "), ".", call. = FALSE)
    }

    x$scores[names(out)] <- out

    x$decode <- list(dictionary = dict,
                     assumeNonActive = assumeNonActive,
                     generated = names(out),
                     counts = list(
                         decode = table(out$decodeStatus),
                         extent = table(out$extentStatus)
                     ))

    x
}
