##' Resolve source columns of a moult data frame
##'
##' @param Data Data frame with original field names.
##' @param col Character column names or integer positions.
##'
##' @return Integer vector of column positions.
##' @keywords internal
moultCol <- function(Data, col) {

    if (is.character(col)) {

        if (anyNA(col) || any(!nzchar(col))) {
            stop("Column names cannot be missing or empty.", call. = FALSE)
        }

        idx <- vapply(col, function(nm) {
            hit <- which(names(Data) == nm)
            if (length(hit) != 1L) {
                stop("Column '", nm, "' is missing or ambiguous; ",
                     "use a column position for duplicated headings.",
                     call. = FALSE)
            }
            hit
        }, integer(1))

        return(unname(idx))
    }

    if (!is.numeric(col) || is.complex(col) || anyNA(col) ||
        any(!is.finite(col)) || any(col != floor(col)) ||
        any(col < 1 | col > ncol(Data))) {
        stop("Invalid source column position.", call. = FALSE)
    }

    as.integer(col)
}


##' Validate a wide-format moult column map
##'
##' @param map Data frame describing the score columns.
##' @param Data Source data frame.
##'
##' @return The map, with source columns expressed as positions.
##' @keywords internal
chkMoultMap <- function(map, Data) {

    req <- c("col", "tract", "n", "side", "measure", "scale")

    if (!is.data.frame(map) || nrow(map) == 0L ||
        anyDuplicated(names(map)) || !all(req %in% names(map))) {
        stop("map must be a non-empty data frame containing: ",
             paste(req, collapse = ", "), ".", call. = FALSE)
    }

    valid <- vapply(map[req], function(z) {
        is.atomic(z) && is.null(dim(z)) && length(z) == nrow(map)
    }, logical(1))

    if (!all(valid)) {
        stop("Map fields must be atomic vectors.", call. = FALSE)
    }

    map$col <- moultCol(Data, map$col)

    if (anyDuplicated(map$col)) {
        stop("Each source score column must occur once in map.",
             call. = FALSE)
    }

    ## Built-in maps include expected source headings. Check them
    ## before trusting positions, especially for bilateral templates.
    if ("label" %in% names(map)) {

        expected <- toupper(trimws(as.character(map$label)))
        actual <- toupper(trimws(names(Data)[map$col]))

        bad <- which(is.na(expected) | is.na(actual) |
                     expected != actual)

        if (length(bad)) {
            j <- bad[1L]
            stop("Unexpected heading at column ", map$col[j],
                 ": expected '", map$label[j], "', found '",
                 names(Data)[map$col[j]], "'. Check the template ",
                 "and import it with check.names = FALSE.",
                 call. = FALSE)
        }
    }

    ## Validate descriptors even if Data has no capture records.
    fields <- c("side", "tract", "n", "measure", "scale")

    if ("protocol" %in% names(map)) fields <- c(fields, "protocol")

    tmp <- data.frame(recID = rep("map", nrow(map)),
                      map[fields], raw = rep(NA_character_, nrow(map)),
                      stringsAsFactors = FALSE)

    tmp <- moultObs(tmp, "map")
    map[fields] <- tmp[fields]

    map
}


##' Create a capture-level record table
##'
##' @param Data Source data frame.
##' @param id Optional source column name or position for a unique
##' capture record identifier.
##' @param drop Integer positions of score columns excluded from
##' the record table.
##'
##' @return A data frame with a unique character recID column and
##' the original capture metadata.
##' @keywords internal
moultRec <- function(Data, id = NULL, drop = integer()) {

    rn <- which(names(Data) == "recID")

    if (length(rn) > 1L) {
        stop("Data contains more than one recID column.", call. = FALSE)
    }

    if (is.null(id) && length(rn) == 1L) id <- rn

    if (is.null(id)) {
        key <- as.character(seq_len(nrow(Data)))
    } else {

        idx <- moultCol(Data, id)

        if (length(idx) != 1L || idx %in% drop) {
            stop("id must identify one non-score column.",
                 call. = FALSE)
        }

        if (length(rn) && idx != rn) {
            stop("Data already contains recID; use it as the record key.",
                 call. = FALSE)
        }

        key <- as.character(Data[[idx]])

        if (length(key) != nrow(Data) || anyNA(key) ||
            any(!nzchar(trimws(key))) || anyDuplicated(key)) {
            stop("The capture record identifier must be non-missing ",
                 "and unique; an individual ring number may repeat.",
                 call. = FALSE)
        }
    }

    if (length(rn) && rn %in% drop) {
        stop("recID cannot be used as a score column.", call. = FALSE)
    }

    keep <- setdiff(seq_len(ncol(Data)), c(drop, rn))

    ## Preserve source metadata, making duplicated field names unique.
    meta <- Data[, keep, drop = FALSE]
    names(meta) <- make.unique(names(meta))

    rec <- data.frame(recID = key, meta,
                      check.names = FALSE, stringsAsFactors = FALSE)

    row.names(rec) <- NULL

    attr(rec, "sourceCols") <- data.frame(
        col = keep,
        name = names(Data)[keep],
        field = names(meta),
        stringsAsFactors = FALSE
    )

    rec
}


##' Standardise feather score observations
##'
##' @param scores Long-format data frame containing record and
##' feather identifiers, raw scores and score descriptors.
##' @param recID Character vector of valid capture record identifiers.
##'
##' @return A standardised long-format score data frame.
##' @keywords internal
moultObs <- function(scores, recID) {

    req <- c("recID", "side", "tract", "n", "measure", "scale", "raw")

    if (!is.data.frame(scores) || anyDuplicated(names(scores)) ||
        !all(req %in% names(scores))) {
        stop("scores must contain: ", paste(req, collapse = ", "),
             ".", call. = FALSE)
    }

    valid <- vapply(scores[req], function(z) {
        is.atomic(z) && is.null(dim(z)) && length(z) == nrow(scores)
    }, logical(1))

    if (!all(valid)) {
        stop("Required score fields must be atomic vectors.",
             call. = FALSE)
    }

    scores$recID <- as.character(scores$recID)

    if (anyNA(scores$recID) || any(!(scores$recID %in% recID))) {
        stop("Every score must refer to an existing recID.",
             call. = FALSE)
    }

    ## Standardise identifiers without constraining feather counts.
    scores$side <- toupper(trimws(as.character(scores$side)))

    if (anyNA(scores$side) ||
        any(!(scores$side %in% c("L", "R", "U", "B", "N")))) {
        stop("side must be L, R, U, B or N.", call. = FALSE)
    }

    for (nm in c("tract", "measure", "scale")) {

        z <- tolower(trimws(as.character(scores[[nm]])))

        if (anyNA(z) || any(!nzchar(z))) {
            stop(nm, " must be non-missing and non-empty.",
                 call. = FALSE)
        }

        scores[[nm]] <- z
    }

    ## A missing feather number denotes an aggregate tract score.
    num <- trimws(as.character(scores$n))
    na <- is.na(num) | !nzchar(num)
    j <- suppressWarnings(as.numeric(num))
    j[na] <- NA_real_

    if (any(!na & (!is.finite(j) | j < 1 | j != floor(j))) ||
        any(j > .Machine$integer.max, na.rm = TRUE)) {
        stop("n must contain positive integer feather numbers or NA.",
             call. = FALSE)
    }

    scores$n <- as.integer(j)

    ## Keep protocol provenance separate from the score scale.
    protocol <- rep(NA_character_, nrow(scores))

    if ("protocol" %in% names(scores)) {
        z <- scores$protocol
        if (!is.atomic(z) || !is.null(dim(z)) || length(z) != nrow(scores)) {
            stop("protocol must be an atomic vector.", call. = FALSE)
        }
        protocol <- tolower(trimws(as.character(z)))
        protocol[is.na(protocol) | !nzchar(protocol)] <- NA_character_
        scores$protocol <- protocol
    }

    knownScale <- scores$scale %in% c("ibermuda", "muda2009")
    if (any(knownScale & !is.na(protocol) & scores$scale != protocol)) {
        stop("The score scale and recording protocol disagree.",
             call. = FALSE)
    }

    ## Preserve raw observations, including unrecognised score codes.
    scores$raw <- as.character(scores$raw)
    blank <- is.na(scores$raw) | !nzchar(trimws(scores$raw))

    ## IBERMUDA example cards contain dashes in unscored cells.
    ## Retain the original dash, without inferring anatomical
    ## absence or whether a feather was examined.
    iber <- scores$scale %in% "ibermuda" | protocol %in% "ibermuda"
    dash <- iber & !is.na(scores$raw) & trimws(scores$raw) == "-"

    if (!"status" %in% names(scores)) {
        scores$status <- rep("observed", length(blank))
        scores$status[blank | dash] <- "missing"
    } else {
        if (!is.atomic(scores$status) || !is.null(dim(scores$status)) ||
            length(scores$status) != nrow(scores)) {
            stop("status must be an atomic vector.", call. = FALSE)
        }
        scores$status <- as.character(scores$status)
    }

    if (anyNA(scores$status) ||
        any(!(scores$status %in%
            c("observed", "missing", "notExamined", "absent")))) {
        stop("Invalid score status.", call. = FALSE)
    }

    obs <- scores$status == "observed"

    if (any(obs & blank)) {
        stop("Observed scores must have a non-empty raw value.",
             call. = FALSE)
    }

    numRaw <- trimws(scores$raw)

    ## A percentage sign is only interpreted on an explicit pct scale.
    isPct <- scores$scale == "pct"
    numRaw[isPct] <- trimws(sub("%$", "", numRaw[isPct]))

    val <- suppressWarnings(as.numeric(numRaw))
    val[!is.finite(val) | !obs] <- NA_real_

    ## Only validate ranges when the scale explicitly defines them.
    prop <- obs & scores$scale == "prop"
    pct <- obs & scores$scale == "pct"

    if (any(prop & (is.na(val) | val < 0 | val > 1)) ||
        any(pct & (is.na(val) | val < 0 | val > 100))) {
        stop("Observed prop/pct scores must be numeric and within ",
             "0-1 or 0-100, respectively.", call. = FALSE)
    }

    scores$score <- val

    key <- c("recID", "side", "tract", "n", "measure")

    if (anyDuplicated(scores[key])) {
        stop("Duplicate scores for the same record, side, tract, ",
             "feather and measure.", call. = FALSE)
    }

    if (!"srcCol" %in% names(scores)) {
        scores$srcCol <- rep(NA_integer_, nrow(scores))
    }

    if (!"srcName" %in% names(scores)) {
        scores$srcName <- rep(NA_character_, nrow(scores))
    }

    first <- c(req, "score", "status", "srcCol", "srcName")
    scores <- scores[, c(first, setdiff(names(scores), first)), drop = FALSE]
    row.names(scores) <- NULL

    scores
}


##' Format moult card records
##'
##' Convert wide-format moult data to a standardised long-format
##' representation, or combine a capture table with pre-existing
##' long-format feather scores. Each capture can have multiple
##' feather observations and separate left and right side records.
##'
##' @param Data Data frame. One row per capture event, containing
##' arbitrary capture metadata and optionally wide-format scores.
##' @param map A column map from \code{moultMap()}, a custom data
##' frame, or the name of a supported format ("ibermuda" or
##' "muda2009"). Specify either map or scores, not both.
##' @param id Optional column name or position identifying captures
##' uniquely. If omitted, use recID when available; otherwise
##' generate sequential character record identifiers. Do not use
##' a ring number alone when individuals are recaptured.
##' @param scores Optional long-format data frame containing recID,
##' side, tract, n, measure, scale and raw, with optional status
##' and additional observation-level fields.
##'
##' @return An object of class moult, a list containing rec
##' (one row per capture), scores (one row per feather/tract
##' observation) and map (the source map, or NULL for long input).
##'
##' @details
##' A custom map requires columns col, tract, n, side, measure and
##' scale. The optional label column specifies an expected source
##' heading, and protocol identifies the recording protocol when
##' known. Column positions are recommended for ambiguous headings.
##'
##' Recognised side codes are L (left), R (right), U (unspecified),
##' B (explicitly combined bilateral score) and N (not applicable).
##' A missing n denotes a score for a whole tract.
##'
##' Raw values are retained as character strings. The numeric
##' score column contains only numeric interpretations of the raw
##' values, not a rescaling. The scale "prop" denotes proportions
##' (0-1), "pct" percentages expressed in percentage points
##' (0-100, optionally with a percent sign), and "raw" an
##' unspecified original scale. Protocol-specific scales such as
##' "ibermuda" and "muda2009" retain the original categorical codes.
##' Other named scales may also be retained.
##'
##' Empty or missing source cells receive status "missing".
##' Dashes in IBERMUDA example cards are retained in raw and also
##' receive status "missing" if no explicit status is supplied.
##' Codes of unknown feather generation (e.g. 9) remain original
##' observations and require protocol-specific interpretation.
##' Status "notExamined" and "absent" (anatomically not applicable)
##' must be identified explicitly in long-format data; they are
##' not inferred from blanks or from unknown score codes.
##' The score is NA for all non-observed statuses.
##'
##' Original metadata types are retained; dates and individual
##' identifiers are not reformatted automatically.
##'
##' @examples
##' d <- data.frame(
##'     ring = c("AB123", "AB123"),
##'     date = as.Date(c("2026-09-10", "2026-09-20")),
##'     P1 = c(0, 1),
##'     P2 = c(NA, .5)
##' )
##'
##' m <- data.frame(
##'     col = c("P1", "P2"), tract = "p", n = 1:2,
##'     side = "L", measure = "extent", scale = "prop"
##' )
##'
##' x <- formatMoult(d, map = m)
##' x$rec
##' x$scores
##'
##' @export
formatMoult <- function(Data, map = NULL, id = NULL, scores = NULL) {

    if (!is.data.frame(Data)) {
        stop("Data must be a data frame.", call. = FALSE)
    }

    if (is.null(map) == is.null(scores)) {
        stop("Specify exactly one of map or scores.", call. = FALSE)
    }

    if (is.character(map)) map <- moultMap(map)

    if (!is.null(map)) {

        map <- chkMoultMap(map, Data)

        rec <- moultRec(Data, id = id, drop = map$col)
        nr <- nrow(rec)

        ## Convert each source score column without assuming
        ## a biological interpretation of its original coding.
        parts <- lapply(seq_len(nrow(map)), function(i) {

            j <- map$col[i]
            z <- Data[[j]]

            if (!is.atomic(z) || !is.null(dim(z)) || length(z) != nr) {
                stop("Score column ", j, " must be an atomic vector.",
                     call. = FALSE)
            }

            part <- data.frame(
                recID = rec$recID,
                side = rep(map$side[i], nr),
                tract = rep(map$tract[i], nr),
                n = rep(map$n[i], nr),
                measure = rep(map$measure[i], nr),
                scale = rep(map$scale[i], nr),
                raw = as.character(z),
                srcCol = rep(j, nr),
                srcName = rep(names(Data)[j], nr),
                stringsAsFactors = FALSE
            )

            if ("protocol" %in% names(map)) {
                part$protocol <- rep(map$protocol[i], nr)
            }

            part
        })

        scores <- do.call(rbind, parts)

    } else {
        rec <- moultRec(Data, id = id)
    }

    scores <- moultObs(scores, rec$recID)

    ## Group observations by capture, retaining source order
    ## within each capture rather than re-numbering feathers.
    scores <- scores[order(match(scores$recID, rec$recID),
                           seq_len(nrow(scores))), , drop = FALSE]
    row.names(scores) <- NULL

    structure(list(rec = rec, scores = scores, map = map),
              class = "moult")
}
