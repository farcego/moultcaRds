##' Group rows by categorical or scalar metadata
##'
##' @param tab Data frame containing grouping columns.
##' @return List with distinct group descriptors and corresponding
##' row indices, in order of first appearance. NA is a valid group.
##' @keywords internal
extGroups <- function(tab) {

    if (!nrow(tab)) return(list(tab = tab, rows = list()))

    code <- lapply(tab, function(z) {

        if ((!is.atomic(z) && !inherits(z, "POSIXlt")) ||
            !is.null(dim(z)) || length(z) != nrow(tab)) {
            stop("Grouping fields must be scalar-valued columns.",
                 call. = FALSE)
        }

        if (inherits(z, "POSIXlt")) z <- as.POSIXct(z)

        match(z, unique(z))
    })

    key <- do.call(paste, c(unname(code), list(sep = "|")))
    lev <- unique(key)
    idx <- match(key, lev)

    rows <- unname(split(seq_len(nrow(tab)),
                         factor(idx, levels = seq_along(lev))))

    tab <- tab[match(lev, key), , drop = FALSE]
    row.names(tab) <- NULL

    list(tab = tab, rows = rows)
}


##' Select one capture for each known individual in a group
##'
##' @param ii Integer indices of capture records in a group.
##' @param ids Character individual identifiers, or NULL for
##' capture-level estimates.
##' @param recap Character rule for repeated captures.
##' @param tm Numeric chronological ordering values, or NULL.
##' @return Integer indices of selected capture records.
##' @keywords internal
extRec <- function(ii, ids, recap, tm) {

    if (is.null(ids)) return(ii)

    ii <- ii[!is.na(ids[ii])]

    if (!anyDuplicated(ids[ii])) return(ii)

    if (recap == "error") {
        stop("Repeated individuals within a group. Specify recap = ",
             "'first' or 'last' and a time column, or refine by ",
             "(e.g. moult cycle).", call. = FALSE)
    }

    idx <- match(ids[ii], unique(ids[ii]))
    parts <- split(ii, idx)

    sel <- vapply(parts, function(j) {

        if (length(j) == 1L) return(j)

        if (any(!is.finite(tm[j])) || anyDuplicated(tm[j])) {
            stop("Repeated captures require distinct, finite time values ",
                 "within each individual and group.", call. = FALSE)
        }

        if (recap == "first") j[which.min(tm[j])] else j[which.max(tm[j])]
    }, integer(1))

    sort(unname(sel))
}


##' Summarise selection of capture units within observed strata
##'
##' @param grp Group descriptor and row indices from extGroups().
##' @param ir Indices of eligible captures in the original capture table.
##' @param selected List of original capture indices selected per group.
##' @param ids Individual identifiers, or NULL for capture-level selection.
##' @param unit Character unit of selection.
##' @return Data frame with one row per eligible stratum, including
##' strata in which every eligible capture was excluded.
##' @keywords internal
extStrata <- function(grp, ir, selected, ids, unit) {

    n <- nrow(grp$tab)
    nr <- lengths(grp$rows)
    noID <- if (is.null(ids)) rep.int(0L, n) else
        vapply(grp$rows, function(j) sum(is.na(ids[ir[j]])), integer(1))
    ns <- lengths(selected)
    cbind(grp$tab, data.frame(unit = rep(unit, n), nRec = nr,
                              nRecNoID = noID, nRecRepeated = nr - noID - ns,
                              nRecSelected = ns, stringsAsFactors = FALSE))
}


##' Retrieve capture selection diagnostics from a moult analysis
##'
##' @param x Result of a moult analysis or a derived summary retaining
##' its original selection diagnostics.
##' @return Data frame with one row per observed eligible stratum,
##' its grouping fields, unit, nRec (eligible captures), nRecNoID
##' (missing individual ID), nRecRepeated (excluded recaptures) and
##' nRecSelected (selected captures). With individual-level analysis
##' the last count is also the number of selected individuals in
##' that stratum. For moultHist(), the unit is capture and repeat
##' captures are retained. For moultSeason(), rows are by actual
##' cycle year and seasonal bin, before optional pooling of years.
##' @details Diagnostics describe the original capture selection,
##' independently of feather scores, layout, side, coverage, or later
##' subsetting of the returned analytical table. They are not updated
##' by subsetting; rerun the analysis on a subset to change selection.
##' No rows are fabricated for metadata combinations without eligible
##' captures. A row with nRecSelected = 0 records an observed group
##' excluded at selection, not an estimated zero moult probability.
##' Estimates with no classifiable observations remain NA.
##' @export
moultStrata <- function(x) {

    z <- attr(x, "strata", exact = TRUE)
    if (is.null(z) && is.list(x) && !is.data.frame(x)) {
        z <- x[["strata", exact = TRUE]]
    }
    if (!is.data.frame(z)) {
        stop("No capture-stratum diagnostics available; rerun the moult analysis.",
             call. = FALSE)
    }
    z
}


##' Generate anatomical descriptors for observed zero-selected strata
##'
##' @param strata Selection diagnostics from extStrata().
##' @param by Character grouping fields.
##' @param layout Data frame of unique anatomical descriptors.
##' @param fields Named list of scalar analysis settings.
##' @return Data frame crossing zero-selected strata and valid anatomical
##' descriptors. No capture, individual or score rows are created.
##' @keywords internal
extZeroGrid <- function(strata, by, layout, fields = list()) {

    g <- strata[strata$nRecSelected == 0L, c(by, "unit"), drop = FALSE]
    n <- nrow(g)
    k <- nrow(layout)
    z <- cbind(g[rep(seq_len(n), each = k), , drop = FALSE],
               layout[rep(seq_len(k), times = n), , drop = FALSE])
    for (nm in names(fields)) z[[nm]] <- rep(fields[[nm]], nrow(z))
    row.names(z) <- NULL
    z
}


##' Add zero-selection group descriptors to an existing grouping
##'
##' @param grp Existing group descriptor and indices.
##' @param grid Output from extZeroGrid(), with matching group fields.
##' @return Group list with extra descriptors and empty index vectors.
##' @keywords internal
extAddGroups <- function(grp, grid) {

    if (!nrow(grid)) return(grp)
    grp$tab <- rbind(grp$tab, grid[names(grp$tab)])
    grp$rows <- c(grp$rows, rep(list(integer()), nrow(grid)))
    row.names(grp$tab) <- NULL
    grp
}


##' Append aggregate rows without inventing capture observations
##'
##' @param tab Existing summary table.
##' @param grid Output from extZeroGrid().
##' @param val One-row summary evaluated on an empty data frame.
##' @return Summary with zero-selection anatomical groups appended.
##' @keywords internal
extAddZero <- function(tab, grid, val) {

    if (!nrow(grid)) return(tab)
    z <- cbind(grid, val[rep(1L, nrow(grid)), , drop = FALSE])
    ans <- rbind(tab, z[names(tab)])
    row.names(ans) <- NULL
    ans
}


##' Prepare common capture strata and recapture selections
##'
##' @param x Valid moult object with standardised metadata.
##' @param by Additional capture grouping fields.
##' @param id Individual identifier column, or NULL.
##' @param side,period,active Optional observation and card filters.
##' @param recap Recapture selection strategy.
##' @param time Chronological ordering column.
##' @param reserved Names reserved for summary output columns.
##' @return List with capture and score tables, grouping indices,
##' selected capture indices, filters, settings and counts.
##' @keywords internal
extSetup <- function(x, by, id, side, period, active, recap, time,
                     reserved) {

    rec <- x$rec
    sc <- x$scores

    if (!"period" %in% names(rec)) {
        rec$period <- rep(NA_character_, nrow(rec))
    }

    if (!"active" %in% names(rec)) {
        rec$active <- rep(NA, nrow(rec))
    }

    if ((!is.character(rec$period) &&
         !(is.logical(rec$period) && all(is.na(rec$period)))) ||
        !is.null(dim(rec$period)) ||
        length(rec$period) != nrow(rec) ||
        any(!is.na(rec$period) &
            !(rec$period %in% c("summer", "winter", "earlyWinter", "lateWinter")))) {
        stop("rec$period must be standardised. Use moultMeta() first.",
             call. = FALSE)
    }

    if (!is.logical(rec$active) || !is.null(dim(rec$active)) ||
        length(rec$active) != nrow(rec)) {
        stop("rec$active must be logical. Use moultMeta() first.",
             call. = FALSE)
    }

    rec$period <- as.character(rec$period)

    if (!is.character(by) || anyNA(by) || any(!nzchar(by)) ||
        anyDuplicated(by) || any(!(by %in% names(rec)))) {
        stop("by must contain distinct capture metadata fields.",
             call. = FALSE)
    }

    diagNames <- c("unit", "nRec", "nRecNoID", "nRecRepeated", "nRecSelected")
    if (any(by %in% c("recID", reserved, diagNames))) {
        stop("by cannot contain recID or reserved output fields.",
             call. = FALSE)
    }

    by <- unique(c(by, "period", "active"))

    if (!is.null(side) &&
        (!is.character(side) || !length(side) || anyNA(side) ||
         any(!(side %in% c("L", "R", "U", "B", "N"))))) {
        stop("side must be NULL or contain valid side codes.",
             call. = FALSE)
    }

    if (is.logical(period) && length(period) && all(is.na(period))) {
        period <- as.character(period)
    }

    if (!is.null(period) &&
        (!is.character(period) || !length(period) ||
         any(!is.na(period) &
             !(period %in% c("summer", "winter", "earlyWinter", "lateWinter"))))) {
        stop("period must contain standardised moult periods or NA.",
             call. = FALSE)
    }

    if (!is.null(active) && (!is.logical(active) || !length(active))) {
        stop("active must be NULL or a logical vector.", call. = FALSE)
    }

    ids <- NULL
    idName <- NULL

    if (!is.null(id)) {
        ind <- moultID(rec, id)
        ids <- ind$values
        idName <- ind$name
    }

    if (is.null(ids) && recap != "error") {
        stop("Recapture selection requires an individual id.",
             call. = FALSE)
    }

    tm <- NULL
    timeName <- NULL

    if (recap != "error") {

        if (is.null(time)) {
            stop("A time column is required for first/last selection.",
                 call. = FALSE)
        }

        j <- moultCol(rec, time)

        if (length(j) != 1L) {
            stop("time must select a single chronological column.",
                 call. = FALSE)
        }

        z <- rec[[j]]
        timeName <- names(rec)[j]

        if (inherits(z, "POSIXlt")) z <- as.POSIXct(z)

        if ((!is.numeric(z) && !inherits(z, c("Date", "POSIXct"))) ||
            is.complex(z) || !is.null(dim(z)) ||
            length(z) != nrow(rec)) {
            stop("time must be numeric, Date or POSIXt.", call. = FALSE)
        }

        tm <- as.numeric(z)

    } else if (!is.null(time)) {

        stop("time is only used with recap = 'first' or 'last'.",
             call. = FALSE)
    }

    eligible <- rep(TRUE, nrow(rec))

    if (!is.null(period)) eligible <- eligible & rec$period %in% period
    if (!is.null(active)) eligible <- eligible & rec$active %in% active

    ir <- which(eligible)
    grp <- extGroups(rec[ir, by, drop = FALSE])

    ## Group capture records first, before selecting feather rows.
    gRec <- rep(NA_integer_, nrow(rec))

    for (g in seq_along(grp$rows)) {
        gRec[ir[grp$rows[[g]]]] <- g
    }

    jRec <- match(sc$recID, rec$recID)
    inRec <- eligible[jRec]

    inSide <- rep(TRUE, nrow(sc))
    if (!is.null(side)) inSide <- sc$side %in% side

    selected <- lapply(grp$rows, function(j) {
        extRec(ir[j], ids, recap, tm)
    })

    used <- rep(FALSE, nrow(rec))
    used[as.integer(unlist(selected, use.names = FALSE))] <- TRUE

    noID <- if (is.null(ids)) 0L else sum(eligible & is.na(ids))

    unit <- if (is.null(ids)) "capture" else "individual"

    settings <- list(by = by, id = idName, unit = unit, side = side,
                     period = period, active = active, recap = recap,
                     time = timeName)

    counts <- c(nRec = nrow(rec), nRecEligible = sum(eligible),
                nRecNoID = noID, nRecSelected = sum(used),
                nRecRepeated = sum(eligible) - noID - sum(used))

    strata <- extStrata(grp, ir, selected, ids, unit)

    list(rec = rec, sc = sc, grp = grp, ir = ir, gRec = gRec,
         jRec = jRec, inRec = inRec, inSide = inSide, ids = ids,
         selected = selected, used = used, settings = settings,
         counts = counts, strata = strata)
}


##' Estimate observed feather replacement proportions
##'
##' Calculate the proportion of individuals or capture records
##' for which each identifiable feather was replaced in the
##' reference moult period, excluding unclassifiable observations.
##'
##' @param x Object of class moult, previously processed with
##' \code{moultDecode()}.
##' @param by Character vector of additional capture-level
##' grouping fields (e.g. species, age, sex, population, cycle).
##' Reference period and active-card status are always included.
##' @param id Optional name or position of the individual identifier
##' column. With NULL, the statistical unit is a capture record,
##' not necessarily a distinct individual. Missing individual IDs
##' are excluded when id is supplied.
##' @param type Character. "completed" for fully renewed feathers
##' or "started" for feathers whose replacement has begun.
##' @param side Optional character vector of sides to retain
##' (L, R, U, B or N). NULL retains all sides separately.
##' @param period Optional character vector of reference periods
##' to retain (summer, winter, earlyWinter, lateWinter, or NA).
##' NULL retains all periods separately.
##' @param active Optional logical vector of active-card statuses
##' to retain (TRUE, FALSE or NA). NULL retains all statuses
##' separately. Use FALSE to restrict to non-active cards.
##' @param recap Treatment of several captures of the same
##' individual within a group. "error" requires an explicit
##' decision; "first" or "last" selects a whole capture card
##' using time. Repeated captures in different groups are allowed.
##' @param time Name or position of a numeric, Date or POSIXt
##' chronological column. Required for first or last.
##'
##' @return Data frame of class moultExt, with one row per
##' group, side, tract and feather number. Columns include:
##' unit (individual or capture), type (completed or started),
##' nRec (eligible captures before selection), nRecNoID
##' (excluded captures lacking individual IDs), nUnit (selected
##' individuals or captures), nKnown (classifiable units),
##' nMoult (positive outcomes), nNotMoult (negative outcomes),
##' nAbsent (anatomically absent feathers), nUnknown (remaining
##' unclassifiable units, including unrecorded rows), nNoScore
##' (units without a row for that feather), and prop
##' (nMoult / nKnown, NA when nKnown is zero).
##' Settings and exclusions are stored as attributes.
##'
##' @details
##' Results are descriptive proportions among classifiable
##' observations, not estimates corrected for sampling bias.
##' The same right and left feathers are never pooled. With
##' individually identified data, one entire capture per individual
##' is selected within each stratum, not separately
##' for each feather. First/last selection must be chronological
##' and ties among repeated captures are rejected. Use a moult
##' cycle/year in by when analysing several annual cycles.
##'
##' The total number of selected units is the same for every
##' feather within a stratum, including cards with no score row
##' for that feather. The denominator for prop is nKnown, not
##' nUnit. Anatomical absence is never interpreted as no moult.
##' Feather keys are taken from eligible cards before recapture
##' selection, so entirely missing estimates remain visible.
##'
##' Period and active-card status are kept separate even if
##' not requested in by. Individuals may occur in multiple
##' strata, so observations across strata need not be independent.
##' Active-card estimates describe replacement at observation
##' time and do not estimate the ultimate extent of that moult.
##'
##' Only state measurements with an individual feather number
##' are included. Whole-tract percentages and proportions do
##' not identify which feather was replaced, and are excluded.
##' They must be summarised separately as tract extent, not as
##' a proportion of individuals replacing a particular feather.
##'
##' Decoding is refreshed from original codes using the stored
##' dictionary and decoding settings, so previous derived
##' fields cannot silently become outdated.
##'
##' @seealso \code{moultDecode()}, \code{moultMeta()},
##' \code{moultStrata()} for capture selection by eligible stratum.
##' @export
moultExt <- function(x, by = character(), id = NULL,
                     type = c("completed", "started"), side = NULL,
                     period = NULL, active = NULL,
                     recap = c("error", "first", "last"), time = NULL) {

    type <- match.arg(type)
    recap <- match.arg(recap)

    if (!is.list(x) || !is.list(x$decode) ||
        is.null(x$decode$dictionary) ||
        is.null(x$decode$assumeNonActive)) {
        stop("Use moultDecode() before moultExt().", call. = FALSE)
    }

    x <- moultDecode(x, dict = x$decode$dictionary,
                     assumeNonActive = x$decode$assumeNonActive)

    cols <- c("side", "tract", "n", "unit", "type", "nRec",
              "nRecNoID", "nUnit", "nKnown", "nMoult", "nNotMoult",
              "nAbsent", "nUnknown", "nNoScore", "prop")

    st <- extSetup(x, by, id, side, period, active, recap, time, cols)

    rec <- st$rec
    sc <- st$sc
    grp <- st$grp
    by <- st$settings$by
    unit <- st$settings$unit
    used <- st$used
    jRec <- st$jRec
    inRec <- st$inRec
    inSide <- st$inSide

    feather <- sc$measure == "state" & !is.na(sc$n) &
        !(sc$scale %in% c("pct", "prop"))
    take <- which(inRec & feather & inSide)

    parts <- split(take, factor(st$gRec[jRec[take]],
                                levels = seq_along(grp$rows)))

    keys <- c("side", "tract", "n")
    result <- vector("list", length(grp$rows))

    ## An output row for each feather key present before selection.
    for (g in seq_along(grp$rows)) {

        ii <- st$ir[grp$rows[[g]]]
        sel <- st$selected[[g]]

        jj <- parts[[g]]
        ft <- extGroups(sc[jj, keys, drop = FALSE])

        if (!nrow(ft$tab)) next

        nRecNoID <- if (is.null(st$ids)) 0L else sum(is.na(st$ids[ii]))

        vals <- lapply(ft$rows, function(k) {

            kk <- jj[k]
            kk <- kk[used[jRec[kk]]]

            z <- sc[[type]][kk]
            known <- !is.na(z)
            nm <- sum(z %in% TRUE)
            nn <- sum(z %in% FALSE)
            na <- sum(sc$status[kk] == "absent")

            data.frame(nRec = length(ii),
                       nRecNoID = nRecNoID,
                       nUnit = length(sel),
                       nKnown = sum(known),
                       nMoult = nm,
                       nNotMoult = nn,
                       nAbsent = na,
                       nUnknown = length(sel) - sum(known) - na,
                       nNoScore = length(sel) - length(kk),
                       prop = if (any(known)) nm / sum(known) else NA_real_)
        })

        tab <- cbind(grp$tab[rep(g, nrow(ft$tab)), , drop = FALSE],
                     ft$tab, unit = unit, type = type,
                     do.call(rbind, vals))

        result[[g]] <- tab
    }

    keep <- !vapply(result, is.null, logical(1))

    if (any(keep)) {

        out <- do.call(rbind, result[keep])

    } else {

        out <- cbind(rec[FALSE, by, drop = FALSE],
                     sc[FALSE, keys, drop = FALSE],
                     unit = character(), type = character())

        for (nm in setdiff(cols, c(keys, "unit", "type", "prop"))) {
            out[[nm]] <- integer()
        }

        out$prop <- numeric()
    }

    row.names(out) <- NULL

    noID <- st$counts[["nRecNoID"]]

    settings <- st$settings
    settings$type <- type
    attr(out, "settings") <- settings
    attr(out, "strata") <- st$strata
    attr(out, "counts") <- c(st$counts,
                            nExcludedScore = sum(inRec & inSide & !feather))

    class(out) <- c("moultExt", "data.frame")

    if (noID > 0L) {
        warning(noID, " eligible capture(s) lacking individual ID excluded.",
                call. = FALSE)
    }

    out
}
