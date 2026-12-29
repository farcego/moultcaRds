##' Validate the expected feather keys for tract calculations
##'
##' @param x Valid moult object.
##' @param layout Explicit data frame of side, tract and feather n,
##' or NULL to use the individually scored feathers in x$map.
##' @return Data frame of unique, standardised expected feather keys.
##' @keywords internal
tractLayout <- function(x, layout) {

    keys <- c("side", "tract", "n")

    if (is.null(layout)) {

        if (is.null(x$map)) {
            stop("Supply layout for long-format data without a feather map.",
                 call. = FALSE)
        }

        keep <- x$map$measure == "state" & !is.na(x$map$n) &
            !(x$map$scale %in% c("prop", "pct"))

        layout <- x$map[keep, keys, drop = FALSE]
    }

    if (!is.data.frame(layout) || !nrow(layout) ||
        anyDuplicated(names(layout)) ||
        !all(keys %in% names(layout))) {
        stop("layout must contain expected side, tract and n keys.",
             call. = FALSE)
    }

    ## Reuse the canonical feather-key validation.
    z <- data.frame(recID = rep("layout", nrow(layout)),
                    layout[keys], measure = "state",
                    scale = "raw", raw = NA_character_,
                    stringsAsFactors = FALSE)

    z <- moultObs(z, "layout")

    if (anyNA(z$n)) {
        stop("layout must identify individual feathers, not whole tracts.",
             call. = FALSE)
    }

    z[keys]
}


##' Standardise and validate selected tract identifiers
##'
##' @param tract Character vector of requested tract identifiers, or NULL.
##' @param layout Validated feather layout before side or capture filtering.
##' @param arg Name of the argument for diagnostic messages.
##' @return Unique lower-case tract identifiers, or NULL.
##' @details A requested tract must occur in the supplied anatomical
##' layout. A valid tract may have no scores or no applicable positions
##' on a selected side; those cases are not spelling errors.
##' @keywords internal
chkTract <- function(tract, layout, arg = "tract") {

    if (is.null(tract)) return(NULL)
    if (!is.character(tract) || !is.null(dim(tract)) || !length(tract) ||
        anyNA(tract) || any(!nzchar(trimws(tract)))) {
        stop(arg, " must contain non-empty character identifiers.",
             call. = FALSE)
    }
    tract <- unique(tolower(trimws(tract)))
    bad <- setdiff(tract, layout$tract)
    if (length(bad)) {
        stop("Unknown tract(s) in layout (", arg, "): ",
             paste(bad, collapse = ", "), ".", call. = FALSE)
    }
    tract
}


##' Summarise unit-level tract extents
##'
##' @param val Numeric vector of unit-level proportions or NA.
##' @param absent Logical vector for anatomically absent tracts.
##' @param noScore Logical vector for units without a score row.
##' @param nFea Number of expected feather positions, or NA.
##' @param partial Logical vector indicating estimates based on
##' incomplete examination, or NULL for recorded tract extents.
##' @param coverage Numeric examination coverage per unit, or NULL.
##' @return One-row data frame with counts and descriptive statistics.
##' @keywords internal
tractSum <- function(val, absent, noScore, nFea = NA_integer_,
                     partial = NULL, coverage = NULL) {

    known <- !is.na(val)
    nk <- sum(known)
    na <- sum(absent)

    data.frame(nUnit = length(val),
               nKnown = nk,
               nAbsent = na,
               nUnknown = length(val) - nk - na,
               nNoScore = sum(noScore),
               nFea = nFea,
               nPartial = if (is.null(partial)) NA_integer_ else sum(partial),
               meanCoverage = if (is.null(coverage) ||
                                  !any(!is.na(coverage))) NA_real_
                              else mean(coverage, na.rm = TRUE),
               meanProp = if (nk) mean(val[known]) else NA_real_,
               sd = if (nk > 1L) stats::sd(val[known]) else NA_real_)
}


##' Summarise directly recorded tract extents
##'
##' @param sc Feather observations for one whole-tract key,
##' restricted to selected capture records.
##' @param recID Capture identifiers for the selected units.
##' @return One-row summary of the original recorded proportions.
##' @keywords internal
tractRecorded <- function(sc, recID) {

    n <- length(recID)
    j <- match(sc$recID, recID)

    val <- rep(NA_real_, n)
    absent <- rep(FALSE, n)
    seen <- rep(FALSE, n)

    v <- sc$score
    pct <- sc$scale == "pct"
    v[pct] <- v[pct] / 100
    v[sc$status != "observed"] <- NA_real_

    val[j] <- v
    absent[j] <- sc$status == "absent"
    seen[j] <- TRUE

    tractSum(val, absent, !seen)
}


##' Calculate tract extent from identified individual feathers
##'
##' @param sc Feather observations for one tract and selected units.
##' @param recID Capture identifiers for the selected units.
##' @param nFea Number of expected feather keys for this tract.
##' @param type Binary outcome column (completed or started).
##' @param minCoverage Minimum fraction of applicable feather
##' positions that must be classifiable.
##' @return One-row summary of unit-level tract extents.
##' @keywords internal
tractFeathers <- function(sc, recID, nFea, type, minCoverage) {

    n <- length(recID)
    j <- match(sc$recID, recID)
    z <- sc[[type]]

    nSeen <- tabulate(j, nbins = n)
    nAbs <- tabulate(j[sc$status == "absent"], nbins = n)
    nKnown <- tabulate(j[!is.na(z)], nbins = n)
    nMoult <- tabulate(j[z %in% TRUE], nbins = n)

    nPresent <- nFea - nAbs
    absent <- nPresent == 0L

    coverage <- rep(NA_real_, n)
    coverage[!absent] <- nKnown[!absent] / nPresent[!absent]

    ok <- nKnown > 0L & !is.na(coverage) & coverage >= minCoverage

    val <- rep(NA_real_, n)
    val[ok] <- nMoult[ok] / nKnown[ok]

    tractSum(val, absent, nSeen == 0L, nFea = nFea,
             partial = ok & coverage < 1,
             coverage = coverage)
}


##' Summarise observed moult extent by feather tract
##'
##' Estimate the mean proportion of feathers renewed within a
##' tract, giving each selected individual (or capture) equal
##' weight. Directly recorded tract percentages and estimates
##' derived from identifiable feathers remain separate.
##'
##' @param x Object of class moult. Use moultMeta() to standardise
##' card metadata where available. Feather-derived estimates also
##' require moultDecode().
##' @param by,id,side,period,active,recap,time Grouping, filtering
##' and capture selection arguments as in \code{moultExt()}.
##' @param method Character. "recorded" summarises whole-tract
##' extent measurements recorded on prop or pct scales;
##' "feathers" calculates tract extent from individual feather
##' outcomes; "both" returns the two methods as separate rows.
##' @param type Character. "completed" or "started" for the
##' feather-derived method. Recorded percentages retain the
##' original protocol's meaning and are labelled "recorded".
##' @param layout Data frame containing side, tract and n for all
##' expected individual feather positions in the requested tracts.
##' If NULL, use the individually scored keys in x$map. Required
##' for feather-derived estimates from long-format data without
##' a map. Supply a species-appropriate layout. Tracts absent from
##' an explicitly supplied layout are not estimated by feathers.
##' @param minCoverage Numeric in (0, 1]. Minimum proportion of
##' applicable feather positions that must be classifiable for an
##' individual tract estimate. Default 1 requires full coverage.
##' Applies only to the feather-derived method.
##'
##' @return Data frame of class moultTract, with one row per
##' stratum, side, tract and method. Columns include:
##' unit (individual or capture), method, type, nRec
##' (eligible captures), nRecNoID (captures excluded for missing ID),
##' nUnit (selected units), nKnown (units with usable tract extent),
##' nAbsent (entire tract anatomically absent), nUnknown
##' (remaining units without usable estimates), nNoScore
##' (units with no score row for the relevant key or keys),
##' nFea (expected feather positions), nPartial (usable estimates
##' based on incomplete examination), meanCoverage (mean fraction
##' of applicable feather positions classifiable), meanProp
##' (mean unit-level extent, 0-1), and sd (sample standard deviation
##' of unit-level extents). nFea, nPartial and meanCoverage
##' are NA for directly recorded extents. Settings and diagnostic
##' counts are stored as attributes.
##'
##' @details
##' For recorded whole-tract measurements, pct scores are divided
##' by 100 and prop scores are retained. The source protocol may
##' not identify whether the score represents started or completed
##' replacement; this distinction is not inferred. Missing scores
##' and anatomical absence are not converted to zero.
##'
##' For feather-derived estimates, each applicable position must
##' be represented in the expected layout. Explicitly anatomically
##' absent positions are removed from the denominator; unrecorded,
##' unexamined and unresolved positions reduce examination coverage.
##' An individual with no applicable feathers or no classifiable
##' feathers receives NA. When minCoverage is less than 1, the
##' proportion is calculated among classifiable feathers only
##' and may be biased if missingness is informative.
##'
##' A feather-derived layout defines the expected positions rather
##' than inferring them from scored rows. Extra feather numbers
##' observed for a selected layout tract cause an error. When
##' x$map is a partial template, supply a complete layout explicitly.
##' Layout tracts are returned even when all observations are
##' missing. Recorded-only tracts are returned if represented
##' by a score row on an eligible card, before recapture selection.
##'
##' Means give one vote to each selected individual or capture,
##' not to each feather or recorded score. This is a mean fraction
##' of feathers renewed per tract, not the proportion of individuals
##' renewing at least one feather or a particular feather.
##' A standard deviation is returned only for at least two usable
##' units. These are descriptive statistics, not sampling-bias
##' corrected population estimates.
##'
##' Periods, active-card statuses and lateralities are stratified
##' as in moultExt(). A unit may contribute to several strata.
##' Active-card estimates describe the state at observation, not
##' necessarily the eventual extent of the moult. Direct and
##' feather-derived values are not automatically combined.
##'
##' @seealso \code{moultExt()}, \code{moultDecode()},
##' \code{moultStrata()} for capture selection by eligible stratum.
##' @export
moultTract <- function(x, by = character(), id = NULL,
                       method = c("recorded", "feathers", "both"),
                       type = c("completed", "started"), side = NULL,
                       period = NULL, active = NULL,
                       recap = c("error", "first", "last"), time = NULL,
                       layout = NULL, minCoverage = 1) {

    method <- match.arg(method)
    type <- match.arg(type)
    recap <- match.arg(recap)

    if (!is.numeric(minCoverage) || is.complex(minCoverage) ||
        length(minCoverage) != 1L || !is.finite(minCoverage) ||
        minCoverage <= 0 || minCoverage > 1) {
        stop("minCoverage must be a number in (0, 1].", call. = FALSE)
    }

    useRecorded <- method %in% c("recorded", "both")
    useFeathers <- method %in% c("feathers", "both")

    if (useFeathers) {

        if (!is.list(x) || !is.list(x$decode) ||
            is.null(x$decode$dictionary) ||
            is.null(x$decode$assumeNonActive)) {
            stop("Use moultDecode() before deriving tract extent from feathers.",
                 call. = FALSE)
        }

        x <- moultDecode(x, dict = x$decode$dictionary,
                         assumeNonActive = x$decode$assumeNonActive)

        layout <- tractLayout(x, layout)

    } else {

        checkMoult(x, fail = TRUE)

        if (!is.null(layout) || minCoverage != 1) {
            stop("layout and minCoverage apply only to feather-derived estimates.",
                 call. = FALSE)
        }
    }

    keys <- c("side", "tract")

    cols <- c(keys, "unit", "method", "type", "nRec", "nRecNoID",
              "nUnit", "nKnown", "nAbsent", "nUnknown", "nNoScore",
              "nFea", "nPartial", "meanCoverage", "meanProp", "sd")

    st <- extSetup(x, by, id, side, period, active, recap, time, cols)

    rec <- st$rec
    sc <- st$sc
    grp <- st$grp
    by <- st$settings$by
    unit <- st$settings$unit

    recorded <- sc$measure == "extent" & is.na(sc$n) &
        sc$scale %in% c("prop", "pct")

    feather <- sc$measure == "state" & !is.na(sc$n) &
        !(sc$scale %in% c("prop", "pct"))

    ir <- which(st$inRec & st$inSide & recorded)
    iff <- which(st$inRec & st$inSide & feather)

    lev <- seq_along(grp$rows)

    rp <- split(ir, factor(st$gRec[st$jRec[ir]], levels = lev))
    fp <- split(iff, factor(st$gRec[st$jRec[iff]], levels = lev))

    if (useFeathers) {

        if (!is.null(side)) {
            layout <- layout[layout$side %in% side, , drop = FALSE]
        }

        lt <- extGroups(layout[keys])
    }

    out <- vector("list", length(grp$rows))

    for (g in seq_along(grp$rows)) {

        ii <- st$ir[grp$rows[[g]]]
        sel <- st$selected[[g]]
        recID <- rec$recID[sel]

        nRecNoID <- if (is.null(st$ids)) 0L else sum(is.na(st$ids[ii]))

        ## Attach the same capture denominator to every tract.
        add <- function(desc, meth, tp, val) {

            cbind(grp$tab[g, , drop = FALSE], desc,
                  unit = unit, method = meth, type = tp,
                  nRec = length(ii), nRecNoID = nRecNoID, val)
        }

        rows <- list()

        if (useRecorded) {

            jj <- rp[[g]]
            rt <- extGroups(sc[jj, keys, drop = FALSE])

            for (k in seq_along(rt$rows)) {

                kk <- jj[rt$rows[[k]]]
                kk <- kk[st$used[st$jRec[kk]]]

                val <- tractRecorded(sc[kk, , drop = FALSE], recID)

                rows[[length(rows) + 1L]] <-
                    add(rt$tab[k, , drop = FALSE], "recorded", "recorded", val)
            }
        }

        if (useFeathers) {

            jj <- fp[[g]]

            for (k in seq_along(lt$rows)) {

                d <- lt$tab[k, , drop = FALSE]
                expected <- layout$n[lt$rows[[k]]]

                kk <- jj[sc$side[jj] == d$side & sc$tract[jj] == d$tract]

                if (any(!(sc$n[kk] %in% expected))) {
                    stop("Unexpected feather number outside layout: ",
                         d$side, "/", d$tract, ".", call. = FALSE)
                }

                kk <- kk[st$used[st$jRec[kk]]]

                val <- tractFeathers(sc[kk, , drop = FALSE], recID,
                                     length(expected), type, minCoverage)

                rows[[length(rows) + 1L]] <- add(d, "feathers", type, val)
            }
        }

        if (length(rows)) out[[g]] <- do.call(rbind, rows)
    }

    keep <- !vapply(out, is.null, logical(1))

    if (any(keep)) {

        out <- do.call(rbind, out[keep])

    } else {

        out <- cbind(rec[FALSE, by, drop = FALSE],
                     sc[FALSE, keys, drop = FALSE],
                     unit = character(), method = character(),
                     type = character())

        for (nm in setdiff(cols, c(keys, "unit", "method", "type",
                                   "meanCoverage", "meanProp", "sd"))) {
            out[[nm]] <- integer()
        }

        out$meanCoverage <- numeric()
        out$meanProp <- numeric()
        out$sd <- numeric()
    }

    row.names(out) <- NULL

    settings <- st$settings
    settings$method <- method
    settings$type <- if (useFeathers) type else "recorded"
    settings$layout <- layout
    settings$minCoverage <- if (useFeathers) minCoverage else NA_real_

    attr(out, "settings") <- settings
    attr(out, "strata") <- st$strata
    attr(out, "counts") <- c(st$counts, nRecordedScore = length(ir),
                            nFeatherScore = length(iff))

    class(out) <- c("moultTract", "data.frame")

    noID <- st$counts[["nRecNoID"]]

    if (noID > 0L) {
        warning(noID, " eligible capture(s) lacking individual ID excluded.",
                call. = FALSE)
    }

    out
}
