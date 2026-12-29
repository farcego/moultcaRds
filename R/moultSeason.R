##' Convert capture dates to calendar dates
##'
##' @param z Date, POSIXt or character ISO YYYY-MM-DD vector.
##' @param tz Time zone for POSIXt conversion.
##' @return Date vector. Missing dates are retained.
##' @keywords internal
moultSeasonDate <- function(z, tz) {

    if (!is.character(tz) || length(tz) != 1L || is.na(tz) ||
        !nzchar(tz) || !tz %in% c("UTC", "GMT", OlsonNames())) {
        stop("tz must be a recognised time zone.", call. = FALSE)
    }
    if (!is.null(dim(z))) stop("date must be a vector.", call. = FALSE)
    if (inherits(z, "Date")) {
        d <- z
    } else if (inherits(z, "POSIXt")) {
        d <- as.Date(as.POSIXct(z), tz = tz)
    } else if (is.character(z) || is.factor(z)) {
        z <- trimws(as.character(z))
        z[!is.na(z) & !nzchar(z)] <- NA_character_
        d <- as.Date(z, format = "%Y-%m-%d")
        invalid <- !is.na(z) & (!grepl("^[0-9]{4}-[0-9]{2}-[0-9]{2}$", z) |
                                is.na(d) | format(d, "%Y-%m-%d") != z)
        if (any(invalid)) {
            stop("Character dates must use valid YYYY-MM-DD dates.",
                 call. = FALSE)
        }
    } else {
        stop("date must contain Date, POSIXt or YYYY-MM-DD values.",
             call. = FALSE)
    }
    if (any(is.nan(as.numeric(d)) | is.infinite(as.numeric(d)))) {
        stop("Capture dates must be finite or NA.", call. = FALSE)
    }
    d
}


##' Define a standard 365-day seasonal calendar
##'
##' @param bin Character. "pentad", "decad", "month", "day" or "week".
##' @param start Month-day string (MM-DD) defining the first day of
##' the annual cycle. For month bins it must be the first of a month.
##' @return List with one row per reference day (days) and one per
##' interval (bins); calendar dates use the non-leap years 2001/2002.
##' @keywords internal
moultSeasonCal <- function(bin, start) {

    if (!is.character(start) || length(start) != 1L || is.na(start) ||
        !grepl("^[0-9]{2}-[0-9]{2}$", start)) {
        stop("start must be a valid MM-DD string, other than 02-29.",
             call. = FALSE)
    }
    d0 <- as.Date(paste0("2001-", start), format = "%Y-%m-%d")
    if (is.na(d0) || format(d0, "%m-%d") != start) {
        stop("start must be a valid MM-DD string, other than 02-29.",
             call. = FALSE)
    }
    if (bin == "month" && format(d0, "%d") != "01") {
        stop("For month bins, start must be the first day of a month.",
             call. = FALSE)
    }
    date <- seq(d0, by = "day", length.out = 365L)
    day <- seq_len(365L)
    b <- if (bin == "month") {
        match(format(date, "%Y-%m"), unique(format(date, "%Y-%m")))
    } else {
        width <- switch(bin, pentad = 5L, decad = 10L, day = 1L, week = 7L)
        (day - 1L) %/% width + 1L
    }
    days <- data.frame(md = format(date, "%m-%d"), day = day,
                       bin = as.integer(b), stringsAsFactors = FALSE)
    j <- split(day, b)
    first <- vapply(j, min, integer(1))
    last <- vapply(j, max, integer(1))
    mid <- (first + last) / 2
    bins <- data.frame(bin = seq_along(j), dayFrom = unname(first),
                       dayTo = unname(last), dayMid = unname(mid),
                       from = format(date[first], "%m-%d"),
                       to = format(date[last], "%m-%d"),
                       mid = format(date[floor(mid)], "%m-%d"),
                       stringsAsFactors = FALSE)
    list(days = days, bins = bins, start = start, bin = bin)
}


##' Assign calendar dates to seasonal bins and cycle years
##'
##' @param d Date vector.
##' @param cal Calendar returned by moultSeasonCal().
##' @return Data frame of cycleYear and bin; missing dates give NA.
##' @details February 29 is assigned to the same calendar position
##' as February 28. Cycle year denotes the year of the cycle start.
##' @keywords internal
moultSeasonIndex <- function(d, cal) {

    md <- format(d, "%m-%d")
    md[!is.na(md) & md == "02-29"] <- "02-28"
    j <- match(md, cal$days$md)
    year <- as.integer(format(d, "%Y"))
    cycleYear <- as.integer(year - (md < cal$start))
    data.frame(cycleYear = cycleYear, bin = cal$days$bin[j])
}


##' Summarise exact counts within one seasonal interval
##'
##' @param v Vector of exact replacement or retention counts.
##' @param present Number of applicable feathers per unit.
##' @param cycleYear Cycle year per unit.
##' @param probs Lower and upper individual quantile probabilities.
##' @return One-row data frame of sample sizes, descriptive statistics
##' and proportions at the none/any/all endpoints.
##' @keywords internal
moultSeasonStat <- function(v, present, cycleYear, probs) {

    ok <- !is.na(v)
    n <- sum(ok)
    val <- v[ok]
    frac <- val / present[ok]
    q <- function(z) {
        if (length(z)) stats::quantile(z, probs = probs, names = FALSE,
                                      type = 7L) else rep(NA_real_, 2L)
    }
    qn <- q(val)
    qp <- q(frac)
    data.frame(nUnit = length(v), nExact = n,
               nIncomplete = sum(!ok & present > 0L),
               nAbsent = sum(present == 0L),
               nCycles = length(unique(cycleYear)),
               nCyclesExact = length(unique(cycleYear[ok])),
               meanN = if (n) mean(val) else NA_real_,
               sdN = if (n > 1L) stats::sd(val) else NA_real_,
               qLoN = qn[1L], qHiN = qn[2L],
               meanProp = if (n) mean(frac) else NA_real_,
               qLoProp = qp[1L], qHiProp = qp[2L],
               pNone = if (n) mean(val == 0L) else NA_real_,
               pAny = if (n) mean(val > 0L) else NA_real_,
               pAll = if (n) mean(val == present[ok]) else NA_real_)
}


##' Describe seasonal variation in observed moult extent
##'
##' Group exact individual feather counts by seasonal date interval
##' and calculate the mean, empirical quantiles, extent class
##' frequencies and probabilities of none, some or all feathers
##' having the selected outcome. Non-active cards are selected by
##' default; this is NOT an estimate of active moult progression.
##'
##' @param x Decoded moult object (not a moultN summary); the original
##' capture metadata are needed for seasonal grouping.
##' @param date Name or position of the capture date column. Accepts
##' Date, POSIXt or ISO YYYY-MM-DD strings. Missing dates are excluded
##' before capture selection; invalid non-missing dates are errors.
##' @param bin Character. "pentad" (5 days), "decad" (10 days),
##' "month", "day" or "week" (7 days). With start = "01-01",
##' pentads and decads follow the calendar in Jenni and Winkler
##' (2020, Table 5, p. 101). The final fixed-width bin may be shorter.
##' @param start String MM-DD. Start of the annual seasonal cycle;
##' default "01-01". For months, use the first day of a month.
##' @param pool Logical. TRUE pools seasonal bins across cycle years;
##' FALSE retains the cycle year as a grouping variable.
##' @param by,id,type,side,period,active,recap,tract,layout See
##' \code{moultN()}. Default active = FALSE and type = completed.
##' @param time Optional chronological column for first/last recapture
##' selection. If recap is not error and time is NULL, use the capture
##' date column (including time of day when it is POSIXt).
##' @param target Character. "moult" for the selected replacement
##' outcome or "retained" for identified retention relative to the
##' reference episode (not necessarily juvenile retention).
##' @param probs Length-two increasing numeric vector of quantile
##' probabilities, default c(0.1, 0.9). These describe variation
##' among individuals, NOT confidence intervals for the mean.
##' @param full Logical. Include the entire seasonal calendar for
##' each represented stratum (TRUE), or all bins from its first to
##' last selected observations, including gaps (FALSE, default).
##' @param tz Time zone used when converting POSIXt capture times to
##' dates. Default UTC; set to the study's local time zone if needed.
##'
##' @return Object of class moultSeason, a list with:
##' \describe{
##'   \item{summary}{One row per stratum and seasonal bin, with
##'   cycleYear (NA if pooled), bin, dayFrom/dayTo/dayMid, from/to/mid
##'   month-day labels, nUnit, nExact, nIncomplete, nAbsent, nCycles,
##'   nCyclesExact, meanN, sdN, qLoN/qHiN, meanProp and qLoProp/qHiProp,
##'   pNone, pAny and pAll. The fraction statistics use each unit's own
##'   applicable denominator. Empty bins have zero sample counts and
##'   NA statistics.}
##'   \item{freq}{Exact count frequencies by bin and count k, with
##'   freq, prop (NA when no exact units), and nUnit/nExact. Classes
##'   run from zero to the maximum applicable count in the stratum.}
##'   \item{calendar}{The interval definitions.}
##'   \item{settings}{Grouping, selection and season definitions.}
##'   \item{counts}{Capture selection and missing-date diagnostics.}
##'   \item{strata}{Original capture selection by cycle year and bin,
##'   including eligible strata with no selected captures. See moultStrata().}
##' }
##'
##' @details
##' A standard 365-day calendar is used across years. February 29
##' shares the position of February 28, so it increases the number
##' of real calendar days in that interval in leap years. Fixed-width
##' bins are anchored to start, not reset at month boundaries.
##' Cycle year denotes the year of the cycle start (e.g. January 2027
##' belongs to cycle year 2026 if start = "07-01").
##'
##' Whole-card recapture selection is performed separately within
##' each cycle year, seasonal bin and metadata stratum, even when
##' years are subsequently pooled. The same bird can contribute to
##' multiple bins or cycle years, so strata need not be independent.
##' If id is NULL, the statistical unit is a capture. When years are
##' pooled, statistics give equal weight to selected units, not equal
##' weight to cycle years. Period, activity and sides remain separate.
##'
##' Unknown or partially examined tracts are not extrapolated. All
##' descriptive estimates, including pAny and pAll, use exact counts.
##' The pNone and pAll endpoints use each unit's applicable denominator,
##' so pAll is not necessarily the frequency of the maximum raw count.
##' Use appropriate species-specific layouts and group by species when
##' comparing raw counts with variable numbers of feathers. Activity
##' FALSE alone does not establish that the biological episode ended:
##' the analyst must select appropriate completed-episode records.
##' A seasonal pattern in cross-sectional observations is not evidence
##' that individuals change their completed moult extent over time.
##'
##' @references Jenni, L. & Winkler, R. (2020). Moult and Ageing of
##' European Passerines. 2nd edition. Helm, pp. 100-101.
##' @seealso \code{moultN()}, \code{moultFreq()}, \code{moultRel()}
##' @export
moultSeason <- function(x, date = "date",
                        bin = c("pentad", "decad", "month", "day", "week"),
                        start = "01-01", pool = TRUE,
                        by = character(), id = NULL,
                        type = c("completed", "started"), side = NULL,
                        period = NULL, active = FALSE,
                        recap = c("error", "first", "last"), time = NULL,
                        tract = NULL, layout = NULL,
                        target = c("moult", "retained"),
                        probs = c(.1, .9), full = FALSE, tz = "UTC") {

    bin <- match.arg(bin)
    target <- match.arg(target)
    type <- match.arg(type)
    recap <- match.arg(recap)
    if (!is.logical(pool) || length(pool) != 1L || is.na(pool) ||
        !is.logical(full) || length(full) != 1L || is.na(full)) {
        stop("pool and full must be TRUE or FALSE.", call. = FALSE)
    }
    if (!is.numeric(probs) || is.complex(probs) || length(probs) != 2L ||
        any(!is.finite(probs)) || probs[1L] < 0 || probs[2L] > 1 ||
        probs[1L] >= probs[2L]) {
        stop("probs must be two increasing probabilities in [0,1].",
             call. = FALSE)
    }
    if (!inherits(x, "moult") || !is.list(x$decode)) {
        stop("Supply a decoded moult object; capture dates are required.",
             call. = FALSE)
    }
    checkMoult(x, fail = TRUE)
    cal <- moultSeasonCal(bin, start)
    rec <- x$rec
    j <- moultCol(rec, date)
    if (length(j) != 1L) stop("date must select one capture column.", call. = FALSE)
    dateName <- names(rec)[j]
    d <- moultSeasonDate(rec[[j]], tz)
    if (length(d) != nrow(rec)) stop("Invalid capture dates.", call. = FALSE)
    ind <- moultSeasonIndex(d, cal)

    ## The temporary metadata columns are added to a local copy.
    tmp <- c(".mSeasonYear", ".mSeasonBin", ".mSeasonDate")
    reserved <- c(names(cal$bins), "cycleYear", "nCycles", "nCyclesExact",
                  "nUnit", "nExact", "nIncomplete", "nAbsent", "meanN", "sdN",
                  "qLoN", "qHiN", "meanProp", "qLoProp", "qHiProp",
                  "pNone", "pAny", "pAll", "target", "k", "freq", "prop", tmp)
    if (any(tmp %in% names(rec))) {
        stop("Temporary season metadata names already exist in rec.", call. = FALSE)
    }
    if (!is.character(by) || anyNA(by) || any(!nzchar(by)) ||
        anyDuplicated(by) || any(!by %in% names(rec)) ||
        any(by %in% c(reserved, dateName))) {
        stop("by must contain distinct non-date, non-reserved metadata columns.",
             call. = FALSE)
    }
    ## Preserve one selection per individual within cycle-year and
    ## bin even when the final output pools those years.
    x$rec[[tmp[1L]]] <- ind$cycleYear
    x$rec[[tmp[2L]]] <- ind$bin
    x$rec[[tmp[3L]]] <- d
    if (recap != "error" && is.null(time)) {
        time <- if (inherits(rec[[j]], c("Date", "POSIXt"))) dateName else tmp[3L]
    }
    validDate <- !is.na(d)
    x$rec <- x$rec[validDate, , drop = FALSE]
    x$scores <- x$scores[x$scores$recID %in% x$rec$recID, , drop = FALSE]

    n <- moultN(x, by = c(by, tmp[1:2]), id = id, type = type,
                side = side, period = period, active = active,
                recap = recap, time = time, tract = tract, layout = layout)
    st <- attr(n, "settings", exact = TRUE)
    strata <- moultStrata(n)
    names(strata)[match(tmp[1:2], names(strata))] <- c("cycleYear", "bin")
    val <- moultNGroup(n, target)$val
    cy <- n[[tmp[1L]]]
    b <- n[[tmp[2L]]]
    n$cycleYear <- if (pool) rep(NA_integer_, nrow(n)) else cy
    keys <- c(unique(c(by, "period", "active")), "side", "tract", "unit",
              "type", "cycleYear")
    grp <- extGroups(n[keys])

    ans <- freq <- vector("list", length(grp$rows))
    for (g in seq_along(grp$rows)) {
        jj <- grp$rows[[g]]
        bins <- if (full) cal$bins$bin else seq.int(min(b[jj]), max(b[jj]))
        k <- seq.int(0L, max(n$nPresent[jj]))
        parts <- split(jj, factor(b[jj], levels = bins))
        stats <- lapply(parts, function(ii) {
            moultSeasonStat(val[ii], n$nPresent[ii], cy[ii], probs)
        })
        stats <- do.call(rbind, stats)
        rows <- cbind(grp$tab[rep(g, length(bins)), , drop = FALSE],
                      target = target, cal$bins[bins, , drop = FALSE], stats)
        ans[[g]] <- rows
        ft <- lapply(seq_along(parts), function(i) {
            ii <- parts[[i]]
            v <- val[ii][!is.na(val[ii])]
            nk <- length(v)
            count <- tabulate(v + 1L, nbins = length(k))
            cbind(rows[rep(i, length(k)), c(keys, "target", names(cal$bins),
                                          "nUnit", "nExact"), drop = FALSE],
                  data.frame(k = k, freq = count,
                             prop = if (nk) count / nk else rep(NA_real_, length(k))))
        })
        freq[[g]] <- do.call(rbind, ft)
    }
    if (length(ans)) {
        ans <- do.call(rbind, ans)
        freq <- do.call(rbind, freq)
    } else {
        ans <- cbind(grp$tab, data.frame(target = character()),
                     cal$bins[FALSE, , drop = FALSE],
                     moultSeasonStat(numeric(), integer(), integer(), probs)[FALSE, ])
        freq <- cbind(ans[c(keys, "target", names(cal$bins), "nUnit", "nExact")],
                      data.frame(k = integer(), freq = integer(), prop = numeric()))
    }
    row.names(ans) <- row.names(freq) <- NULL
    attr(ans, "strata") <- attr(freq, "strata") <- strata
    settings <- list(by = unique(c(by, "period", "active")), keys = keys,
                     date = dateName, bin = bin, start = start, pool = pool,
                     target = target, probs = probs, full = full, tz = tz,
                     type = type, countSettings = st)
    counts <- c(nRecInput = nrow(rec), nDateMissing = sum(!validDate),
                attr(n, "counts", exact = TRUE))
    if (any(!validDate)) {
        warning(sum(!validDate), " capture(s) lacking date excluded before selection.",
                call. = FALSE)
    }
    structure(list(summary = ans, freq = freq, calendar = cal$bins,
                   strata = strata, settings = settings, counts = counts),
              class = "moultSeason")
}


##' Extract seasonal summaries
##'
##' @param object Object returned by \code{moultSeason()}.
##' @param ... Unused.
##' @return Seasonal descriptive statistics data frame.
##' @export
summary.moultSeason <- function(object, ...) object$summary


##' Print the seasonal moult summary
##'
##' @param x Object returned by \code{moultSeason()}.
##' @param ... Arguments passed to print.data.frame().
##' @return Invisibly returns x.
##' @export
print.moultSeason <- function(x, ...) {
    cat("Seasonal moult extent (", x$settings$bin, "; ",
        if (x$settings$pool) "pooled cycle years" else "separate cycle years",
        ")\n", sep = "")
    print(x$summary, ...)
    invisible(x)
}


##' Draw an individual seasonal extent panel
##'
##' @param d Seasonal summary rows for a panel.
##' @param f Seasonal frequency rows for that panel.
##' @param label Panel label.
##' @param type Plot style: mean, freq, any, none or all.
##' @param scale Scale for mean plot: count or prop.
##' @param xmax,xmin Common x-axis limits in seasonal days.
##' @param ymax Common upper y-axis limit.
##' @param tick Data frame of selected seasonal calendar intervals.
##' @param col Colour used for points and mean lines.
##' @param showN Show exact-sample sizes for labelled bins.
##' @param row,column Panel indices of outer layout.
##' @return Invisible NULL; draws to the current graphics device.
##' @keywords internal
moultSeasonPanel <- function(d, f, label, type, scale, xmin, xmax,
                             ymax, tick, col, showN, row, column) {

    grid::pushViewport(grid::viewport(layout.pos.row = row,
                                      layout.pos.col = column))
    on.exit(grid::popViewport())
    grid::grid.text(label, y = .96, gp = grid::gpar(cex = .76))
    grid::grid.text(paste0("N = ", sum(d$nExact), "/", sum(d$nUnit), " exact"),
                    y = .89, gp = grid::gpar(cex = .68))
    ylim <- if (type == "freq") c(-.5, ymax + .5) else c(0, ymax)
    grid::pushViewport(grid::viewport(x = .54, y = .45, width = .77,
                                      height = .61, xscale = c(xmin, xmax),
                                      yscale = ylim))
    on.exit(grid::popViewport(), add = TRUE, after = FALSE)
    grid::grid.rect(gp = grid::gpar(fill = NA, col = "grey75"))

    if (type == "freq") {
        good <- !is.na(f$prop)
        ## Rectangles encode exact count frequencies, with the same
        ## white = zero and black = one convention as wing cards.
        if (any(good)) {
            grid::grid.rect(x = f$dayMid[good], y = f$k[good],
                            width = f$dayTo[good] - f$dayFrom[good] + 1,
                            height = 1, default.units = "native",
                            gp = grid::gpar(fill = grDevices::gray(1 - f$prop[good]),
                                            col = "grey85", lwd = .4))
        }
        if (any(!good)) {
            grid::grid.rect(x = f$dayMid[!good], y = f$k[!good],
                            width = f$dayTo[!good] - f$dayFrom[!good] + 1,
                            height = 1, default.units = "native",
                            gp = grid::gpar(fill = NA, col = "grey65", lty = 2))
        }
    } else {
        if (type == "mean") {
            y <- if (scale == "count") d$meanN else d$meanProp
            lo <- if (scale == "count") d$qLoN else d$qLoProp
            hi <- if (scale == "count") d$qHiN else d$qHiProp
            ok <- !is.na(lo) & !is.na(hi)
            if (any(ok)) {
                grid::grid.segments(x0 = d$dayMid[ok], x1 = d$dayMid[ok],
                                    y0 = lo[ok], y1 = hi[ok],
                                    default.units = "native",
                                    gp = grid::gpar(col = "grey55", lwd = 1.4))
            }
        } else {
            y <- d[[switch(type, any = "pAny", none = "pNone", all = "pAll")]]
        }
        ok <- !is.na(y)
        ## Join only consecutive estimable bins; never bridge missing
        ## observations or imply a trajectory for individual birds.
        i <- which(diff(d$bin) == 1L & utils::head(ok, -1L) & utils::tail(ok, -1L))
        if (length(i)) {
            grid::grid.segments(x0 = d$dayMid[i], x1 = d$dayMid[i + 1L],
                                y0 = y[i], y1 = y[i + 1L],
                                default.units = "native", gp = grid::gpar(col = col))
        }
        if (any(ok)) {
            grid::grid.points(x = d$dayMid[ok], y = y[ok], pch = 16,
                              size = grid::unit(1.7, "mm"),
                              default.units = "native", gp = grid::gpar(col = col))
        }
    }
    if (!any(d$nExact > 0L)) {
        grid::grid.text("No exact counts", gp = grid::gpar(cex = .8))
    }
    grid::grid.xaxis(at = tick$dayMid, label = tick$mid,
                     gp = grid::gpar(cex = .65))
    percent <- type %in% c("any", "none", "all") ||
        (type == "mean" && scale == "prop")
    yt <- if (percent) seq(0, 1, .25) else pretty(c(0, ymax), n = 5L)
    yt <- unique(yt[yt >= 0 & yt <= ymax])
    if (type == "freq") {
        yt <- unique(as.integer(round(yt)))
    }
    grid::grid.yaxis(at = yt,
                     label = if (percent) paste0(100 * yt, "%") else
                         format(yt, trim = TRUE), gp = grid::gpar(cex = .65))
    if (showN) {
        j <- match(tick$bin, d$bin)
        z <- d$nExact[j]
        z[is.na(j)] <- 0L
        grid::grid.text(as.character(z), x = tick$dayMid,
                        y = grid::unit(1, "npc") + grid::unit(.35, "lines"),
                        default.units = "native", gp = grid::gpar(cex = .62))
    }
    invisible(NULL)
}


##' Plot seasonal variation in moult extent
##'
##' @param x Object returned by \code{moultSeason()}.
##' @param ... Unused.
##' @param type Character. "mean" shows means and empirical quantile
##' ranges, "freq" shows a count-by-date frequency heatmap, and
##' "any", "none", "all" show the exact-count endpoint probabilities.
##' @param scale Character. For mean plots, "count" uses feather
##' counts and "prop" uses per-unit fractions of applicable feathers.
##' @param ncol Number of panels per row, or NULL for automatic layout.
##' @param col Colour of points and lines (not the frequency palette).
##' @param showN Logical. Show number of exact units above labelled bins.
##' @param newpage Logical. Start a new grid page.
##' @return Invisibly returns the input object.
##' @export
plot.moultSeason <- function(x, ..., type = c("mean", "freq", "any", "none", "all"),
                             scale = c("count", "prop"), ncol = NULL,
                             col = "grey25", showN = TRUE, newpage = TRUE) {

    type <- match.arg(type)
    scale <- match.arg(scale)
    if (!inherits(x, "moultSeason") || !is.list(x$settings) ||
        !is.data.frame(x$summary) || !is.data.frame(x$freq)) {
        stop("Expected a moultSeason object.", call. = FALSE)
    }
    if (!is.logical(showN) || length(showN) != 1L || is.na(showN) ||
        !is.logical(newpage) || length(newpage) != 1L || is.na(newpage)) {
        stop("showN and newpage must be TRUE or FALSE.", call. = FALSE)
    }
    if (!is.null(ncol) && (!is.numeric(ncol) || is.complex(ncol) ||
        length(ncol) != 1L || !is.finite(ncol) || ncol < 1L ||
        ncol != floor(ncol))) {
        stop("ncol must be a positive integer.", call. = FALSE)
    }
    st <- x$settings
    d <- x$summary
    f <- x$freq
    keys <- st$keys
    grp <- extGroups(d[keys])
    np <- nrow(grp$tab)
    if (newpage) grid::grid.newpage()
    if (!np) {
        grid::grid.text("No selected seasonal observations")
        return(invisible(x))
    }
    ## Match summary and frequency strata by their grouping values,
    ## not their row order; group NA values remain valid strata.
    both <- rbind(d[keys], f[keys])
    fg <- extGroups(both)
    map <- integer(nrow(both))
    for (i in seq_along(fg$rows)) map[fg$rows[[i]]] <- i
    nc <- if (is.null(ncol)) min(2L, np) else as.integer(min(ncol, np))
    nr <- ceiling(np / nc)
    xmin <- min(d$dayFrom) - .5
    xmax <- max(d$dayTo) + .5
    tick <- x$calendar[x$calendar$dayMid >= xmin & x$calendar$dayMid <= xmax, , drop = FALSE]
    if (nrow(tick) > 8L) {
        tick <- tick[unique(round(seq(1, nrow(tick), length.out = 7))), , drop = FALSE]
    }
    ymax <- if (type == "freq") max(f$k) else
        if (type != "mean" || scale == "prop") 1 else max(1, max(f$k))
    grid::pushViewport(grid::viewport(layout = grid::grid.layout(
        nr + 2L, nc, heights = grid::unit.c(grid::unit(1.6, "lines"),
                         grid::unit(rep(1, nr), "null"), grid::unit(2.2, "lines")))))
    on.exit(grid::popViewport())
    what <- if (st$target == "retained") "retained" else
        if (st$type == "started") "started" else "renewed"
    title <- if (type == "mean") {
        paste0("Mean ", if (scale == "count") "number" else "proportion",
               " of feathers ", what, " (", 100 * st$probs[1L], "-",
               100 * st$probs[2L], "th percentiles)")
    } else if (type == "freq") paste0("Frequency by number of feathers ", what) else
        paste0("% of units with ", type, " feathers ", what)
    grid::grid.text(title, vp = grid::viewport(layout.pos.row = 1L,
                    layout.pos.col = c(1L, nc)), gp = grid::gpar(cex = .82))
    for (i in seq_len(np)) {
        j <- grp$rows[[i]]
        z <- d[j, , drop = FALSE]
        z <- z[order(z$bin), , drop = FALSE]
        ff <- f[map[nrow(d) + seq_len(nrow(f))] == map[j[1L]], , drop = FALSE]
        ## If users remove summary rows, do not draw unmatched bins.
        ff <- ff[ff$bin %in% z$bin, , drop = FALSE]
        labs <- c(st$by, "side", "tract", if (!st$pool) "cycleYear")
        label <- paste(paste(labs, vapply(z[labs], function(v)
            as.character(v[1L]), character(1)), sep = "="), collapse = " | ")
        moultSeasonPanel(z, ff, label, type, scale, xmin, xmax, ymax,
                         tick, col, showN, row = (i - 1L) %/% nc + 2L,
                         column = (i - 1L) %% nc + 1L)
    }
    foot <- paste0("Seasonal date (MM-DD) | cycle starts ", st$start,
                   if (showN) " | N above labelled bins" else "",
                   if (type == "freq") "\nWhite = 0%; black = 100%; dashed = NA" else "")
    grid::grid.text(foot, vp = grid::viewport(layout.pos.row = nr + 2L,
                    layout.pos.col = c(1L, nc)), gp = grid::gpar(cex = .74))
    invisible(x)
}
