##' Count classified feather outcomes within one tract
##'
##' @param sc Decoded individual feather observations for a tract.
##' @param recID Character vector of selected capture keys.
##' @param nFea Number of expected feather positions in the layout.
##' @param type Binary outcome to count: completed or started.
##' @return One row of counts per selected capture, including
##' logical bounds and exact counts where all applicable positions
##' are classified.
##' @keywords internal
moultNCount <- function(sc, recID, nFea, type) {

    n <- length(recID)
    j <- match(sc$recID, recID)
    z <- sc[[type]]

    nSeen <- tabulate(j, nbins = n)
    nAbs <- tabulate(j[sc$status == "absent"], nbins = n)
    nKnown <- tabulate(j[!is.na(z)], nbins = n)
    nMoult <- tabulate(j[z %in% TRUE], nbins = n)
    nRet <- tabulate(j[sc$started %in% FALSE], nbins = n)
    growth <- moultGrowing(sc)
    nGrowing <- tabulate(j[growth], nbins = n)
    nGrowingRef <- tabulate(j[growth & sc$started %in% TRUE &
                               sc$completed %in% FALSE], nbins = n)
    nPresent <- nFea - nAbs
    nUnknown <- nPresent - nKnown
    nNotMoult <- nKnown - nMoult

    ## Bounds describe possible counts, not confidence intervals.
    applicable <- nPresent > 0L
    exact <- applicable & nUnknown == 0L
    coverage <- rep(NA_real_, n)
    coverage[applicable] <- nKnown[applicable] / nPresent[applicable]

    nMin <- nMoult
    nMax <- nMoult + nUnknown
    nMin[!applicable] <- nMax[!applicable] <- NA_integer_
    nExact <- rep(NA_integer_, n)
    nExact[exact] <- nMoult[exact]

    ## Retention means known not to have started replacement. A
    ## growing feather is NOT retained, even for type = completed.
    retKnown <- tabulate(j[!is.na(sc$started)], nbins = n)
    nRetMin <- nRet
    nRetMax <- nRet + nPresent - retKnown
    nRetMin[!applicable] <- nRetMax[!applicable] <- NA_integer_
    nRetExact <- rep(NA_integer_, n)
    ok <- applicable & retKnown == nPresent
    nRetExact[ok] <- nRet[ok]

    data.frame(nFea = rep(as.integer(nFea), n),
               nPresent = as.integer(nPresent), nKnown = nKnown,
               nMoult = nMoult, nNotMoult = nNotMoult,
               nRet = nRet, nGrowing = nGrowing, nGrowingRef = nGrowingRef,
               nAbsent = nAbs, nUnknown = as.integer(nUnknown),
               nNoScore = as.integer(nFea - nSeen),
               nMin = as.integer(nMin), nMax = as.integer(nMax),
               nExact = nExact, nRetMin = as.integer(nRetMin),
               nRetMax = as.integer(nRetMax), nRetExact = nRetExact,
               coverage = coverage)
}


##' Calculate individual feather counts by tract
##'
##' Count replacement outcomes within each tract, separately for
##' each selected capture and side. Unknown feather outcomes yield
##' bounds rather than extrapolated counts.
##'
##' @param x Object of class moult, processed with \code{moultDecode()}.
##' @param by,id,side,period,recap,time Grouping, filtering and
##' capture selection as in \code{moultExt()}. Reference period and
##' activity are always included in the strata.
##' @param type Character. "completed" counts fully renewed feathers;
##' "started" also counts growing or shed feathers. Retained feathers
##' are identified separately as feathers whose replacement has not
##' started in the reference episode, regardless of type.
##' @param active Activity filter as in \code{moultExt()}. Default
##' FALSE selects non-active cards; NULL retains all activity strata.
##' Non-active status alone does not establish that the episode ended.
##' @param tract Optional character vector of tract identifiers.
##' NULL retains all individually scored layout tracts.
##' Requested tracts must occur in the full expected feather layout.
##' @param layout Data frame of expected side, tract and n keys, or
##' NULL to use the individually scored positions of x$map. Required
##' for long-format data without a map. The layout must cover every
##' expected position of each selected tract. Explicit absent score
##' rows can describe anatomical variation among individuals or sides.
##'
##' @return Data frame of class moultN with one row per selected
##' capture, side and tract, including grouping variables, recID,
##' indID (NA when id is NULL), unit, type, and:
##' \itemize{
##'   \item nFea, nPresent: expected layout positions and applicable
##'   positions after removing explicitly anatomically absent ones.
##'   \item nKnown, nUnknown: classifiable and unresolved applicable
##'   positions for the requested outcome.
##'   \item nMoult, nNotMoult: identified positive and negative outcomes.
##'   \item nRet: feathers known not to have started replacement in
##'   the reference episode, independently of type.
##'   \item nGrowing: observed and decoded growing, shed or sheathed
##'   feathers, irrespective of reference period.
##'   \item nGrowingRef: subset of nGrowing classified as initiated
##'   but not fully renewed in the reference episode. For completed
##'   counts, nKnown = nMoult + nRet + nGrowingRef; the physical
##'   count nGrowing can be larger if the reference period is missing.
##'   \item nAbsent, nNoScore: explicitly absent positions and expected
##'   positions lacking a categorical feather score row.
##'   \item nMin, nMax: lower and upper possible values of the number
##'   of feathers with the requested replacement outcome.
##'   \item nRetMin, nRetMax: analogous bounds for retention.
##'   \item nExact, nRetExact: exact replacement and retention counts,
##'   respectively, or NA if not all applicable positions can be classified.
##'   \item coverage: nKnown / nPresent.
##' }
##' Settings and capture diagnostics are retained as attributes.
##'
##' @details
##' The anatomical denominator comes from the expected layout,
##' never the subset of feather positions observed in an individual.
##' A position without a row, with missing or unexamined status, or
##' with an unresolved code is unknown, not retained. Explicit
##' anatomical absence removes it from the applicable denominator.
##' For an entirely absent tract the bounds, exact counts and coverage
##' are NA. If no positions can be classified but the tract has
##' applicable positions, the bounds are 0 and nPresent, not estimates.
##'
##' Whole-tract percentage and proportion scores cannot determine
##' individual feather counts and are not used. If a selected tract
##' has an observed categorical feather key outside the layout, an
##' error is raised. Other tracts outside an explicit layout are not
##' included. With heterogeneous species, provide an appropriate
##' layout per analysis, or a common superset together with explicitly
##' absent positions and group by species. Missing is not absent.
##'
##' The counts describe classification relative to the reference
##' episode at observation, not necessarily eventual moult completion.
##' In particular, nNotMoult for type = "completed" can include growing
##' feathers; it is not nRet. The latter is not necessarily the number
##' of juvenile feathers retained. Use age/cycle/episode information
##' to define biologically appropriate subsets. Recaptures are selected
##' at the whole-card level, before counting feathers; sides are not
##' pooled. Decode fields are refreshed using the stored dictionary.
##'
##' @seealso \code{moultExt()}, \code{moultTract()}, \code{moultFreq()},
##' \code{moultStrata()} for capture selection by eligible stratum.
##' @export
moultN <- function(x, by = character(), id = NULL,
                   type = c("completed", "started"), side = NULL,
                   period = NULL, active = FALSE,
                   recap = c("error", "first", "last"), time = NULL,
                   tract = NULL, layout = NULL) {

    type <- match.arg(type)
    recap <- match.arg(recap)

    if (!is.list(x) || !is.list(x$decode) ||
        is.null(x$decode$dictionary) || is.null(x$decode$assumeNonActive)) {
        stop("Use moultDecode() before moultN().", call. = FALSE)
    }


    x <- moultDecode(x, dict = x$decode$dictionary,
                     assumeNonActive = x$decode$assumeNonActive)
    layout <- tractLayout(x, layout)
    tract <- chkTract(tract, layout)
    layoutAll <- layout

    cols <- c("side", "tract", "indID", "unit", "type", "nFea",
              "nPresent", "nKnown", "nMoult", "nNotMoult", "nRet",
              "nGrowing", "nGrowingRef", "nAbsent", "nUnknown", "nNoScore", "nMin",
              "nMax", "nExact", "nRetMin", "nRetMax", "nRetExact", "coverage")
    ## Reserve summary fields too, so subsequent summary tables
    ## never overwrite a user-supplied grouping column.
    reserved <- unique(c(cols, "target", "k", "freq", "prop", "nUnit",
                         "nIncomplete", "meanN", "sd", "min", "max",
                         "mode", "pNone", "pAll"))
    st <- extSetup(x, by, id, side, period, active, recap, time, reserved)

    rec <- st$rec
    sc <- st$sc
    grp <- st$grp
    by <- st$settings$by
    unit <- st$settings$unit

    if (!is.null(side)) layout <- layout[layout$side %in% side, , drop = FALSE]
    if (!is.null(tract)) layout <- layout[layout$tract %in% tract, , drop = FALSE]

    keys <- c("side", "tract")
    lt <- extGroups(layout[keys])
    feather <- sc$measure == "state" & !is.na(sc$n) &
        !(sc$scale %in% c("prop", "pct"))
    take <- which(st$inRec & st$inSide & feather)
    if (!is.null(tract)) take <- take[sc$tract[take] %in% tract]

    ## Match tracts independently of their feather numbering and
    ## the drawing geometry. Check all eligible cards, including
    ## cards not retained by the recapture selection rule.
    parts <- vector("list", nrow(lt$tab))
    for (k in seq_along(lt$rows)) {
        d <- lt$tab[k, , drop = FALSE]
        kk <- take[sc$side[take] == d$side & sc$tract[take] == d$tract]
        expected <- layout$n[lt$rows[[k]]]
        if (any(!(sc$n[kk] %in% expected))) {
            stop("Unexpected feather number outside layout: ",
                 d$side, "/", d$tract, ".", call. = FALSE)
        }
        kk <- kk[st$used[st$jRec[kk]]]
        parts[[k]] <- split(kk, factor(st$gRec[st$jRec[kk]],
                                      levels = seq_along(grp$rows)))
    }

    out <- vector("list", length(grp$rows))
    for (g in seq_along(grp$rows)) {
        sel <- st$selected[[g]]
        if (!length(sel) || !nrow(lt$tab)) next
        n <- length(sel)
        recID <- rec$recID[sel]
        indID <- if (is.null(st$ids)) rep(NA_character_, n) else st$ids[sel]
        rows <- vector("list", nrow(lt$tab))

        for (k in seq_along(lt$rows)) {
            val <- moultNCount(sc[parts[[k]][[g]], , drop = FALSE], recID,
                               length(lt$rows[[k]]), type)
            rows[[k]] <- cbind(rec[sel, by, drop = FALSE],
                               data.frame(recID = recID, indID = indID,
                                          unit = unit, type = type,
                                          stringsAsFactors = FALSE),
                               lt$tab[rep(k, n), , drop = FALSE], val)
        }
        out[[g]] <- do.call(rbind, rows)
    }

    keep <- !vapply(out, is.null, logical(1))
    if (any(keep)) {
        out <- do.call(rbind, out[keep])
    } else {
        out <- cbind(rec[FALSE, by, drop = FALSE],
                     data.frame(recID = character(), indID = character(),
                                unit = character(), type = character()),
                     layout[FALSE, keys, drop = FALSE],
                     moultNCount(sc[FALSE, , drop = FALSE], character(),
                                 0L, type))
    }
    row.names(out) <- NULL
    settings <- st$settings
    settings$type <- type
    settings$tract <- tract
    settings$layout <- layout
    settings$layoutAll <- layoutAll
    attr(out, "settings") <- settings
    attr(out, "strata") <- st$strata
    attr(out, "counts") <- c(st$counts, nRows = nrow(out))
    class(out) <- c("moultN", "data.frame")

    noID <- st$counts[["nRecNoID"]]
    if (noID > 0L) {
        warning(noID, " eligible capture(s) lacking individual ID excluded.",
                call. = FALSE)
    }
    out
}


##' Retrieve grouped exact count data
##'
##' @param x Object of class moultN.
##' @param target Character. "moult" or "retained".
##' @param empty Include original zero-selected strata for selected anatomy.
##' @return List containing exact counts, grouping information and
##' a vector of applicable feather counts.
##' @keywords internal
moultNGroup <- function(x, target, empty = FALSE) {

    st <- attr(x, "settings", exact = TRUE)
    keys <- c(st$by, "side", "tract", "unit", "type")
    req <- c(keys, "recID", "nExact", "nRetExact", "nPresent")
    if (!inherits(x, "moultN") || !is.data.frame(x) ||
        !is.list(st) || !is.character(st$by) ||
        anyDuplicated(names(x)) || !all(req %in% names(x))) {
        stop("Expected a moultN object from moultN().", call. = FALSE)
    }
    if (anyDuplicated(x[c(keys, "recID")])) {
        stop("Duplicate capture/tract keys in moultN object.", call. = FALSE)
    }
    present <- x$nPresent
    val <- if (target == "moult") x$nExact else x$nRetExact
    if (!is.numeric(present) || any(!is.finite(present)) ||
        any(present < 0 | present != floor(present)) ||
        !is.numeric(val) || any(is.nan(val)) ||
        any(!is.na(val) & (!is.finite(val) | val < 0 | val != floor(val) |
                           val > present | present == 0))) {
        stop("Invalid exact counts in moultN object.", call. = FALSE)
    }
    if (!is.logical(empty) || length(empty) != 1L || is.na(empty)) {
        stop("empty must be TRUE or FALSE.", call. = FALSE)
    }
    grp <- extGroups(x[keys])
    if (empty) {
        ly <- unique(st$layout[c("side", "tract")])
        grid <- extZeroGrid(moultStrata(x), st$by, ly,
                            list(type = st$type))
        grp <- extAddGroups(grp, grid)
    }
    list(groups = grp, val = val, present = present, keys = keys)
}


##' Summarise exact individual counts by group
##'
##' @param object Object returned by \code{moultN()}.
##' @param target Character. "moult" summarises the specified replacement
##' outcome; "retained" summarises feathers known not to have started
##' replacement in the reference episode.
##' @param ... Unused.
##' @param empty Logical. Include original eligible strata with no
##' selected individuals or captures, crossed with the selected anatomy.
##' Default FALSE summarises only units in object (safe after subsetting).
##' @return Data frame with counts of selected, exactly classifiable,
##' incompletely classifiable and anatomically absent units; mean,
##' standard deviation, range, modes (comma-separated in ties), and
##' proportions with none or all applicable feathers having the target
##' outcome. Statistics use exact counts only; no usable units return NA.
##' @export
summary.moultN <- function(object, ..., target = c("moult", "retained"),
                           empty = FALSE) {

    target <- match.arg(target)
    z <- moultNGroup(object, target, empty)
    grp <- z$groups
    ans <- lapply(seq_along(grp$rows), function(g) {
        j <- grp$rows[[g]]
        k <- !is.na(z$val[j])
        v <- z$val[j][k]
        n <- length(v)
        p <- z$present[j]
        mode <- if (n) {
            tb <- table(v)
            paste(names(tb)[tb == max(tb)], collapse = ", ")
        } else NA_character_
        cbind(grp$tab[g, , drop = FALSE], target = target,
              data.frame(nUnit = length(j), nExact = n,
                         nIncomplete = sum(!k & p > 0L),
                         nAbsent = sum(p == 0L),
                         meanN = if (n) mean(v) else NA_real_,
                         sd = if (n > 1L) stats::sd(v) else NA_real_,
                         min = if (n) min(v) else NA_real_,
                         max = if (n) max(v) else NA_real_, mode = mode,
                         pNone = if (n) mean(v == 0L) else NA_real_,
                         pAll = if (n) mean(v == p[k]) else NA_real_,
                         stringsAsFactors = FALSE))
    })
    if (length(ans)) {
        ans <- do.call(rbind, ans)
    } else {
        ans <- cbind(grp$tab, data.frame(target = character(),
                      nUnit = integer(), nExact = integer(),
                      nIncomplete = integer(), nAbsent = integer(),
                      meanN = numeric(), sd = numeric(), min = numeric(),
                      max = numeric(), mode = character(), pNone = numeric(),
                      pAll = numeric()))
    }
    row.names(ans) <- NULL
    attr(ans, "strata") <- attr(object, "strata", exact = TRUE)
    ans
}


##' Frequency distribution of exact feather counts
##'
##' @param x Object from \code{moultN()}.
##' @param target Character. See \code{summary.moultN()}.
##' @param empty Logical. As in summary.moultN(); zero-selected
##' strata enumerate 0 to the nominal layout size, with freq = 0
##' and prop = NA (no sample-based anatomical maximum exists).
##' @return Data frame with a row for each group and possible integer
##' count k from zero to the largest applicable number of feathers
##' in the group. freq is the number of units with the exact count k;
##' prop is freq / nExact, or NA when no exact count is available.
##' nUnit, nExact, nIncomplete and nAbsent describe the denominator.
##' Variable anatomical denominators are permitted: k is an absolute
##' count, not a proportion of the tract. Use summary() for pAll.
##' @export
moultFreq <- function(x, target = c("moult", "retained"), empty = FALSE) {

    target <- match.arg(target)
    z <- moultNGroup(x, target, empty)
    grp <- z$groups
    ans <- lapply(seq_along(grp$rows), function(g) {
        j <- grp$rows[[g]]
        p <- z$present[j]
        ok <- !is.na(z$val[j])
        n <- sum(ok)
        ## For an explicitly requested zero-selected group, the
        ## nominal layout (not a nonexistent sample) defines the range.
        mx <- if (length(p)) max(p) else {
            ly <- attr(x, "settings", exact = TRUE)$layout
            sum(ly$side == grp$tab$side[g] & ly$tract == grp$tab$tract[g])
        }
        k <- seq.int(0L, mx)
        freq <- tabulate(z$val[j][ok] + 1L, nbins = length(k))
        cbind(grp$tab[rep(g, length(k)), , drop = FALSE], target = target,
              data.frame(k = k, freq = freq,
                         prop = if (n) freq / n else rep(NA_real_, length(k)),
                         nUnit = length(j), nExact = n,
                         nIncomplete = sum(!ok & p > 0L),
                         nAbsent = sum(p == 0L)))
    })
    if (length(ans)) {
        ans <- do.call(rbind, ans)
    } else {
        ans <- cbind(grp$tab, data.frame(target = character(), k = integer(),
                     freq = integer(), prop = numeric(), nUnit = integer(),
                     nExact = integer(), nIncomplete = integer(),
                     nAbsent = integer()))
    }
    row.names(ans) <- NULL
    attr(ans, "strata") <- attr(x, "strata", exact = TRUE)
    ans
}


##' Draw a panel of an exact feather count distribution
##'
##' @param d Rows returned by moultFreq() for a single stratum.
##' @param label Stratum label.
##' @param scale "prop" or "count".
##' @param ymax Shared upper y-axis bound.
##' @param col Bar fill colour.
##' @param row,column Panel indices in the outer grid layout.
##' @return Invisible NULL; draws to the current graphics device.
##' @keywords internal
moultNPanel <- function(d, label, scale, ymax, col, row, column) {

    grid::pushViewport(grid::viewport(layout.pos.row = row,
                                      layout.pos.col = column))
    on.exit(grid::popViewport())
    grid::grid.text(label, y = .96, gp = grid::gpar(cex = .76))
    grid::grid.text(paste0("N = ", d$nExact[1L], "/", d$nUnit[1L],
                           " exact; ", d$nAbsent[1L], " absent"),
                    y = .88, gp = grid::gpar(cex = .66))

    grid::pushViewport(grid::viewport(x = .54, y = .46,
                                      width = .77, height = .64,
                                      xscale = c(-.5, max(d$k) + .5),
                                      yscale = c(0, ymax)))
    on.exit(grid::popViewport(), add = TRUE, after = FALSE)
    grid::grid.rect(gp = grid::gpar(fill = NA, col = "grey75"))
    y <- if (scale == "prop") d$prop else d$freq
    if (d$nExact[1L] > 0L) {
        take <- y > 0
        grid::grid.rect(x = d$k[take], y = y[take] / 2,
                        width = .8, height = y[take],
                        default.units = "native",
                        gp = grid::gpar(fill = col, col = "grey25"))
    } else {
        grid::grid.text("No exact counts", gp = grid::gpar(cex = .8))
    }
    xt <- d$k
    if (length(xt) > 12L) xt <- xt[xt %% ceiling(length(xt) / 10) == 0L |
                                    xt == max(xt)]
    yt <- if (scale == "prop") seq(0, 1, .25) else pretty(c(0, ymax), n = 4L)
    yt <- yt[yt >= 0 & yt <= ymax]
    grid::grid.xaxis(at = xt, label = as.character(xt),
                     gp = grid::gpar(cex = .65))
    grid::grid.yaxis(at = yt,
                     label = if (scale == "prop") paste0(100 * yt, "%")
                             else format(yt, trim = TRUE),
                     gp = grid::gpar(cex = .65))
    invisible(NULL)
}


##' Plot the distribution of exact feather counts
##'
##' @param x Object returned by \code{moultN()}.
##' @param ... Unused.
##' @param target "moult" or "retained"; see \code{moultFreq()}.
##' @param scale Character. "prop" plots percentages, "count" frequencies.
##' @param ncol Number of panels per row, or NULL for automatic layout.
##' @param col Bar fill colour.
##' @param newpage Logical. Start a new grid page.
##' @return Invisibly, the frequency table displayed.
##' @details Each panel uses exact counts only and reports the exact
##' and selected sample sizes. The y-axis scale is shared across
##' panels. No estimate is drawn for a stratum without exact counts.
##' @export
plot.moultN <- function(x, ..., target = c("moult", "retained"),
                        scale = c("prop", "count"), ncol = NULL,
                        col = "grey40", newpage = TRUE) {

    target <- match.arg(target)
    scale <- match.arg(scale)
    if (!is.logical(newpage) || length(newpage) != 1L || is.na(newpage)) {
        stop("newpage must be TRUE or FALSE.", call. = FALSE)
    }
    f <- moultFreq(x, target = target)
    st <- attr(x, "settings", exact = TRUE)
    keys <- c(st$by, "side", "tract", "unit", "type", "target")
    grp <- extGroups(f[keys])
    np <- nrow(grp$tab)

    if (!is.null(ncol) && (!is.numeric(ncol) || is.complex(ncol) ||
        length(ncol) != 1L || !is.finite(ncol) || ncol < 1L ||
        ncol != floor(ncol))) {
        stop("ncol must be a positive integer.", call. = FALSE)
    }
    if (newpage) grid::grid.newpage()
    if (!np) {
        grid::grid.text("No selected counts")
        return(invisible(f))
    }

    nc <- if (is.null(ncol)) min(2L, np) else as.integer(min(ncol, np))
    nr <- ceiling(np / nc)
    ymax <- if (scale == "prop") 1 else max(1, pretty(c(0, max(f$freq))))
    grid::pushViewport(grid::viewport(layout = grid::grid.layout(
        nr + 2L, nc, heights = grid::unit.c(grid::unit(1.3, "lines"),
                         grid::unit(rep(1, nr), "null"), grid::unit(1.5, "lines")))))
    on.exit(grid::popViewport())

    grid::grid.text(if (scale == "prop") "Percentage of exact units"
                    else "Number of exact units",
                    vp = grid::viewport(layout.pos.row = 1L,
                                        layout.pos.col = c(1L, nc)),
                    gp = grid::gpar(cex = .85))
    for (i in seq_len(np)) {
        d <- f[grp$rows[[i]], , drop = FALSE]
        labs <- c(st$by, "side", "tract")
        label <- paste(paste(labs, vapply(d[labs], function(v)
            as.character(v[1L]), character(1)), sep = "="), collapse = " | ")
        moultNPanel(d, label, scale, ymax, col,
                    row = (i - 1L) %/% nc + 2L, column = (i - 1L) %% nc + 1L)
    }
    grid::grid.text(if (target == "retained") "Number of retained feathers"
                    else if (st$type == "started") "Number of replacements started"
                    else "Number of completely renewed feathers",
                    vp = grid::viewport(layout.pos.row = nr + 2L,
                                        layout.pos.col = c(1L, nc)),
                    gp = grid::gpar(cex = .85))
    invisible(f)
}
