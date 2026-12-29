##' Select the count and bounds for a feather outcome
##'
##' @param x Data frame of class moultN, or its rows.
##' @param target Character. "moult" or "retained".
##' @return Data frame of applicable numbers, exact counts and bounds.
##' @keywords internal
moultRelCount <- function(x, target) {

    fields <- if (target == "moult") c("nExact", "nMin", "nMax")
              else c("nRetExact", "nRetMin", "nRetMax")
    if (!all(c("nPresent", fields) %in% names(x))) {
        stop("moultN object does not contain the required count bounds.",
             call. = FALSE)
    }
    ans <- x[c("nPresent", fields)]
    names(ans) <- c("nPresent", "exact", "lo", "hi")
    if (!all(vapply(ans, function(z) is.numeric(z) && !is.complex(z) &&
                    is.null(dim(z)), logical(1)))) {
        stop("Count fields must be numeric vectors.", call. = FALSE)
    }
    p <- ans$nPresent
    a <- p > 0L
    if (any(!is.finite(p) | p < 0 | p != floor(p))) {
        stop("Invalid number of applicable feathers.", call. = FALSE)
    }
    lo <- ans$lo[a]
    hi <- ans$hi[a]
    e <- ans$exact[a]
    if (any(!is.finite(lo) | !is.finite(hi) | lo < 0 | hi < lo |
            hi > p[a] | lo != floor(lo) | hi != floor(hi)) ||
        any(is.na(e) != (lo != hi)) ||
        any(!is.na(e) & e != lo, na.rm = TRUE) ||
        any(!is.na(ans$lo[!a]) | !is.na(ans$hi[!a]) |
            !is.na(ans$exact[!a]))) {
        stop("Inconsistent exact counts or bounds in moultN object.",
             call. = FALSE)
    }
    ans
}


##' Classify a feather count event from its logical bounds
##'
##' @param z Data frame from moultRelCount(), possibly with missing
##' rows introduced by matching capture identifiers.
##' @param event Character. "atLeast", "all" or "none".
##' @param minN Minimum number of feathers for event = "atLeast".
##' @return Logical vector; NA for unidentifiable or absent outcomes.
##' @keywords internal
moultRelEvent <- function(z, event, minN) {

    out <- rep(NA, nrow(z))
    ok <- !is.na(z$nPresent) & z$nPresent > 0L &
        !is.na(z$lo) & !is.na(z$hi)
    if (event == "atLeast") {
        out[which(ok & z$lo >= minN)] <- TRUE
        out[which(ok & z$hi < minN)] <- FALSE
    } else if (event == "all") {
        out[which(ok & z$lo == z$nPresent)] <- TRUE
        out[which(ok & z$hi < z$nPresent)] <- FALSE
    } else {
        out[which(ok & z$hi == 0L)] <- TRUE
        out[which(ok & z$lo > 0L)] <- FALSE
    }
    out
}


##' Summarise a target event by exact reference counts
##'
##' @param ref Reference count table matched to capture identifiers.
##' @param dst Target count table matched to the same identifiers.
##' @param ev Target event (TRUE, FALSE or NA).
##' @param common Logical vector selecting permitted common cases.
##' @param k Integer classes of the reference count.
##' @return Data frame of denominators, event counts and proportions.
##' @keywords internal
moultRelTab <- function(ref, dst, ev, common, k) {

    j <- ref$exact + 1L
    n <- length(k)
    nRef <- tabulate(j, nbins = n)
    available <- !is.na(ev)
    known <- available & common
    absent <- !is.na(dst$nPresent) & dst$nPresent == 0L
    noRow <- is.na(dst$nPresent)

    nAvailable <- tabulate(j[available], nbins = n)
    nKnown <- tabulate(j[known], nbins = n)
    nEvent <- tabulate(j[known & ev %in% TRUE], nbins = n)
    nAbsent <- tabulate(j[absent], nbins = n)
    nNoRow <- tabulate(j[noRow], nbins = n)
    prop <- rep(NA_real_, n)
    ok <- nKnown > 0L
    prop[ok] <- nEvent[ok] / nKnown[ok]

    data.frame(k = k, nUnit = nrow(ref),
               nRefExact = sum(!is.na(ref$exact)),
               nRefAbsent = sum(ref$nPresent %in% 0L),
               nRefNoRow = sum(is.na(ref$nPresent)),
               nRefUnknown = sum(!is.na(ref$nPresent) &
                                 ref$nPresent > 0L & is.na(ref$exact)),
               nRef = nRef, nAvailable = nAvailable, nKnown = nKnown,
               nEvent = nEvent, nNoEvent = nKnown - nEvent,
               nAbsent = nAbsent, nNoRow = nNoRow,
               nUnknown = nRef - nAvailable - nAbsent - nNoRow,
               nExcluded = nRef - nKnown,
               nExcludedCommon = nAvailable - nKnown, prop = prop)
}


##' Relationship between moult extent in different feather tracts
##'
##' Estimate the empirical proportion of units with a specified
##' replacement or retention event in a target tract conditional
##' on an exact count in a reference tract, e.g. the probability of
##' renewing at least one tertial given the number of greater coverts
##' renewed. Pair tracts within the same capture and recorded side.
##'
##' @param x Object of class moultN, or decoded moult object (in which
##' case \code{moultN()} is called first).
##' @param ref Character. Reference tract identifier; default "gc".
##' @param tract Character vector of target tract identifiers. They and
##' ref must occur in the expected feather layout. NULL
##' uses all available individually counted tracts except ref.
##' @param target Character. "moult" uses the replacement outcome in
##' x (completed or started); "retained" uses known retention relative
##' to the reference episode, not specifically juvenile retention.
##' @param refTarget Character. Outcome counted in the reference
##' tract, independently of target (default "moult").
##' @param event Character. "atLeast" tests whether at least minN
##' applicable feathers have the target outcome; "all" tests whether
##' all applicable feathers have it, and "none" tests whether none do.
##' @param minN Positive integer threshold for event = "atLeast".
##' Default 1 represents at least one feather. For other events leave
##' minN at its default value; the output records NA for the threshold.
##' @param cases Character. "complete" (default) requires exact counts
##' of the reference and every target tract on a common set of units;
##' "common" requires exact reference counts and identifiable events
##' for every target (even if some target counts are not exact);
##' "available" uses an exact reference count and an identifiable
##' event in each target separately, with target-specific denominators.
##' @param ... Additional arguments passed to moultN() when x is a
##' decoded moult object (e.g. by, id, layout, side, period, active,
##' recap, time and type). Not used when x is already a moultN object.
##'
##' @return Data frame of class moultRel, with one row per stratum,
##' reference count k and target tract, including reference and target
##' definitions, and the following counts:
##' \itemize{
##'   \item nUnit, nRefExact, nRefAbsent, nRefNoRow, nRefUnknown:
##'   total paired-side units and reference classification diagnostics
##'   in the stratum (repeated across k and target tracts).
##'   \item nRef: exact reference counts equal to k, before target
##'   selection. nAvailable: identifiable events in this target.
##'   \item nKnown: units retained for the conditional estimate after
##'   applying the requested common/available case rule.
##'   \item nEvent, nNoEvent: positive and negative target events among
##'   nKnown; prop = nEvent / nKnown, or NA if nKnown is zero.
##'   \item nAbsent, nNoRow, nUnknown: among nRef, target entirely
##'   absent, no target row in x, or target event unidentifiable.
##'   \item nExcluded: nRef - nKnown. nExcludedCommon: identifiable
##'   target events excluded by the common-case rule.
##' }
##' Settings include the reference, event definition, selection rule,
##' grouping variables and original count settings. Diagnostics record
##' side/metadata strata without reference or target rows.
##'
##' @details
##' The reference count must be exact for every rule. Target events
##' can often be identified despite incomplete coverage: a confirmed
##' positive feather establishes the at-least-one event even if other
##' feathers are unknown; absence of any known positive feather does
##' not establish a negative event unless its upper bound is zero.
##' Whole-tract anatomical absence is not a negative event. For all,
##' the threshold is the individual's number of applicable feathers.
##' The threshold minN is absolute, not a fraction of the tract.
##'
##' The default common exact-count rule operationalises the common
##' examined-tract sample of Jenni and Winkler (2020, p. 100).
##' The weaker common-event and available-event rules are explicit
##' alternatives, not corrections for informative missingness.
##' With available cases, panels can have different underlying units.
##' No observations are imputed and no significance or causal effect
##' is inferred from these descriptive conditional proportions.
##'
##' Counts are matched by recID within metadata, period, activity,
##' side and statistical unit/type, never by row order or ring alone.
##' Side groups without reference or target rows are skipped; they
##' are not matched across different sides. When x is a subset of a
##' moultN object and tract is NULL, only the target tracts still
##' represented in that stratum are used for common-case selection.
##' Explicit target tracts with no rows in a comparable stratum are
##' unclassifiable, not silently removed from the common-case rule.
##' Reference classes span
##' zero to the largest applicable number of reference feathers,
##' including classes with no exact count. The distribution of raw
##' counts may depend on anatomy; group by species if appropriate.
##'
##' @seealso \code{moultN()}, \code{moultExt()}, \code{moultFreq()}
##' @references Jenni, L. & Winkler, R. (2020). Moult and Ageing of
##' European Passerines. 2nd edition. Helm, p. 100.
##' @seealso \code{moultStrata()} for capture selection by eligible stratum.
##' @export
moultRel <- function(x, ref = "gc", tract = NULL,
                     target = c("moult", "retained"),
                     refTarget = c("moult", "retained"),
                     event = c("atLeast", "all", "none"), minN = 1L,
                     cases = c("complete", "common", "available"), ...) {

    target <- match.arg(target)
    refTarget <- match.arg(refTarget)
    event <- match.arg(event)
    cases <- match.arg(cases)
    if (!is.character(ref) || !is.null(dim(ref)) || length(ref) != 1L || is.na(ref) ||
        !nzchar(trimws(ref))) {
        stop("ref must be one tract identifier.", call. = FALSE)
    }
    ref <- tolower(trimws(ref))
    if (!is.null(tract)) {
        if (!is.character(tract) || !is.null(dim(tract)) || !length(tract) || anyNA(tract) ||
            any(!nzchar(trimws(tract)))) {
            stop("tract must contain non-empty character identifiers.",
                 call. = FALSE)
        }
        tract <- unique(tolower(trimws(tract)))
        if (ref %in% tract) {
            stop("The target tracts must differ from the reference tract.",
                 call. = FALSE)
        }
    }
    if (!is.numeric(minN) || is.complex(minN) || length(minN) != 1L ||
        !is.finite(minN) || minN < 1 || minN != floor(minN) ||
        minN > .Machine$integer.max || (event != "atLeast" && minN != 1L)) {
        stop("minN must be a positive integer; use it only with atLeast.",
             call. = FALSE)
    }
    minN <- as.integer(minN)

    if (inherits(x, "moultN")) {
        if (length(list(...))) {
            stop("Supply capture selection arguments to moultN() first.",
                 call. = FALSE)
        }
    } else {
        x <- moultN(x, tract = if (is.null(tract)) NULL else c(ref, tract), ...)
    }
    ## Reuse the count object's validation and check both sets of bounds.
    moultNGroup(x, target)
    st <- attr(x, "settings", exact = TRUE)
    keys <- c(st$by, "side", "unit", "type")
    cols <- c("ref", "refTarget", "tract", "target", "event", "minN",
              "cases", "k", "nUnit", "nRefExact", "nRefAbsent",
              "nRefNoRow", "nRefUnknown", "nRef", "nAvailable", "nKnown",
              "nEvent", "nNoEvent", "nAbsent", "nNoRow", "nUnknown",
              "nExcluded", "nExcludedCommon", "prop")
    if (any(st$by %in% cols)) {
        stop("Moult grouping columns conflict with relationship fields.",
             call. = FALSE)
    }
    rc <- moultRelCount(x, refTarget)
    dc <- moultRelCount(x, target)

    ## Validate even when no captures are selected. For older count
    ## objects, the selected anatomy is the best available inventory.
    ly <- st$layoutAll
    if (is.null(ly)) ly <- st$layout
    if (is.null(ly)) ly <- data.frame(tract = unique(x$tract))
    ref <- chkTract(ref, ly, "ref")
    tract <- chkTract(tract, ly)

    if (nrow(x) && !ref %in% x$tract) {
        stop("Reference tract is not represented in moultN data: ", ref,
             call. = FALSE)
    }
    if (nrow(x) && !is.null(tract) && any(!tract %in% x$tract)) {
        stop("Target tract(s) not represented in moultN data: ",
             paste(setdiff(tract, x$tract), collapse = ", "), call. = FALSE)
    }

    grp <- extGroups(x[keys])
    ans <- vector("list", length(grp$rows))
    noRef <- noTarget <- 0L
    threshold <- if (event == "atLeast") minN else NA_integer_

    for (g in seq_along(grp$rows)) {
        j <- grp$rows[[g]]
        z <- x[j, , drop = FALSE]
        refRows <- which(z$tract == ref)
        targets <- if (is.null(tract)) setdiff(unique(z$tract), ref)
                   else tract
        if (!length(refRows)) { noRef <- noRef + 1L; next }
        if (!length(targets) || !any(targets %in% z$tract)) {
            noTarget <- noTarget + 1L; next
        }

        ## Include the union of capture IDs in the requested tracts;
        ## match every tract to this fixed reference ordering.
        ids <- unique(z$recID[z$tract %in% c(ref, targets)])
        rr <- rc[j[refRows][match(ids, z$recID[refRows])], , drop = FALSE]
        k <- seq.int(0L, max(rr$nPresent, na.rm = TRUE))
        dst <- lapply(targets, function(tract) {
            ii <- which(z$tract == tract)
            dc[j[ii][match(ids, z$recID[ii])], , drop = FALSE]
        })
        ev <- lapply(dst, moultRelEvent, event = event, minN = minN)
        common <- switch(cases,
            complete = Reduce(`&`, lapply(dst, function(d) !is.na(d$exact))),
            common = Reduce(`&`, lapply(ev, function(e) !is.na(e))),
            available = rep(TRUE, length(ids)))

        rows <- lapply(seq_along(targets), function(i) {
            cbind(grp$tab[rep(g, length(k)), , drop = FALSE],
                  data.frame(ref = ref, refTarget = refTarget,
                             tract = targets[i], target = target,
                             event = event, minN = threshold, cases = cases,
                             stringsAsFactors = FALSE),
                  moultRelTab(rr, dst[[i]], ev[[i]], common, k))
        })
        ans[[g]] <- do.call(rbind, rows)
    }
    keep <- !vapply(ans, is.null, logical(1))
    if (any(keep)) {
        ans <- do.call(rbind, ans[keep])
    } else {
        ans <- cbind(grp$tab[FALSE, , drop = FALSE],
                     data.frame(ref = character(), refTarget = character(),
                                tract = character(), target = character(),
                                event = character(), minN = integer(),
                                cases = character()))
        for (nm in setdiff(cols, c("ref", "refTarget", "tract", "target",
                                  "event", "minN", "cases", "prop"))) {
            ans[[nm]] <- integer()
        }
        ans$prop <- numeric()
    }
    row.names(ans) <- NULL
    attr(ans, "settings") <- list(by = st$by, ref = ref, tract = tract,
                                  target = target, refTarget = refTarget,
                                  event = event, minN = threshold,
                                  cases = cases, countSettings = st)
    attr(ans, "strata") <- attr(x, "strata", exact = TRUE)
    attr(ans, "counts") <- c(nStrata = length(grp$rows),
                             nStrataNoRef = noRef,
                             nStrataNoTarget = noTarget)
    class(ans) <- c("moultRel", "data.frame")
    ans
}


##' Describe a conditional count event for a plot
##'
##' @param st Relationship settings attribute.
##' @return Character label for the vertical axis.
##' @keywords internal
moultRelLabel <- function(st) {

    what <- if (st$target == "retained") "retained" else
        if (st$countSettings$type == "started") "started" else "renewed"
    ev <- switch(st$event,
                 atLeast = paste0("at least ", st$minN),
                 all = "all", none = "no")
    paste0("% of units with ", ev, " feather(s) ", what)
}


##' Draw one conditional moult relationship panel
##'
##' @param d Rows of one moultRel stratum and target tract.
##' @param label Panel label.
##' @param xmax Shared largest reference count across plotted panels.
##' @param col Bar fill colour.
##' @param showN Logical. Show class-specific usable N.
##' @param row,column Panel indices in an outer grid layout.
##' @return Invisible NULL; draws to the current graphics device.
##' @keywords internal
moultRelPanel <- function(d, label, xmax, col, showN, row, column) {

    grid::pushViewport(grid::viewport(layout.pos.row = row,
                                      layout.pos.col = column))
    on.exit(grid::popViewport())
    grid::grid.text(label, y = .96, gp = grid::gpar(cex = .76))
    grid::grid.text(paste0("N = ", sum(d$nKnown), "/", sum(d$nRef),
                           " with exact reference"), y = .89,
                    gp = grid::gpar(cex = .68))
    grid::pushViewport(grid::viewport(x = .54, y = .45,
                                      width = .77, height = .61,
                                      xscale = c(-.5, xmax + .5),
                                      yscale = c(0, 1)))
    on.exit(grid::popViewport(), add = TRUE, after = FALSE)
    grid::grid.rect(gp = grid::gpar(fill = NA, col = "grey75"))
    known <- !is.na(d$prop)
    positive <- which(known & d$prop > 0)
    zero <- which(known & d$prop == 0)
    if (length(positive)) {
        grid::grid.rect(x = d$k[positive], y = d$prop[positive] / 2,
                        width = .8, height = d$prop[positive],
                        default.units = "native",
                        gp = grid::gpar(fill = col, col = "grey25"))
    }
    ## A zero estimate is marked explicitly, unlike an absent bar
    ## for a reference class without an estimable conditional event.
    if (length(zero)) {
        grid::grid.points(x = d$k[zero], y = rep(0, length(zero)),
                          default.units = "native", pch = 16,
                          size = grid::unit(1.3, "mm"),
                          gp = grid::gpar(col = col))
    }
    if (!any(known)) {
        grid::grid.text("No estimable events", gp = grid::gpar(cex = .8))
    }
    xt <- seq.int(0L, xmax)
    if (length(xt) > 12L) {
        xt <- xt[xt %% ceiling(length(xt) / 10) == 0L | xt == xmax]
    }
    grid::grid.xaxis(at = xt, label = as.character(xt),
                     gp = grid::gpar(cex = .65))
    grid::grid.yaxis(at = seq(0, 1, .25), label = paste0(seq(0, 100, 25), "%"),
                     gp = grid::gpar(cex = .65))
    if (showN) {
        take <- d$k %in% xt
        grid::grid.text(as.character(d$nKnown[take]), x = d$k[take],
                        y = grid::unit(1, "npc") + grid::unit(.35, "lines"),
                        default.units = "native", gp = grid::gpar(cex = .62))
    }
    invisible(NULL)
}


##' Plot conditional moult extent by reference feather count
##'
##' @param x Object from \code{moultRel()}.
##' @param ... Unused.
##' @param ncol Number of panels per row, or NULL for automatic layout.
##' @param col Bar fill colour.
##' @param showN Logical. Display N of usable units above each labelled
##' reference count (zero when no estimate is available).
##' @param newpage Logical. Start a new grid page.
##' @return The plotted moultRel data, invisibly.
##' @export
plot.moultRel <- function(x, ..., ncol = NULL, col = "grey40",
                          showN = TRUE, newpage = TRUE) {

    st <- attr(x, "settings", exact = TRUE)
    if (!inherits(x, "moultRel") || !is.data.frame(x) || !is.list(st) ||
        !is.character(st$by)) {
        stop("Expected a moultRel object.", call. = FALSE)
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
    keys <- c(st$by, "side", "unit", "type", "tract")
    if (!all(c(keys, "k", "prop", "nKnown", "nRef") %in% names(x)) ||
        anyDuplicated(x[c(keys, "k")]) ||
        any(!is.finite(x$k) | x$k < 0 | x$k != floor(x$k)) ||
        any(!is.na(x$prop) & (!is.finite(x$prop) | x$prop < 0 | x$prop > 1))) {
        stop("Invalid moultRel plot data.", call. = FALSE)
    }
    grp <- extGroups(x[keys])
    np <- nrow(grp$tab)
    if (newpage) grid::grid.newpage()
    if (!np) {
        grid::grid.text("No comparable tracts")
        return(invisible(x))
    }
    nc <- if (is.null(ncol)) min(2L, np) else as.integer(min(ncol, np))
    nr <- ceiling(np / nc)
    xmax <- max(x$k)
    grid::pushViewport(grid::viewport(layout = grid::grid.layout(
        nr + 2L, nc, heights = grid::unit.c(grid::unit(1.5, "lines"),
                         grid::unit(rep(1, nr), "null"), grid::unit(2, "lines")))))
    on.exit(grid::popViewport())
    grid::grid.text(moultRelLabel(st),
                    vp = grid::viewport(layout.pos.row = 1L,
                                        layout.pos.col = c(1L, nc)),
                    gp = grid::gpar(cex = .85))
    for (i in seq_len(np)) {
        d <- x[grp$rows[[i]], , drop = FALSE]
        labs <- c(st$by, "side", "tract")
        label <- paste(paste(labs, vapply(d[labs], function(v)
            as.character(v[1L]), character(1)), sep = "="), collapse = " | ")
        moultRelPanel(d, label, xmax, col, showN,
                      row = (i - 1L) %/% nc + 2L,
                      column = (i - 1L) %% nc + 1L)
    }
    refLabel <- if (st$refTarget == "retained") "retained" else
        if (st$countSettings$type == "started") "replacement started" else "renewed"
    foot <- paste0("Number of ", toupper(st$ref), " feathers ", refLabel,
                   "  |  Cases: ", st$cases,
                   if (showN) "  |  N above bars" else "")
    grid::grid.text(foot,
                    vp = grid::viewport(layout.pos.row = nr + 2L,
                                        layout.pos.col = c(1L, nc)),
                    gp = grid::gpar(cex = .78))
    invisible(x)
}
