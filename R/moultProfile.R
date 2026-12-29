##' Calculate position-specific outcomes for selected units
##'
##' @param sc Decoded categorical feather observations of one tract
##' and side, restricted to eligible selected captures.
##' @param recID Character vector of capture identifiers in the class.
##' @param expected Integer vector of expected feather numbers.
##' @param type "completed" or "started".
##' @param target "moult" or "retained".
##' @return Data frame of denominators and outcomes by feather number.
##' @keywords internal
moultProfileTab <- function(sc, recID, expected, type, target) {

    n <- length(recID)
    sc <- sc[sc$recID %in% recID, , drop = FALSE]
    j <- match(sc$n, expected)
    nf <- length(expected)
    z <- if (target == "retained") !sc$started else sc[[type]]
    nKnown <- tabulate(j[!is.na(z)], nbins = nf)
    nTarget <- tabulate(j[z %in% TRUE], nbins = nf)
    nAbsent <- tabulate(j[sc$status == "absent"], nbins = nf)
    nNoScore <- n - tabulate(j, nbins = nf)
    prop <- rep(NA_real_, nf)
    ok <- nKnown > 0L
    prop[ok] <- nTarget[ok] / nKnown[ok]

    data.frame(n = expected, nUnit = n, nKnown = nKnown,
               nTarget = nTarget, nNotTarget = nKnown - nTarget,
               nAbsent = nAbsent, nUnknown = n - nKnown - nAbsent,
               nNoScore = nNoScore, prop = prop)
}


##' Estimate renewal or retention profiles along feather tracts
##'
##' Estimate the empirical proportion of units with a specified
##' outcome at each feather position, either in the selected sample
##' or conditional on an exact number of feathers having an outcome
##' in a reference tract. Designs are independent of wing geometry.
##'
##' @param x Decoded moult object (processed by \code{moultDecode()}).
##' @param by,id,type,side,period,active,recap,time Grouping, filtering
##' and capture selection as in \code{moultN()}. Default active = FALSE,
##' type = completed. The selected side and period are kept separate.
##' @param tract Character vector of target tract identifiers, or NULL
##' for all individually scored layout tracts.
##' Requested tracts must occur in the full expected feather layout.
##' @param layout Expected side/tract/n keys. As in moultN(), NULL uses
##' the categorical feather keys of x$map; for long-format data
##' without a map supply the expected layout explicitly. This defines
##' both target and reference positions even if no score is present.
##' @param target Character. "moult" for the completed/started outcome,
##' or "retained" for feathers known not to have started renewal in
##' the reference episode. Retention does not necessarily mean juvenile.
##' @param condition Character. "none" for unconditional profiles;
##' "count" conditions on an exact reference tract count.
##' @param ref Character reference tract identifier for condition =
##' "count". Default NULL uses the target tract itself. A specific
##' reference tract is matched on the same recorded side and capture.
##' @param refTarget Character. Outcome counted in the reference tract
##' when condition = "count"; "moult" (default) or "retained". It is
##' independent of target.
##' @param k Optional non-negative integer reference counts to display
##' for condition = "count"; NULL includes all classes from zero to
##' the number of expected reference positions. Classes exceeding the
##' number of reference positions for a given layout are not estimated.
##'
##' @return Data frame of class moultProfile with a row per metadata
##' stratum, side, target tract and expected feather number, and per
##' exact reference count when conditioned. ref/refTarget/k identify
##' the reference definition (NA for unconditional profiles). Counts:
##' \itemize{
##'   \item nRec, nRecNoID: eligible captures before selection and
##'   captures excluded because their individual ID is missing.
##'   \item nSelected: selected capture/individual units in the stratum
##'   before conditioning on an exact reference count.
##'   \item nRefFea, nRefExact, nRefAbsent, nRefUnknown: number of
##'   expected reference positions, and reference classification
##'   diagnostics among nSelected; NA if unconditional.
##'   \item nUnit: units in the relevant reference count class, or
##'   nSelected for unconditional profiles.
##'   \item nKnown, nTarget, nNotTarget: classifiable feather outcomes,
##'   positive and negative outcomes for the selected target.
##'   \item nAbsent, nUnknown, nNoScore: explicitly absent positions,
##'   unknown outcomes (including unrecorded rows), and positions
##'   without a categorical score row, respectively.
##'   \item prop: nTarget / nKnown, NA if nKnown is zero.
##' }
##' Settings and selection diagnostics are stored as attributes.
##'
##' @details
##' All expected target positions are represented, including when
##' unexamined or entirely unclassifiable. Whole-tract percentage
##' scores are not individual observations and are excluded. Explicit
##' absence is not a negative outcome. A growing feather is not a
##' retained feather. Each selected unit contributes once per position.
##' The anatomical denominator comes from the layout, not the set of
##' observed score rows. Unexpected categorical feather numbers for
##' a selected target/reference tract are rejected before selection.
##'
##' Conditional profiles use only exact reference counts; partial
##' counts are never imputed even if bounds overlap the requested k.
##' If the reference and target are different, classifiability of the
##' target position determines its own denominator; target N can
##' differ among positions. Reference tracts absent from an entire
##' side's layout cannot be paired and those comparisons are skipped.
##' No pooling across sides or arbitrary alignment of left/right
##' feather numbers is done. A common anatomical layout may represent
##' variable counts through explicitly absent positions.
##'
##' When conditioning on the same tract and same outcome, the sum of
##' feather-specific proportions equals k if every position is
##' applicable and classifiable for every selected unit. With varying
##' anatomical denominators this identity need not hold. Differences
##' from unconditional profiles can reflect the selection of complete
##' reference counts and informative missingness, not solely biology.
##' Non-active status alone does not establish completion of a moult
##' episode. Profiles describe outcomes at observation relative to
##' the recorded reference episode.
##'
##' @references Jenni, L. & Winkler, R. (2020). Moult and Ageing of
##' European Passerines. 2nd edition. Helm, pp. 30-31, 65-68.
##' @seealso \code{moultExt()}, \code{moultN()}, \code{moultRel()},
##' \code{moultStrata()} for capture selection by eligible stratum.
##' @export
moultProfile <- function(x, by = character(), id = NULL,
                         type = c("completed", "started"), side = NULL,
                         period = NULL, active = FALSE,
                         recap = c("error", "first", "last"), time = NULL,
                         tract = NULL, layout = NULL,
                         target = c("moult", "retained"),
                         condition = c("none", "count"), ref = NULL,
                         refTarget = c("moult", "retained"), k = NULL) {

    type <- match.arg(type)
    recap <- match.arg(recap)
    target <- match.arg(target)
    condition <- match.arg(condition)
    refTarget <- match.arg(refTarget)
    if (!is.list(x) || !is.list(x$decode) ||
        is.null(x$decode$dictionary) || is.null(x$decode$assumeNonActive)) {
        stop("Use moultDecode() before moultProfile().", call. = FALSE)
    }
    if (!is.null(ref)) {
        if (!is.character(ref) || !is.null(dim(ref)) || length(ref) != 1L || is.na(ref) ||
            !nzchar(trimws(ref))) {
            stop("ref must be one tract identifier.", call. = FALSE)
        }
        ref <- tolower(trimws(ref))
    }
    if (!is.null(k)) {
        if (!is.numeric(k) || is.complex(k) || !length(k) ||
            any(!is.finite(k) | k < 0 | k != floor(k) | k > .Machine$integer.max)) {
            stop("k must contain non-negative integers.", call. = FALSE)
        }
        k <- sort(unique(as.integer(k)))
    }
    if (condition == "none" && (!is.null(ref) || !is.null(k))) {
        stop("ref and k require condition = 'count'.", call. = FALSE)
    }

    x <- moultDecode(x, dict = x$decode$dictionary,
                     assumeNonActive = x$decode$assumeNonActive)
    layout <- tractLayout(x, layout)
    tract <- chkTract(tract, layout)
    ref <- chkTract(ref, layout, "ref")
    cols <- c("side", "tract", "n", "unit", "type", "target", "condition",
              "ref", "refTarget", "k", "nRec", "nRecNoID", "nSelected",
              "nRefFea", "nRefExact", "nRefAbsent", "nRefUnknown", "nUnit",
              "nKnown", "nTarget", "nNotTarget", "nAbsent", "nUnknown",
              "nNoScore", "prop")
    st <- extSetup(x, by, id, side, period, active, recap, time, cols)
    rec <- st$rec
    sc <- st$sc
    grp <- st$grp
    by <- st$settings$by
    unit <- st$settings$unit

    ## Keep reference tracts even when they are not requested targets.
    if (!is.null(side)) layout <- layout[layout$side %in% side, , drop = FALSE]
    if (!is.null(tract)) {
        keep <- unique(c(tract, if (condition == "count") ref else NULL))
        layout <- layout[layout$tract %in% keep, , drop = FALSE]
    }
    keys <- c("side", "tract")
    lt <- extGroups(layout[keys])
    targets <- if (is.null(tract)) seq_len(nrow(lt$tab)) else
        which(lt$tab$tract %in% tract)
    if (condition == "count" && !is.null(ref) && length(targets) &&
        !ref %in% lt$tab$tract) {
        stop("Reference tract is not represented in the selected layout: ",
             ref, call. = FALSE)
    }
    refIndex <- rep(NA_integer_, nrow(lt$tab))
    if (condition == "count") {
        for (i in targets) {
            q <- if (is.null(ref)) i else which(lt$tab$side == lt$tab$side[i] &
                                                lt$tab$tract == ref)
            if (length(q)) refIndex[i] <- q
        }
    }
    noRef <- if (condition == "count") sum(is.na(refIndex[targets])) else 0L
    valid <- if (condition == "count") targets[!is.na(refIndex[targets])] else targets

    feather <- sc$measure == "state" & !is.na(sc$n) &
        !(sc$scale %in% c("pct", "prop"))
    take <- which(st$inRec & st$inSide & feather)
    parts <- vector("list", nrow(lt$tab))
    relevant <- unique(c(targets, refIndex[valid]))
    relevant <- relevant[!is.na(relevant)]
    for (i in relevant) {
        d <- lt$tab[i, , drop = FALSE]
        j <- take[sc$side[take] == d$side & sc$tract[take] == d$tract]
        expected <- layout$n[lt$rows[[i]]]
        if (any(!(sc$n[j] %in% expected))) {
            stop("Unexpected feather number outside layout: ",
                 d$side, "/", d$tract, ".", call. = FALSE)
        }
        j <- j[st$used[st$jRec[j]]]
        parts[[i]] <- split(j, factor(st$gRec[st$jRec[j]],
                                      levels = seq_along(grp$rows)))
    }
    ## Check globally whether requested k values are feasible in at
    ## least one reference layout, retaining smaller feasible subsets
    ## for other layouts. No data are inferred for infeasible classes.
    if (condition == "count" && !is.null(k) && length(valid)) {
        maxK <- max(lengths(lt$rows[refIndex[valid]]))
        if (!any(k <= maxK)) stop("Requested k exceeds the reference layout.", call. = FALSE)
    }

    ans <- vector("list", length(grp$rows))
    for (g in seq_along(grp$rows)) {
        ii <- st$ir[grp$rows[[g]]]
        sel <- st$selected[[g]]
        recID <- rec$recID[sel]
        noID <- if (is.null(st$ids)) 0L else sum(is.na(st$ids[ii]))
        ## Memoise reference counts within the stratum: one exact
        ## count per selected record, computed with moultN's helper.
        cache <- vector("list", nrow(lt$tab))
        rows <- list()

        for (i in valid) {
            expected <- sort(layout$n[lt$rows[[i]]])
            d <- sc[parts[[i]][[g]], , drop = FALSE]
            r <- refIndex[i]
            if (condition == "count") {
                nRefFea <- length(lt$rows[[r]])
                if (is.null(cache[[r]])) {
                    rc <- moultNCount(sc[parts[[r]][[g]], , drop = FALSE],
                                      recID, nRefFea, type)
                    cache[[r]] <- rc
                }
                rc <- cache[[r]]
                count <- if (refTarget == "moult") rc$nExact else rc$nRetExact
                nRefExact <- sum(!is.na(count))
                nRefAbsent <- sum(rc$nPresent == 0L)
                nRefUnknown <- length(recID) - nRefExact - nRefAbsent
                classes <- if (is.null(k)) seq.int(0L, nRefFea) else k[k <= nRefFea]
                refName <- lt$tab$tract[r]
                rt <- refTarget
            } else {
                nRefFea <- nRefExact <- nRefAbsent <- nRefUnknown <- NA_integer_
                classes <- NA_integer_
                refName <- rt <- NA_character_
            }
            for (kk in classes) {
                ids <- if (condition == "none") recID else recID[which(count == kk)]
                val <- moultProfileTab(d, ids, expected, type, target)
                rows[[length(rows) + 1L]] <- cbind(
                    grp$tab[rep(g, length(expected)), , drop = FALSE],
                    lt$tab[rep(i, length(expected)), , drop = FALSE],
                    unit = unit, type = type, target = target,
                    condition = condition, ref = refName, refTarget = rt, k = kk,
                    nRec = length(ii), nRecNoID = noID, nSelected = length(sel),
                    nRefFea = nRefFea, nRefExact = nRefExact,
                    nRefAbsent = nRefAbsent, nRefUnknown = nRefUnknown, val)
            }
        }
        if (length(rows)) ans[[g]] <- do.call(rbind, rows)
    }
    keep <- !vapply(ans, is.null, logical(1))
    if (any(keep)) {
        ans <- do.call(rbind, ans[keep])
    } else {
        ans <- cbind(grp$tab[FALSE, , drop = FALSE], lt$tab[FALSE, , drop = FALSE],
                     data.frame(unit = character(), type = character(),
                                target = character(), condition = character(),
                                ref = character(), refTarget = character()))
        for (nm in setdiff(cols, c("side", "tract", "unit", "type", "target",
                                  "condition", "ref", "refTarget", "prop"))) {
            ans[[nm]] <- integer()
        }
        ans$prop <- numeric()
    }
    row.names(ans) <- NULL
    settings <- st$settings
    settings$type <- type
    settings$target <- target
    settings$condition <- condition
    settings$ref <- ref
    settings$refTarget <- if (condition == "count") refTarget else NA_character_
    settings$k <- k
    settings$tract <- tract
    settings$layout <- layout
    attr(ans, "settings") <- settings
    attr(ans, "strata") <- st$strata
    attr(ans, "counts") <- c(st$counts, nLayoutTargets = length(targets),
                             nLayoutNoRef = noRef)
    class(ans) <- c("moultProfile", "data.frame")

    if (st$counts[["nRecNoID"]] > 0L) {
        warning(st$counts[["nRecNoID"]],
                " eligible capture(s) lacking individual ID excluded.", call. = FALSE)
    }
    if (noRef) {
        warning(noRef, " target side/tract layout(s) lacking a same-side reference skipped.",
                call. = FALSE)
    }
    ans
}


##' Draw a feather position profile as a bar panel
##'
##' @param d Rows for a single stratum, tract and reference class.
##' @param label Panel label.
##' @param col Bar colour.
##' @param reverse Logical. Reverse the recorded feather-number order.
##' @param showN Logical. Show position-specific denominators.
##' @param row,column Panel indices in the outer grid layout.
##' @return Invisible NULL; draws to the current graphics device.
##' @keywords internal
moultProfileBar <- function(d, label, col, reverse, showN, row, column) {

    d <- d[order(d$n, decreasing = reverse), , drop = FALSE]
    xp <- seq_len(nrow(d))
    grid::pushViewport(grid::viewport(layout.pos.row = row, layout.pos.col = column))
    on.exit(grid::popViewport())
    grid::grid.text(label, y = .96, gp = grid::gpar(cex = .76))
    grid::grid.text(paste0("N = ", d$nUnit[1L], " selected"), y = .89,
                    gp = grid::gpar(cex = .68))
    grid::pushViewport(grid::viewport(x = .54, y = .45, width = .77,
                                      height = .61, xscale = c(.5, length(xp) + .5),
                                      yscale = c(0, 1)))
    on.exit(grid::popViewport(), add = TRUE, after = FALSE)
    grid::grid.rect(gp = grid::gpar(fill = NA, col = "grey75"))
    pos <- which(!is.na(d$prop) & d$prop > 0)
    zero <- which(!is.na(d$prop) & d$prop == 0)
    if (length(pos)) {
        grid::grid.rect(x = xp[pos], y = d$prop[pos] / 2,
                        width = .8, height = d$prop[pos], default.units = "native",
                        gp = grid::gpar(fill = col, col = "grey25"))
    }
    if (length(zero)) {
        grid::grid.points(x = xp[zero], y = rep(0, length(zero)), pch = 16,
                          size = grid::unit(1.3, "mm"), default.units = "native",
                          gp = grid::gpar(col = col))
    }
    if (!any(!is.na(d$prop))) {
        grid::grid.text("No classifiable observations", gp = grid::gpar(cex = .8))
    }
    grid::grid.xaxis(at = xp, label = as.character(d$n), gp = grid::gpar(cex = .65))
    grid::grid.yaxis(at = seq(0, 1, .25), label = paste0(seq(0, 100, 25), "%"),
                     gp = grid::gpar(cex = .65))
    if (showN) {
        grid::grid.text(as.character(d$nKnown), x = xp,
                        y = grid::unit(1, "npc") + grid::unit(.35, "lines"),
                        default.units = "native", gp = grid::gpar(cex = .62))
    }
    invisible(NULL)
}


##' Draw a conditional feather profile heatmap
##'
##' @param d Rows of one stratum and target tract, across count classes.
##' @param label Panel label.
##' @param pal Function mapping a numeric vector of proportions to colours.
##' @param reverse Logical. Reverse the recorded feather-number order.
##' @param showN Logical. Show the actual classifiable N inside cells.
##' @param row,column Panel indices in the outer grid layout.
##' @return Invisible NULL; draws to the current graphics device.
##' @keywords internal
moultProfileHeat <- function(d, label, pal, reverse, showN, row, column) {

    ns <- sort(unique(d$n), decreasing = reverse)
    ks <- sort(unique(d$k))
    xp <- match(d$n, ns)
    yp <- match(d$k, ks)
    good <- !is.na(d$prop)
    fill <- if (any(good)) pal(d$prop[good]) else character()
    if (!is.character(fill) || length(fill) != sum(good) || anyNA(fill)) {
        stop("pal must return a valid colour for every supplied proportion.",
             call. = FALSE)
    }
    rgb <- if (length(fill)) grDevices::col2rgb(fill) else matrix(0, 3L, 0L)
    ## Choose contrasting text colours for both grayscale and custom palettes.
    lum <- if (length(fill)) drop(c(.299, .587, .114) %*% rgb) / 255 else numeric()
    textCol <- rep("grey35", nrow(d))
    textCol[good] <- ifelse(lum < .48, "white", "black")

    grid::pushViewport(grid::viewport(layout.pos.row = row, layout.pos.col = column))
    on.exit(grid::popViewport())
    grid::grid.text(label, y = .96, gp = grid::gpar(cex = .76))
    grid::grid.text(paste0("N = ", d$nRefExact[1L], "/", d$nSelected[1L],
                           " exact reference"), y = .89, gp = grid::gpar(cex = .68))
    grid::pushViewport(grid::viewport(x = .54, y = .45, width = .77,
                                      height = .65,
                                      xscale = c(.5, length(ns) + .5),
                                      yscale = c(.5, length(ks) + .5)))
    on.exit(grid::popViewport(), add = TRUE, after = FALSE)
    grid::grid.rect(gp = grid::gpar(fill = NA, col = "grey75"))
    if (any(good)) {
        grid::grid.rect(x = xp[good], y = yp[good], width = 1, height = 1,
                        default.units = "native", gp = grid::gpar(fill = fill,
                                                                  col = "grey65"))
    }
    if (any(!good)) {
        grid::grid.rect(x = xp[!good], y = yp[!good], width = .95, height = .95,
                        default.units = "native",
                        gp = grid::gpar(fill = NA, col = "grey60", lty = 2))
    }
    if (showN) {
        grid::grid.text(as.character(d$nKnown), x = xp, y = yp,
                        default.units = "native", gp = grid::gpar(col = textCol,
                                                                      cex = .61))
    }
    grid::grid.xaxis(at = seq_along(ns), label = as.character(ns), gp = grid::gpar(cex = .65))
    grid::grid.yaxis(at = seq_along(ks), label = as.character(ks), gp = grid::gpar(cex = .65))
    invisible(NULL)
}


##' Plot feather renewal and retention profiles
##'
##' @param x Data frame from \code{moultProfile()}.
##' @param ... Unused.
##' @param type "auto" (bar for unconditional, heat for conditional),
##' "bar" for position-specific bars, or "heat" for conditional
##' count-by-position matrices. Conditional bars use a panel per k.
##' @param k Optional count-class filter for conditional plots.
##' @param ncol Number of panels per row, or NULL for automatic layout.
##' @param col Bar colour.
##' @param pal Function mapping proportions to colours for heatmaps.
##' Default colSc() maps 0 to white and 1 to black. Unclassifiable
##' cells have dashed borders independently of the palette.
##' @param reverse Logical. Display feather numbers in descending order.
##' @param showN Logical. Display classifiable denominators above bars
##' or inside heatmap cells.
##' @param newpage Logical. Start a new grid page.
##' @return Invisibly returns the input profile (restricted to k if used).
##' @export
plot.moultProfile <- function(x, ..., type = c("auto", "bar", "heat"),
                              k = NULL, ncol = NULL, col = "grey40",
                              pal = colSc, reverse = FALSE,
                              showN = TRUE, newpage = TRUE) {

    type <- match.arg(type)
    st <- attr(x, "settings", exact = TRUE)
    if (!inherits(x, "moultProfile") || !is.data.frame(x) ||
        !is.list(st) || !is.character(st$by)) {
        stop("Expected a moultProfile object.", call. = FALSE)
    }
    for (v in list(reverse, showN, newpage)) {
        if (!is.logical(v) || length(v) != 1L || is.na(v)) {
            stop("reverse, showN and newpage must be TRUE or FALSE.", call. = FALSE)
        }
    }
    if (!is.function(pal)) stop("pal must be a colour mapping function.", call. = FALSE)
    if (!is.null(ncol) && (!is.numeric(ncol) || is.complex(ncol) ||
        length(ncol) != 1L || !is.finite(ncol) || ncol < 1L || ncol != floor(ncol))) {
        stop("ncol must be a positive integer.", call. = FALSE)
    }
    conditional <- st$condition == "count"
    if (type == "auto") type <- if (conditional) "heat" else "bar"
    if (type == "heat" && !conditional) {
        stop("Heatmaps require profiles with condition = 'count'.", call. = FALSE)
    }
    if (!is.null(k)) {
        if (!conditional || !is.numeric(k) || is.complex(k) || !length(k) ||
            any(!is.finite(k) | k < 0 | k != floor(k))) {
            stop("k requires a conditional profile and non-negative integers.",
                 call. = FALSE)
        }
        x <- x[x$k %in% k, , drop = FALSE]
    }
    keys <- c(st$by, "side", "tract", "unit", "type", "target", "ref", "refTarget")
    panel <- c(keys, if (type == "bar" && conditional) "k")
    if (!all(c(keys, "k", "n", "nKnown", "prop", "nUnit", "nRefExact", "nSelected") %in% names(x)) ||
        anyDuplicated(x[c(keys, "k", "n")]) ||
        any(!is.finite(x$n) | x$n < 1 | x$n != floor(x$n)) ||
        any(!is.finite(x$nKnown) | x$nKnown < 0 | x$nKnown != floor(x$nKnown)) ||
        any(!is.na(x$prop) & (!is.finite(x$prop) | x$prop < 0 | x$prop > 1)) ||
        any(is.na(x$prop) != (x$nKnown == 0L))) {
        stop("Invalid moultProfile plot data.", call. = FALSE)
    }
    grp <- extGroups(x[panel])
    np <- nrow(grp$tab)
    if (newpage) grid::grid.newpage()
    if (!np) {
        grid::grid.text("No comparable feather profiles")
        return(invisible(x))
    }
    nc <- if (is.null(ncol)) min(2L, np) else as.integer(min(ncol, np))
    nr <- ceiling(np / nc)
    grid::pushViewport(grid::viewport(layout = grid::grid.layout(
        nr + 2L, nc, heights = grid::unit.c(grid::unit(1.5, "lines"),
                           grid::unit(rep(1, nr), "null"), grid::unit(2.4, "lines")))))
    on.exit(grid::popViewport())
    what <- if (st$target == "retained") "retained" else
        if (st$type == "started") "with replacement started" else "renewed"
    title <- paste0("% of classifiable units: feather ", what)
    grid::grid.text(title, vp = grid::viewport(layout.pos.row = 1L,
                    layout.pos.col = c(1L, nc)), gp = grid::gpar(cex = .85))
    for (i in seq_len(np)) {
        d <- x[grp$rows[[i]], , drop = FALSE]
        labs <- c(st$by, "side", "tract")
        label <- paste(paste(labs, vapply(d[labs], function(v)
            as.character(v[1L]), character(1)), sep = "="), collapse = " | ")
        if (conditional) {
            rw <- if (d$refTarget[1L] == "retained") "retained" else
                if (d$type[1L] == "started") "started" else "renewed"
            label <- paste0(label, " | ", d$ref[1L], " ", rw,
                            if (type == "bar") paste0(" = ", d$k[1L]) else "")
        }
        if (type == "bar") {
            moultProfileBar(d, label, col, reverse, showN,
                            row = (i - 1L) %/% nc + 2L,
                            column = (i - 1L) %% nc + 1L)
        } else {
            moultProfileHeat(d, label, pal, reverse, showN,
                             row = (i - 1L) %/% nc + 2L,
                             column = (i - 1L) %% nc + 1L)
        }
    }
    foot <- if (type == "bar") {
        paste0("Feather number", if (showN) " | N above bars" else "")
    } else {
        paste0("X: feather number | Y: exact reference count",
               if (showN) " | numbers: classifiable N" else "",
               "\n", if (identical(pal, colSc)) "White = 0%; black = 100%; " else
                    "Custom palette; ", "dashed = NA")
    }
    grid::grid.text(foot, vp = grid::viewport(layout.pos.row = nr + 2L,
                    layout.pos.col = c(1L, nc)), gp = grid::gpar(cex = .76))
    invisible(x)
}
