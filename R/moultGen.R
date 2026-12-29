##' Define the juvenile origin of identified generation labels
##'
##' @param origin Optional named character vector mapping additional
##' decoded generation labels to "juvenile" or "nonJuvenile".
##' @param labels Character vector of labels in the code dictionary.
##' @return Named character vector of origin classifications.
##' @keywords internal
genOrigin <- function(origin, labels) {

    map <- c(juvenile = "juvenile",
             olderSummer = "nonJuvenile", summer = "nonJuvenile",
             winter = "nonJuvenile", earlyWinter = "nonJuvenile",
             lateWinter = "nonJuvenile", reference = "nonJuvenile",
             nonJuvenile = "nonJuvenile")

    if (is.null(origin)) return(map)

    if (!is.character(origin) || !length(origin) || is.null(names(origin)) ||
        anyNA(names(origin)) || any(!nzchar(names(origin))) ||
        anyDuplicated(names(origin)) || anyNA(origin) ||
        any(!(origin %in% c("juvenile", "nonJuvenile"))) ||
        any(!(names(origin) %in% labels))) {
        stop("origin must map distinct dictionary generation labels to ",
             "'juvenile' or 'nonJuvenile'.", call. = FALSE)
    }
    ## 'old' explicitly means relative age, not biological origin.
    if ("old" %in% names(origin)) {
        stop("The relative label 'old' cannot establish juvenile origin. ",
             "Use an explicitly identified generation instead.", call. = FALSE)
    }
    j <- intersect(names(origin), names(map))
    if (any(origin[j] != map[j])) {
        stop("origin cannot redefine standard generation labels.", call. = FALSE)
    }
    c(map, origin[setdiff(names(origin), names(map))])
}


##' Classify observed generation evidence and juvenile origin
##'
##' @param sc Decoded categorical feather observations.
##' @param origin Named generation-to-origin mapping from genOrigin().
##' @return Data frame with recorded label, origin and in-growth flag.
##' @details A labelled retained feather can establish origin only
##' when its label does. Relative old feathers remain unresolved
##' for origin. Unknown and growing feathers are not assigned a
##' generation even if the reference period or age is known.
##' @keywords internal
genClass <- function(sc, origin) {

    z <- rep(NA_character_, nrow(sc))
    ok <- sc$status == "observed" & sc$decodeStatus == "decoded" &
        sc$state %in% c("retained", "generation")

    z[ok] <- sc$generation[ok]
    growing <- moultGrowing(sc)

    data.frame(label = z, origin = unname(origin[match(z, names(origin))]),
               growing = growing, stringsAsFactors = FALSE)
}


##' Summarise generation categories across positions in one tract
##'
##' @param sc Decoded selected observations with genClass() fields.
##' @param expected Integer expected feather numbers.
##' @param nUnit Number of selected capture or individual units.
##' @param type "generation" for labels or "origin" for juvenile origin.
##' @param lev Character output categories in desired order.
##' @return Long data frame of counts, coverage and proportions.
##' @keywords internal
genTab <- function(sc, expected, nUnit, type, lev) {

    nf <- length(expected)
    nc <- length(lev)
    j <- match(sc$n, expected)
    z <- if (type == "generation") sc$label else sc$origin
    k <- match(z, lev)

    known <- tabulate(j[!is.na(z)], nbins = nf)
    count <- tabulate(j + (k - 1L) * nf, nbins = nf * nc)
    absent <- tabulate(j[sc$status == "absent"], nbins = nf)
    present <- nUnit - absent
    noScore <- nUnit - tabulate(j, nbins = nf)
    labKnown <- tabulate(j[!is.na(sc$label)], nbins = nf)
    orgKnown <- tabulate(j[!is.na(sc$origin)], nbins = nf)
    old <- tabulate(j[sc$label %in% "old"], nbins = nf)
    growing <- tabulate(j[sc$growing], nbins = nf)

    i <- rep(seq_len(nf), times = nc)
    prop <- rep(NA_real_, nf * nc)
    ok <- known[i] > 0L
    prop[ok] <- count[ok] / known[i[ok]]
    coverage <- rep(NA_real_, nf)
    ok <- present > 0L
    coverage[ok] <- known[ok] / present[ok]

    ## Counts other than nGen repeat across category rows because
    ## they describe the same population and feather denominator.
    data.frame(n = expected[i], generation = rep(lev, each = nf),
               nUnit = nUnit, nPresent = present[i], nKnown = known[i],
               nGen = count, nAbsent = absent[i],
               nUnknown = present[i] - known[i], nNoScore = noScore[i],
               nLabelKnown = labKnown[i], nOriginKnown = orgKnown[i],
               nOld = old[i], nGrowing = growing[i],
               coverage = coverage[i], prop = prop,
               stringsAsFactors = FALSE)
}


##' Summarise feather generations and retained juvenile origin
##'
##' Estimate the empirical distribution of recorded generation labels
##' or the frequency of juvenile versus non-juvenile feathers along
##' each tract. These are distinct from replacement relative to the
##' reference moult episode, as estimated by moultExt().
##'
##' @param x Moult object processed with \code{moultDecode()}.
##' @param by,id,side,period,active,recap,time Grouping, filtering and
##' capture selection as in \code{moultN()}. By default, select
##' non-active cards; period and activity remain separate strata.
##' @param tract Character vector of tract identifiers, or NULL for
##' all individually scored layout tracts.
##' Requested tracts must occur in the full expected feather layout.
##' @param layout Expected side/tract/n keys. NULL uses the categorical
##' feather keys of x$map; required for long-format data without a map.
##' @param type Character. "generation" summarises recorded generation
##' labels, including relative or incompletely resolved labels such as
##' old and winter. "origin" estimates the distribution of juvenile
##' versus nonJuvenile among feathers of known biological origin.
##' @param origin Optional named character vector for additional custom
##' generation labels, with values "juvenile" or "nonJuvenile".
##' Standard origin meanings cannot be overridden; "old" never implies
##' juvenile or non-juvenile. Custom labels without an origin mapping
##' remain unresolved for the origin analysis.
##'
##' @return Data frame of class moultGen. Each row represents a
##' metadata stratum, side, tract, position n and generation category.
##' The category is in generation even when type = "origin".
##' \itemize{
##'   \item nRec, nRecNoID: eligible captures and those lacking an ID.
##'   \item nUnit, nPresent: selected units and applicable positions
##'   after removing explicitly anatomically absent ones.
##'   \item nKnown, nGen: units classifiable for the selected type
##'   and units assigned to the given category.
##'   \item nUnknown, nAbsent, nNoScore: unresolved applicable
##'   positions, explicitly absent positions and expected positions
##'   lacking any categorical score row, respectively.
##'   \item nLabelKnown, nOriginKnown: counts with an interpretable
##'   recorded generation label and with identified juvenile origin.
##'   \item nOld: count labelled old (origin unresolved); nGrowing:
##'   count decoded as growing, shed or sheathed.
##'   \item coverage: nKnown / nPresent; prop: nGen / nKnown.
##'   Both ratios are NA when their denominator is zero.
##' }
##' Counts other than nGen repeat across category rows at a position.
##' Selection settings and capture diagnostics are stored as attributes.
##'
##' @details
##' The label distribution describes what the protocol distinguishes,
##' not necessarily a distribution over exact biological generations.
##' For example, an unspecified winter label is not assigned to
##' earlyWinter or lateWinter, an olderSummer label may represent more
##' than one episode, and old is not synonymous with juvenile.
##' Zero frequency of a recorded label does not demonstrate biological
##' absence of that generation when the protocol cannot identify it.
##' For juvenile retention, use type = "origin"; an old IBERMUDA code
##' contributes to the label distribution but not its origin denominator.
##' MUDA 2009 code 1 explicitly identifies a juvenile feather.
##'
##' A standard summer, olderSummer, winter, earlyWinter or lateWinter
##' label denotes a post-juvenile feather generation; reference denotes
##' a custom dictionary's completed reference-moult generation. Use
##' these standard labels only with their documented meanings. The
##' function does not infer a feather's generation from age, reference
##' period, size, wear, a growing state or capture date. A missing
##' reference period does not preclude identifying a generation.
##'
##' Output categories for type = "generation" are the defined labels
##' in the dictionaries used by eligible categorical score rows
##' (all stored dictionary labels if none are represented). Absent
##' categories in a stratum remain zero when there is a known
##' denominator. All expected layout positions are retained and no
##' missing observations are imputed. If no generation labels are
##' defined, standard categories are displayed with NA proportions.
##'
##' Comparisons across protocols must consider different classification
##' resolution, especially old labels and winter sub-periods. Group
##' by a capture-level protocol field when available, or analyse each
##' protocol separately. Differences in coverage may reflect
##' informative missingness; estimates are conditional on classification.
##' Non-active cards need not represent a finished episode.
##' No exact year, episode number or longitudinal history is inferred.
##'
##' @references Jenni, L. & Winkler, R. (2020). The Biology of Moult
##' in Birds. Helm, pp. 58-64. Jenni et al. (2026). Moult, ageing and
##' sexing of European Hoopoe, Bee-eater, Kingfisher and woodpeckers.
##' Ringing & Migration 41:1-70.
##' @seealso \code{moultDecode()}, \code{moultExt()}, \code{moultProfile()},
##' \code{moultStrata()} for capture selection by eligible stratum.
##' @export
moultGen <- function(x, by = character(), id = NULL, side = NULL,
                     period = NULL, active = FALSE,
                     recap = c("error", "first", "last"), time = NULL,
                     tract = NULL, layout = NULL,
                     type = c("generation", "origin"), origin = NULL) {

    type <- match.arg(type)
    recap <- match.arg(recap)
    if (!is.list(x) || !is.list(x$decode) ||
        is.null(x$decode$dictionary) || is.null(x$decode$assumeNonActive)) {
        stop("Use moultDecode() before moultGen().", call. = FALSE)
    }

    x <- moultDecode(x, dict = x$decode$dictionary,
                     assumeNonActive = x$decode$assumeNonActive)
    layout <- tractLayout(x, layout)
    tract <- chkTract(tract, layout)
    dict <- x$decode$dictionary
    eligibleDict <- dict$defined & dict$state %in% c("generation", "retained") &
        !is.na(dict$generation)
    om <- genOrigin(origin, unique(dict$generation[eligibleDict]))

    cols <- c("side", "tract", "n", "unit", "type", "generation",
              "nRec", "nRecNoID", "nUnit", "nPresent", "nKnown",
              "nGen", "nAbsent", "nUnknown", "nNoScore", "nLabelKnown",
              "nOriginKnown", "nOld", "nGrowing", "coverage", "prop")
    st <- extSetup(x, by, id, side, period, active, recap, time, cols)
    rec <- st$rec
    sc <- st$sc
    grp <- st$grp

    if (!is.null(side)) layout <- layout[layout$side %in% side, , drop = FALSE]
    if (!is.null(tract)) layout <- layout[layout$tract %in% tract, , drop = FALSE]
    lt <- extGroups(layout[c("side", "tract")])

    feather <- sc$measure == "state" & !is.na(sc$n) &
        !(sc$scale %in% c("prop", "pct"))
    take <- which(st$inRec & st$inSide & feather)
    parts <- vector("list", nrow(lt$tab))
    scales <- character()
    for (i in seq_len(nrow(lt$tab))) {
        d <- lt$tab[i, , drop = FALSE]
        j <- take[sc$side[take] == d$side & sc$tract[take] == d$tract]
        expected <- layout$n[lt$rows[[i]]]
        if (any(!(sc$n[j] %in% expected))) {
            stop("Unexpected feather number outside layout: ",
                 d$side, "/", d$tract, ".", call. = FALSE)
        }
        scales <- union(scales, sc$scale[j])
        j <- j[st$used[st$jRec[j]]]
        parts[[i]] <- split(j, factor(st$gRec[st$jRec[j]],
                                      levels = seq_along(grp$rows)))
    }

    ord <- c("juvenile", "olderSummer", "summer", "winter",
               "earlyWinter", "lateWinter", "reference", "nonJuvenile", "old")
    if (type == "generation") {
        pr <- intersect(scales, dict$protocol)
        use <- if (length(pr)) dict$protocol %in% pr else rep(TRUE, nrow(dict))
        labs <- unique(dict$generation[eligibleDict & use])
        lev <- if (length(labs)) c(intersect(ord, labs), setdiff(labs, ord)) else ord
    } else {
        lev <- c("juvenile", "nonJuvenile")
    }

    ## Keep helper fields local; never overwrite user score columns.
    cl <- genClass(sc, om)
    val <- cbind(sc[c("recID", "side", "tract", "n", "status")], cl)
    ans <- vector("list", length(grp$rows))
    for (g in seq_along(grp$rows)) {
        ii <- st$ir[grp$rows[[g]]]
        sel <- st$selected[[g]]
        noID <- if (is.null(st$ids)) 0L else sum(is.na(st$ids[ii]))
        rows <- vector("list", nrow(lt$tab))
        for (i in seq_len(nrow(lt$tab))) {
            expected <- sort(layout$n[lt$rows[[i]]])
            tab <- genTab(val[parts[[i]][[g]], , drop = FALSE],
                          expected, length(sel), type, lev)
            nr <- nrow(tab)
            rows[[i]] <- cbind(grp$tab[rep(g, nr), , drop = FALSE],
                               lt$tab[rep(i, nr), , drop = FALSE],
                               unit = st$settings$unit, type = type,
                               nRec = length(ii), nRecNoID = noID, tab)
        }
        if (length(rows)) ans[[g]] <- do.call(rbind, rows)
    }

    keep <- !vapply(ans, is.null, logical(1))
    if (any(keep)) {
        ans <- do.call(rbind, ans[keep])
    } else {
        ans <- cbind(grp$tab[FALSE, , drop = FALSE],
                     lt$tab[FALSE, , drop = FALSE],
                     data.frame(unit = character(), type = character(),
                                generation = character()))
        for (nm in setdiff(cols, c("side", "tract", "unit", "type",
                                  "generation", "coverage", "prop"))) {
            ans[[nm]] <- integer()
        }
        ans$coverage <- ans$prop <- numeric()
    }
    row.names(ans) <- NULL
    settings <- st$settings
    settings$type <- type
    settings$origin <- om
    settings$levels <- lev
    settings$tract <- tract
    settings$layout <- layout
    attr(ans, "settings") <- settings
    attr(ans, "strata") <- st$strata
    attr(ans, "counts") <- st$counts
    class(ans) <- c("moultGen", "data.frame")

    if (st$counts[["nRecNoID"]] > 0L) {
        warning(st$counts[["nRecNoID"]],
                " eligible capture(s) lacking individual ID excluded.",
                call. = FALSE)
    }
    ans
}


##' Draw a feather generation frequency matrix
##'
##' @param d Rows from one stratum, side and tract.
##' @param label Panel label.
##' @param lev Character vector of displayed generation categories.
##' @param pal Function mapping proportions to colours.
##' @param reverse Logical. Reverse feather numbering.
##' @param showN Logical. Show position-specific denominators.
##' @param row,column Panel indices in the outer grid layout.
##' @return Invisible NULL; draws into the current grid viewport.
##' @keywords internal
genHeat <- function(d, label, lev, pal, reverse, showN, row, column) {

    ns <- sort(unique(d$n), decreasing = reverse)
    xp <- match(d$n, ns)
    yp <- length(lev) + 1L - match(d$generation, lev)
    good <- !is.na(d$prop)
    fill <- if (any(good)) pal(d$prop[good]) else character()
    if (!is.character(fill) || length(fill) != sum(good) || anyNA(fill)) {
        stop("pal must return a colour for every classifiable proportion.",
             call. = FALSE)
    }
    if (length(fill)) grDevices::col2rgb(fill)

    grid::pushViewport(grid::viewport(layout.pos.row = row, layout.pos.col = column))
    on.exit(grid::popViewport())
    grid::grid.text(label, y = .96, gp = grid::gpar(cex = .76))
    grid::grid.text(paste0("N = ", d$nUnit[1L], " selected"), y = .89,
                    gp = grid::gpar(cex = .68))

    ## Use a text-derived left margin for categorical row labels.
    labelWidth <- max(grid::stringWidth(lev)) + grid::unit(2.5, "mm")
    grid::pushViewport(grid::viewport(
        x = labelWidth + grid::unit(2, "mm"), just = c("left", "centre"),
        y = .45, height = .62,
        width = grid::unit(.96, "npc") - labelWidth - grid::unit(2, "mm"),
        xscale = c(.5, length(ns) + .5),
        yscale = c(.5, length(lev) + .5)))
    on.exit(grid::popViewport(), add = TRUE, after = FALSE)

    if (any(good)) {
        grid::grid.rect(x = xp[good], y = yp[good], width = 1, height = 1,
                        default.units = "native",
                        gp = grid::gpar(fill = fill, col = "grey65"))
    }
    if (any(!good)) {
        grid::grid.rect(x = xp[!good], y = yp[!good], width = .95, height = .95,
                        default.units = "native",
                        gp = grid::gpar(fill = NA, col = "grey60", lty = 2))
    }
    grid::grid.xaxis(at = seq_along(ns), label = as.character(ns),
                     gp = grid::gpar(cex = .65))
    grid::grid.text(lev, x = grid::unit(0, "npc") - grid::unit(1.5, "mm"),
                    y = grid::unit(rev(seq_along(lev)), "native"),
                    just = "right", gp = grid::gpar(cex = .72))
    if (showN) {
        grid::grid.text(as.character(d$nKnown[match(ns, d$n)]),
                        x = grid::unit(seq_along(ns), "native"),
                        y = grid::unit(1, "npc") + grid::unit(.35, "lines"),
                        gp = grid::gpar(cex = .65))
    }
    invisible(NULL)
}


##' Plot population feather generation frequencies
##'
##' @param x Data frame from \code{moultGen()}.
##' @param ... Unused.
##' @param generation Optional displayed category labels. NULL shows
##' all categories. Filtering does not change frequency denominators.
##' @param pal Function mapping probabilities to colours. By default
##' colSc() gives white at zero, black at one; NA cells are dashed.
##' @param ncol Number of panels per row, or NULL for automatic layout.
##' @param reverse Logical. Display feather numbers in descending order.
##' @param showN Logical. Display the classifiable N above each column.
##' @param newpage Logical. Start a new grid page.
##' @return Invisibly returns the input moultGen object.
##' @export
plot.moultGen <- function(x, ..., generation = NULL, pal = colSc,
                          ncol = NULL, reverse = FALSE, showN = TRUE,
                          newpage = TRUE) {

    st <- attr(x, "settings", exact = TRUE)
    if (!inherits(x, "moultGen") || !is.data.frame(x) || !is.list(st) ||
        !is.character(st$by) || !is.character(st$levels) ||
        !length(st$levels) || anyDuplicated(st$levels)) {
        stop("Expected a moultGen object.", call. = FALSE)
    }
    for (v in list(reverse, showN, newpage)) {
        if (!is.logical(v) || length(v) != 1L || is.na(v)) {
            stop("reverse, showN and newpage must be TRUE or FALSE.",
                 call. = FALSE)
        }
    }
    if (!is.function(pal)) stop("pal must be a colour mapping function.", call. = FALSE)
    if (!is.null(ncol) && (!is.numeric(ncol) || is.complex(ncol) ||
        length(ncol) != 1L || !is.finite(ncol) || ncol < 1L ||
        ncol != floor(ncol))) {
        stop("ncol must be a positive integer.", call. = FALSE)
    }

    lev <- st$levels
    if (!is.null(generation)) {
        if (!is.character(generation) || !length(generation) || anyNA(generation) ||
            any(!(generation %in% lev))) {
            stop("generation must contain available category labels.", call. = FALSE)
        }
        lev <- lev[lev %in% generation]
    }
    keys <- c(st$by, "side", "tract", "unit", "type")
    if (!all(c(keys, "n", "generation", "nKnown", "nUnit", "prop") %in% names(x)) ||
        anyDuplicated(x[c(keys, "n", "generation")]) ||
        any(!is.finite(x$n) | x$n < 1 | x$n != floor(x$n)) ||
        any(!(x$generation %in% st$levels)) ||
        any(!is.finite(x$nKnown) | x$nKnown < 0 | x$nKnown != floor(x$nKnown)) ||
        any(!is.na(x$prop) & (!is.finite(x$prop) | x$prop < 0 | x$prop > 1)) ||
        any(is.na(x$prop) != (x$nKnown == 0L))) {
        stop("Invalid moultGen plot data.", call. = FALSE)
    }

    d <- x[x$generation %in% lev, , drop = FALSE]
    grp <- extGroups(d[keys])
    np <- nrow(grp$tab)
    if (newpage) grid::grid.newpage()
    if (!np) {
        grid::grid.text("No comparable feather generations")
        return(invisible(x))
    }

    nc <- if (is.null(ncol)) min(2L, np) else as.integer(min(ncol, np))
    nr <- ceiling(np / nc)
    grid::pushViewport(grid::viewport(layout = grid::grid.layout(
        nr + 2L, nc, heights = grid::unit.c(grid::unit(1.6, "lines"),
            grid::unit(rep(1, nr), "null"), grid::unit(3, "lines")))))
    on.exit(grid::popViewport())

    title <- if (st$type == "origin")
        "% among feathers of known juvenile/non-juvenile origin" else
        "% among feathers with a recorded generation label"
    grid::grid.text(title, vp = grid::viewport(layout.pos.row = 1L,
                    layout.pos.col = c(1L, nc)), gp = grid::gpar(cex = .85))

    for (i in seq_len(np)) {
        a <- d[grp$rows[[i]], , drop = FALSE]
        labs <- c(st$by, "side", "tract")
        label <- paste(paste(labs, vapply(a[labs], function(v)
            as.character(v[1L]), character(1)), sep = "="), collapse = " | ")
        genHeat(a, label, lev, pal, reverse, showN,
                row = (i - 1L) %/% nc + 2L,
                column = (i - 1L) %% nc + 1L)
    }

    ## Continuous colour semantics are shared by all categories.
    z <- seq(0, 1, length.out = 11L)
    fill <- pal(z)
    if (!is.character(fill) || length(fill) != length(z) || anyNA(fill)) {
        stop("pal must return a colour for every supplied probability.", call. = FALSE)
    }
    grDevices::col2rgb(fill)
    grid::pushViewport(grid::viewport(layout.pos.row = nr + 2L,
                                      layout.pos.col = c(1L, nc)))
    on.exit(grid::popViewport(), add = TRUE, after = FALSE)
    xp <- seq(.24, .64, length.out = length(z))
    grid::grid.rect(x = xp, y = .65, width = .04, height = .23,
                    gp = grid::gpar(fill = fill, col = "grey65"))
    grid::grid.text(c("0%", "100%"), x = c(xp[1L], xp[length(xp)]),
                    y = .36, gp = grid::gpar(cex = .65))
    grid::grid.rect(x = .78, y = .65, width = .05, height = .23,
                    gp = grid::gpar(fill = NA, col = "grey60", lty = 2))
    grid::grid.text("NA", x = .78, y = .36, gp = grid::gpar(cex = .65))
    grid::grid.text(paste0("Feather number", if (showN) " | N above columns" else ""),
                    y = .08, gp = grid::gpar(cex = .7))
    invisible(x)
}
