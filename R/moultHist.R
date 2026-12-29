##' Match an anatomical feather key
##'
##' @param z Data frame with side, tract and feather number n.
##' @return Character key for matching positions, independent of geometry.
##' @keywords internal
histKey <- function(z) {
    if (!nrow(z)) return(character())
    paste(z$side, z$tract, z$n, sep = "\r")
}


##' Describe evidence between consecutive selected captures
##'
##' @param h Rectangular capture-by-position history table, ordered by
##' individual, occasion and layout position.
##' @param nf Number of positions per capture.
##' @param stable Labels explicitly defined as stable within individuals.
##' @return Data frame of paired observations and interval diagnostics.
##' @keywords internal
histChange <- function(h, nf, stable) {

    to <- which(h$occ > 1L)
    from <- to - nf
    a <- h[from, , drop = FALSE]
    b <- h[to, , drop = FALSE]
    lg <- !is.na(a$generation) & !is.na(b$generation)
    og <- !is.na(a$origin) & !is.na(b$origin)
    lc <- oc <- rep(NA, length(to))
    lc[lg] <- a$generation[lg] != b$generation[lg]
    oc[og] <- a$origin[og] != b$origin[og]
    ev <- rep("unresolved", length(to))

    ev[lc %in% FALSE] <- "sameLabel"
    ev[lc %in% TRUE] <- "differentLabel"
    dis <- lc %in% TRUE & a$generation %in% stable & b$generation %in% stable
    ev[dis] <- "differentStable"
    ev[og & a$origin %in% "juvenile" & b$origin %in% "nonJuvenile"] <-
        "juvenileToNonJuvenile"
    ev[og & a$origin %in% "nonJuvenile" & b$origin %in% "juvenile"] <-
        "originConflict"
    ev[a$growing | b$growing] <- "growing"
    ev[a$status == "absent" | b$status == "absent"] <- "absent"

    out <- data.frame(indID = b$indID,
                      recFrom = a$recID, recTo = b$recID,
                      occFrom = a$occ, occTo = b$occ,
                      timeFrom = a$time, timeTo = b$time,
                      dt = as.numeric(b$time) - as.numeric(a$time),
                      side = b$side, tract = b$tract, n = b$n,
                      statusFrom = a$status, statusTo = b$status,
                      genFrom = a$generation, genTo = b$generation,
                      originFrom = a$origin, originTo = b$origin,
                      labelChange = lc, originChange = oc,
                      evidence = ev, stringsAsFactors = FALSE)
    row.names(out) <- NULL
    out
}


##' Construct individual longitudinal feather histories
##'
##' Arrange decoded feather observations into chronologically ordered
##' histories, without assuming that seasonal generation labels identify
##' persistent feather cohorts. The reference-episode outcome and
##' biological generation at observation are kept separate.
##'
##' @param x Moult object processed with \code{moultDecode()}.
##' @param id Name or position of the individual identifier column.
##' Unlike recID, this identifier can recur in multiple captures.
##' @param time Name or position of a chronological capture field
##' (numeric, Date, POSIXct or POSIXlt). Selected captures of one
##' individual must have distinct, finite time values.
##' @param ind Optional vector of individual identifiers to retain.
##' NULL includes all individuals with known IDs.
##' @param side,tract Optional vectors of side codes and tract identifiers.
##' NULL includes all individually scored layout positions.
##' Requested tracts must occur in the full expected feather layout.
##' @param period Optional reference-period filter as in moultExt().
##' NULL includes all periods, including unknown.
##' @param active Activity filter as in moultExt(); default FALSE.
##' NULL includes all activity statuses. Non-active is not necessarily
##' post-moult.
##' @param layout Expected side/tract/n keys, or NULL to use x$map.
##' Required for long-format data without a map.
##' @param meta Character vector of additional capture metadata fields
##' to preserve (e.g. age, cycle, episode, phase). These fields do not
##' split an individual history or collapse repeated episodes.
##' @param origin Optional custom mapping of decoded generation labels
##' to juvenile or nonJuvenile, as in \code{moultGen()}.
##' @param stable Optional character vector of custom generation labels
##' known to denote stable, distinct biological cohorts within an
##' individual (e.g. explicitly identified production episodes). Relative
##' or broadly defined standard labels cannot be declared stable.
##'
##' @return List of class moultHist with:
##' \itemize{
##'   \item rec: selected capture table, sorted by individual and time,
##'   with occasion number occ (reset for each individual), canonical
##'   indID, recID, time, period and active, plus requested metadata.
##'   \item hist: one row per selected capture and expected position,
##'   containing capture metadata, side, tract, n, original scale/raw,
##'   status, decoded state, generation, codePeriod, decodeStatus,
##'   growthBand and extentStatus, origin, growing, started, completed,
##'   and renewal (retained, growing, renewed or NA relative to the card).
##'   \item change: one row per position and consecutive pair of selected
##'   captures of the same individual. Contains paired capture identifiers,
##'   occasions, times and dt, status, generation and origin; labelChange
##'   and originChange are logical comparisons only when both values are
##'   known; evidence describes their interpretation (see below).
##'   \item strata: capture selection by period and active status,
##'   with repeat captures retained (see \code{moultStrata()}).
##'   \item layout, settings, counts: anatomical positions, analysis
##'   settings and selection diagnostics, including missing IDs.
##' }
##'
##' @details
##' All selected captures are retained, including those without a
##' categorical feather score. A missing row is labelled noScore,
##' not anatomically absent and not retained. Existing score status
##' values (missing, notExamined, absent, observed) are preserved.
##' Whole-tract percentage/proportion scores are ignored. Unexpected
##' categorical feather numbers inside selected layout tracts cause
##' an error. The common layout must correctly identify homologous
##' positions across captures; do not compare incompatible anatomies.
##'
##' Observed generation labels are drawn from the stored dictionary,
##' not inferred from age, calendar year, time elapsed or the reference
##' period. Growing/shed/sheathed feathers do not receive an invented
##' generation. Juvenile origin classification follows moultGen().
##' Recapture histories are not split by age, period or activity.
##'
##' The change table compares adjacent SELECTED captures, and may
##' span unobserved episodes or filtered cards. It does not bridge an
##' unresolved observation, interpolate data or estimate the date
##' or number of replacements. Calendar dt is in days for Date, seconds
##' for POSIXt, or the original units for a numeric time field.
##' Evidence values:
##' \itemize{
##'   \item sameLabel/differentLabel: comparable recorded labels agree
##'   or differ; neither establishes persistence or replacement.
##'   \item juvenileToNonJuvenile: a formerly juvenile position is
##'   observed with non-juvenile origin; supports replacement between
##'   observations if the classifications and homologous key are valid.
##'   \item originConflict: non-juvenile followed by juvenile, requiring
##'   review of identification, numbering or scores rather than an
##'   inferred reversal.
##'   \item differentStable: both observations belong to different
##'   explicitly specified stable cohorts; supports a cohort change,
##'   conditional on the supplied label definitions. No date or
##'   ordering of cohorts is inferred.
##'   \item growing, absent, unresolved: at least one endpoint is in
##'   growth, explicitly absent or lacks comparable generation evidence.
##' }
##' Origin transitions take precedence over stable cohort changes and
##' label comparisons. Absence and in-growth states take precedence
##' over those comparisons. Stable labels must have consistent meanings
##' across the recording protocols used; this declaration is not
##' inferred or validated biologically by the software.
##'
##' @references Jenni et al. (2026). Moult, ageing and sexing of
##' European Hoopoe, Bee-eater, Kingfisher and woodpeckers.
##' Ringing & Migration 41:1-70 (especially Fig. 28).
##' @seealso \code{moultGen()}, \code{moultProfile()}, \code{moultDecode()}
##' @export
moultHist <- function(x, id, time, ind = NULL, side = NULL, tract = NULL,
                      period = NULL, active = FALSE, layout = NULL,
                      meta = character(), origin = NULL, stable = NULL) {

    if (!is.list(x) || !is.list(x$decode) ||
        is.null(x$decode$dictionary) || is.null(x$decode$assumeNonActive)) {
        stop("Use moultDecode() before moultHist().", call. = FALSE)
    }
    if (missing(id) || missing(time)) stop("Supply id and time.", call. = FALSE)
    if (!is.null(side) && (!is.character(side) || !length(side) || anyNA(side) ||
        any(!(side %in% c("L", "R", "U", "B", "N"))))) {
        stop("side must be NULL or contain valid side codes.", call. = FALSE)
    }
    if (is.logical(period) && length(period) && all(is.na(period))) {
        period <- as.character(period)
    }
    if (!is.null(period) && (!is.character(period) || !length(period) ||
        any(!is.na(period) &
            !(period %in% c("summer", "winter", "earlyWinter", "lateWinter"))))) {
        stop("period must contain standardised moult periods or NA.", call. = FALSE)
    }
    if (!is.null(active) && (!is.logical(active) || !length(active))) {
        stop("active must be NULL or logical.", call. = FALSE)
    }

    x <- moultDecode(x, dict = x$decode$dictionary,
                     assumeNonActive = x$decode$assumeNonActive)
    ly <- tractLayout(x, layout)
    tract <- chkTract(tract, ly)
    if (!is.null(side)) ly <- ly[ly$side %in% side, , drop = FALSE]
    if (!is.null(tract)) ly <- ly[ly$tract %in% tract, , drop = FALSE]
    ly <- ly[order(ly$side, ly$tract, ly$n), , drop = FALSE]
    row.names(ly) <- NULL
    nf <- nrow(ly)

    d <- x$decode$dictionary
    labels <- unique(d$generation[d$defined &
                  d$state %in% c("generation", "retained") & !is.na(d$generation)])
    om <- genOrigin(origin, labels)
    if (!is.null(stable)) {
        relative <- c("juvenile", "old", "olderSummer", "summer", "winter",
                      "earlyWinter", "lateWinter", "reference", "nonJuvenile")
        if (!is.character(stable) || !length(stable) || anyNA(stable) ||
            anyDuplicated(stable) || any(!(stable %in% labels)) ||
            any(stable %in% relative)) {
            stop("stable must contain distinct custom stable generation labels.",
                 call. = FALSE)
        }
    }

    rec <- x$rec
    sc <- x$scores
    if (!"period" %in% names(rec)) rec$period <- rep(NA_character_, nrow(rec))
    if (!"active" %in% names(rec)) rec$active <- rep(NA, nrow(rec))
    rec$period <- as.character(rec$period)
    ident <- moultID(rec, id)
    iTime <- moultCol(rec, time)
    if (length(iTime) != 1L) stop("time must select one column.", call. = FALSE)
    tm <- rec[[iTime]]
    if (inherits(tm, "POSIXlt")) tm <- as.POSIXct(tm)
    if ((!is.numeric(tm) && !inherits(tm, c("Date", "POSIXct"))) ||
        is.complex(tm) || !is.null(dim(tm)) || length(tm) != nrow(rec)) {
        stop("time must be numeric, Date or POSIXt.", call. = FALSE)
    }
    tmNum <- as.numeric(tm)
    timeUnit <- if (inherits(tm, "Date")) "days" else
        if (inherits(tm, "POSIXct")) "seconds" else "input units"

    reserved <- c("indID", "recID", "occ", "time", "period", "active",
                  "side", "tract", "n", "scale", "raw", "status", "codeKey",
                  "state", "generation", "codePeriod", "growthBand",
                  "decodeStatus", "extentStatus", "origin", "growing",
                  "started", "completed", "renewal")
    if (!is.character(meta) || anyNA(meta) || anyDuplicated(meta) ||
        any(!(meta %in% names(rec))) || any(meta %in% reserved)) {
        stop("meta must contain distinct, non-reserved capture field names.",
             call. = FALSE)
    }
    for (nm in meta) {
        z <- rec[[nm]]
        if (inherits(z, "POSIXlt")) z <- as.POSIXct(z)
        if (!is.atomic(z) || !is.null(dim(z)) || length(z) != nrow(rec)) {
            stop("meta fields must be scalar-valued columns.", call. = FALSE)
        }
        rec[[nm]] <- z
    }

    eligible <- rep(TRUE, nrow(rec))
    if (!is.null(period)) eligible <- eligible & rec$period %in% period
    if (!is.null(active)) eligible <- eligible & rec$active %in% active
    if (!is.null(ind)) {
        if ((!is.character(ind) && !is.numeric(ind)) || is.complex(ind) ||
            !is.null(dim(ind)) || !length(ind) || anyNA(ind) ||
            any(!nzchar(trimws(as.character(ind))))) {
            stop("ind must contain valid individual identifiers.", call. = FALSE)
        }
        ind <- unique(as.character(ind))
        if (any(!(ind %in% ident$values))) {
            stop("Requested ind not found in the capture table.", call. = FALSE)
        }
        eligible <- eligible & ident$values %in% ind
    }
    noID <- sum(eligible & is.na(ident$values))
    ii <- which(eligible & !is.na(ident$values))
    if (any(!is.finite(tmNum[ii]))) {
        stop("Selected captures require finite chronological times.", call. = FALSE)
    }
    ord <- order(match(ident$values[ii], unique(ident$values[ii])), tmNum[ii])
    ii <- ii[ord]
    ids <- ident$values[ii]
    if (anyDuplicated(data.frame(indID = ids, time = tmNum[ii]))) {
        stop("Repeated time within an individual: supply distinct capture times.",
             call. = FALSE)
    }
    occ <- if (length(ii)) sequence(rle(ids)$lengths) else integer()
    rr <- data.frame(indID = ids, recID = rec$recID[ii], occ = occ,
                     time = tm[ii], period = rec$period[ii], active = rec$active[ii],
                     stringsAsFactors = FALSE)
    if (length(meta)) rr[meta] <- rec[ii, meta, drop = FALSE]
    row.names(rr) <- NULL

    ## Match score rows to a rectangular grid of selected captures and
    ## expected positions; absent score rows remain explicit noScore.
    jRec <- match(sc$recID, rr$recID)
    cand <- !is.na(jRec) & sc$measure == "state" & !is.na(sc$n) &
        !(sc$scale %in% c("prop", "pct"))
    tractKey <- function(z) {
        if (!nrow(z)) return(character())
        paste(z$side, z$tract, sep = "\r")
    }
    jj <- which(cand & tractKey(sc) %in% tractKey(ly))
    jFea <- match(histKey(sc[jj, , drop = FALSE]), histKey(ly))
    if (anyNA(jFea)) {
        k <- jj[which(is.na(jFea))[1L]]
        stop("Unexpected feather number outside layout: ", sc$side[k], "/",
             sc$tract[k], "/", sc$n[k], ".", call. = FALSE)
    }
    key <- (as.double(jRec[jj]) - 1) * nf + jFea
    at <- match(seq_len(as.double(nrow(rr)) * nf), key)
    rows <- jj[at]
    ## Classify actual observations only, before adding missing grid cells.
    cs <- genClass(sc, om)
    fields <- c("scale", "raw", "status", "codeKey", "state", "codePeriod",
                "growthBand", "decodeStatus", "extentStatus", "started", "completed")
    v <- sc[rows, fields, drop = FALSE]
    v$generation <- cs$label[rows]
    v$origin <- cs$origin[rows]
    v$growing <- cs$growing[rows] %in% TRUE
    missing <- is.na(rows)
    v$status[missing] <- "noScore"
    v$decodeStatus[missing] <- "noScore"
    v$extentStatus[missing] <- "noScore"
    v$renewal <- rep(NA_character_, nrow(v))
    v$renewal[v$started %in% FALSE] <- "retained"
    v$renewal[v$started %in% TRUE & v$completed %in% FALSE] <- "growing"
    v$renewal[v$completed %in% TRUE] <- "renewed"
    row.names(v) <- NULL
    h <- cbind(rr[rep(seq_len(nrow(rr)), each = nf), , drop = FALSE],
               ly[rep(seq_len(nf), times = nrow(rr)), , drop = FALSE], v)
    row.names(h) <- NULL
    ch <- histChange(h, nf, stable)

    settings <- list(id = ident$name, time = names(rec)[iTime],
                     timeUnit = timeUnit, ind = ind, side = side, tract = tract,
                     period = period, active = active, meta = meta,
                     stable = stable, origin = om, generations = labels)
    ## Histories keep all known-ID captures; selection diagnostics
    ## therefore count captures rather than distinct individuals.
    ir <- which(eligible)
    gp <- extGroups(rec[ir, c("period", "active"), drop = FALSE])
    chosen <- lapply(gp$rows, function(j) ir[j][!is.na(ident$values[ir[j]])])
    strata <- extStrata(gp, ir, chosen, ident$values, "capture")
    counts <- c(nRec = nrow(rec), nRecEligible = sum(eligible),
                nRecNoID = noID, nRecSelected = nrow(rr),
                nInd = length(unique(rr$indID)), nFea = nf,
                nRows = nrow(h), nNoScore = sum(missing),
                nIntervals = nrow(rr) - length(unique(rr$indID)),
                nPairs = nrow(ch))
    if (noID && is.null(ind)) {
        warning(noID, " eligible capture(s) lacking individual ID excluded.",
                call. = FALSE)
    }
    structure(list(rec = rr, hist = h, change = ch, layout = ly,
                   strata = strata, settings = settings, counts = counts),
              class = "moultHist")
}


##' Report the size and evidence of an individual moult history
##'
##' @param x Object of class moultHist.
##' @param ... Unused.
##' @return Invisibly returns x.
##' @export
print.moultHist <- function(x, ...) {

    cat("Moult histories\n")
    cat(" Individuals:", x$counts[["nInd"]], "\n")
    cat(" Selected captures:", x$counts[["nRecSelected"]], "\n")
    cat(" Expected positions per capture:", x$counts[["nFea"]], "\n")
    cat(" Position observations:", x$counts[["nRows"]],
        "(no score:", x$counts[["nNoScore"]], ")\n")
    cat(" Paired positions between selected captures:", nrow(x$change), "\n")
    if (nrow(x$change)) print(table(x$change$evidence))
    invisible(x)
}


##' Prepare categorical history plot values and colours
##'
##' @param x Moult history object.
##' @param type generation, origin, renewal or change.
##' @param pal Optional function accepting the number of known
##' categories and returning that number of colours.
##' @return List containing data, categorical level keys, labels and colours.
##' @keywords internal
histPlot <- function(x, type, pal) {

    ## Prefix keys so dictionary labels never collide with diagnostic states.
    if (type == "change") {
        d <- x$change
        d$occ <- d$occTo
        d$time <- d$timeTo
        raw <- d$evidence
        lev <- c("sameLabel", "differentLabel", "differentStable",
                 "juvenileToNonJuvenile", "originConflict")
        text <- c("Same label", "Different label", "Different stable cohorts",
                  "Juvenile to non-juvenile", "Origin conflict")
        fill <- c("#C9D3D9", "#7297AE", "#8A73B5", "#287A57", "#B74440")
    } else {
        d <- x$hist
        raw <- d[[type]]
        if (type == "generation") {
            lev <- x$settings$generations
            text <- lev
            fill <- if (length(lev)) grDevices::hcl.colors(length(lev), "Dark 3") else character()
        } else if (type == "origin") {
            lev <- c("juvenile", "nonJuvenile")
            text <- c("Juvenile", "Non-juvenile")
            fill <- c("#D5AD60", "#347D7D")
        } else {
            lev <- c("retained", "renewed")
            text <- c("Retained", "Renewed")
            fill <- c("white", "black")
        }
    }
    if (!is.null(pal) && length(lev)) {
        fill <- pal(length(lev))
        if (!is.character(fill) || length(fill) != length(lev) || anyNA(fill)) {
            stop("pal must return one colour for each known category.", call. = FALSE)
        }
    }
    if (length(fill)) grDevices::col2rgb(fill)
    keys <- paste0("value:", lev)
    if (!length(lev)) keys <- character()
    cat <- rep("state:unknown", nrow(d))
    ok <- !is.na(raw) & raw %in% lev
    cat[ok] <- paste0("value:", raw[ok])
    if (type == "change") {
        cat[raw %in% "growing"] <- "state:growing"
        cat[raw %in% "absent"] <- "state:absent"
    } else {
        ## Growth without a classified episode is not a classified
        ## renewal outcome; it is displayed as unknown in renewal.
        gr <- if (type == "renewal") raw %in% "growing" else d$growing
        cat[gr] <- "state:growing"
        cat[d$status == "absent"] <- "state:absent"
    }
    d$category <- cat
    list(data = d,
         labels = setNames(c(text, "Growing / shed", "Unresolved", "Absent"),
                           c(keys, "state:growing", "state:unknown", "state:absent")),
         cols = setNames(c(fill, "#D99138", NA_character_, "grey93"),
                         c(keys, "state:growing", "state:unknown", "state:absent")))
}


##' Draw one individual/side/tract history panel
##'
##' @param d Plot-ready rows from one individual, side and tract.
##' @param cols Named category colours.
##' @param labels Chronological row labels, in ascending occasion order.
##' @param reverse Logical. Reverse feather numbers.
##' @param title Panel title.
##' @param row,column Panel positions in the outer grid layout.
##' @return Invisible NULL; draws in the current grid viewport.
##' @keywords internal
histPanel <- function(d, cols, labels, reverse, title, row, column) {

    ns <- sort(unique(d$n), decreasing = reverse)
    os <- sort(unique(d$occ))
    xp <- match(d$n, ns)
    yp <- length(os) + 1L - match(d$occ, os)
    known <- d$category != "state:unknown"
    absent <- d$category == "state:absent"

    grid::pushViewport(grid::viewport(layout.pos.row = row, layout.pos.col = column))
    on.exit(grid::popViewport())
    grid::grid.text(title, y = .96, gp = grid::gpar(cex = .78))
    ## Reduce label size on narrower panels instead of creating a
    ## negative viewport width for long date or episode labels.
    labelW <- grid::convertWidth(max(grid::stringWidth(labels)), "npc",
                                 valueOnly = TRUE)
    cex <- if (labelW > 0) min(.70, .38 / labelW) else .70
    margin <- min(.42, labelW * cex + .035)
    grid::pushViewport(grid::viewport(x = margin, just = c("left", "centre"),
                       y = .47, height = .77, width = .97 - margin,
                       xscale = c(.5, length(ns) + .5),
                       yscale = c(.5, length(os) + .5)))
    on.exit(grid::popViewport(), add = TRUE, after = FALSE)

    if (any(known)) {
        grid::grid.rect(x = xp[known], y = yp[known], width = 1, height = 1,
                        default.units = "native",
                        gp = grid::gpar(fill = unname(cols[d$category[known]]),
                                        col = "grey65"))
    }
    if (any(!known)) {
        grid::grid.rect(x = xp[!known], y = yp[!known], width = .93, height = .93,
                        default.units = "native",
                        gp = grid::gpar(fill = NA, col = "grey60", lty = 2))
    }
    if (any(absent)) {
        grid::grid.points(x = xp[absent], y = yp[absent], pch = 4,
                          default.units = "native", size = grid::unit(2, "mm"),
                          gp = grid::gpar(col = "grey45"))
    }
    grid::grid.text(labels, x = grid::unit(0, "npc") - grid::unit(1.5, "mm"),
                    y = grid::unit(rev(seq_along(os)), "native"),
                    just = "right", gp = grid::gpar(cex = cex))
    grid::grid.xaxis(at = seq_along(ns), label = as.character(ns),
                     gp = grid::gpar(cex = .65))
    invisible(NULL)
}


##' Plot individual feather histories
##'
##' @param x Object of class moultHist.
##' @param ... Unused.
##' @param ind Optional individual identifiers to display.
##' @param type Character. "generation" displays observed labels,
##' "origin" juvenile/non-juvenile, "renewal" classified outcomes
##' relative to each capture card, and "change" interval evidence.
##' @param side,tract Optional side and tract filters for display.
##' @param label Optional field in x$rec (e.g. episode), appended to
##' chronological row labels. On interval plots the label describes
##' the destination capture.
##' @param pal Optional function accepting the number of known category
##' levels and returning that many colours; diagnostic states have
##' fixed symbols. NULL uses categorical colours.
##' @param ncol Number of panels per row, or NULL for automatic layout.
##' @param reverse Logical. Reverse the feather-number order.
##' @param newpage Logical. Start a new grid page.
##' @return Invisibly returns x.
##' @details Rows are captures (or adjacent selected capture pairs),
##' not imputed dates or a regularly spaced time axis. The first
##' capture is shown at the top. The figure is categorical, unlike
##' moultGen's population proportion scale. Dashed cells are unresolved;
##' crossed cells are explicitly absent. An interval colour is not an
##' assertion about the number or timing of replacement events.
##' @export
plot.moultHist <- function(x, ..., ind = NULL,
                           type = c("generation", "origin", "renewal", "change"),
                           side = NULL, tract = NULL, label = NULL, pal = NULL,
                           ncol = NULL, reverse = FALSE, newpage = TRUE) {

    type <- match.arg(type)
    if (!inherits(x, "moultHist") || !is.list(x) ||
        !all(c("rec", "hist", "change", "settings") %in% names(x))) {
        stop("Expected a moultHist object.", call. = FALSE)
    }
    for (v in list(reverse, newpage)) {
        if (!is.logical(v) || length(v) != 1L || is.na(v)) {
            stop("reverse and newpage must be TRUE or FALSE.", call. = FALSE)
        }
    }
    if (!is.null(pal) && !is.function(pal)) stop("pal must be a function.", call. = FALSE)
    if (!is.null(ncol) && (!is.numeric(ncol) || is.complex(ncol) ||
        length(ncol) != 1L || !is.finite(ncol) || ncol < 1L ||
        ncol != floor(ncol))) stop("ncol must be a positive integer.", call. = FALSE)
    if (!is.null(label) && (!is.character(label) || length(label) != 1L ||
        is.na(label) || !(label %in% names(x$rec)))) {
        stop("label must select a capture metadata field.", call. = FALSE)
    }
    b <- histPlot(x, type, pal)
    d <- b$data
    if (!is.null(ind)) d <- d[d$indID %in% as.character(ind), , drop = FALSE]
    if (!is.null(side)) d <- d[d$side %in% side, , drop = FALSE]
    if (!is.null(tract)) d <- d[d$tract %in% tolower(tract), , drop = FALSE]
    grp <- extGroups(d[c("indID", "side", "tract")])
    np <- nrow(grp$tab)
    if (newpage) grid::grid.newpage()
    if (!np) {
        grid::grid.text("No comparable history rows")
        return(invisible(x))
    }

    nc <- if (is.null(ncol)) min(2L, np) else as.integer(min(ncol, np))
    nr <- ceiling(np / nc)
    lev <- names(b$labels)[names(b$labels) %in% d$category]
    lc <- min(3L, length(lev))
    lr <- ceiling(length(lev) / lc)
    grid::pushViewport(grid::viewport(layout = grid::grid.layout(
        nr + 2L, nc, heights = grid::unit.c(grid::unit(1.6, "lines"),
                grid::unit(rep(1, nr), "null"), grid::unit(lr + 1.8, "lines")))))
    on.exit(grid::popViewport())
    what <- switch(type, generation = "Observed generation labels",
                   origin = "Juvenile origin", renewal = "Reference-episode outcome",
                   change = "Evidence between adjacent selected captures")
    grid::grid.text(what, vp = grid::viewport(layout.pos.row = 1L,
                    layout.pos.col = c(1L, nc)), gp = grid::gpar(cex = .86))
    for (i in seq_len(np)) {
        a <- d[grp$rows[[i]], , drop = FALSE]
        os <- sort(unique(a$occ))
        j <- match(os, a$occ)
        tt <- if (inherits(a$time, "Date")) {
            format(a$time[j], "%Y-%m-%d")
        } else if (inherits(a$time, "POSIXct")) {
            format(a$time[j], "%Y-%m-%d %H:%M:%S")
        } else {
            format(a$time[j], trim = TRUE)
        }
        lab <- if (type == "change") paste0(a$occFrom[j], "->", os, ": ", tt) else
            paste0(os, ": ", tt)
        if (!is.null(label)) {
            index <- match(if (type == "change") a$recTo[j] else a$recID[j], x$rec$recID)
            lab <- paste0(lab, " | ", as.character(x$rec[[label]][index]))
        }
        ttl <- paste(a$indID[1L], a$side[1L], a$tract[1L], sep = " | ")
        histPanel(a, b$cols, lab, reverse, ttl,
                  row = (i - 1L) %/% nc + 2L,
                  column = (i - 1L) %% nc + 1L)
    }

    grid::pushViewport(grid::viewport(layout.pos.row = nr + 2L,
                                      layout.pos.col = c(1L, nc)))
    on.exit(grid::popViewport(), add = TRUE, after = FALSE)
    for (i in seq_along(lev)) {
        xx <- (i - 1L) %% lc / lc + .04
        yy <- 1 - ((i - 1L) %/% lc + .5) / (lr + 1.25)
        key <- lev[i]
        grid::grid.rect(x = xx, y = yy, width = grid::unit(3.2, "mm"),
                        height = grid::unit(3.2, "mm"),
                        gp = grid::gpar(fill = b$cols[key], col = "grey60",
                                        lty = if (key == "state:unknown") 2 else 1))
        if (key == "state:absent") {
            grid::grid.points(x = xx, y = yy, pch = 4, size = grid::unit(2, "mm"),
                              gp = grid::gpar(col = "grey45"))
        }
        grid::grid.text(b$labels[key], x = grid::unit(xx, "npc") + grid::unit(2.5, "mm"),
                        y = yy, just = "left", gp = grid::gpar(cex = .68))
    }
    foot <- if (type == "change") "Feather number | Pair of selected occasions; destination time" else
        "Feather number | Capture occasions ordered by time"
    grid::grid.text(foot, y = .08, gp = grid::gpar(cex = .73))
    invisible(x)
}
