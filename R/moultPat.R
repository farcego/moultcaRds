##' Define links between ordered anatomical positions
##'
##' @param layout Validated side/tract/n layout.
##' @param adj Optional data frame of side, tract, n1 and n2 links.
##' Only successive positions in the sorted layout may be linked.
##' @return Sorted layout with logical linkPrev identifying a link
##' from the preceding row (within the same side and tract).
##' @details Default links join successive integer feather numbers.
##' An explicit link table replaces the default, not extends it.
##' @keywords internal
patLayout <- function(layout, adj = NULL) {

    ly <- layout[order(layout$side, layout$tract, layout$n), , drop = FALSE]
    row.names(ly) <- NULL
    nr <- nrow(ly)
    ly$linkPrev <- rep(FALSE, nr)
    ii <- if (nr > 1L) seq.int(2L, nr) else integer()
    same <- ly$side[ii] == ly$side[ii - 1L] &
        ly$tract[ii] == ly$tract[ii - 1L]
    ii <- ii[same]
    if (is.null(adj)) {
        ly$linkPrev[ii] <- ly$n[ii] - ly$n[ii - 1L] == 1L
        return(ly)
    }

    req <- c("side", "tract", "n1", "n2")
    if (!is.data.frame(adj) || anyDuplicated(names(adj)) ||
        !all(req %in% names(adj))) {
        stop("adj must contain side, tract, n1 and n2.", call. = FALSE)
    }
    if (!all(vapply(adj[req], function(z) is.atomic(z) &&
                    is.null(dim(z)), logical(1)))) {
        stop("adj fields must be atomic vectors.", call. = FALSE)
    }
    adj <- adj[req]
    adj$side <- toupper(trimws(as.character(adj$side)))
    adj$tract <- tolower(trimws(as.character(adj$tract)))
    a <- suppressWarnings(as.numeric(as.character(adj$n1)))
    b <- suppressWarnings(as.numeric(as.character(adj$n2)))
    if (anyNA(adj$side) || anyNA(adj$tract) ||
        any(!nzchar(adj$side)) || any(!nzchar(adj$tract)) ||
        any(!is.finite(a) | !is.finite(b) | a < 1 | b < 1 |
            a != floor(a) | b != floor(b) | a == b |
            a > .Machine$integer.max | b > .Machine$integer.max)) {
        stop("adj must contain valid, distinct positive feather keys.", call. = FALSE)
    }
    adj$n1 <- as.integer(pmin(a, b))
    adj$n2 <- as.integer(pmax(a, b))
    if (anyDuplicated(adj)) stop("Duplicated anatomical links in adj.", call. = FALSE)
    if (!nrow(adj)) return(ly)

    key <- function(z) paste(z$side, z$tract, z$n1, z$n2, sep = "\r")
    candidates <- data.frame(side = ly$side[ii], tract = ly$tract[ii],
                             n1 = ly$n[ii - 1L], n2 = ly$n[ii],
                             stringsAsFactors = FALSE)
    available <- if (nrow(candidates)) key(candidates) else character()
    j <- match(key(adj), available)
    if (anyNA(j)) {
        stop("Each adj link must connect successive positions in the same ",
             "side and tract of layout.", call. = FALSE)
    }
    ly$linkPrev[ii[j]] <- TRUE
    ly
}


##' Bound the number of positive runs in one connected chain
##'
##' @param z Character vector containing 0, 1 or ?.
##' @return Integer vector of minimum and maximum possible run counts.
##' @details Dynamic programming conditions on the previous binary
##' state. At a 0-to-1 transition a new positive run starts. Unknown
##' entries can take either state; they are not imputed.
##' @keywords internal
patRun <- function(z) {

    lo <- c(0, Inf)
    hi <- c(0, -Inf)
    for (v in z) {
        ## New state 0 starts no block; state 1 starts a block
        ## only if the previous state was 0.
        l <- c(min(lo), min(lo[1L] + 1, lo[2L]))
        h <- c(max(hi), max(hi[1L] + 1, hi[2L]))
        if (v == "0") {
            l[2L] <- Inf
            h[2L] <- -Inf
        } else if (v == "1") {
            l[1L] <- Inf
            h[1L] <- -Inf
        }
        lo <- l
        hi <- h
    }
    as.integer(c(min(lo), max(hi)))
}


##' Describe blocks and discontinuity in a feather pattern
##'
##' @param z Character vector with 0 (negative), 1 (positive),
##' ? (unresolved), and - (anatomically absent).
##' @param link Logical vector of links to preceding positions.
##' @return One-row data frame with chain counts, run bounds,
##' discontinuity, pattern shape and terminal-position category.
##' @keywords internal
patShape <- function(z, link) {

    present <- z != "-"
    nPresent <- sum(present)
    if (!nPresent) {
        return(data.frame(nSeg = 0L, nBlocksMin = NA_integer_,
                          nBlocksMax = NA_integer_, nBlocks = NA_integer_,
                          discontinuous = NA, shape = "absent",
                          edge = NA_character_, stringsAsFactors = FALSE))
    }
    prev <- c(FALSE, utils::head(present, -1L))
    start <- present & (!link | !prev)
    seg <- cumsum(start)
    chains <- split(which(present), seg[present])
    bounds <- vapply(chains, function(j) patRun(z[j]), integer(2))
    lower <- sum(bounds[1L, ])
    upper <- sum(bounds[2L, ])
    exact <- !any(z == "?")

    ## Multiple chains are not themselves a biological discontinuity.
    ## A discontinuity requires two positive runs within ONE chain.
    dis <- if (any(bounds[1L, ] >= 2L)) TRUE else
        if (all(bounds[2L, ] < 2L)) FALSE else NA

    nt <- sum(z == "1")
    shape <- if (!exact) "incomplete" else if (!nt) "none" else
        if (nt == nPresent) "all" else if (lower == 1L) "singleBlock" else
            "multipleBlocks"

    ## The endpoints are feather-number endpoints, not assumed
    ## proximal/distal directions. Do not infer ends across breaks.
    edge <- NA_character_
    if (exact && length(chains) == 1L) {
        p <- z[present]
        edge <- if (!nt) "none" else if (nt == nPresent) "all" else
            if (p[1L] == "1" && p[length(p)] == "1") "both" else
            if (p[1L] == "1") "low" else if (p[length(p)] == "1") "high" else
                "internal"
    }
    data.frame(nSeg = length(chains), nBlocksMin = as.integer(lower),
               nBlocksMax = as.integer(upper),
               nBlocks = if (lower == upper) as.integer(lower) else NA_integer_,
               discontinuous = dis, shape = shape, edge = edge,
               stringsAsFactors = FALSE)
}


##' Build one binary pattern per selected capture in a tract
##'
##' @param sc Decoded categorical feather observations of one tract.
##' @param recID Selected capture identifiers.
##' @param lay Ordered layout rows containing n and linkPrev.
##' @param type "completed" or "started".
##' @param target "moult" or "retained".
##' @return Individual pattern signatures and descriptive diagnostics.
##' @keywords internal
patTab <- function(sc, recID, lay, type, target) {

    nr <- length(recID)
    nf <- nrow(lay)
    i <- match(sc$recID, recID)
    j <- match(sc$n, lay$n)
    take <- which(!is.na(i) & !is.na(j))
    sc <- sc[take, , drop = FALSE]
    i <- i[take]
    j <- j[take]
    at <- (as.double(j) - 1) * nr + i

    p <- matrix("?", nrow = nr, ncol = nf)
    z <- if (target == "retained") !sc$started else sc[[type]]
    p[at[z %in% FALSE]] <- "0"
    p[at[z %in% TRUE]] <- "1"
    p[at[sc$status == "absent"]] <- "-"

    ## Lexicographic pattern order follows increasing feather number.
    signature <- vapply(seq_len(nr), function(k)
        paste0(p[k, ], collapse = ""), character(1))
    nAbs <- rowSums(p == "-")
    nPresent <- nf - nAbs
    nTarget <- rowSums(p == "1")
    nKnown <- rowSums(p == "0" | p == "1")
    nUnknown <- nPresent - nKnown
    nNoScore <- nf - tabulate(i, nbins = nr)
    growth <- moultGrowing(sc)
    nGrowing <- tabulate(i[growth], nbins = nr)
    nGrowingRef <- tabulate(i[growth & sc$started %in% TRUE &
                               sc$completed %in% FALSE], nbins = nr)

    exact <- nPresent > 0L & nUnknown == 0L
    nMin <- as.integer(nTarget)
    nMax <- as.integer(nTarget + nUnknown)
    nMin[nPresent == 0L] <- nMax[nPresent == 0L] <- NA_integer_
    nExact <- rep(NA_integer_, nr)
    nExact[exact] <- as.integer(nTarget[exact])
    coverage <- rep(NA_real_, nr)
    ok <- nPresent > 0L
    coverage[ok] <- nKnown[ok] / nPresent[ok]

    out <- data.frame(pattern = signature, nFea = rep(nf, nr),
                      nPresent = as.integer(nPresent), nKnown = as.integer(nKnown),
                      nTarget = as.integer(nTarget),
                      nNotTarget = as.integer(nKnown - nTarget),
                      nAbsent = as.integer(nAbs), nUnknown = as.integer(nUnknown),
                      nNoScore = nNoScore, nGrowing = nGrowing,
                      nGrowingRef = nGrowingRef,
                      exact = exact, nMin = nMin, nMax = nMax,
                      nExact = nExact, coverage = coverage,
                      stringsAsFactors = FALSE)
    ## Reuse shape calculations across identical signatures.
    lev <- unique(signature)
    shapes <- do.call(rbind, lapply(lev, function(s)
        patShape(strsplit(s, "", fixed = TRUE)[[1L]], lay$linkPrev)))
    cbind(out, shapes[match(signature, lev), , drop = FALSE])
}


##' Describe individual patterns of feather renewal or retention
##'
##' Calculate the ordered binary signature of each selected capture
##' or individual in each side and tract. Retain uncertainty about
##' unknown outcomes and distinguish structural absence.
##'
##' @param x Moult object processed with \code{moultDecode()}.
##' @param by,id,type,side,period,active,recap,time Grouping, filtering
##' and capture selection as in moultN(). Default type = "completed",
##' active = FALSE. Period and activity are kept separate.
##' @param tract Character vector of tract identifiers, or NULL for
##' all individually scored layout tracts.
##' Requested tracts must occur in the full expected feather layout.
##' @param layout Expected side/tract/n keys, or NULL to use x$map.
##' Required for long-format data without a map.
##' @param target "moult" uses the chosen type; "retained" counts
##' feathers whose renewal has not started in the reference episode.
##' Retention is not necessarily juvenile.
##' @param adj Optional data frame (side, tract, n1, n2) of anatomical
##' links. NULL connects consecutive integer numbers within each
##' side/tract. An explicit table replaces all default links, and may
##' contain zero rows. Each link must join two successive positions
##' of the sorted layout; the lower-numbered endpoint may be supplied
##' in either column. Non-linear topologies are not supported.
##'
##' @return Data frame of class moultPat with one row per selected
##' capture or individual, side and tract, containing recID, indID,
##' unit, type, target, metadata and:
##' \itemize{
##'   \item pattern: ordered signature, 1 = positive, 0 = negative,
##'   ? = unresolved and - = anatomically absent.
##'   \item nFea, nPresent, nKnown, nTarget, nNotTarget, nAbsent,
##'   nUnknown, nNoScore, nGrowing and nGrowingRef: layout, classification,
##'   observation and decoded in-growth counts.
##'   \item exact: all applicable outcomes are known and at least
##'   one applicable position exists.
##'   \item nMin, nMax, nExact: possible and (where identified)
##'   exact target counts; coverage = nKnown / nPresent (NA when
##'   nPresent is zero).
##'   \item nSeg: number of connected chains of applicable positions.
##'   \item nBlocksMin, nBlocksMax, nBlocks: bounds and, when identical,
##'   exact number of connected positive runs. NA if all positions
##'   are absent. An incomplete pattern can have an identified
##'   number of blocks even if its exact signature is unknown.
##'   \item discontinuous: TRUE if at least one chain must contain
##'   two or more positive runs; FALSE if none can; NA if unresolved
##'   or all positions are absent.
##'   \item shape: absent, incomplete, none, all, singleBlock or
##'   multipleBlocks. The last four describe exact patterns only.
##'   \item edge: none, all, low, high, both or internal, according
##'   to positive outcomes at the endpoints of a single applicable
##'   chain; NA for incomplete or multi-chain patterns.
##' }
##' Settings (including sorted layout/linkPrev) and capture counts
##' are preserved as attributes.
##'
##' @details
##' A 0 means the selected outcome is known to be FALSE. In particular,
##' for type = "completed", growing feathers can be negative outcomes
##' even though they are not retained; nGrowing is the observed physical
##' count and nGrowingRef is its subset classified in the reference episode.
##' Use target = "retained" for genuine retention, or type = "started"
##' when initiated replacement is the relevant event.
##'
##' Unknown or unexamined positions and missing score rows are
##' unresolved, not 0. Anatomically absent positions break connected
##' chains, and are not assumed to be a negative outcome or a link
##' across the gap. A number gap also breaks the default adjacency
##' unless an explicit anatomical link is supplied.
##'
##' Block bounds range over all possible binary assignments of unknown
##' positions, not statistical confidence intervals. Unknown positions
##' may merge two observed positive fragments, or create additional
##' blocks. Multiple runs in different disconnected chains alone do
##' not establish discontinuity. Edge labels refer to numbering, not
##' assumed biological inner/outer positions. An internal run is not
##' automatically evidence of an eccentric moult sequence.
##'
##' Whole-tract percentage/proportion scores are ignored. Unexpected
##' feather numbers within a selected layout tract are rejected, including
##' in eligible recaptures not retained by recap. Sides are never pooled.
##' Non-active status alone does not establish completion of a moult.
##' @seealso \code{moultN()}, \code{moultProfile()}, \code{moultPatFreq()},
##' \code{moultStrata()} for capture selection by eligible stratum.
##' @export
moultPat <- function(x, by = character(), id = NULL,
                     type = c("completed", "started"), side = NULL,
                     period = NULL, active = FALSE,
                     recap = c("error", "first", "last"), time = NULL,
                     tract = NULL, layout = NULL,
                     target = c("moult", "retained"), adj = NULL) {

    type <- match.arg(type)
    recap <- match.arg(recap)
    target <- match.arg(target)
    if (!is.list(x) || !is.list(x$decode) ||
        is.null(x$decode$dictionary) || is.null(x$decode$assumeNonActive)) {
        stop("Use moultDecode() before moultPat().", call. = FALSE)
    }

    x <- moultDecode(x, dict = x$decode$dictionary,
                     assumeNonActive = x$decode$assumeNonActive)
    ly <- tractLayout(x, layout)
    tract <- chkTract(tract, ly)
    ly <- patLayout(ly, adj)
    cols <- c("side", "tract", "indID", "unit", "type", "target", "pattern",
              "nFea", "nPresent", "nKnown", "nTarget", "nNotTarget", "nAbsent",
              "nUnknown", "nNoScore", "nGrowing", "nGrowingRef", "exact", "nMin", "nMax", "nExact",
              "coverage", "nSeg", "nBlocksMin", "nBlocksMax", "nBlocks",
              "discontinuous", "shape", "edge")
    reserved <- unique(c(cols, "mode", "freq", "prop", "nUnit", "nUsed",
                         "nIncomplete", "nAllAbsent", "nDistinct"))

    st <- extSetup(x, by, id, side, period, active, recap, time, reserved)
    rec <- st$rec
    sc <- st$sc
    grp <- st$grp
    if (!is.null(side)) ly <- ly[ly$side %in% side, , drop = FALSE]
    if (!is.null(tract)) ly <- ly[ly$tract %in% tract, , drop = FALSE]
    row.names(ly) <- NULL
    lt <- extGroups(ly[c("side", "tract")])

    feather <- sc$measure == "state" & !is.na(sc$n) &
        !(sc$scale %in% c("prop", "pct"))
    take <- which(st$inRec & st$inSide & feather)
    parts <- vector("list", nrow(lt$tab))
    for (i in seq_len(nrow(lt$tab))) {
        d <- lt$tab[i, , drop = FALSE]
        j <- take[sc$side[take] == d$side & sc$tract[take] == d$tract]
        expected <- ly$n[lt$rows[[i]]]
        if (any(!(sc$n[j] %in% expected))) {
            stop("Unexpected feather number outside layout: ",
                 d$side, "/", d$tract, ".", call. = FALSE)
        }
        j <- j[st$used[st$jRec[j]]]
        parts[[i]] <- split(j, factor(st$gRec[st$jRec[j]],
                                      levels = seq_along(grp$rows)))
    }

    ans <- vector("list", length(grp$rows))
    for (g in seq_along(grp$rows)) {
        sel <- st$selected[[g]]
        if (!length(sel) || !nrow(lt$tab)) next
        nr <- length(sel)
        recID <- rec$recID[sel]
        indID <- if (is.null(st$ids)) rep(NA_character_, nr) else st$ids[sel]
        rows <- vector("list", nrow(lt$tab))
        for (i in seq_len(nrow(lt$tab))) {
            lay <- ly[lt$rows[[i]], , drop = FALSE]
            tab <- patTab(sc[parts[[i]][[g]], , drop = FALSE], recID,
                          lay, type, target)
            rows[[i]] <- cbind(rec[sel, st$settings$by, drop = FALSE],
                               data.frame(recID = recID, indID = indID,
                                          unit = st$settings$unit, type = type,
                                          target = target, stringsAsFactors = FALSE),
                               lt$tab[rep(i, nr), , drop = FALSE], tab)
        }
        ans[[g]] <- do.call(rbind, rows)
    }

    keep <- !vapply(ans, is.null, logical(1))
    if (any(keep)) {
        ans <- do.call(rbind, ans[keep])
    } else {
        chars <- c("indID", "unit", "type", "target", "pattern", "shape", "edge")
        logs <- c("exact", "discontinuous")
        ans <- cbind(rec[FALSE, st$settings$by, drop = FALSE],
                     data.frame(recID = character()),
                     lt$tab[FALSE, , drop = FALSE])
        for (nm in chars) ans[[nm]] <- character()
        for (nm in logs) ans[[nm]] <- logical()
        for (nm in setdiff(cols, c("side", "tract", "coverage", chars, logs))) {
            ans[[nm]] <- integer()
        }
        ans$coverage <- numeric()
    }
    row.names(ans) <- NULL
    settings <- st$settings
    settings$type <- type
    settings$target <- target
    settings$tract <- tract
    settings$layout <- ly
    settings$adj <- if (is.null(adj)) "consecutiveNumbers" else "explicit"
    attr(ans, "settings") <- settings
    attr(ans, "strata") <- st$strata
    attr(ans, "counts") <- st$counts
    class(ans) <- c("moultPat", "data.frame")

    if (st$counts[["nRecNoID"]] > 0L) {
        warning(st$counts[["nRecNoID"]],
                " eligible capture(s) lacking individual ID excluded.",
                call. = FALSE)
    }
    ans
}


##' Summarise frequencies of individual feather patterns
##'
##' @param x Data frame from \code{moultPat()}.
##' @param mode "exact" includes only records with every applicable
##' outcome identified. "observed" includes incomplete signatures
##' with question marks as distinct recorded patterns.
##' @param empty Logical. Include original zero-selected strata crossed
##' with the selected anatomy, returning pattern = NA and prop = NA.
##' Default FALSE uses only units present in x.
##' @return Data frame of class moultPatFreq, with one row per
##' signature and stratum, side and tract. freq is its count and prop
##' = freq / nUsed. nUnit, nExact, nIncomplete, nAllAbsent give the
##' total, fully classified, incomplete and entirely absent units.
##' nUsed is the frequency denominator and nDistinct the number of
##' distinct signatures within it. These counts repeat across rows
##' for a stratum/side/tract. A group with zero eligible patterns has
##' pattern = NA, freq = 0, prop = NA and nUsed = 0.
##' @details Entirely absent tracts are excluded in both modes.
##' Exact signatures preserve explicit structural absences (-).
##' Signatures with different anatomical absence patterns are distinct
##' and must not be interpreted as different renewal alone.
##' Exact frequencies are conditional on classification; differences
##' may reflect informative missingness. Observed mode describes
##' recorded signatures, not the distribution of true biological
##' patterns, since question marks can mask multiple patterns.
##' @seealso \code{moultPat()}
##' @export
moultPatFreq <- function(x, mode = c("exact", "observed"), empty = FALSE) {

    mode <- match.arg(mode)
    st <- attr(x, "settings", exact = TRUE)
    if (!inherits(x, "moultPat") || !is.data.frame(x) ||
        !is.list(st) || !is.character(st$by)) {
        stop("Expected a moultPat object.", call. = FALSE)
    }
    keys <- c(st$by, "side", "tract", "unit", "type", "target")
    if (!all(c(keys, "pattern", "nPresent", "exact") %in% names(x)) ||
        anyNA(x$pattern) || anyNA(x$exact) || anyNA(x$nPresent) ||
        any(!grepl("^[01?-]+$", x$pattern)) ||
        any(x$exact != (x$nPresent > 0L & !grepl("?", x$pattern, fixed = TRUE)))) {
        stop("Invalid moultPat frequency data.", call. = FALSE)
    }

    if (!is.logical(empty) || length(empty) != 1L || is.na(empty)) {
        stop("empty must be TRUE or FALSE.", call. = FALSE)
    }
    grp <- extGroups(x[keys])
    if (empty) {
        ly <- unique(st$layout[c("side", "tract")])
        grid <- extZeroGrid(moultStrata(x), st$by, ly,
                            list(type = st$type, target = st$target))
        grp <- extAddGroups(grp, grid)
    }
    out <- vector("list", nrow(grp$tab))
    for (g in seq_along(grp$rows)) {
        d <- x[grp$rows[[g]], , drop = FALSE]
        applicable <- d$nPresent > 0L
        use <- if (mode == "exact") d$exact else applicable
        nUsed <- sum(use)
        pattern <- unique(d$pattern[use])
        f <- tabulate(match(d$pattern[use], pattern), nbins = length(pattern))
        nDistinct <- length(pattern)
        if (!length(pattern)) {
            pattern <- NA_character_
            f <- 0L
            prop <- NA_real_
        } else {
            j <- order(-f, pattern)
            pattern <- pattern[j]
            f <- f[j]
            prop <- f / nUsed
        }
        out[[g]] <- cbind(grp$tab[rep(g, length(pattern)), , drop = FALSE],
                          data.frame(mode = mode, pattern = pattern,
                                     nUnit = nrow(d), nExact = sum(d$exact),
                                     nIncomplete = sum(applicable & !d$exact),
                                     nAllAbsent = sum(!applicable),
                                     nUsed = nUsed, nDistinct = nDistinct,
                                     freq = f, prop = prop,
                                     stringsAsFactors = FALSE))
    }
    if (length(out)) {
        out <- do.call(rbind, out)
    } else {
        out <- cbind(x[FALSE, keys, drop = FALSE],
                     data.frame(mode = character(), pattern = character(),
                                nUnit = integer(), nExact = integer(),
                                nIncomplete = integer(), nAllAbsent = integer(),
                                nUsed = integer(), nDistinct = integer(),
                                freq = integer(), prop = numeric()))
    }
    row.names(out) <- NULL
    st$mode <- mode
    attr(out, "settings") <- st
    attr(out, "strata") <- attr(x, "strata", exact = TRUE)
    class(out) <- c("moultPatFreq", "data.frame")
    out
}


##' Draw a panel of frequent feather pattern signatures
##'
##' @param d One stratum/side/tract of a moultPatFreq table,
##' in descending frequency order.
##' @param lay Ordered expected feather layout of the panel.
##' @param top Maximum number of signatures to display.
##' @param fill Two colours for negative and positive outcomes.
##' @param reverse Logical. Reverse feather numbering.
##' @param title Panel title.
##' @param row,column Panel indices in the outer grid layout.
##' @return Invisible NULL; draws into the current viewport.
##' @keywords internal
patPanel <- function(d, lay, top, fill, reverse, title, row, column) {

    grid::pushViewport(grid::viewport(layout.pos.row = row, layout.pos.col = column))
    on.exit(grid::popViewport())
    grid::grid.text(title, y = .96, gp = grid::gpar(cex = .78))
    used <- d$nUsed[1L]
    total <- d$nUnit[1L]
    distinct <- d$nDistinct[1L]
    d <- d[!is.na(d$pattern), , drop = FALSE]
    d <- d[order(-d$freq, d$pattern), , drop = FALSE]
    d <- utils::head(d, min(top, nrow(d)))
    nr <- nrow(d)
    grid::grid.text(paste0("N = ", used, "/", total,
                           " | ", nr, "/", distinct, " patterns"),
                    y = .88, gp = grid::gpar(cex = .68))
    if (!nr) {
        grid::grid.text("No eligible patterns")
        return(invisible(NULL))
    }

    ns <- lay$n
    nf <- length(ns)
    m <- strsplit(d$pattern, "", fixed = TRUE)
    if (any(lengths(m) != nf)) {
        stop("Pattern length does not match the stored layout.", call. = FALSE)
    }
    mat <- do.call(rbind, m)
    if (reverse) {
        ns <- rev(ns)
        mat <- mat[, rev(seq_len(nf)), drop = FALSE]
    }
    xp <- rep(seq_len(nf), each = nr)
    yp <- rep(rev(seq_len(nr)), times = nf)
    z <- as.vector(mat)
    known <- z %in% c("0", "1")
    absent <- z == "-"
    unknown <- z == "?"

    grid::pushViewport(grid::viewport(x = .36, y = .46, width = .66,
                                      height = .62, xscale = c(.5, nf + .5),
                                      yscale = c(.5, nr + .5)))
    on.exit(grid::popViewport(), add = TRUE, after = FALSE)
    if (any(known)) {
        grid::grid.rect(x = xp[known], y = yp[known], width = 1, height = 1,
                        default.units = "native",
                        gp = grid::gpar(fill = fill[match(z[known], c("0", "1"))],
                                        col = "grey65"))
    }
    if (any(unknown)) {
        grid::grid.rect(x = xp[unknown], y = yp[unknown], width = .93, height = .93,
                        default.units = "native",
                        gp = grid::gpar(fill = NA, col = "grey60", lty = 2))
    }
    if (any(absent)) {
        grid::grid.rect(x = xp[absent], y = yp[absent], width = 1, height = 1,
                        default.units = "native", gp = grid::gpar(fill = "grey93",
                        col = "grey65"))
        grid::grid.points(x = xp[absent], y = yp[absent], pch = 4,
                          default.units = "native", size = grid::unit(2, "mm"),
                          gp = grid::gpar(col = "grey45"))
    }
    grid::grid.xaxis(at = seq_len(nf), label = as.character(ns),
                     gp = grid::gpar(cex = .65))
    lab <- paste0(d$freq, " (", formatC(100 * d$prop, format = "f", digits = 1), "%)")
    grid::grid.text(lab, x = grid::unit(1, "npc") + grid::unit(2, "mm"),
                    y = grid::unit(rev(seq_len(nr)), "native"),
                    just = "left", gp = grid::gpar(cex = .68))
    invisible(NULL)
}


##' Plot the distribution of feather pattern signatures
##'
##' @param x Data frame from moultPatFreq().
##' @param ... Unused.
##' @param top Maximum number of signatures displayed per panel.
##' @param pal Function mapping 0 and 1 to colours. Default
##' colSc() gives white and black. Unknown and absent positions
##' have distinct symbols independent of the palette.
##' @param reverse Logical. Display feather numbers in descending order.
##' @param ncol Number of panels per row, or NULL for automatic layout.
##' @param newpage Logical. Start a new grid page.
##' @return Invisibly returns x. Displayed percentages retain the
##' full frequency denominator even when only top patterns are drawn.
##' @export
plot.moultPatFreq <- function(x, ..., top = 10L, pal = colSc,
                              reverse = FALSE, ncol = NULL, newpage = TRUE) {

    st <- attr(x, "settings", exact = TRUE)
    if (!inherits(x, "moultPatFreq") || !is.data.frame(x) ||
        !is.list(st) || !is.character(st$by)) {
        stop("Expected a moultPatFreq object.", call. = FALSE)
    }
    if (!is.numeric(top) || is.complex(top) || length(top) != 1L ||
        !is.finite(top) || top < 1 || top != floor(top)) {
        stop("top must be a positive integer.", call. = FALSE)
    }
    if (!is.null(ncol) && (!is.numeric(ncol) || is.complex(ncol) ||
        length(ncol) != 1L || !is.finite(ncol) || ncol < 1 ||
        ncol != floor(ncol))) stop("ncol must be a positive integer.", call. = FALSE)
    for (v in list(reverse, newpage)) {
        if (!is.logical(v) || length(v) != 1L || is.na(v)) {
            stop("reverse and newpage must be TRUE or FALSE.", call. = FALSE)
        }
    }
    if (!is.function(pal)) stop("pal must be a colour mapping function.", call. = FALSE)
    fill <- pal(c(0, 1))
    if (!is.character(fill) || length(fill) != 2L || anyNA(fill)) {
        stop("pal must return a colour for 0 and for 1.", call. = FALSE)
    }
    grDevices::col2rgb(fill)

    keys <- c(st$by, "side", "tract", "unit", "type", "target")
    grp <- extGroups(x[keys])
    np <- nrow(grp$tab)
    if (newpage) grid::grid.newpage()
    if (!np) {
        grid::grid.text("No comparable feather patterns")
        return(invisible(x))
    }
    nc <- if (is.null(ncol)) min(2L, np) else as.integer(min(ncol, np))
    nr <- ceiling(np / nc)
    grid::pushViewport(grid::viewport(layout = grid::grid.layout(
        nr + 2L, nc, heights = grid::unit.c(grid::unit(1.6, "lines"),
            grid::unit(rep(1, nr), "null"), grid::unit(2.7, "lines")))))
    on.exit(grid::popViewport())
    what <- if (st$target == "retained") "retention" else
        if (st$type == "started") "initiated replacement" else "completed renewal"
    title <- paste(if (st$mode == "exact") "Exact" else "Recorded",
                   "patterns of", what)
    grid::grid.text(title, vp = grid::viewport(layout.pos.row = 1L,
                    layout.pos.col = c(1L, nc)), gp = grid::gpar(cex = .86))
    for (i in seq_len(np)) {
        d <- x[grp$rows[[i]], , drop = FALSE]
        lay <- st$layout[st$layout$side == d$side[1L] &
                         st$layout$tract == d$tract[1L], , drop = FALSE]
        labs <- c(st$by, "side", "tract")
        ttl <- paste(paste(labs, vapply(d[labs], function(v)
            as.character(v[1L]), character(1)), sep = "="), collapse = " | ")
        patPanel(d, lay, top, fill, reverse, ttl,
                 row = (i - 1L) %/% nc + 2L,
                 column = (i - 1L) %% nc + 1L)
    }

    grid::pushViewport(grid::viewport(layout.pos.row = nr + 2L,
                                      layout.pos.col = c(1L, nc)))
    on.exit(grid::popViewport(), add = TRUE, after = FALSE)
    xp <- c(.07, .27, .47, .72)
    for (i in 1:4) {
        grid::grid.rect(x = xp[i], y = .68, width = grid::unit(3.2, "mm"),
                        height = grid::unit(3.2, "mm"),
                        gp = grid::gpar(fill = c(fill, NA, "grey93")[i],
                                        col = "grey60", lty = if (i == 3L) 2 else 1))
        if (i == 4L) grid::grid.points(x = xp[i], y = .68, pch = 4,
                             size = grid::unit(2, "mm"), gp = grid::gpar(col = "grey45"))
        grid::grid.text(c("0: negative", "1: positive", "?: unresolved", "-: absent")[i],
                        x = grid::unit(xp[i], "npc") + grid::unit(2.5, "mm"),
                        y = .68, just = "left", gp = grid::gpar(cex = .70))
    }
    grid::grid.text("Feather number | frequency (% of eligible units)",
                    y = .18, gp = grid::gpar(cex = .72))
    invisible(x)
}


##' Plot frequency-ranked individual moult patterns
##'
##' @param x Data frame from moultPat().
##' @param ... Arguments passed to plot.moultPatFreq().
##' @param mode "exact" or "observed", as in moultPatFreq().
##' @return Invisibly returns x.
##' @export
plot.moultPat <- function(x, ..., mode = c("exact", "observed")) {

    mode <- match.arg(mode)
    plot.moultPatFreq(moultPatFreq(x, mode = mode), ...)
    invisible(x)
}
