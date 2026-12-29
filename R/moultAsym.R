##' Define homologous left/right feather pairs
##'
##' @param layout Validated side/tract/n layout.
##' @param pairs Optional data frame of tract, nL and nR.
##' @return Sorted data frame of one-to-one homologous positions.
##' @details Default pairs match identical numbers within tracts.
##' An explicit table replaces the default pairing. Only L/R
##' positions in the supplied layout can be paired.
##' @keywords internal
asymLayout <- function(layout, pairs = NULL) {

    l <- layout[layout$side == "L", c("tract", "n"), drop = FALSE]
    r <- layout[layout$side == "R", c("tract", "n"), drop = FALSE]
    if (is.null(pairs)) {
        z <- merge(l, r, by = c("tract", "n"))
        pairs <- data.frame(tract = z$tract, nL = z$n, nR = z$n,
                            stringsAsFactors = FALSE)
    } else {
        req <- c("tract", "nL", "nR")
        if (!is.data.frame(pairs) || anyDuplicated(names(pairs)) ||
            !all(req %in% names(pairs)) ||
            !all(vapply(pairs[req], function(z) is.atomic(z) &&
                        is.null(dim(z)), logical(1)))) {
            stop("pairs must contain scalar tract, nL and nR fields.",
                 call. = FALSE)
        }
        pairs <- pairs[req]
        pairs$tract <- tolower(trimws(as.character(pairs$tract)))
        if (anyNA(pairs$tract) || any(!nzchar(pairs$tract))) {
            stop("pairs$tract must contain non-empty identifiers.", call. = FALSE)
        }
        for (nm in c("nL", "nR")) {
            v <- suppressWarnings(as.numeric(as.character(pairs[[nm]])))
            if (any(!is.finite(v) | v < 1 | v != floor(v) |
                    v > .Machine$integer.max)) {
                stop("pairs must contain positive integer feather numbers.",
                     call. = FALSE)
            }
            pairs[[nm]] <- as.integer(v)
        }
        if (anyDuplicated(pairs[c("tract", "nL")]) ||
            anyDuplicated(pairs[c("tract", "nR")])) {
            stop("Each left or right position can belong to only one pair.",
                 call. = FALSE)
        }
        key <- function(t, n) {
            if (!length(t)) return(character())
            paste(t, n, sep = "\r")
        }
        if (any(!(key(pairs$tract, pairs$nL) %in% key(l$tract, l$n))) ||
            any(!(key(pairs$tract, pairs$nR) %in% key(r$tract, r$n)))) {
            stop("Every explicit pair must match both sides of layout.", call. = FALSE)
        }
    }
    pairs <- pairs[order(pairs$tract, pairs$nL, pairs$nR), , drop = FALSE]
    row.names(pairs) <- NULL
    pairs
}


##' Align observations to selected capture-by-pair cells
##'
##' @param sc Decoded score rows of one side and tract.
##' @param recID Selected capture identifiers.
##' @param ns Vector of paired feather numbers on this side.
##' @param type "completed" or "started".
##' @param target "moult" or "retained".
##' @param side "L" or "R", appended to output field names.
##' @return Data frame of aligned evidence, including missing score rows.
##' @keywords internal
asymSide <- function(sc, recID, ns, type, target, side) {

    nr <- length(recID)
    i <- match(sc$recID, recID)
    j <- match(sc$n, ns)
    take <- which(!is.na(i) & !is.na(j))
    sc <- sc[take, , drop = FALSE]
    key <- (as.double(j[take]) - 1) * nr + i[take]
    at <- match(seq_len(as.double(nr) * length(ns)), key)

    z <- if (target == "retained") !sc$started else sc[[type]]
    status <- sc$status[at]
    status[is.na(at)] <- "noScore"
    decoded <- sc$decodeStatus[at]
    decoded[is.na(at)] <- "noScore"
    val <- z[at]
    val[status == "absent"] <- NA
    growing <- moultGrowing(sc)[at] %in% TRUE

    out <- data.frame(value = val, status = status, raw = sc$raw[at],
                      scale = sc$scale[at], decode = decoded,
                      growing = growing, stringsAsFactors = FALSE)
    names(out) <- paste0(names(out), side)
    out
}


##' Classify paired bilateral outcomes
##'
##' @param sc Selected categorical score rows of one tract.
##' @param recID Selected capture identifiers.
##' @param pairs Homologous nL/nR positions for the tract.
##' @param type "completed" or "started".
##' @param target "moult" or "retained".
##' @return Long table ordered by pair then by selected capture.
##' @keywords internal
asymPair <- function(sc, recID, pairs, type, target) {

    l <- asymSide(sc[sc$side == "L", , drop = FALSE], recID,
                  pairs$nL, type, target, "L")
    r <- asymSide(sc[sc$side == "R", , drop = FALSE], recID,
                  pairs$nR, type, target, "R")
    d <- cbind(l, r)
    a <- d$valueL
    b <- d$valueR
    present <- d$statusL != "absent" & d$statusR != "absent"
    known <- present & !is.na(a) & !is.na(b)
    dis <- rep(NA, nrow(d))
    dis[known] <- a[known] != b[known]
    dif <- rep(NA_integer_, nrow(d))
    dif[known] <- as.integer(a[known]) - as.integer(b[known])
    category <- rep("unknown", nrow(d))
    category[!present] <- "absent"
    category[known & a %in% FALSE & b %in% FALSE] <- "00"
    category[known & a %in% FALSE & b %in% TRUE] <- "01"
    category[known & a %in% TRUE & b %in% FALSE] <- "10"
    category[known & a %in% TRUE & b %in% TRUE] <- "11"

    ## Sharp bounds on signed L-R differences, including one-sided
    ## information where the contralateral observation is unknown.
    amin <- amax <- as.integer(a)
    bmin <- bmax <- as.integer(b)
    amin[is.na(a)] <- bmin[is.na(b)] <- 0L
    amax[is.na(a)] <- bmax[is.na(b)] <- 1L
    dmin <- amin - bmax
    dmax <- amax - bmin
    dmin[!present] <- dmax[!present] <- NA_integer_

    cbind(d, data.frame(present = present, known = known,
                        category = category, dis = dis, diff = dif,
                        diffMin = dmin, diffMax = dmax,
                        stringsAsFactors = FALSE))
}


##' Summarise a set of paired binary observations
##'
##' @param d Rows from asymPair(), possibly from one individual
##' across positions or one position across individuals.
##' @return One-row diagnostic, discrepancy and direction summary.
##' @keywords internal
asymStats <- function(d) {

    n <- nrow(d)
    np <- sum(d$present)
    nk <- sum(d$known)
    n00 <- sum(d$category == "00")
    n01 <- sum(d$category == "01")
    n10 <- sum(d$category == "10")
    n11 <- sum(d$category == "11")
    nd <- n01 + n10
    nu <- np - nk
    exact <- np > 0L && nu == 0L
    anyAsym <- if (nd > 0L) TRUE else if (exact) FALSE else NA
    prop <- function(v) if (nk) v / nk else NA_real_

    data.frame(nPair = n, nPresent = np, nKnown = nk,
               nAbsent = n - np, nUnknown = nu,
               nKnownL = sum(d$present & !is.na(d$valueL)),
               nKnownR = sum(d$present & !is.na(d$valueR)),
               nOneKnown = sum(d$present & xor(!is.na(d$valueL), !is.na(d$valueR))),
               nAbsentL = sum(d$statusL == "absent"),
               nAbsentR = sum(d$statusR == "absent"),
               nNoScoreL = sum(d$statusL == "noScore"),
               nNoScoreR = sum(d$statusR == "noScore"),
               n00 = n00, n01 = n01, n10 = n10, n11 = n11,
               nDis = nd, nDiff = if (nk) n10 - n01 else NA_integer_,
               nDisMin = if (np) nd else NA_integer_,
               nDisMax = if (np) nd + nu else NA_integer_,
               nDisExact = if (exact) nd else NA_integer_,
               diffMin = if (np) sum(d$diffMin, na.rm = TRUE) else NA_integer_,
               diffMax = if (np) sum(d$diffMax, na.rm = TRUE) else NA_integer_,
               diffExact = if (exact) n10 - n01 else NA_integer_,
               exact = exact, anyAsym = anyAsym,
               coverage = if (np) nk / np else NA_real_,
               propDis = prop(nd), prop10 = prop(n10), prop01 = prop(n01),
               propL = prop(n10 + n11), propR = prop(n01 + n11),
               propDiff = prop(n10 - n01))
}


##' Summarise bilateral asymmetry across selected units
##'
##' @param d Individual tract summaries from asymStats().
##' @return One-row population summary and prevalence bounds.
##' @keywords internal
asymSum <- function(d) {

    n <- nrow(d)
    applicable <- d$nPresent > 0L
    na <- sum(applicable)
    ny <- sum(d$anyAsym %in% TRUE)
    nn <- sum(d$anyAsym %in% FALSE)
    nk <- ny + nn
    nu <- na - nk
    m <- function(v) if (any(!is.na(v))) mean(v, na.rm = TRUE) else NA_real_

    data.frame(nUnit = n, nApplicable = na, nAllAbsent = n - na,
               nAnyKnown = nk, nAsym = ny, nSym = nn, nUnknownAny = nu,
               nExact = sum(d$exact), nWithPairs = sum(d$nKnown > 0L),
               nAsymExact = sum(d$exact & d$anyAsym %in% TRUE),
               propAsym = if (nk) ny / nk else NA_real_,
               propAsymExact = if (any(d$exact))
                   sum(d$exact & d$anyAsym %in% TRUE) / sum(d$exact) else NA_real_,
               propAsymMin = if (na) ny / na else NA_real_,
               propAsymMax = if (na) (ny + nu) / na else NA_real_,
               meanDis = m(d$propDis), meanDisExact = m(d$propDis[d$exact]),
               meanDiff = m(d$propDiff), meanCoverage = m(d$coverage),
               pairDis = if (sum(d$nKnown)) sum(d$nDis) / sum(d$nKnown) else NA_real_)
}


##' Apply a one-row summary to categorical groups
##'
##' @param d Input data frame.
##' @param keys Grouping field names.
##' @param fun Function returning a single data frame row, also for
##' zero-row input.
##' @return Grouped summaries, including a typed zero-row result.
##' @keywords internal
asymGroup <- function(d, keys, fun) {

    gr <- extGroups(d[keys])
    if (!nrow(gr$tab)) {
        return(cbind(d[FALSE, keys, drop = FALSE],
                     fun(d[FALSE, , drop = FALSE])[FALSE, , drop = FALSE]))
    }
    ans <- lapply(seq_along(gr$rows), function(g)
        cbind(gr$tab[g, , drop = FALSE], fun(d[gr$rows[[g]], , drop = FALSE])))
    ans <- do.call(rbind, ans)
    row.names(ans) <- NULL
    ans
}


##' Estimate paired bilateral moult asymmetry
##'
##' Compare homologous left and right feather positions within the
##' same capture. Quantify positional discordance separately from
##' directional differences in the total number of positive outcomes.
##'
##' @param x Moult object processed with \code{moultDecode()}.
##' @param by,id,type,period,active,recap,time Grouping, filtering and
##' capture selection as in moultN(). Default active = FALSE and
##' type = "completed". Period and activity remain separate strata.
##' @param tract Character vector of tract identifiers, or NULL for
##' all tracts represented by the bilateral layout.
##' Requested tracts must occur in the full expected feather layout.
##' @param layout Expected side/tract/n keys. NULL uses x$map; required
##' for long-format data without a map.
##' @param target "moult" uses type; "retained" uses known non-initiation
##' of replacement, independent of type.
##' @param pairs Optional data frame (tract, nL, nR) specifying homologous
##' positions explicitly. NULL matches identical feather numbers in
##' the same tract. Each left and right position can occur in just
##' one pair. This defines the compared anatomy, not an observed match.
##'
##' @return List of class moultAsym with:
##' \itemize{
##'   \item pair: a row per selected capture and homologous pair, including
##'   capture fields, tract, nL/nR, original raw and scale, status,
##'   decode diagnostic, growing flag and logical value on each side.
##'   present means neither position is explicitly absent; known means
##'   both outcomes are classified in an applicable pair.
##'   category is 00, 01, 10, 11 (left then right), unknown or absent.
##'   dis is the binary discrepancy; diff is signed L-R, both NA when
##'   not classifiable. diffMin/diffMax bound the signed difference.
##'   \item fea: population summary per position and metadata stratum.
##'   \item ind: summary per selected capture/individual and tract.
##'   \item sum: individual-level prevalence and average asymmetry,
##'   per stratum and tract.
##'   \item strata: capture selection table (see \code{moultStrata()}).
##'   \item pairs, settings, counts: selected homologues, definitions
##'   and capture/layout diagnostics.
##' }
##'
##' @details
##' For anatomically defined groups, fea and sum retain zero-selection
##' strata with zero denominators and NA frequencies. The individual
##' and observation tables contain no fabricated captures.
##'
##' The fea and ind tables have the same paired-count fields. nPair
##' is the selected number of pair observations; nPresent excludes
##' pairs with explicit anatomical absence on either side. nKnown
##' requires both outcomes, nUnknown = nPresent - nKnown. nKnownL,
##' nKnownR and nOneKnown describe unilateral information among
##' applicable pairs. nAbsentL/R and nNoScoreL/R refer to all expected
##' pair observations and can overlap across sides.
##'
##' Among classifiable pairs, n00/n01/n10/n11 count the four paired
##' outcomes. nDis = n01 + n10 is the number of discrepancies;
##' nDiff = n10 - n01 is signed L-R (NA if no known pairs). propDis,
##' prop10, prop01, propL, propR and propDiff use nKnown as denominator
##' (NA if zero). Left and right marginal proportions therefore use
##' an identical paired sample. The sign of propDiff indicates a
##' left/right excess; opposite discrepancies can cancel in nDiff
##' even when nDis is large.
##'
##' Coverage is nKnown / nPresent. nDisMin/nDisMax bound the number
##' of discrepancies among applicable pairs: known discrepancies
##' and known discrepancies plus unresolved pairs. diffMin/diffMax
##' bound signed L-R including unilateral information. Bounds are
##' logical possibilities, not confidence intervals. All are NA
##' when nPresent = 0. exact requires complete applicable pairing;
##' nDisExact and diffExact are NA otherwise. anyAsym is TRUE
##' when at least one discrepancy is observed, FALSE only when all
##' applicable pairs are known and concordant, otherwise NA.
##'
##' In sum, nAnyKnown counts units with identified anyAsym, nAsym
##' and nSym its positive and negative outcomes. propAsym is
##' conditional on those classifiable units. Its classification rule
##' detects positives in incomplete records but cannot confirm negatives
##' in them, so selection can depend on the outcome. propAsymExact
##' (nAsymExact / nExact) is the corresponding complete-applicable-pair
##' prevalence. Neither conditional estimate removes informative
##' missingness. propAsymMin/Max bound prevalence across all applicable units. Units for which all
##' homologues are structurally absent are excluded. meanDis and
##' meanDiff average the observed paired proportions across units
##' with any known pairs; meanDisExact uses only exact units.
##' pairDis pools discordant counts over classifiable pair observations
##' and consequently weights units by their number of known pairs.
##' These are descriptive estimates, not independence-based tests.
##'
##' An unrecorded side is unresolved, not retained or asymmetrical.
##' Explicitly absent feathers invalidate that pair for renewal
##' comparisons; anatomical asymmetry is a separate phenomenon.
##' Non-homologous or unpaired layout positions are not compared;
##' their counts are reported. Unexpected feather numbers in a
##' selected L/R layout tract are rejected. No cross-capture matching,
##' left/right pooling, or arbitrary alignment is done.
##'
##' For completed replacement, a growing feather may be a classified
##' negative even though it is not retained. Use target = "retained"
##' or type = "started" for a different question. Non-active status
##' does not itself guarantee that the episode has completed.
##' @seealso \code{moultN()}, \code{moultPat()}, \code{moultExt()}
##' @export
moultAsym <- function(x, by = character(), id = NULL,
                      type = c("completed", "started"), period = NULL,
                      active = FALSE, recap = c("error", "first", "last"),
                      time = NULL, tract = NULL, layout = NULL,
                      target = c("moult", "retained"), pairs = NULL) {

    type <- match.arg(type)
    recap <- match.arg(recap)
    target <- match.arg(target)
    if (!is.list(x) || !is.list(x$decode) ||
        is.null(x$decode$dictionary) || is.null(x$decode$assumeNonActive)) {
        stop("Use moultDecode() before moultAsym().", call. = FALSE)
    }

    x <- moultDecode(x, dict = x$decode$dictionary,
                     assumeNonActive = x$decode$assumeNonActive)
    ly <- tractLayout(x, layout)
    tract <- chkTract(tract, ly)
    pr <- asymLayout(ly, pairs)
    ly <- ly[ly$side %in% c("L", "R"), , drop = FALSE]
    if (!is.null(tract)) {
        ly <- ly[ly$tract %in% tract, , drop = FALSE]
        pr <- pr[pr$tract %in% tract, , drop = FALSE]
    }
    row.names(pr) <- row.names(ly) <- NULL

    ## Obtain typed output field names from empty paired rows. Reserve
    ## every output name before accepting metadata grouping columns.
    sc <- x$scores
    empty <- asymPair(sc[FALSE, , drop = FALSE], character(),
                      pr[FALSE, , drop = FALSE], type, target)
    stats <- asymStats(empty)
    summ <- asymSum(stats[FALSE, , drop = FALSE])
    reserved <- unique(c("side", "tract", "n", "nL", "nR", "indID", "unit",
                         "type", "target", names(empty), names(stats), names(summ)))
    st <- extSetup(x, by, id, c("L", "R"), period, active, recap, time, reserved)
    rec <- st$rec
    sc <- st$sc
    gp <- st$grp
    feather <- sc$measure == "state" & !is.na(sc$n) &
        !(sc$scale %in% c("prop", "pct"))

    ## Validate all eligible positions in represented bilateral tracts,
    ## even for recaptures not retained, before taking the paired subset.
    take <- which(st$inRec & st$inSide & feather & sc$tract %in% ly$tract)
    key <- function(a) {
        if (!nrow(a)) return(character())
        paste(a$side, a$tract, a$n, sep = "\r")
    }
    j <- match(key(sc[take, , drop = FALSE]), key(ly))
    if (anyNA(j)) {
        k <- take[which(is.na(j))[1L]]
        stop("Unexpected feather number outside bilateral layout: ",
             sc$side[k], "/", sc$tract[k], "/", sc$n[k], ".", call. = FALSE)
    }
    take <- take[st$used[st$jRec[take]]]

    tr <- unique(pr$tract)
    parts <- lapply(tr, function(t) {
        j <- take[sc$tract[take] == t]
        split(j, factor(st$gRec[st$jRec[j]], levels = seq_along(gp$rows)))
    })

    out <- vector("list", length(gp$rows))
    for (g in seq_along(gp$rows)) {
        sel <- st$selected[[g]]
        if (!length(sel) || !length(tr)) next
        nr <- length(sel)
        recID <- rec$recID[sel]
        indID <- if (is.null(st$ids)) rep(NA_character_, nr) else st$ids[sel]
        rows <- vector("list", length(tr))
        for (i in seq_along(tr)) {
            p <- pr[pr$tract == tr[i], , drop = FALSE]
            v <- asymPair(sc[parts[[i]][[g]], , drop = FALSE], recID,
                          p, type, target)
            j <- rep(seq_len(nr), times = nrow(p))
            rows[[i]] <- cbind(rec[sel[j], st$settings$by, drop = FALSE],
                               data.frame(recID = recID[j], indID = indID[j],
                                          unit = st$settings$unit, type = type,
                                          target = target, stringsAsFactors = FALSE),
                               p[rep(seq_len(nrow(p)), each = nr), , drop = FALSE], v)
        }
        out[[g]] <- do.call(rbind, rows)
    }
    keep <- !vapply(out, is.null, logical(1))
    if (any(keep)) {
        d <- do.call(rbind, out[keep])
    } else {
        d <- cbind(rec[FALSE, st$settings$by, drop = FALSE],
                   data.frame(recID = character(), indID = character(),
                              unit = character(), type = character(),
                              target = character()), pr[FALSE, , drop = FALSE], empty)
    }
    row.names(d) <- NULL
    base <- c(st$settings$by, "unit", "type", "target")
    fea <- asymGroup(d, c(base, "tract", "nL", "nR"), asymStats)
    ind <- asymGroup(d, c(base, "recID", "indID", "tract"), asymStats)
    su <- asymGroup(ind, c(base, "tract"), asymSum)
    ## Anatomical pairs are known even if a capture stratum has no
    ## selected units. Retain zero-denominator aggregate rows only.
    fields <- list(type = type, target = target)
    gf <- extZeroGrid(st$strata, st$settings$by, pr, fields)
    gs <- extZeroGrid(st$strata, st$settings$by, unique(pr["tract"]), fields)
    fea <- extAddZero(fea, gf, stats)
    su <- extAddZero(su, gs, summ)
    attr(fea, "strata") <- attr(ind, "strata") <- attr(su, "strata") <- st$strata

    counts <- c(st$counts, nPairs = nrow(pr),
                nUnpairedL = sum(ly$side == "L") - nrow(pr),
                nUnpairedR = sum(ly$side == "R") - nrow(pr),
                nPairObs = nrow(d))
    settings <- st$settings
    settings$type <- type
    settings$target <- target
    settings$tract <- tract
    settings$layout <- ly
    settings$pairing <- if (is.null(pairs)) "sameNumber" else "explicit"

    if (st$counts[["nRecNoID"]] > 0L) {
        warning(st$counts[["nRecNoID"]],
                " eligible capture(s) lacking individual ID excluded.",
                call. = FALSE)
    }
    if (!nrow(pr)) {
        warning("No homologous L/R pairs in the selected layout.", call. = FALSE)
    } else if (is.null(pairs) && sum(counts[c("nUnpairedL", "nUnpairedR")]) > 0L) {
        warning("Unpaired positions excluded; check layout or supply explicit pairs.",
                call. = FALSE)
    }

    structure(list(pair = d, fea = fea, ind = ind, sum = su,
                   pairs = pr, strata = st$strata, settings = settings, counts = counts),
              class = "moultAsym")
}


##' Print a paired moult asymmetry summary
##'
##' @param x Object of class moultAsym.
##' @param ... Unused.
##' @return Invisibly returns x.
##' @export
print.moultAsym <- function(x, ...) {

    cat("Bilateral moult asymmetry\n")
    cat(" Selected captures:", x$counts[["nRecSelected"]], "\n")
    cat(" Homologous positions:", x$counts[["nPairs"]], "\n")
    cat(" Unpaired L/R positions:", x$counts[["nUnpairedL"]], "/",
        x$counts[["nUnpairedR"]], "\n")
    if (nrow(x$sum)) {
        key <- c(x$settings$by, "tract", "nUnit", "nAnyKnown", "nAsym",
                 "propAsym", "propAsymExact", "meanDis", "meanDisExact", "meanDiff")
        print(x$sum[key], row.names = FALSE)
    }
    invisible(x)
}


##' Draw paired position-specific asymmetry frequencies
##'
##' @param d Position summaries in one metadata stratum and tract.
##' @param title Panel label.
##' @param pal Function mapping proportions to colours.
##' @param reverse Logical. Reverse position order.
##' @param showN Logical. Display paired denominators above columns.
##' @param row,column Panel indices in the outer grid layout.
##' @return Invisible NULL; draws in the current viewport.
##' @keywords internal
asymHeat <- function(d, title, pal, reverse, showN, row, column) {

    d <- d[order(d$nL, d$nR, decreasing = reverse), , drop = FALSE]
    ns <- ifelse(d$nL == d$nR, as.character(d$nL),
                 paste0("L", d$nL, ":R", d$nR))
    nf <- nrow(d)
    z <- as.vector(rbind(d$propDis, d$prop10, d$prop01))
    xp <- rep(seq_len(nf), each = 3L)
    yp <- rep(3:1, times = nf)
    good <- !is.na(z)
    fill <- if (any(good)) pal(z[good]) else character()
    if (!is.character(fill) || length(fill) != sum(good) || anyNA(fill)) {
        stop("pal must return a colour for every classified frequency.",
             call. = FALSE)
    }
    if (length(fill)) grDevices::col2rgb(fill)

    grid::pushViewport(grid::viewport(layout.pos.row = row, layout.pos.col = column))
    on.exit(grid::popViewport())
    grid::grid.text(title, y = .96, gp = grid::gpar(cex = .78))
    grid::grid.text(paste0("N = ", d$nPair[1L], " selected pairs per position"),
                    y = .88, gp = grid::gpar(cex = .68))
    ylab <- c("Discordant", "L only", "R only")
    labelW <- grid::convertWidth(max(grid::stringWidth(ylab)), "npc",
                                 valueOnly = TRUE)
    cex <- if (labelW > 0) min(.72, .29 / labelW) else .72
    margin <- min(.33, labelW * cex + .035)
    grid::pushViewport(grid::viewport(x = margin, just = c("left", "centre"),
                       y = .46, height = .57, width = .97 - margin,
                       xscale = c(.5, nf + .5), yscale = c(.5, 3.5)))
    on.exit(grid::popViewport(), add = TRUE, after = FALSE)
    if (any(good)) {
        grid::grid.rect(x = xp[good], y = yp[good], width = 1, height = 1,
                        default.units = "native",
                        gp = grid::gpar(fill = fill, col = "grey65"))
    }
    if (any(!good)) {
        grid::grid.rect(x = xp[!good], y = yp[!good], width = .94, height = .94,
                        default.units = "native",
                        gp = grid::gpar(fill = NA, col = "grey60", lty = 2))
    }
    grid::grid.text(ylab, x = grid::unit(0, "npc") - grid::unit(1.5, "mm"),
                    y = grid::unit(3:1, "native"), just = "right",
                    gp = grid::gpar(cex = cex))
    grid::grid.xaxis(at = seq_len(nf), label = ns, gp = grid::gpar(cex = .65))
    if (showN) {
        grid::grid.text(as.character(d$nKnown), x = grid::unit(seq_len(nf), "native"),
                        y = grid::unit(1, "npc") + grid::unit(.35, "lines"),
                        gp = grid::gpar(cex = .65))
    }
    invisible(NULL)
}


##' Draw the distribution of individual discrepancy proportions
##'
##' @param d Individual tract summaries of one stratum.
##' @param title Panel label.
##' @param exact Logical. Use only individuals with complete applicable
##' pair classification; otherwise include units with known pairs.
##' @param row,column Panel indices in the outer grid layout.
##' @return Invisible NULL; draws in the current viewport.
##' @keywords internal
asymIndPlot <- function(d, title, exact, row, column) {

    use <- if (exact) d$exact else !is.na(d$propDis)
    z <- d$propDis[use]
    grid::pushViewport(grid::viewport(layout.pos.row = row, layout.pos.col = column))
    on.exit(grid::popViewport())
    grid::grid.text(title, y = .96, gp = grid::gpar(cex = .78))
    grid::grid.text(paste0("N = ", length(z), "/", nrow(d),
                           if (exact) " exact" else " with known pairs"),
                    y = .88, gp = grid::gpar(cex = .68))
    grid::pushViewport(grid::viewport(x = .54, y = .47, height = .61,
                                      width = .77, xscale = c(-.025, 1.025),
                                      yscale = c(0, 1)))
    on.exit(grid::popViewport(), add = TRUE, after = FALSE)
    grid::grid.rect(gp = grid::gpar(fill = NA, col = "grey75"))
    if (length(z)) {
        v <- sort(unique(z))
        f <- tabulate(match(z, v), nbins = length(v)) / length(z)
        grid::grid.segments(x0 = v, x1 = v, y0 = 0, y1 = f,
                            default.units = "native", gp = grid::gpar(col = "grey30", lwd = 2))
        grid::grid.points(x = v, y = f, pch = 16, default.units = "native",
                          size = grid::unit(1.8, "mm"))
    } else {
        grid::grid.text("No eligible units", gp = grid::gpar(cex = .75))
    }
    grid::grid.xaxis(at = seq(0, 1, .25), label = paste0(seq(0, 100, 25), "%"),
                     gp = grid::gpar(cex = .65))
    grid::grid.yaxis(at = seq(0, 1, .25), label = paste0(seq(0, 100, 25), "%"),
                     gp = grid::gpar(cex = .65))
    invisible(NULL)
}


##' Plot bilateral moult asymmetry
##'
##' @param x Object of class moultAsym.
##' @param ... Unused.
##' @param type "feather" for position-specific paired discrepancy,
##' left-only and right-only frequencies; "individual" for the
##' distribution of individual proportions of discrepant positions.
##' @param exact For individual plots, TRUE uses exact applicable
##' pairs only; FALSE includes all units with at least one known pair.
##' @param pal Function mapping probabilities to colours for feather
##' plots. Default colSc() gives white at 0 and black at 1.
##' @param reverse Logical. Reverse feather numbering in feather plots.
##' @param showN Logical. Display paired denominators in feather plots.
##' @param ncol Number of panels per row, or NULL for automatic layout.
##' @param newpage Logical. Start a new grid page.
##' @return Invisibly returns x.
##' @export
plot.moultAsym <- function(x, ..., type = c("feather", "individual"),
                           exact = TRUE, pal = colSc, reverse = FALSE,
                           showN = TRUE, ncol = NULL, newpage = TRUE) {

    type <- match.arg(type)
    if (!inherits(x, "moultAsym") || !is.list(x) ||
        !all(c("fea", "ind", "settings") %in% names(x))) {
        stop("Expected a moultAsym object.", call. = FALSE)
    }
    for (v in list(exact, reverse, showN, newpage)) {
        if (!is.logical(v) || length(v) != 1L || is.na(v)) {
            stop("exact, reverse, showN and newpage must be TRUE or FALSE.",
                 call. = FALSE)
        }
    }
    if (!is.null(ncol) && (!is.numeric(ncol) || is.complex(ncol) ||
        length(ncol) != 1L || !is.finite(ncol) || ncol < 1L ||
        ncol != floor(ncol))) stop("ncol must be a positive integer.", call. = FALSE)
    if (!is.function(pal)) stop("pal must be a colour mapping function.", call. = FALSE)
    st <- x$settings
    d <- if (type == "feather") x$fea else x$ind
    keys <- c(st$by, "unit", "type", "target", "tract")
    gp <- extGroups(d[keys])
    np <- nrow(gp$tab)
    if (newpage) grid::grid.newpage()
    if (!np) {
        grid::grid.text("No homologous feather comparisons")
        return(invisible(x))
    }

    nc <- if (is.null(ncol)) min(2L, np) else as.integer(min(ncol, np))
    nr <- ceiling(np / nc)
    grid::pushViewport(grid::viewport(layout = grid::grid.layout(
        nr + 2L, nc, heights = grid::unit.c(grid::unit(1.6, "lines"),
            grid::unit(rep(1, nr), "null"), grid::unit(2.8, "lines")))))
    on.exit(grid::popViewport())
    what <- if (st$target == "retained") "retention" else
        if (st$type == "started") "initiated replacement" else "completed renewal"
    grid::grid.text(paste("Bilateral asymmetry:", what),
                    vp = grid::viewport(layout.pos.row = 1L,
                    layout.pos.col = c(1L, nc)), gp = grid::gpar(cex = .86))
    for (i in seq_len(np)) {
        a <- d[gp$rows[[i]], , drop = FALSE]
        labs <- c(st$by, "tract")
        ttl <- paste(paste(labs, vapply(a[labs], function(v)
            as.character(v[1L]), character(1)), sep = "="), collapse = " | ")
        row <- (i - 1L) %/% nc + 2L
        column <- (i - 1L) %% nc + 1L
        if (type == "feather") {
            asymHeat(a, ttl, pal, reverse, showN, row, column)
        } else {
            asymIndPlot(a, ttl, exact, row, column)
        }
    }

    grid::pushViewport(grid::viewport(layout.pos.row = nr + 2L,
                                      layout.pos.col = c(1L, nc)))
    on.exit(grid::popViewport(), add = TRUE, after = FALSE)
    if (type == "feather") {
        z <- seq(0, 1, length.out = 11L)
        fill <- pal(z)
        if (!is.character(fill) || length(fill) != length(z) || anyNA(fill)) {
            stop("pal must return a colour for every supplied probability.", call. = FALSE)
        }
        grDevices::col2rgb(fill)
        xp <- seq(.24, .64, length.out = length(z))
        grid::grid.rect(x = xp, y = .66, width = .04, height = .23,
                        gp = grid::gpar(fill = fill, col = "grey65"))
        grid::grid.text(c("0%", "100%"), x = range(xp), y = .37,
                        gp = grid::gpar(cex = .65))
        grid::grid.rect(x = .78, y = .66, width = .05, height = .23,
                        gp = grid::gpar(fill = NA, col = "grey60", lty = 2))
        grid::grid.text("NA", x = .78, y = .37, gp = grid::gpar(cex = .65))
        grid::grid.text(paste0("Positions | paired frequencies",
                              if (showN) " | classified N above" else ""),
                        y = .08, gp = grid::gpar(cex = .70))
    } else {
        grid::grid.text("X: % of discrepant paired positions | Y: % of eligible units",
                        y = .45, gp = grid::gpar(cex = .74))
    }
    invisible(x)
}
