##' Extract adjacent positions from a linked feather layout
##'
##' @param layout Sorted layout with logical linkPrev from patLayout().
##' @return Data frame of side, tract, lower-numbered n1 and
##' higher-numbered n2 for each defined anatomical link.
##' @keywords internal
limLinks <- function(layout) {

    i <- which(layout$linkPrev)
    data.frame(side = layout$side[i], tract = layout$tract[i],
               n1 = layout$n[i - 1L], n2 = layout$n[i],
               stringsAsFactors = FALSE)
}


##' Align decoded evidence to one endpoint of each linked position
##'
##' @param sc Decoded score rows of one side and tract.
##' @param recID Selected capture identifiers.
##' @param ns Endpoint feather numbers in link order.
##' @param mode "renewal", "origin", "label" or "generation".
##' @param type "completed" or "started".
##' @param target "moult" or "retained".
##' @param om Named origin mapping from genOrigin().
##' @param end Endpoint suffix, 1 or 2.
##' @return Aligned endpoint observations, including missing rows.
##' @keywords internal
limEnd <- function(sc, recID, ns, mode, type, target, om, end) {

    nr <- length(recID)
    i <- match(sc$recID, recID)
    j <- match(sc$n, ns)
    take <- which(!is.na(i) & !is.na(j))
    sc <- sc[take, , drop = FALSE]
    key <- (as.double(j[take]) - 1) * nr + i[take]
    at <- match(seq_len(as.double(nr) * length(ns)), key)

    cl <- genClass(sc, om)
    z <- if (mode == "renewal") {
        if (target == "retained") !sc$started else sc[[type]]
    } else if (mode == "origin") {
        v <- rep(NA, nrow(sc))
        v[cl$origin %in% "juvenile"] <- FALSE
        v[cl$origin %in% "nonJuvenile"] <- TRUE
        v
    } else {
        rep(NA, nrow(sc))
    }

    status <- sc$status[at]
    status[is.na(at)] <- "noScore"
    decoded <- sc$decodeStatus[at]
    decoded[is.na(at)] <- "noScore"
    val <- z[at]
    val[status == "absent"] <- NA
    out <- data.frame(value = val, status = status, raw = sc$raw[at],
                      scale = sc$scale[at], decode = decoded,
                      generation = cl$label[at], origin = cl$origin[at],
                      growing = cl$growing[at] %in% TRUE,
                      stringsAsFactors = FALSE)
    names(out) <- paste0(names(out), end)
    out
}


##' Compare generation evidence conservatively within a capture
##'
##' @param d Aligned adjacent endpoint table.
##' @param stable Custom explicitly stable and distinct generation labels.
##' @return Logical boundary and character evidence fields.
##' @details Coarse labels can overlap; identical or different
##' coarse labels alone do not resolve a biological generation boundary.
##' @keywords internal
limGen <- function(d, stable) {

    a <- d$generation1
    b <- d$generation2
    oa <- d$origin1
    ob <- d$origin2
    present <- d$status1 != "absent" & d$status2 != "absent"
    known <- present & !is.na(a) & !is.na(b)
    sameScale <- known & !is.na(d$scale1) & !is.na(d$scale2) &
        d$scale1 == d$scale2
    boundary <- rep(NA, nrow(d))
    evidence <- rep("unresolved", nrow(d))
    evidence[known] <- "ambiguousGeneration"

    ## The standard summer and finer winter labels identify the same
    ## recorded cohort within a card using a common protocol. Generic
    ## winter, olderSummer and old do not necessarily do so.
    fine <- c("summer", "earlyWinter", "lateWinter")
    same <- known & a %in% "juvenile" & b %in% "juvenile"
    same <- same | (sameScale & a %in% fine & b %in% fine & a == b)
    same[is.na(same)] <- FALSE
    boundary[same] <- FALSE
    evidence[same] <- "sameIdentifiedGeneration"

    ## Seasonal categories can be disjoint even when one is broad.
    ## Generic winter overlaps early and late winter, however.
    seasonal <- c("summer", "olderSummer", "winter", "earlyWinter", "lateWinter")
    overlap <- (a %in% "winter" & b %in% c("earlyWinter", "lateWinter")) |
        (b %in% "winter" & a %in% c("earlyWinter", "lateWinter"))
    dif <- sameScale & a %in% seasonal & b %in% seasonal & a != b & !overlap
    dif[is.na(dif)] <- FALSE
    boundary[dif] <- TRUE
    evidence[dif] <- "differentSeasonalGeneration"

    bothStable <- known & a %in% stable & b %in% stable
    boundary[bothStable] <- a[bothStable] != b[bothStable]
    evidence[bothStable] <- ifelse(boundary[bothStable],
                                   "differentStable", "sameStable")

    ## Identified juvenile versus non-juvenile origin is disjoint
    ## even across recording scales. Origin equality is not used
    ## as evidence of equal generation.
    originDif <- known & !is.na(oa) & !is.na(ob) & oa != ob
    originDif[is.na(originDif)] <- FALSE
    boundary[originDif] <- TRUE
    evidence[originDif] <- "differentOrigin"
    evidence[!present] <- "absent"

    data.frame(boundary = boundary, evidence = evidence,
               stringsAsFactors = FALSE)
}


##' Classify the evidence at linked feather positions
##'
##' @param sc Decoded categorical observations of one side and tract.
##' @param recID Selected capture identifiers.
##' @param links Anatomical n1/n2 links, in order.
##' @param mode,type,target,om,stable Comparison settings.
##' @return Data frame ordered by link then selected record.
##' @keywords internal
limPair <- function(sc, recID, links, mode, type, target, om, stable) {

    a <- limEnd(sc, recID, links$n1, mode, type, target, om, 1L)
    b <- limEnd(sc, recID, links$n2, mode, type, target, om, 2L)
    d <- cbind(a, b)
    present <- d$status1 != "absent" & d$status2 != "absent"
    direction <- rep(NA_character_, nrow(d))
    if (mode == "generation") {
        z <- limGen(d, stable)
        boundary <- z$boundary
        evidence <- z$evidence
    } else {
        boundary <- rep(NA, nrow(d))
        evidence <- rep("unresolved", nrow(d))
        if (mode == "label") {
            known <- present & !is.na(d$generation1) & !is.na(d$generation2)
            boundary[known] <- d$generation1[known] != d$generation2[known]
            evidence[known] <- ifelse(boundary[known], "differentLabel", "sameLabel")
        } else {
            known <- present & !is.na(d$value1) & !is.na(d$value2)
            boundary[known] <- d$value1[known] != d$value2[known]
            direction[known] <- paste0(as.integer(d$value1[known]),
                                       as.integer(d$value2[known]))
            evidence[known] <- ifelse(boundary[known], "differentOutcome", "sameOutcome")
        }
        evidence[!present] <- "absent"
    }
    boundary[!present] <- NA
    cbind(d, data.frame(present = present, known = !is.na(boundary),
                        boundary = boundary, direction = direction,
                        evidence = evidence, stringsAsFactors = FALSE))
}


##' Bound binary changes along one connected chain
##'
##' @param z Logical binary outcomes in chain order; NA means unknown.
##' @return Integer vector of minimum and maximum possible changes.
##' @details Dynamic programming conditions on the previous outcome.
##' A transition 0->1 or 1->0 contributes one change.
##' @keywords internal
limRun <- function(z) {

    lo <- c(0, 0)
    hi <- c(0, 0)
    for (i in seq_along(z)) {
        if (i > 1L) {
            l <- c(min(lo[1L], lo[2L] + 1), min(lo[1L] + 1, lo[2L]))
            h <- c(max(hi[1L], hi[2L] + 1), max(hi[1L] + 1, hi[2L]))
            lo <- l
            hi <- h
        }
        if (z[i] %in% FALSE) {
            lo[2L] <- Inf
            hi[2L] <- -Inf
        } else if (z[i] %in% TRUE) {
            lo[1L] <- Inf
            hi[1L] <- -Inf
        }
    }
    as.integer(c(min(lo), max(hi)))
}


##' Calculate sharp binary boundary count bounds in one tract
##'
##' @param d Individual link rows from limPair(), with n1/n2 keys.
##' @return Integer vector of attainable minimum and maximum counts.
##' @details Absent positions invalidate incident links. Non-linked
##' positions break chains. Unknown shared endpoints are assigned
##' consistently, not independently for adjacent links.
##' @keywords internal
limBounds <- function(d) {

    d <- d[d$present, , drop = FALSE]
    if (!nrow(d)) return(c(NA_integer_, NA_integer_))
    d <- d[order(d$n1, d$n2), , drop = FALSE]
    first <- c(TRUE, utils::tail(d$n1, -1L) != utils::head(d$n2, -1L))
    parts <- split(seq_len(nrow(d)), cumsum(first))
    mm <- vapply(parts, function(j) {
        z <- c(d$value1[j[1L]], d$value2[j])
        limRun(z)
    }, integer(2))
    as.integer(rowSums(mm))
}


##' Summarise a set of linked feather comparisons
##'
##' @param d Edge-level records and boundary classifications.
##' @param binary Logical, TRUE for renewal or origin comparisons.
##' @param coupled Logical. Apply joint binary bounds across an
##' individual chain rather than independent-edge bounds.
##' @return One-row diagnostic, frequency and boundary-count summary.
##' @keywords internal
limStats <- function(d, binary, coupled = FALSE) {

    nr <- nrow(d)
    np <- sum(d$present)
    nk <- sum(d$known)
    nl <- sum(d$boundary %in% TRUE)
    nu <- np - nk
    mm <- if (!np) c(NA_integer_, NA_integer_) else if (binary && coupled) {
        limBounds(d)
    } else {
        as.integer(c(nl, nl + nu))
    }
    exact <- np > 0L && mm[1L] == mm[2L]
    allKnown <- np > 0L && nu == 0L
    anyLim <- if (np && mm[1L] > 0L) TRUE else
        if (np && mm[2L] == 0L) FALSE else NA
    n01 <- if (binary) sum(d$direction %in% "01") else NA_integer_
    n10 <- if (binary) sum(d$direction %in% "10") else NA_integer_
    prop <- function(v) if (nk) v / nk else NA_real_

    data.frame(nLink = nr, nPresent = np, nKnown = nk, nLim = nl,
               nNoLim = nk - nl, nAbsent = nr - np, nUnknown = nu,
               nNoScore1 = sum(d$status1 == "noScore"),
               nNoScore2 = sum(d$status2 == "noScore"),
               n01 = n01, n10 = n10, nMin = mm[1L], nMax = mm[2L],
               nExact = if (exact) mm[1L] else NA_integer_,
               exact = exact, allKnown = allKnown, anyLim = anyLim,
               coverage = if (np) nk / np else NA_real_,
               prop = prop(nl), prop01 = prop(n01), prop10 = prop(n10),
               propMin = if (np) mm[1L] / np else NA_real_,
               propMax = if (np) mm[2L] / np else NA_real_)
}


##' Summarise individual boundary counts and prevalence
##'
##' @param d Individual tract summaries from limStats().
##' @return One-row population summary and uncertainty bounds.
##' @keywords internal
limSum <- function(d) {

    n <- nrow(d)
    na <- sum(d$nPresent > 0L)
    ny <- sum(d$anyLim %in% TRUE)
    nn <- sum(d$anyLim %in% FALSE)
    nk <- ny + nn
    nu <- na - nk
    ne <- sum(d$exact)
    known <- sum(d$allKnown)
    m <- function(v) if (any(!is.na(v))) mean(v, na.rm = TRUE) else NA_real_

    data.frame(nUnit = n, nApplicable = na, nAllAbsent = n - na,
               nAnyKnown = nk, nWithLim = ny, nWithoutLim = nn,
               nUnknownAny = nu, nExact = ne, nAllKnown = known,
               nWithKnownLinks = sum(d$nKnown > 0L),
               propAny = if (nk) ny / nk else NA_real_,
               propAnyMin = if (na) ny / na else NA_real_,
               propAnyMax = if (na) (ny + nu) / na else NA_real_,
               propAnyAllKnown = if (known)
                   sum(d$allKnown & d$anyLim %in% TRUE) / known else NA_real_,
               meanProp = m(d$prop),
               meanPropExact = m(d$nExact[d$exact] / d$nPresent[d$exact]),
               meanPropMin = m(d$propMin), meanPropMax = m(d$propMax),
               meanCoverage = m(d$coverage),
               linkProp = if (sum(d$nKnown)) sum(d$nLim) / sum(d$nKnown) else NA_real_)
}


##' Apply a one-row summary to categorical groups
##'
##' @param d Input data frame.
##' @param keys Grouping field names.
##' @param fun Function producing one summary row, including when
##' its data frame argument contains zero rows.
##' @return Grouped summaries with a typed empty result.
##' @keywords internal
limGroup <- function(d, keys, fun) {

    gr <- extGroups(d[keys])
    if (!nrow(gr$tab)) {
        return(cbind(d[FALSE, keys, drop = FALSE],
                     fun(d[FALSE, , drop = FALSE])[FALSE, , drop = FALSE]))
    }
    out <- lapply(seq_along(gr$rows), function(g)
        cbind(gr$tab[g, , drop = FALSE], fun(d[gr$rows[[g]], , drop = FALSE])))
    out <- do.call(rbind, out)
    row.names(out) <- NULL
    out
}


##' Locate and summarise limits between adjacent feathers
##'
##' Estimate frequencies of contrasting outcomes across anatomically
##' linked positions in the same capture. Binary renewal boundaries,
##' juvenile-origin boundaries, recorded label contrasts and biological
##' generation evidence answer distinct questions.
##'
##' @param x Moult object processed with \code{moultDecode()}.
##' @param by,id,type,side,period,active,recap,time Grouping, filtering
##' and capture selection as in moultN(). Default active = FALSE and
##' type = "completed". Period and activity remain separate strata.
##' @param tract Character vector of tract identifiers, or NULL for
##' all tracts with linked layout positions.
##' Requested tracts must occur in the full expected feather layout.
##' @param layout Expected side/tract/n keys; NULL uses x$map.
##' Required for long-format data without a map.
##' @param adj Optional explicit side/tract/n1/n2 link table as in
##' \code{moultPat()}. NULL links consecutive integer feather numbers
##' in the same side and tract. Explicit links replace defaults.
##' @param target "moult" uses type; "retained" uses known non-initiation
##' of replacement. Only relevant to mode = "renewal".
##' @param mode "renewal" compares classified binary outcomes;
##' "origin" compares juvenile (0) versus non-juvenile (1);
##' "label" compares recorded generation categories;
##' "generation" compares conservative generation evidence.
##' type and target are not used in the other modes.
##' @param origin Optional custom mapping of generation labels to
##' juvenile/nonJuvenile, as in \code{moultGen()}.
##' @param stable Optional custom generation labels declared to denote
##' distinct, stable biological cohorts (as in moultHist()). Only
##' used in generation mode; relative standard labels are not allowed.
##'
##' @return List of class moultLim:
##' \itemize{
##'   \item edge: one row per selected capture and defined adjacent
##'   pair, with side, tract, n1/n2, raw, scale, status, decode,
##'   observed generation, origin, in-growth flag and binary value
##'   at each endpoint (value is NA in generation or label mode).
##'   present means neither endpoint is explicitly absent; known
##'   means the boundary can be classified. boundary is logical,
##'   direction is 00, 01, 10 or 11 for classified binary comparisons
##'   (lower number first). evidence records the basis of comparison.
##'   \item fea: population summary per link and metadata stratum.
##'   \item ind: summary per selected capture or individual, side
##'   and tract, including possible total numbers of boundaries.
##'   \item sum: individual-level prevalence and average frequencies.
##'   \item strata: capture selection table (see \code{moultStrata()}).
##'   \item links, layout, settings, counts: anatomical and selection
##'   definitions and diagnostics.
##' }
##'
##' @details
##' For anatomically defined groups, fea and sum retain zero-selection
##' strata with zero denominators and NA frequencies. The individual
##' and observation tables contain no fabricated captures.
##'
##' In generation mode, known different juvenile origins establish
##' a contrast. Within a common recording scale and capture, summer,
##' earlyWinter and lateWinter identify their named recorded cohort,
##' assuming the dictionary's standard meanings; juvenile denotes
##' the juvenile generation. Equal such labels support no identified
##' boundary. Distinct seasonal labels are disjoint except generic
##' winter overlaps earlyWinter and lateWinter. Identical olderSummer,
##' winter, old or other coarse labels do not establish equal cohorts.
##' Distinct labels involving old, reference or ambiguous custom labels
##' remain unresolved unless independently identified by different
##' origin or a supplied stable cohort declaration. Stable labels
##' must retain their cohort meanings across protocols; this is a
##' data assumption, not automatically verified.
##'
##' Label mode merely compares recorded categories: different labels
##' can represent the same biological generation, and equal coarse
##' labels can mask a boundary. Origin mode does not distinguish
##' different non-juvenile generations. Renewal mode asks whether
##' outcomes differ relative to the reference moult, not necessarily
##' whether generations differ. For completed replacement, growing
##' feathers may have a classified FALSE outcome despite not being
##' retained. Neither mode infers a direction of chronological
##' moult from ascending feather numbers.
##'
##' In fea and ind, nLink counts expected link observations, nPresent
##' applicable links, nKnown classifiable comparisons, nLim known
##' positive boundaries, nNoLim known negatives, nUnknown unresolved
##' applicable links and nAbsent links incident to explicit absence.
##' nNoScore1/2 counts missing categorical rows across all links.
##' prop = nLim / nKnown and coverage = nKnown / nPresent, NA if the
##' denominator is zero. n01/n10 and prop01/prop10 are direction
##' counts and frequencies for binary modes only.
##'
##' nMin/nMax bound total possible boundaries among applicable links.
##' For individual renewal and origin patterns, these bounds are sharp
##' over binary assignments of unknown positions: adjacent links
##' sharing a feather must use the same assignment. Other bounds are
##' conservative independent-link envelopes. They are logical bounds,
##' not confidence intervals. nExact is the total if bounds coincide;
##' exact indicates this, whereas allKnown indicates every applicable
##' boundary is located. An incomplete binary signature can identify
##' the number of boundaries without localising each of them.
##' anyLim is TRUE if nMin > 0, FALSE if nMax = 0, NA otherwise.
##' propMin/Max = nMin/Max divided by nPresent.
##'
##' In sum, propAny is the proportion with a boundary among units
##' with classifiable anyLim. This classification depends on the
##' evidence (positive results can be identified in incomplete
##' patterns), so propAnyMin/Max provide bounds among all applicable
##' units; propAnyAllKnown uses only fully located boundaries.
##' meanProp averages the frequencies among units with known links;
##' meanPropExact uses exact boundary counts over applicable links.
##' meanPropMin/Max average individual logical frequency bounds;
##' linkProp pools nLim / nKnown across units. These are descriptive
##' estimates, not independence-based tests.
##'
##' Absent feathers break chains and their incident links are removed,
##' not treated as negative. Missing score rows are unresolved.
##' Unlinked number gaps are not bridged without explicit adjacency.
##' Links do not cross sides or tracts. Whole-tract scores are ignored.
##' Non-active status alone does not establish a completed moult.
##' @seealso \code{moultPat()}, \code{moultGen()}, \code{moultAsym()}
##' @export
moultLim <- function(x, by = character(), id = NULL,
                     type = c("completed", "started"), side = NULL,
                     period = NULL, active = FALSE,
                     recap = c("error", "first", "last"), time = NULL,
                     tract = NULL, layout = NULL, adj = NULL,
                     target = c("moult", "retained"),
                     mode = c("renewal", "generation", "origin", "label"),
                     origin = NULL, stable = NULL) {

    type <- match.arg(type)
    recap <- match.arg(recap)
    target <- match.arg(target)
    mode <- match.arg(mode)
    binary <- mode %in% c("renewal", "origin")
    if (!is.list(x) || !is.list(x$decode) ||
        is.null(x$decode$dictionary) || is.null(x$decode$assumeNonActive)) {
        stop("Use moultDecode() before moultLim().", call. = FALSE)
    }

    x <- moultDecode(x, dict = x$decode$dictionary,
                     assumeNonActive = x$decode$assumeNonActive)
    ly <- tractLayout(x, layout)
    tract <- chkTract(tract, ly)
    ly <- patLayout(ly, adj)
    dict <- x$decode$dictionary
    labels <- unique(dict$generation[dict$defined &
                  dict$state %in% c("generation", "retained") & !is.na(dict$generation)])
    om <- genOrigin(origin, labels)
    if (!is.null(stable)) {
        relative <- c("juvenile", "old", "olderSummer", "summer", "winter",
                      "earlyWinter", "lateWinter", "reference", "nonJuvenile")
        if (mode != "generation" || !is.character(stable) || !length(stable) ||
            anyNA(stable) || anyDuplicated(stable) ||
            any(!(stable %in% labels)) || any(stable %in% relative)) {
            stop("stable requires generation mode and distinct custom stable labels.",
                 call. = FALSE)
        }
    }

    ## Produce typed zero-row tables using the same classification
    ## functions, and reserve every output name for metadata validation.
    sc <- x$scores
    links <- limLinks(ly)
    empty <- limPair(sc[FALSE, , drop = FALSE], character(),
                     links[FALSE, , drop = FALSE], mode, type, target, om, stable)
    stats <- limStats(empty, binary)
    su <- limSum(stats[FALSE, , drop = FALSE])
    reserved <- unique(c("side", "tract", "n", "n1", "n2", "indID", "unit",
                         "type", "target", "mode", names(empty), names(stats), names(su)))
    st <- extSetup(x, by, id, side, period, active, recap, time, reserved)
    rec <- st$rec
    sc <- st$sc
    gp <- st$grp
    if (!is.null(side)) ly <- ly[ly$side %in% side, , drop = FALSE]
    if (!is.null(tract)) ly <- ly[ly$tract %in% tract, , drop = FALSE]
    row.names(ly) <- NULL
    links <- limLinks(ly)
    lt <- extGroups(links[c("side", "tract")])

    feather <- sc$measure == "state" & !is.na(sc$n) &
        !(sc$scale %in% c("prop", "pct"))
    take <- which(st$inRec & st$inSide & feather)
    groupKey <- function(z) {
        if (!nrow(z)) return(character())
        paste(z$side, z$tract, sep = "\r")
    }
    key <- function(z) {
        if (!nrow(z)) return(character())
        paste(z$side, z$tract, z$n, sep = "\r")
    }
    take <- take[groupKey(sc[take, , drop = FALSE]) %in% groupKey(ly)]
    j <- match(key(sc[take, , drop = FALSE]), key(ly))
    if (anyNA(j)) {
        k <- take[which(is.na(j))[1L]]
        stop("Unexpected feather number outside layout: ", sc$side[k], "/",
             sc$tract[k], "/", sc$n[k], ".", call. = FALSE)
    }
    take <- take[st$used[st$jRec[take]]]

    parts <- lapply(seq_len(nrow(lt$tab)), function(i) {
        d <- lt$tab[i, , drop = FALSE]
        j <- take[sc$side[take] == d$side & sc$tract[take] == d$tract]
        split(j, factor(st$gRec[st$jRec[j]], levels = seq_along(gp$rows)))
    })

    typ <- if (mode == "renewal") type else NA_character_
    tar <- if (mode == "renewal") target else NA_character_
    out <- vector("list", length(gp$rows))
    for (g in seq_along(gp$rows)) {
        sel <- st$selected[[g]]
        if (!length(sel) || !nrow(lt$tab)) next
        nr <- length(sel)
        recID <- rec$recID[sel]
        indID <- if (is.null(st$ids)) rep(NA_character_, nr) else st$ids[sel]
        rows <- vector("list", nrow(lt$tab))
        for (i in seq_len(nrow(lt$tab))) {
            p <- links[lt$rows[[i]], , drop = FALSE]
            v <- limPair(sc[parts[[i]][[g]], , drop = FALSE], recID,
                         p, mode, type, target, om, stable)
            j <- rep(seq_len(nr), times = nrow(p))
            rows[[i]] <- cbind(rec[sel[j], st$settings$by, drop = FALSE],
                               data.frame(recID = recID[j], indID = indID[j],
                                          unit = st$settings$unit, mode = mode,
                                          type = typ, target = tar,
                                          stringsAsFactors = FALSE),
                               p[rep(seq_len(nrow(p)), each = nr), , drop = FALSE], v)
        }
        out[[g]] <- do.call(rbind, rows)
    }
    keep <- !vapply(out, is.null, logical(1))
    if (any(keep)) {
        d <- do.call(rbind, out[keep])
    } else {
        d <- cbind(rec[FALSE, st$settings$by, drop = FALSE],
                   data.frame(recID = character(), indID = character(), unit = character(),
                              mode = character(), type = character(), target = character()),
                   links[FALSE, , drop = FALSE], empty)
    }
    row.names(d) <- NULL
    base <- c(st$settings$by, "unit", "mode", "type", "target")
    fea <- limGroup(d, c(base, "side", "tract", "n1", "n2"),
                    function(z) limStats(z, binary))
    ind <- limGroup(d, c(base, "recID", "indID", "side", "tract"),
                    function(z) limStats(z, binary, coupled = TRUE))
    su <- limGroup(ind, c(base, "side", "tract"), limSum)
    fields <- list(mode = mode, type = typ, target = tar)
    gf <- extZeroGrid(st$strata, st$settings$by, links, fields)
    gs <- extZeroGrid(st$strata, st$settings$by,
                      unique(links[c("side", "tract")]), fields)
    fea <- extAddZero(fea, gf, stats)
    su <- extAddZero(su, gs, limSum(ind[FALSE, , drop = FALSE]))
    attr(fea, "strata") <- attr(ind, "strata") <- attr(su, "strata") <- st$strata

    counts <- c(st$counts, nLinks = nrow(links),
                nTractNoLinks = nrow(unique(ly[c("side", "tract")])) - nrow(lt$tab),
                nEdgeObs = nrow(d))
    settings <- st$settings
    settings$type <- typ
    settings$target <- tar
    settings$mode <- mode
    settings$tract <- tract
    settings$adj <- if (is.null(adj)) "consecutiveNumbers" else "explicit"
    settings$origin <- om
    settings$stable <- stable
    if (st$counts[["nRecNoID"]] > 0L) {
        warning(st$counts[["nRecNoID"]],
                " eligible capture(s) lacking individual ID excluded.",
                call. = FALSE)
    }
    if (!nrow(links)) warning("No anatomical links in the selected layout.", call. = FALSE)
    structure(list(edge = d, fea = fea, ind = ind, sum = su,
                   links = links, layout = ly, strata = st$strata,
                   settings = settings, counts = counts),
              class = "moultLim")
}


##' Print a moult limit summary
##'
##' @param x Object of class moultLim.
##' @param ... Unused.
##' @return Invisibly returns x.
##' @export
print.moultLim <- function(x, ...) {

    cat("Moult limits:", x$settings$mode, "\n")
    cat(" Selected captures:", x$counts[["nRecSelected"]], "\n")
    cat(" Anatomical links:", x$counts[["nLinks"]], "\n")
    cat(" Side/tract layouts without links:", x$counts[["nTractNoLinks"]], "\n")
    if (nrow(x$sum)) {
        key <- c(x$settings$by, "side", "tract", "nUnit", "nAnyKnown",
                 "nWithLim", "propAny", "propAnyMin", "propAnyMax",
                 "meanProp", "meanPropExact")
        print(x$sum[key], row.names = FALSE)
    }
    invisible(x)
}


##' Draw population boundary frequencies along one tract
##'
##' @param d Link summaries of one stratum, side and tract.
##' @param title Panel label.
##' @param pal Function mapping proportions to colours.
##' @param binary Logical. Show 01/10 directions for binary mode.
##' @param reverse Logical. Reverse link order (direction codes
##' still refer to increasing feather number).
##' @param showN Logical. Show classified-link denominators.
##' @param row,column Panel indices in the outer grid layout.
##' @return Invisible NULL; draws in the current viewport.
##' @keywords internal
limHeat <- function(d, title, pal, binary, reverse, showN, row, column) {

    d <- d[order(d$n1, d$n2, decreasing = reverse), , drop = FALSE]
    ns <- paste(d$n1, d$n2, sep = "-")
    nf <- nrow(d)
    z <- as.vector(if (binary) rbind(d$prop, d$prop01, d$prop10) else rbind(d$prop))
    ylab <- if (binary) c("Boundary", "0 to 1", "1 to 0") else "Boundary"
    ny <- length(ylab)
    xp <- rep(seq_len(nf), each = ny)
    yp <- rep(rev(seq_len(ny)), times = nf)
    good <- !is.na(z)
    fill <- if (any(good)) pal(z[good]) else character()
    if (!is.character(fill) || length(fill) != sum(good) || anyNA(fill)) {
        stop("pal must return a colour for every classifiable frequency.",
             call. = FALSE)
    }
    if (length(fill)) grDevices::col2rgb(fill)

    grid::pushViewport(grid::viewport(layout.pos.row = row, layout.pos.col = column))
    on.exit(grid::popViewport())
    grid::grid.text(title, y = .96, gp = grid::gpar(cex = .78))
    grid::grid.text(paste0("N = ", d$nLink[1L], " selected units per link"),
                    y = .88, gp = grid::gpar(cex = .68))
    labelW <- grid::convertWidth(max(grid::stringWidth(ylab)), "npc",
                                 valueOnly = TRUE)
    cex <- if (labelW > 0) min(.72, .29 / labelW) else .72
    margin <- min(.33, labelW * cex + .035)
    grid::pushViewport(grid::viewport(x = margin, just = c("left", "centre"),
                       y = .46, height = if (ny == 1L) .27 else .57,
                       width = .97 - margin, xscale = c(.5, nf + .5),
                       yscale = c(.5, ny + .5)))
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
                    y = grid::unit(rev(seq_len(ny)), "native"), just = "right",
                    gp = grid::gpar(cex = cex))
    grid::grid.xaxis(at = seq_len(nf), label = ns, gp = grid::gpar(cex = .65))
    if (showN) {
        grid::grid.text(as.character(d$nKnown), x = grid::unit(seq_len(nf), "native"),
                        y = grid::unit(1, "npc") + grid::unit(.35, "lines"),
                        gp = grid::gpar(cex = .65))
    }
    invisible(NULL)
}


##' Draw individual boundary fraction frequencies
##'
##' @param d Individual summaries for one stratum and tract.
##' @param title Panel label.
##' @param exact Use identified total boundary counts, or fractions
##' among known links only.
##' @param row,column Panel indices in the outer grid layout.
##' @return Invisible NULL; draws in the current viewport.
##' @keywords internal
limIndPlot <- function(d, title, exact, row, column) {

    z <- if (exact) d$nExact[d$exact] / d$nPresent[d$exact] else
        d$prop[!is.na(d$prop)]
    grid::pushViewport(grid::viewport(layout.pos.row = row, layout.pos.col = column))
    on.exit(grid::popViewport())
    grid::grid.text(title, y = .96, gp = grid::gpar(cex = .78))
    grid::grid.text(paste0("N = ", length(z), "/", nrow(d),
                           if (exact) " exact counts" else " with known links"),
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
                            default.units = "native",
                            gp = grid::gpar(col = "grey30", lwd = 2))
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


##' Plot population moult limits or individual boundary frequency
##'
##' @param x Object of class moultLim.
##' @param ... Unused.
##' @param type "edge" for position-specific boundary frequency and
##' binary direction (where applicable); "individual" for distribution
##' of individual boundary fractions.
##' @param exact For individual plots, TRUE uses identified total
##' boundary counts, even when positions are not completely classified.
##' FALSE uses the frequency among known links.
##' @param pal Function mapping probabilities to colours. Default
##' colSc() gives white at 0, black at 1; dashed cells denote NA.
##' @param reverse Logical. Reverse link order for edge plots.
##' @param showN Logical. Show classifiable N for edge plots.
##' @param ncol Number of panels per row, or NULL for automatic layout.
##' @param newpage Logical. Start a new grid page.
##' @return Invisibly returns x.
##' @export
plot.moultLim <- function(x, ..., type = c("edge", "individual"),
                          exact = TRUE, pal = colSc, reverse = FALSE,
                          showN = TRUE, ncol = NULL, newpage = TRUE) {

    type <- match.arg(type)
    if (!inherits(x, "moultLim") || !is.list(x) ||
        !all(c("fea", "ind", "settings") %in% names(x))) {
        stop("Expected a moultLim object.", call. = FALSE)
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
    binary <- st$mode %in% c("renewal", "origin")
    d <- if (type == "edge") x$fea else x$ind
    keys <- c(st$by, "unit", "mode", "type", "target", "side", "tract")
    gp <- extGroups(d[keys])
    np <- nrow(gp$tab)
    if (newpage) grid::grid.newpage()
    if (!np) {
        grid::grid.text("No adjacent feather comparisons")
        return(invisible(x))
    }

    nc <- if (is.null(ncol)) min(2L, np) else as.integer(min(ncol, np))
    nr <- ceiling(np / nc)
    grid::pushViewport(grid::viewport(layout = grid::grid.layout(
        nr + 2L, nc, heights = grid::unit.c(grid::unit(1.6, "lines"),
            grid::unit(rep(1, nr), "null"), grid::unit(2.8, "lines")))))
    on.exit(grid::popViewport())
    what <- switch(st$mode,
                   renewal = if (st$target == "retained") "retention" else
                       if (st$type == "started") "initiated replacement" else "completed renewal",
                   origin = "juvenile origin", label = "recorded labels",
                   generation = "identified generation")
    grid::grid.text(paste("Adjacent feather contrasts:", what),
                    vp = grid::viewport(layout.pos.row = 1L,
                    layout.pos.col = c(1L, nc)), gp = grid::gpar(cex = .86))
    for (i in seq_len(np)) {
        a <- d[gp$rows[[i]], , drop = FALSE]
        labs <- c(st$by, "side", "tract")
        ttl <- paste(paste(labs, vapply(a[labs], function(v)
            as.character(v[1L]), character(1)), sep = "="), collapse = " | ")
        row <- (i - 1L) %/% nc + 2L
        column <- (i - 1L) %% nc + 1L
        if (type == "edge") {
            limHeat(a, ttl, pal, binary, reverse, showN, row, column)
        } else {
            limIndPlot(a, ttl, exact, row, column)
        }
    }

    grid::pushViewport(grid::viewport(layout.pos.row = nr + 2L,
                                      layout.pos.col = c(1L, nc)))
    on.exit(grid::popViewport(), add = TRUE, after = FALSE)
    if (type == "edge") {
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
        grid::grid.text(paste0("Adjacent positions | boundary frequency",
                              if (showN) " | classified N above" else ""),
                        y = .08, gp = grid::gpar(cex = .70))
    } else {
        grid::grid.text("X: % of links with boundaries | Y: % of eligible units",
                        y = .45, gp = grid::gpar(cex = .74))
    }
    invisible(x)
}
