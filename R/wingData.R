##' Define the position of individual feather keys on a wing card
##'
##' @param alOrder Integer permutation of 1:3, giving recorded alula
##' feather numbers in schematic display order.
##' @return Data frame mapping tract and feather number to drawing
##' argument and position.
##' @keywords internal
wingKeys <- function(alOrder = 1:3) {

    if (!is.numeric(alOrder) || is.complex(alOrder) ||
        length(alOrder) != 3L || anyNA(alOrder) ||
        !setequal(alOrder, 1:3)) {
        stop("alOrder must be a permutation of 1:3.", call. = FALSE)
    }

    data.frame(arg = rep(c("gc", "ts", "cc", "al", "pc", "p", "r"),
                         c(10L, 9L, 1L, 3L, 9L, 10L, 6L)),
               pos = c(1:10, 1:9, 1L, 1:3, 1:9, 1:10, 1:6),
               tract = c(rep("gc", 10L), rep("t", 3L), rep("s", 6L),
                         "cc", rep("al", 3L), rep("pc", 9L),
                         rep("p", 10L), rep("r", 6L)),
               n = c(10:1, 9:7, 6:1, 1L, as.integer(alOrder),
                     1:9, 1:10, 1:6),
               stringsAsFactors = FALSE)
}


##' Validate a summary table for wing card plotting
##'
##' @param x Data frame returned by moultExt() or moultTract().
##' @param cls Expected summary class.
##' @param value Proportion column name.
##' @return Stored summary settings.
##' @keywords internal
wingCheck <- function(x, cls, value) {

    if (!inherits(x, cls) || !is.data.frame(x) || anyDuplicated(names(x))) {
        stop("Expected an object of class ", cls, ".", call. = FALSE)
    }

    st <- attr(x, "settings", exact = TRUE)
    by <- if (is.list(st)) st$by else NULL

    if (!is.list(st) || !is.character(by) || anyNA(by) ||
        any(!nzchar(by)) || anyDuplicated(by) ||
        !all(c("period", "active") %in% by) ||
        !all(by %in% names(x))) {
        stop("Summary grouping metadata is missing or invalid.",
             call. = FALSE)
    }

    counts <- c("nRec", "nRecNoID", "nUnit", "nKnown")
    req <- c("side", "tract", "unit", "type", value, counts)

    if (cls == "moultExt") req <- c(req, "n", "nMoult")
    if (cls == "moultTract") req <- c(req, "method")

    if (any(by %in% req) || !all(req %in% names(x))) {
        stop("Invalid wing card summary columns.", call. = FALSE)
    }

    if (!is.character(st$unit) || length(st$unit) != 1L ||
        !(st$unit %in% c("capture", "individual")) ||
        any(!(x$unit %in% st$unit))) {
        stop("Summary statistical unit is inconsistent.", call. = FALSE)
    }

    for (nm in c(counts, if (cls == "moultExt") "nMoult")) {

        z <- x[[nm]]

        if (!is.numeric(z) || is.complex(z) || !is.null(dim(z)) ||
            any(!is.finite(z) | z < 0 | floor(z) != z)) {
            stop(nm, " must contain non-negative counts.", call. = FALSE)
        }
    }

    if (any(x$nKnown > x$nUnit | x$nUnit + x$nRecNoID > x$nRec)) {
        stop("Inconsistent summary sample counts.", call. = FALSE)
    }

    z <- x[[value]]

    if (!is.numeric(z) || is.complex(z) || !is.null(dim(z)) ||
        any(is.nan(z)) ||
        any(!is.na(z) & (!is.finite(z) | z < 0 | z > 1)) ||
        any(is.na(z) != (x$nKnown == 0L))) {
        stop("Inconsistent proportion or denominator in ", value, ".",
             call. = FALSE)
    }

    if (!is.character(x$side) || any(!(x$side %in% c("L", "R", "U", "B", "N"))) ||
        !is.character(x$tract) || anyNA(x$tract) || any(!nzchar(x$tract))) {
        stop("Invalid feather side or tract.", call. = FALSE)
    }

    if (cls == "moultExt") {

        if (!is.character(st$type) || length(st$type) != 1L ||
            !(st$type %in% c("completed", "started")) ||
            any(!(x$type %in% st$type))) {
            stop("Summary replacement type is inconsistent.", call. = FALSE)
        }

        if (!is.numeric(x$n) || is.complex(x$n) || !is.null(dim(x$n)) ||
            any(!is.finite(x$n) | x$n < 1 | floor(x$n) != x$n)) {
            stop("Individual feather numbers must be positive integers.",
                 call. = FALSE)
        }

        j <- x$nKnown > 0L

        if (any(x$nMoult > x$nKnown) ||
            any(abs(z[j] - x$nMoult[j] / x$nKnown[j]) > 1e-8)) {
            stop("Feather proportions disagree with their counts.",
                 call. = FALSE)
        }

    } else {

        if (any(!(x$method %in% c("recorded", "feathers"))) ||
            any(x$method == "recorded" & !(x$type %in% "recorded")) ||
            any(x$method == "feathers" &
                !(x$type %in% c("completed", "started")))) {
            stop("Invalid tract method or replacement type.", call. = FALSE)
        }
    }

    st
}


##' Match metadata values without losing missing-value groups
##'
##' @param x Grouping vector.
##' @param value Values to retain.
##' @return Logical selection vector.
##' @keywords internal
wingMatch <- function(x, value) {

    if (inherits(x, "POSIXlt")) x <- as.POSIXct(x)
    if (inherits(value, "POSIXlt")) value <- as.POSIXct(value)

    x %in% value
}


##' Create plot-ready wing cards from moult summaries
##'
##' Map population feather proportions and optional mean tract
##' extents to the fixed schematic drawing order of plotWingCard().
##'
##' @param x Summary from \code{moultExt()}.
##' @param tr Optional summary from \code{moultTract()} with the
##' same grouping fields, statistical unit and capture selection
##' rules, calculated from the same underlying capture sample.
##' @param side Optional vector of side codes to plot. NULL keeps
##' all sides as separate cards.
##' @param groups Optional named list of metadata values to retain
##' (e.g. list(species = "species1", age = c(3, 4), active = FALSE)).
##' Multiple selected values are plotted separately. NA can be
##' selected explicitly.
##' @param minN Positive integer. Hide scores based on fewer than
##' minN classifiable units, without modifying original estimates.
##' @param tractMethod Which method to use for MaC and MeC:
##' "recorded" or "feathers". Tract summaries for other areas
##' are not spread across individual feathers.
##' @param alOrder Integer permutation of 1:3, giving source
##' alula indices in schematic display order. Default preserves
##' source numbering. Use 3:1 to reverse display order if needed.
##'
##' @return A list with groups (one row per card, including sample
##' counts), cards (lists of drawing scores, corresponding nKnown
##' values and masked indicators), and counts (diagnostic counts).
##' Missing or masked scores are NA, not zero. Each score list
##' can be passed to plotWingCard() with do.call().
##'
##' @details
##' Cards are produced separately by the original grouping fields
##' (including period and active-card status) and by side. The
##' same geometric template is used for L and R, without mirroring.
##' GC10-GC1 and T9-T7/S6-S1 use the actual recorded feather
##' numbers, independently of summary row order. The alula retains
##' source index order by default; protocols with different
##' anatomical numbering must be harmonised before aggregation.
##'
##' Only MaC and MeC receive whole-tract mean proportions, and
##' only when a matching tract summary is supplied. They do not
##' share the estimand of an individually identifiable feather.
##' The two kinds of values are distinguished in plot.moultExt().
##' Feather-derived tract summaries must use the same replacement
##' type as x. Direct tract measurements retain their recorded
##' interpretation.
##'
##' Matching strata must agree on capture and selected-unit
##' counts. This check is necessary but does not establish that
##' two summary tables came from identical individual records;
##' the caller must calculate both on the same input data and with
##' compatible filters. Extra tract rows are never recycled across
##' groups or sides. Unsupported feather keys are reported and
##' omitted. A card with no represented feather or covert key is
##' not produced, even if a custom summary contains other tracts.
##'
##' @seealso \code{plotWingCard()}, \code{moultExt()}
##' @export
wingData <- function(x, tr = NULL, side = NULL, groups = NULL,
                     minN = 1L, tractMethod = c("recorded", "feathers"),
                     alOrder = 1:3) {

    tractMethod <- match.arg(tractMethod)

    st <- wingCheck(x, "moultExt", "prop")
    by <- st$by
    k <- wingKeys(alOrder)

    if (!is.numeric(minN) || is.complex(minN) || length(minN) != 1L ||
        !is.finite(minN) || minN < 1 || floor(minN) != minN) {
        stop("minN must be a positive integer.", call. = FALSE)
    }

    if (!is.null(side) &&
        (!is.character(side) || !length(side) || anyNA(side) ||
         any(!(side %in% c("L", "R", "U", "B", "N"))))) {
        stop("side must contain valid side codes.", call. = FALSE)
    }

    if (!is.null(groups) &&
        (!is.list(groups) ||
         (length(groups) && (is.null(names(groups)) ||
                            anyNA(names(groups)) ||
                            anyDuplicated(names(groups)) ||
                            any(!(names(groups) %in% by)))))) {
        stop("groups must be a named list of summary grouping fields.",
             call. = FALSE)
    }

    countCols <- c("nRec", "nRecNoID", "nUnit")
    groupCols <- c(by, "side")

    if (!is.null(tr)) {

        trSt <- wingCheck(tr, "moultTract", "meanProp")

        if (!setequal(by, trSt$by) ||
            !all(vapply(c("unit", "id", "recap", "time"), function(nm) {
                identical(st[[nm]], trSt[[nm]])
            }, logical(1)))) {
            stop("x and tr must share grouping and capture selection rules.",
                 call. = FALSE)
        }

        tr0 <- tr

        tr <- tr[tr$method %in% tractMethod, , drop = FALSE]

        if (nrow(tr0) && !nrow(tr)) {
            stop("The requested tractMethod is not present in tr.",
                 call. = FALSE)
        }

        if (tractMethod == "feathers" &&
            any(!(tr$type %in% st$type))) {
            stop("Feather-derived tract type must match x$type.",
                 call. = FALSE)
        }

        tr <- tr[tr$tract %in% c("mac", "mec"), , drop = FALSE]

        ## The two tables should originate from the same metadata.
        for (nm in by) {
            if (!identical(class(x[[nm]]), class(tr[[nm]]))) {
                stop("Grouping field types disagree: ", nm, ".",
                     call. = FALSE)
            }
        }
    }

    keep <- rep(TRUE, nrow(x))

    if (!is.null(side)) keep <- keep & x$side %in% side

    for (nm in names(groups)) {
        val <- groups[[nm]]
        if (!length(val) ||
            ((!is.atomic(val) && !inherits(val, "POSIXlt"))) ||
            !is.null(dim(val))) {
            stop("Group selections must be non-empty vectors.",
                 call. = FALSE)
        }
        keep <- keep & wingMatch(x[[nm]], val)
    }

    x <- x[keep, , drop = FALSE]

    if (!nrow(x)) stop("No feather summary rows match the selection.",
                      call. = FALSE)

    grp <- extGroups(x[groupCols])

    ## A fixed drawing cannot represent every species or tract.
    key <- paste(k$tract, k$n, sep = ":")
    src <- match(paste(x$tract, x$n, sep = ":"), key)

    lens <- c(mac = 1L, mec = 1L, gc = 10L, ts = 9L, cc = 1L,
              al = 3L, pc = 9L, p = 10L, r = 6L)

    cards <- vector("list", length(grp$rows))
    tabs <- vector("list", length(grp$rows))
    nt <- 0L
    nMask <- 0L

    for (g in seq_along(grp$rows)) {

        ii <- grp$rows[[g]]
        d <- grp$tab[g, , drop = FALSE]

        if (anyDuplicated(x[ii, c("tract", "n")]) ||
            nrow(unique(x[ii, countCols, drop = FALSE])) != 1L) {
            stop("Duplicate feather keys or inconsistent group sample counts.",
                 call. = FALSE)
        }

        counts <- x[ii[1L], countCols, drop = FALSE]

        ## Match only the same side and stratum in tr.
        jj <- integer()

        if (!is.null(tr) && nrow(tr)) {

            ok <- rep(TRUE, nrow(tr))

            for (nm in groupCols) {
                ok <- ok & wingMatch(tr[[nm]], d[[nm]])
            }

            jj <- which(ok)

            if (anyDuplicated(tr$tract[jj])) {
                stop("Duplicate MaC/MeC summary rows for a card.",
                     call. = FALSE)
            }

            for (nm in countCols) {

                if (any(tr[[nm]][jj] != counts[[nm]])) {
                    stop("The feather and tract sample counts differ.",
                         call. = FALSE)
                }
            }
        }

        represented <- ii[!is.na(src[ii])]

        if (!length(represented) && !length(jj)) next

        score <- lapply(lens, function(n) rep(NA_real_, n))
        known <- lapply(lens, function(n) rep(NA_integer_, n))
        masked <- lapply(lens, function(n) rep(FALSE, n))

        for (j in represented) {

            pos <- src[j]
            a <- k$arg[pos]
            p <- k$pos[pos]

            known[[a]][p] <- x$nKnown[j]

            mask <- x$nKnown[j] > 0L && x$nKnown[j] < minN

            masked[[a]][p] <- mask

            if (!mask) score[[a]][p] <- x$prop[j]
        }

        for (j in jj) {

            a <- tr$tract[j]
            known[[a]][1L] <- tr$nKnown[j]

            mask <- tr$nKnown[j] > 0L && tr$nKnown[j] < minN

            masked[[a]][1L] <- mask

            if (!mask) score[[a]][1L] <- tr$meanProp[j]
        }

        nt <- nt + length(jj)
        nMask <- nMask + sum(unlist(masked, use.names = FALSE))

        cards[[g]] <- list(scores = score, nKnown = known, masked = masked,
                           hasTract = length(jj) > 0L)

        tabs[[g]] <- cbind(d, counts, unit = st$unit, type = st$type)
    }

    valid <- !vapply(cards, is.null, logical(1))
    nIgnored <- sum(is.na(src))

    if (!any(valid)) {
        stop("No selected keys are represented by the wing schematic.",
             call. = FALSE)
    }

    if (nIgnored > 0L) {
        warning(nIgnored, " feather summary row(s) outside the schematic omitted.",
                call. = FALSE)
    }

    if (!is.null(tr) && nrow(tr) > 0L && nt == 0L) {
        warning("No MaC/MeC rows match the selected cards.", call. = FALSE)
    }

    tab <- do.call(rbind, tabs[valid])
    row.names(tab) <- NULL

    list(groups = tab, cards = cards[valid],
         settings = list(by = by, unit = st$unit, type = st$type,
                         minN = minN, tractMethod = tractMethod,
                         alOrder = alOrder),
         counts = c(nCard = sum(valid), nIgnoredFeather = nIgnored,
                    nMatchedTract = nt, nMasked = nMask))
}


##' Plot population moult extent cards
##'
##' Draw one schematic card per selected stratum and side using
##' the estimates in moultExt() and optionally moultTract().
##'
##' @param x Object returned by \code{moultExt()}.
##' @param ... Named graphical arguments passed to
##' \code{plotWingCard()} (e.g. legend, hatch, hStep, xlim).
##' @param tr,side,groups,minN,tractMethod,alOrder Arguments passed
##' to \code{wingData()}.
##' @param title Optional character title for a single card, or
##' a vector of one title per card. NULL generates group labels.
##' @param newpage Logical. Open a new grid page for each card.
##' FALSE is only allowed when a single card is selected.
##'
##' @return Invisibly returns the plot-ready list from wingData().
##'
##' @details
##' The feather legend shows the percentage of classified units
##' with initiated or completed replacement. MaC and MeC, when
##' present, show mean percentage extent within the tract instead.
##' The caption identifies the statistical unit and replacement
##' type. NA and nKnown below minN are drawn as unrecorded.
##' Several selected strata or sides are plotted on separate pages.
##' The fixed schematic uses the existing colSc() grey scale.
##'
##' @seealso \code{wingData()}, \code{plotWingCard()}
##' @export
plot.moultExt <- function(x, ..., tr = NULL, side = NULL, groups = NULL,
                          minN = 1L, tractMethod = c("recorded", "feathers"),
                          alOrder = 1:3, title = NULL, newpage = TRUE) {

    tractMethod <- match.arg(tractMethod)

    z <- wingData(x, tr = tr, side = side, groups = groups,
                  minN = minN, tractMethod = tractMethod, alOrder = alOrder)

    n <- length(z$cards)

    if (!is.logical(newpage) || length(newpage) != 1L || is.na(newpage) ||
        (!newpage && n != 1L)) {
        stop("newpage = FALSE requires exactly one card.", call. = FALSE)
    }

    if (!is.null(title) &&
        (!is.character(title) || length(title) != n || anyNA(title))) {
        stop("title must provide one character label per card.",
             call. = FALSE)
    }

    dots <- list(...)
    allowed <- c("hatchPc", "xlim", "ylim", "hatch", "hStep", "hLwd", "legend")

    if (length(dots) && (is.null(names(dots)) || anyNA(names(dots)) ||
                         anyDuplicated(names(dots)) ||
                         any(!(names(dots) %in% allowed)))) {
        stop("Supply only named graphical options in ...: ",
             paste(allowed, collapse = ", "), ".", call. = FALSE)
    }

    for (i in seq_len(n)) {

        d <- z$groups[i, , drop = FALSE]
        card <- z$cards[[i]]

        if (is.null(title)) {

            fields <- c(z$settings$by, "side")
            labels <- vapply(fields, function(nm) {
                paste0(nm, "=", as.character(d[[nm]]))
            }, character(1))

            ttl <- paste(labels, collapse = " | ")

        } else {

            ttl <- title[i]
        }

        unit <- if (d$unit == "individual") "individuals" else "captures"

        note <- paste0("Feathers: % classifiable ", unit, " (", d$type,
                       "); N=", d$nUnit, " selected")

        if (minN > 1L) {
            note <- paste0(note, "; NA includes n < ", minN)
        }

        if (card$hasTract) {
            note <- paste0(note, "\nMaC/MeC: mean % tract extent (",
                           z$settings$tractMethod, ")")
        }

        do.call(plotWingCard, c(card$scores,
                                list(title = ttl, note = note, newpage = newpage),
                                dots))
    }

    invisible(z)
}
