##' Check a moult score vector
##'
##' Validate the length and range of a vector of normalised moult
##' scores, allowing NA for unrecorded scores.
##'
##' @param x Numeric vector of moult scores between 0 and 1, or NA.
##' @param n Integer. Required length of x.
##' @param nm Character. Name used in error messages.
##'
##' @return A numeric vector of length n.
##' @keywords internal
chkScore <- function(x, n, nm) {

    if (!(is.numeric(x) && !is.complex(x)) &&
        !(is.logical(x) && all(is.na(x)))) {
        stop(nm, " must contain numeric moult scores or NA.",
             call. = FALSE)
    }

    ## A single NA denotes an entirely unrecorded feather tract.
    if (length(x) == 1L && is.na(x) && !is.nan(x)) {
        x <- rep(NA_real_, n)
    }

    ok <- !is.na(x)

    if (length(x) != n || any(is.nan(x)) ||
        any(!is.finite(x[ok]) | x[ok] < 0 | x[ok] > 1)) {
        stop(nm, " must have length ", n,
             " and contain values between 0 and 1 or NA.",
             call. = FALSE)
    }

    as.numeric(x)
}


##' Check a hatching vector
##'
##' Validate logical hatching indicators and expand a scalar
##' indicator to all feathers in a tract.
##'
##' @param x Logical vector of hatching indicators.
##' @param n Integer. Number of feathers in the tract.
##' @param nm Character. Name used in error messages.
##'
##' @return A logical vector of length n.
##' @keywords internal
chkHatch <- function(x, n, nm) {

    if (!is.logical(x) || !(length(x) %in% c(1L, n)) || anyNA(x)) {
        stop(nm, " must be logical, with length 1 or ", n, ".",
             call. = FALSE)
    }

    rep(x, length.out = n)
}


##' Draw a rectangular covert tract
##'
##' Draw a rectangular area for a tract recorded as a single
##' proportion. Unrecorded scores use a dashed outline.
##'
##' @param x,y Numeric centre coordinates in native units.
##' @param w,h Numeric rectangle width and height in native units.
##' @param v Numeric moult score between 0 and 1, or NA.
##'
##' @return Invisibly returns NULL.
##' @keywords internal
covRect <- function(x, y, w, h, v) {

    grid::grid.rect(
        x, y, w, h,
        default.units = "native",
        gp = grid::gpar(
            fill = colSc(v, naCol = "white"),
            col = "grey35",
            lwd = .45,
            lty = if (is.na(v)) "dashed" else "solid"
        )
    )

    invisible(NULL)
}


##' Draw the moult card legend
##'
##' Draw a grey-scale legend for normalised scores and a separate
##' symbol for an unrecorded (NA) score.
##'
##' @return Invisibly returns NULL.
##' @keywords internal
wingLegend <- function() {

    vals <- c(0, .1, .3, .6, .9, 1)
    lx <- 19

    for (i in seq_along(vals)) {
        covRect(lx + i * 3.2, 7, 3.2, 2, vals[i])
        txt(vals[i] * 100, lx + i * 3.2, 4.8, .48)
    }

    txt("%", lx + 22, 4.8, .48)

    covRect(lx + 29, 7, 3.2, 2, NA_real_)
    txt("NA", lx + 29, 4.8, .48)

    invisible(NULL)
}


##' Plot a schematic wing and tail moult card
##'
##' Draw a schematic wing and one set of six rectrices using
##' grid graphics. Scores are represented by grey levels and
##' optional hatching.
##'
##' @param mac Numeric scalar. Marginal/small-covert score (MaC).
##' @param mec Numeric scalar. Median-covert score (MeC).
##' @param gc Numeric vector of length 10. Greater-covert scores, ordered
##' from GC10 to GC1.
##' @param ts Numeric vector of length 9. Tertial/secondary scores,
##' ordered from S9/T9 to S1.
##' @param cc Numeric scalar. Carpal-covert score.
##' @param al Numeric vector of length 3. Alula scores, in display order.
##' @param pc Numeric vector of length 9. Primary-covert scores,
##' ordered from inner to outer coverts.
##' @param p Numeric vector of length 10. Primary scores, P1 to P10.
##' @param r Numeric vector of length 6. Rectrix scores, in display order.
##' @param hatchPc Logical scalar or vector of length 9. Legacy
##' hatching argument for primary coverts.
##' @param title Optional plot title.
##' @param xlim,ylim Numeric vectors of two distinct coordinate limits.
##' @param hatch Named list of logical scalars or vectors specifying
##' hatching for individual feather tracts. Valid names are gc, ts,
##' cc, al, pc, p and r. Do not supply both hatchPc and hatch$pc.
##' @param hStep Positive numeric spacing between hatch-line
##' intercepts in native units.
##' @param hLwd Positive numeric hatch-line width.
##' @param legend Logical. Draw the score and missing-value legend.
##' @param newpage Logical. Start a new grid page before plotting.
##' @param note Optional caption below the legend.
##'
##' @return Invisibly returns NULL.
##'
##' @details
##' All scores must be normalised to the interval from 0 to 1.
##' Unrecorded scores (NA) are drawn with white fill and dashed
##' borders. A single NA may be used for an entire unrecorded tract.
##' Hatching is independent of the score and has no predefined
##' biological meaning. The default card contains no invented scores.
##' The schematic currently depicts fixed feather counts, not a
##' species-specific or bilateral anatomical model.
##'
##' @examples
##' plotWingCard()
##' plotWingCard(
##'     gc = c(rep(1, 4), rep(0, 6)),
##'     p = c(rep(0, 8), NA, 1),
##'     hatch = list(gc = c(rep(TRUE, 4), rep(FALSE, 6)))
##' )
##'
##' @export
plotWingCard <- function(
    mac = NA_real_,
    mec = NA_real_,
    gc = rep(NA_real_, 10),
    ts = rep(NA_real_, 9),
    cc = NA_real_,
    al = rep(NA_real_, 3),
    pc = rep(NA_real_, 9),
    p = rep(NA_real_, 10),
    r = rep(NA_real_, 6),
    hatchPc = FALSE,
    title = NULL,
    xlim = c(0, 100),
    ylim = c(0, 70),
    hatch = list(),
    hStep = 1.4,
    hLwd = .45,
    legend = TRUE,
    newpage = TRUE,
    note = NULL
) {

    ## Validate the data before opening a page.
    mac <- chkScore(mac, 1L, "mac")
    mec <- chkScore(mec, 1L, "mec")
    gc <- chkScore(gc, 10L, "gc")
    ts <- chkScore(ts, 9L, "ts")
    cc <- chkScore(cc, 1L, "cc")
    al <- chkScore(al, 3L, "al")
    pc <- chkScore(pc, 9L, "pc")
    p <- chkScore(p, 10L, "p")
    r <- chkScore(r, 6L, "r")

    ## Hatching for individual feather tracts.
    hn <- c(gc = 10L, ts = 9L, cc = 1L, al = 3L,
            pc = 9L, p = 10L, r = 6L)

    if (!is.list(hatch) ||
        (length(hatch) > 0L &&
         (is.null(names(hatch)) || anyNA(names(hatch)) ||
          anyDuplicated(names(hatch)) ||
          any(!(names(hatch) %in% names(hn)))))) {
        stop("hatch must be a named list with unique names: ",
             paste(names(hn), collapse = ", "), ".",
             call. = FALSE)
    }

    if (!missing(hatchPc) && "pc" %in% names(hatch)) {
        stop("Use either hatchPc or hatch$pc, not both.",
             call. = FALSE)
    }

    ht <- lapply(hn, function(n) rep(FALSE, n))
    ht$pc <- chkHatch(hatchPc, hn["pc"], "hatchPc")

    for (nm in names(hatch)) {
        ht[[nm]] <- chkHatch(hatch[[nm]], hn[[nm]],
                             paste0("hatch$", nm))
    }

    for (z in list(hStep, hLwd)) {
        if (!is.numeric(z) || is.complex(z) || length(z) != 1L ||
            !is.finite(z) || z <= 0) {
            stop("hStep and hLwd must be positive finite scalars.",
                 call. = FALSE)
        }
    }

    if (!is.logical(legend) || length(legend) != 1L || is.na(legend)) {
        stop("legend must be TRUE or FALSE.", call. = FALSE)
    }

    initPlot(xlim = xlim, ylim = ylim, newpage = newpage)
    on.exit(endPlot(), add = TRUE)

    ## Main dimensions: unchanged from the original card.
    macX <- 38
    macW <- 35
    macH <- 4.2
    gcH <- 5.5
    nS <- 9
    sW <- macW / nS
    sx <- macX - macW / 2 + (0:(nS - 1)) * sW

    ## Labels.
    if (!is.null(title)) txt(title, 50, 67, .75)
    txt("MaC", 13, 61)
    txt("MeC", 13, 56.8)
    txt("GC", 13, 51.5)
    txt("T/S", 13, 38.5)

    ## Marginal and median coverts.
    covRect(macX, 61, macW, macH, mac)
    covRect(macX, 56.8, macW, macH, mec)

    ## Greater coverts, GC10 followed by GC9-GC1.
    gcY <- 56.8 - macH / 2 - gcH
    gx <- c(sx[1] - sW, sx)

    for (i in seq_along(gx)) {
        fea(gx[i], gcY, w = sW, h = gcH, v = gc[i],
            lab = 11L - i, hatch = ht$gc[i],
            hStep = hStep, hLwd = hLwd)
    }

    ## Tertials and secondaries.
    for (i in seq_len(nS)) {
        fea(sx[i], 29.5, w = sW, h = 16, v = ts[i],
            lab = 10L - i, hatch = ht$ts[i],
            hStep = hStep, hLwd = hLwd)
    }

    ## Carpal covert.
    topMac <- 61 + macH / 2
    ccX <- 56
    ccW <- 3
    ccH <- 5.5
    ccY <- topMac - ccH

    fea(ccX, ccY, w = ccW, h = ccH, v = cc,
        hatch = ht$cc, hStep = hStep, hLwd = hLwd)
    txt("CC", ccX + 5, ccY + ccH / 2)

    ## Alula.
    alW <- 3.1
    alH <- c(6.0, 6.4, 6.8)
    alX <- c(66.0, 68.1, 70.2)

    for (i in seq_along(al)) {
        fea(alX[i], topMac - alH[i] - (i - 1) * .7,
            w = alW, h = alH[i], v = al[i],
            hatch = ht$al[i], hStep = hStep, hLwd = hLwd)
    }

    txt("Al", 75, 60)

    ## Primary coverts and primaries.
    ccMid <- ccX + ccW / 2
    px <- ccMid + seq(0, by = 3.2, length.out = 9)

    for (i in seq_along(px)) {
        fea(px[i], 43, w = 3.2, h = 6.5, v = pc[i],
            hatch = ht$pc[i], hStep = hStep, hLwd = hLwd)
    }

    txt("PC", max(px) + 5, 48)

    for (i in seq_along(px)) {
        fea(px[i], 29, w = 3.2, h = 14, v = p[i],
            lab = i, hatch = ht$p[i],
            hStep = hStep, hLwd = hLwd)
    }

    fea(max(px) + 3.5, 35, w = 3.2, h = 7, v = p[10],
        lab = 10, hatch = ht$p[10],
        hStep = hStep, hLwd = hLwd)

    txt("P", max(px) + 9, 41)

    ## Six rectrices.
    rx <- seq(55, by = 3.2, length.out = 6)

    for (i in seq_along(rx)) {
        fea(rx[i], 14, w = 3.2, h = 9, v = r[i],
            hatch = ht$r[i], hStep = hStep, hLwd = hLwd)
    }

    txt("R", 77, 20)

    if (legend) wingLegend()

    if (!is.null(note)) txt(note, 50, 1.8, .48)

    invisible(NULL)
}


##' Save a wing card to file
##'
##' Draw a card using \code{plotWingCard()} and save it to a
##' PNG, PDF or SVG graphics file.
##'
##' @param file Character. Output file path.
##' @param width Positive numeric plot width in inches.
##' @param height Positive numeric plot height in inches.
##' @param res Positive numeric PNG resolution in dots per inch.
##' @param ... Arguments passed to \code{plotWingCard()}.
##'
##' @return Invisibly returns \code{file}.
##' @export
saveWingCard <- function(file, width = 9, height = 6.3, res = 300, ...) {

    if (!is.character(file) || length(file) != 1L ||
        is.na(file) || !nzchar(file)) {
        stop("file must be a non-empty path.", call. = FALSE)
    }

    for (z in list(width, height, res)) {
        if (!is.numeric(z) || is.complex(z) || length(z) != 1L ||
            !is.finite(z) || z <= 0) {
            stop("width, height and res must be positive finite scalars.",
                 call. = FALSE)
        }
    }

    ext <- tolower(tools::file_ext(file))

    if (ext == "png") {
        grDevices::png(file, width = width, height = height,
                       units = "in", res = res)
    } else if (ext == "pdf") {
        grDevices::pdf(file, width = width, height = height)
    } else if (ext == "svg") {
        grDevices::svg(file, width = width, height = height)
    } else {
        stop("file must end in .png, .pdf, or .svg.", call. = FALSE)
    }

    dev <- grDevices::dev.cur()
    on.exit(grDevices::dev.off(which = dev), add = TRUE)

    plotWingCard(...)

    invisible(file)
}
