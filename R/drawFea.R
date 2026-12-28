##' Calculate hatch segments for a feather
##'
##' Intersect parallel diagonal lines with a convex feather polygon
##' and retain only the segments lying inside the polygon.
##'
##' @param xx,yy Numeric vectors of polygon vertex coordinates, in
##' native units, ordered along its boundary.
##' @param step Positive numeric spacing between the intercepts
##' of consecutive hatch lines, in native units.
##'
##' @return A numeric matrix containing the coordinates of the
##' segment endpoints (x0, y0, x1, y1), one segment per row.
##' @keywords internal
feaHatch <- function(xx, yy, step = 1.4) {

    ## Lines of slope 1 satisfy x - y = k.
    d <- xx - yy
    lim <- range(d)

    ## Centre the hatch pattern on the polygon.
    n <- floor(diff(lim) / (2 * step))
    ks <- mean(lim) + seq.int(-n, n) * step

    ## Index of the next vertex, including the closing edge.
    nxt <- c(seq.int(2L, length(xx)), 1L)

    seg <- matrix(NA_real_, nrow = length(ks), ncol = 4L,
                  dimnames = list(NULL, c("x0", "y0", "x1", "y1")))

    for (i in seq_along(ks)) {

        z <- d - ks[i]

        ## Vertices that lie on the hatch line.
        at <- which(z == 0)

        ## Edges whose endpoints are on opposite sides of the line.
        hit <- which((z < 0 & z[nxt] > 0) |
                     (z > 0 & z[nxt] < 0))

        ## Interpolate the intersection along each crossing edge.
        a <- z[hit] / (z[hit] - z[nxt[hit]])
        yi <- c(yy[at], yy[hit] + a * (yy[nxt[hit]] - yy[hit]))

        ## A convex polygon intersects a line in at most one segment.
        if (length(yi) > 1L) {
            yr <- range(yi)
            if (diff(yr) > 0) {
                seg[i, ] <- c(ks[i] + yr[1L], yr[1L],
                              ks[i] + yr[2L], yr[2L])
            }
        }
    }

    seg[!is.na(seg[, 1L]), , drop = FALSE]
}


##' Draw a schematic feather
##'
##' Draw a five-vertex feather polygon using grid graphics.
##' Optionally add diagonal hatching and a label.
##'
##' @param x Numeric. Left edge of the feather in native coordinates.
##' @param y Numeric. Vertical position of the feather tip.
##' @param w Positive numeric feather width.
##' @param h Positive numeric feather length.
##' @param v Numeric moult value between 0 and 1 used for shading.
##' Missing values (NA) are drawn with a white fill and dashed outline.
##' @param lab Optional label plotted below the feather.
##' @param hatch Logical. Draw diagonal hatching.
##' @param tip Numeric. Tip length, between zero and h.
##' @param hStep Positive numeric spacing between hatch-line
##' intercepts in native units. Smaller values give denser hatching.
##' @param hLwd Positive numeric hatch-line width.
##'
##' @return Invisibly returns NULL.
##'
##' @details
##' Shading is controlled by \code{v} through \code{colSc()}.
##' Hatching is independent of the moult score. Hatch segments are
##' calculated in native coordinates and clipped geometrically to the
##' polygon. Their visual angle depends on the viewport aspect ratio.
##' No additional grid viewport is created.
##'
##' @keywords internal
fea <- function(x, y, w = 3.2, h = 10, v = 0,
                lab = NULL, hatch = FALSE, tip = 1.5,
                hStep = 1.4, hLwd = .45) {

    ## Validate dimensions and plotting parameters.
    isNum <- function(z) {
        is.numeric(z) && !is.complex(z) &&
            length(z) == 1L && is.finite(z)
    }

    if (!all(vapply(list(x, y, w, h, tip), isNum, logical(1)))) {
        stop("x, y, w, h and tip must be finite numeric scalars.",
             call. = FALSE)
    }

    if (w <= 0 || h <= 0 || tip < 0 || tip > h) {
        stop("w and h must be positive, and tip must lie between 0 and h.",
             call. = FALSE)
    }

    if (length(v) != 1L ||
        (!(is.numeric(v) && !is.complex(v)) && !identical(v, NA)) ||
        is.nan(v) ||
        (!is.na(v) && (!is.finite(v) || v < 0 || v > 1))) {
        stop("v must be a numeric scalar between 0 and 1, or NA.",
             call. = FALSE)
    }

    if (!is.logical(hatch) || length(hatch) != 1L || is.na(hatch)) {
        stop("hatch must be TRUE or FALSE.", call. = FALSE)
    }

    if (!isNum(hStep) || hStep <= 0 || !isNum(hLwd) || hLwd <= 0) {
        stop("hStep and hLwd must be positive finite numeric scalars.",
             call. = FALSE)
    }

    ## Keep the original polygon geometry in local coordinates.
    xx <- c(0, w, w, w / 2, 0)
    yy <- c(h, h, tip, 0, tip)

    fill <- if (is.na(v)) "white" else colSc(v)
    lty <- if (is.na(v)) "dashed" else "solid"

    ## Draw the fill first.
    grid::grid.polygon(
        x + xx, y + yy,
        default.units = "native",
        gp = grid::gpar(fill = fill, col = NA)
    )

    ## Draw only the portions of hatch lines inside the polygon.
    if (hatch) {
        seg <- feaHatch(xx, yy, step = hStep)

        if (nrow(seg) > 0L) {
            grid::grid.segments(
                x0 = x + seg[, "x0"],
                y0 = y + seg[, "y0"],
                x1 = x + seg[, "x1"],
                y1 = y + seg[, "y1"],
                default.units = "native",
                gp = grid::gpar(col = "grey45", lwd = hLwd,
                                lineend = "butt")
            )
        }
    }

    ## Draw the outline over the fill and hatch segments.
    grid::grid.polygon(
        x + xx, y + yy,
        default.units = "native",
        gp = grid::gpar(fill = NA, col = "grey35",
                        lwd = .45, lty = lty)
    )

    if (!is.null(lab)) {
        txt(lab, x + w / 2, y - 2.1, .5)
    }

    invisible(NULL)
}
