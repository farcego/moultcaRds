##' Draw text in native coordinates
##'
##' Draw labels using the coordinate system of the current
##' grid viewport.
##'
##' @param z Character, numeric or expression vector of labels.
##' @param x Numeric x coordinates in native units.
##' @param y Numeric y coordinates in native units.
##' @param cex Numeric text expansion factor.
##' @param just Text justification, as in \code{grid::grid.text()}.
##' @param rot Numeric rotation angle in degrees.
##' @param ... Additional graphical parameters passed to
##' \code{grid::gpar()}, such as col, fontface and fontfamily.
##'
##' @return Invisibly returns NULL.
##' @keywords internal
txt <- function(z, x, y, cex = .55,
                just = "centre", rot = 0, ...) {

    grid::grid.text(
        label = z, x = x, y = y,
        default.units = "native",
        just = just, rot = rot,
        gp = grid::gpar(cex = cex, ...)
    )

    invisible(NULL)
}
