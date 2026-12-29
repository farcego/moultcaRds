##' Initialise a moult card viewport
##'
##' Create a named grid viewport with user-defined native
##' coordinate limits.
##'
##' @param xlim Numeric vector of two distinct finite x limits.
##' @param ylim Numeric vector of two distinct finite y limits.
##' @param newpage Logical. Open a new grid page before creating
##' the viewport. If FALSE, create it inside the current viewport.
##'
##' @return Invisibly returns NULL.
##'
##' @details
##' The viewport is named moultcaRds-card and should be closed
##' using \code{endPlot()} after plotting. The default limits
##' preserve the original moult card coordinate system.
##'
##' @keywords internal
initPlot <- function(xlim = c(0, 100),
                     ylim = c(0, 70),
                     newpage = TRUE) {

    ## Validate limits before starting a new page.
    for (lim in list(xlim, ylim)) {
        if (!is.numeric(lim) || is.complex(lim) ||
            length(lim) != 2L || any(!is.finite(lim)) ||
            lim[1L] == lim[2L]) {
            stop("xlim and ylim must each contain two distinct finite numbers.",
                 call. = FALSE)
        }
    }

    if (!is.logical(newpage) || length(newpage) != 1L ||
        is.na(newpage)) {
        stop("newpage must be TRUE or FALSE.", call. = FALSE)
    }

    vp <- grid::viewport(
        xscale = xlim,
        yscale = ylim,
        name = "moultcaRds-card"
    )

    if (newpage) grid::grid.newpage()

    grid::pushViewport(vp)

    invisible(NULL)
}
