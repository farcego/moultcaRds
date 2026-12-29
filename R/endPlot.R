##' Close a moult card viewport
##'
##' Remove the nearest active moultcaRds-card viewport and any
##' of its active descendant viewports, returning to its parent.
##'
##' @return Invisibly returns NULL.
##'
##' @details
##' If there is no active moult card viewport in the current
##' viewport path, nothing happens. Other grid viewports are
##' left untouched. Call this after a matching
##' \code{initPlot()}.
##'
##' @keywords internal
endPlot <- function() {

    ## Do not open a graphics device just to close a viewport.
    if (grDevices::dev.cur() == 1L) return(invisible(NULL))

    vp <- grid::current.vpPath()

    if (is.null(vp)) return(invisible(NULL))

    path <- strsplit(as.character(vp), "::", fixed = TRUE)[[1L]]
    idx <- which(path == "moultcaRds-card")

    ## Never pop unrelated viewports.
    if (length(idx) == 0L) return(invisible(NULL))

    ## Pop the nearest card viewport and any active descendants.
    grid::popViewport(length(path) - max(idx) + 1L)

    invisible(NULL)
}
