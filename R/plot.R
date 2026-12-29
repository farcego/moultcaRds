##' Draw an example moult extent card
##'
##' Draw the original example using explicit illustrative moult
##' scores. All drawing is delegated to the wing card function
##' to avoid duplicating the schematic geometry.
##'
##' @return Invisibly returns NULL.
##'
##' @details
##' The scores are illustrative, not observations. Use
##' \code{plotWingCard()} to plot measured scores or an
##' unrecorded card.
##'
##' @keywords internal
plotExtGrid <- function() {

    plotWingCard(
        mac = .6,
        mec = .6,
        gc = rep(.6, 10),
        ts = c(.6, .6, .6, .6, .6, .45, .25, 0, 0),
        cc = .6,
        al = c(.6, .5, .35),
        pc = rep(.6, 9),
        p = rep(.6, 10),
        r = rep(.6, 6),
        hatchPc = seq_len(9) %% 2 == 0
    )

    invisible(NULL)
}
