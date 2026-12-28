##' Convert moult scores to grey-scale colours
##'
##' Convert numeric moult scores between 0 and 1 to grey-scale
##' colours suitable for plotting feathers.
##'
##' @param x Numeric vector of moult scores between 0 and 1.
##' Missing values (NA) are allowed.
##' @param light Numeric grey level for a score of 0, between 0 and 1.
##' @param dark Numeric grey level for a score of 1, between 0 and
##' \code{light}.
##' @param naCol Character colour assigned to missing scores.
##' The default is NA (no fill).
##'
##' @return A character vector of colours with the same length and
##' names as \code{x}.
##'
##' @details
##' Grey levels decrease linearly from \code{light} to \code{dark}
##' as moult scores increase from 0 to 1. The default scale runs
##' from pure white (0) to pure black (1). Colours are constructed
##' explicitly as RGB hexadecimal strings with equal channels.
##' Missing scores are represented separately from a score of 0.
##'
##' @keywords internal
colSc <- function(x, light = 1, dark = 0, naCol = NA_character_) {

    ## Validate the moult scores.
    if (!(is.numeric(x) && !is.complex(x)) &&
        !(is.logical(x) && all(is.na(x)))) {
        stop("x must be numeric, with optional NA values.",
             call. = FALSE)
    }

    ok <- !is.na(x)

    if (any(is.nan(x)) ||
        any(!is.finite(x[ok]) | x[ok] < 0 | x[ok] > 1)) {
        stop("Moult scores must lie between 0 and 1, or be NA.",
             call. = FALSE)
    }

    ## Validate the grey-scale endpoints.
    if (!is.numeric(light) || !is.numeric(dark) ||
        is.complex(light) || is.complex(dark) ||
        length(light) != 1L || length(dark) != 1L ||
        any(!is.finite(c(light, dark))) ||
        dark < 0 || light > 1 || dark > light) {
        stop("Grey levels must satisfy 0 <= dark <= light <= 1.",
             call. = FALSE)
    }

    ## Validate the colour for missing scores.
    if (length(naCol) != 1L ||
        !(is.character(naCol) || identical(naCol, NA))) {
        stop("naCol must be a colour string or NA.",
             call. = FALSE)
    }

    if (!is.na(naCol)) grDevices::col2rgb(naCol)

    ## Preserve missing values and the input names.
    cols <- rep(as.character(naCol), length(x))

    if (any(ok)) {
        ## Compute each RGB channel directly, independently of gray().
        ## Round to the nearest 8-bit channel value.
        level <- (1 - x[ok]) * light + x[ok] * dark
        g <- as.integer(floor(255 * level + .5))

        cols[ok] <- sprintf("#%02X%02X%02X", g, g, g)
    }

    names(cols) <- names(x)

    cols
}
