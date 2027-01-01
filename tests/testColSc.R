## Base R regression tests of grey-scale conversion.
## Run after sourcing colSc.R (or loading the package).

local({

    ## Exact endpoints and intermediate colours. A monochrome
    ## white result must fail even if the drawing does not error.
    v <- c(0, .25, .5, .75, 1)
    expected <- c("#FFFFFF", "#BFBFBF", "#808080", "#404040", "#000000")

    stopifnot(identical(colSc(v), expected))

    ## Check strict ordering of discrete RGB values over a grid.
    z <- colSc(seq(0, 1, length.out = 11L))
    rgb <- grDevices::col2rgb(z)

    stopifnot(all(diff(rgb[1L, ]) < 0),
              identical(rgb[1L, ], rgb[2L, ]),
              identical(rgb[1L, ], rgb[3L, ]))

    ## Preserve names and distinguish unknown values from zero.
    z <- colSc(c(old = 0, unknown = NA_real_, new = 1),
               naCol = "pink")

    stopifnot(identical(z, c(old = "#FFFFFF", unknown = "pink",
                             new = "#000000")),
              identical(colSc(c(NA_real_, 0, 1)),
                        c(NA_character_, "#FFFFFF", "#000000")),
              identical(colSc(numeric()), character()))

    ## Legacy endpoints remain available explicitly.
    stopifnot(identical(colSc(c(0, 1), dark = .3),
                        c("#FFFFFF", "#4D4D4D")),
              identical(colSc(c(0, 1), light = .5, dark = .5),
                        rep("#808080", 2L)))

    ## Invalid scores or reversed endpoints must fail.
    stopifnot(inherits(try(colSc(-.1), silent = TRUE), "try-error"),
              inherits(try(colSc(1.1), silent = TRUE), "try-error"),
              inherits(try(colSc(NaN), silent = TRUE), "try-error"),
              inherits(try(colSc(.5, light = .2, dark = .5),
                           silent = TRUE), "try-error"))

    message("All colSc tests passed.")
})
