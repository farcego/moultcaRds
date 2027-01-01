## Base R tests of metadata normalisation.
##
## Run after sourcing moultMap.R, formatMoult.R, checkMoult.R
## and moultMeta.R, or after loading the installed package.

local({

    ## IBERMUDA: direct categorical fields and absent selection flags.
    mp <- moultMap("ibermuda")

    d <- as.data.frame(matrix(NA_character_, nrow = 3L, ncol = 64L),
                       stringsAsFactors = FALSE)
    names(d) <- paste0("V", seq_len(64L))
    names(d)[mp$col] <- mp$label
    names(d)[12:13] <- c("Muda activa", "Tipo muda")

    d[[12L]] <- c("Sí", "NO", NA_character_)
    d[[13L]] <- c("Verano", "Invierno", "")

    x <- formatMoult(d, map = mp)
    y <- moultMeta(x)

    stopifnot(checkMoult(y)$ok,
              identical(y$rec$active, c(TRUE, FALSE, NA)),
              identical(y$rec$period, c("summer", "winter", NA_character_)),
              all(is.na(y$rec$special)),
              all(is.na(y$rec$asym)),
              nrow(y$meta$issues) == 0L,
              identical(x$scores, y$scores),
              identical(x$rec[["Muda activa"]], y$rec[["Muda activa"]]),
              identical(x$rec[["Tipo muda"]], y$rec[["Tipo muda"]]))

    ## Original 2009 template with duplicated Yes/No headings.
    mp <- moultMap("muda2009")

    d <- as.data.frame(matrix(NA_character_, nrow = 4L, ncol = 125L),
                       stringsAsFactors = FALSE)
    names(d) <- paste0("V", seq_len(125L))
    names(d)[mp$col] <- mp$label
    names(d)[19:28] <- c(rep(c("SÍ", "NO"), 3L),
                        "VERANO", "INVIERNO",
                        "PRINCIPIOS DE INVIERNO", "FINALES DE INVIERNO")

    d[[19L]] <- c("", "X", "X", "invalid")
    d[[20L]] <- c("X", "", "X", "")
    d[[21L]] <- c("", "X", "", "")
    d[[22L]] <- c("X", "", "", "")
    d[[23L]] <- c("", "X", "", "")
    d[[24L]] <- c("X", "", "", "")
    d[[25L]] <- c("X", "", "X", "invalid")
    d[[26L]] <- c("", "", "X", "")
    d[[27L]] <- c("", "", "", "")
    d[[28L]] <- c("", "X", "", "")

    x <- formatMoult(d, map = mp)
    y <- suppressWarnings(moultMeta(x))

    stopifnot(checkMoult(y)$ok,
              identical(y$rec$active, c(FALSE, TRUE, NA, NA)),
              identical(y$rec$period,
                        c("summer", "lateWinter", NA_character_, NA_character_)),
              identical(y$rec$special, c(FALSE, TRUE, NA, NA)),
              identical(y$rec$asym, c(FALSE, TRUE, NA, NA)),
              nrow(y$meta$issues) == 4L,
              all(c("unknown_mark", "conflicting_marks") %in% y$meta$issues$code),
              identical(x$scores, y$scores),
              all(vapply(names(x$rec), function(nm) {
                  identical(x$rec[[nm]], y$rec[[nm]])
              }, logical(1))),
              identical(attr(x$rec, "sourceCols"), attr(y$rec, "sourceCols")),
              inherits(try(moultMeta(x, strict = TRUE), silent = TRUE),
                       "try-error"))

    ## Repeating the operation is safe and leaves raw metadata intact.
    z <- suppressWarnings(moultMeta(y))
    stopifnot(identical(y, z))

    ## Update generated fields only with explicit permission.
    activeYes <- unname(y$meta$cols$active["yes"])
    activeNo <- unname(y$meta$cols$active["no"])

    y$rec[[activeYes]][3L] <- "X"
    y$rec[[activeNo]][3L] <- ""

    stopifnot(inherits(try(moultMeta(y), silent = TRUE), "try-error"))

    z <- suppressWarnings(moultMeta(y, replace = TRUE))

    stopifnot(isTRUE(z$rec$active[3L]),
              identical(y$rec[[activeYes]], z$rec[[activeYes]]),
              identical(y$rec[[activeNo]], z$rec[[activeNo]]))

    ## Custom mapping: direct metadata fields.
    d <- data.frame(
        season = c("Principios de invierno", "late winter", ""),
        actif = c(TRUE, FALSE, NA),
        P1 = c(5, 6, 9)
    )

    m <- data.frame(
        col = "P1", tract = "p", n = 1L, side = "R",
        measure = "state", scale = "muda2009"
    )

    x <- formatMoult(d, map = m)

    y <- moultMeta(x, cols = list(period = "season", active = "actif"))

    stopifnot(identical(y$rec$period,
                        c("earlyWinter", "lateWinter", NA_character_)),
              identical(y$rec$active, c(TRUE, FALSE, NA)),
              all(is.na(y$rec$special)),
              all(is.na(y$rec$asym)))

    ## Conflicting protocol and invalid values are not silently accepted.
    stopifnot(inherits(try(moultMeta(x, protocol = "ibermuda",
                                    cols = list(period = "season")),
                           silent = TRUE), "try-error"))

    d$actif <- c("Si", "unknown", "No")
    x <- formatMoult(d, map = m)
    y <- suppressWarnings(moultMeta(x, cols = list(active = "actif")))

    stopifnot(identical(y$rec$active, c(TRUE, NA, FALSE)),
              y$meta$issues$code == "unknown_value",
              y$meta$issues$row == 2L)

    ## Empty capture tables remain valid.
    z <- moultMeta(formatMoult(d[FALSE, , drop = FALSE], map = m),
                   cols = list(active = "actif"))
    stopifnot(nrow(z$rec) == 0L,
              length(z$rec$active) == 0L,
              nrow(z$meta$issues) == 0L)

    ## An original field cannot be replaced even with replace = TRUE.
    d$period <- "Verano"
    x <- formatMoult(d, map = m)

    stopifnot(inherits(try(moultMeta(x, cols = list(period = "period"),
                                    replace = TRUE),
                           silent = TRUE), "try-error"))

    message("All moult metadata tests passed.")
})
