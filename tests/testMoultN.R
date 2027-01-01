## Base R tests of individual feather counts, frequency summaries
## and descriptive plots. Run after sourcing the package R files.

local({

    rec <- data.frame(
        recID = as.character(1:10),
        ring = c("A", "A", "B", "C", "D", "E", NA, "F", "G", "H"),
        date = as.Date(c("2026-08-01", "2026-08-02",
                         rep("2026-08-03", 8L))),
        period = c(rep("summer", 8L), "winter", "summer"),
        active = c(rep(FALSE, 7L), TRUE, FALSE, FALSE),
        stringsAsFactors = FALSE
    )

    obs <- function(i, n, raw, side = "R", tract = "p",
                    measure = "state", scale = "ibermuda",
                    status = ifelse(is.na(raw), "missing", "observed")) {
        data.frame(recID = as.character(i), side = side, tract = tract,
                   n = n, measure = measure, scale = scale,
                   raw = as.character(raw), status = status,
                   stringsAsFactors = FALSE)
    }

    sc <- do.call(rbind, list(
        obs(1, 1:3, c(5, 5, 5)),                 # first A: all
        obs(2, 1:3, c(5, 0, 0)),                 # last A: 1/3
        obs(3, 1:3, c(5, 5, NA),                 # B: 2/2 applicable
            status = c("observed", "observed", "absent")),
        obs(4, 1:2, c(5, 0)),                    # C: [1,2]
        obs(5, 1:3, rep(NA, 3L), status = "absent"), # D: absent
        # E (6) has no score for expected tract
        obs(7, 1:3, c(5, 5, 5)),                 # missing ID
        obs(8, 1:3, c(2, 5, 0)),                 # F: active, P1 growing
        obs(9, 1:3, c(6, 5, 0)),                 # G: winter reference
        obs(10, 1:3, c(9, NA, NA),               # H: all unresolved
            status = c("observed", "missing", "notExamined")),
        obs(2, 1:3, c(0, 0, 0), side = "L"),
        obs(3, 1:3, c(5, 5, 5), side = "L"),
        obs(1, NA, 30, tract = "mac", measure = "extent", scale = "pct"),
        obs(2, NA, .75, tract = "p", measure = "extent", scale = "prop")
    ))

    layout <- data.frame(side = rep(c("R", "L"), each = 3L),
                         tract = "p", n = rep(1:3, 2L))
    x0 <- formatMoult(rec, scores = sc)
    x <- moultDecode(x0)

    ## Recapture exclusion and missing ID selection are inherited
    ## from extSetup(), applied once to whole cards rather than
    ## independently to each wing or tract.
    a <- suppressWarnings(moultN(x, id = "ring", recap = "last",
                                time = "date", layout = layout,
                                period = "summer", side = "R"))
    stopifnot(inherits(a, "moultN"), nrow(a) == 6L,
              setequal(a$recID, c("2", "3", "4", "5", "6", "10")),
              all(a$unit == "individual"), all(!a$active),
              attr(a, "counts")[["nRecNoID"]] == 1L,
              attr(a, "counts")[["nRecRepeated"]] == 1L,
              attr(a, "counts")[["nRecSelected"]] == 6L)

    row <- function(i) a[a$recID == as.character(i), , drop = FALSE]
    r <- row(2)
    stopifnot(r$indID == "A", r$nFea == 3L, r$nPresent == 3L,
              r$nKnown == 3L, r$nMoult == 1L, r$nRet == 2L,
              r$nNotMoult == 2L, r$nGrowing == 0L,
              r$nMin == 1L, r$nMax == 1L, r$nExact == 1L,
              r$nRetExact == 2L, r$coverage == 1)

    r <- row(3)
    stopifnot(r$nFea == 3L, r$nPresent == 2L,
              r$nAbsent == 1L, r$nKnown == 2L, r$nExact == 2L,
              r$nRetExact == 0L, r$coverage == 1)

    r <- row(4)
    stopifnot(r$nKnown == 2L, r$nMoult == 1L, r$nRet == 1L,
              r$nUnknown == 1L, r$nNoScore == 1L,
              r$nMin == 1L, r$nMax == 2L, is.na(r$nExact),
              r$nRetMin == 1L, r$nRetMax == 2L,
              is.na(r$nRetExact), r$coverage == 2/3)

    r <- row(5)
    stopifnot(r$nPresent == 0L, r$nAbsent == 3L, r$nNoScore == 0L,
              is.na(r$nMin), is.na(r$nMax), is.na(r$nExact),
              is.na(r$nRetMin), is.na(r$nRetMax),
              is.na(r$nRetExact), is.na(r$coverage))

    for (i in c(6, 10)) {
        r <- row(i)
        stopifnot(r$nKnown == 0L, r$nUnknown == 3L,
                  r$nMin == 0L, r$nMax == 3L, is.na(r$nExact),
                  is.na(r$nRetExact), r$coverage == 0)
    }
    stopifnot(row(6)$nNoScore == 3L, row(10)$nNoScore == 0L,
              all(a$nFea == a$nPresent + a$nAbsent),
              all(a$nPresent == a$nKnown + a$nUnknown),
              all(a$nKnown == a$nMoult + a$nNotMoult),
              all(a$nKnown == a$nMoult + a$nRet + a$nGrowingRef),
              all(a$nGrowingRef <= a$nGrowing))

    ## Frequencies include unobserved integer classes but use only
    ## exact counts. Full moult depends on the individual's anatomy,
    ## not on the largest number of positions in the group.
    f <- moultFreq(a)
    s <- summary(a)
    stopifnot(nrow(f) == 4L, identical(f$k, 0:3),
              identical(as.integer(f$freq), c(0L, 1L, 1L, 0L)),
              isTRUE(all.equal(f$prop, c(0, .5, .5, 0))),
              all(f$nUnit == 6L), all(f$nExact == 2L),
              all(f$nIncomplete == 3L), all(f$nAbsent == 1L),
              nrow(s) == 1L, s$nExact == 2L,
              s$meanN == 1.5, s$mode == "1, 2", s$pNone == 0,
              s$pAll == .5, s$min == 1, s$max == 2,
              isTRUE(all.equal(s$sd, stats::sd(c(1, 2)))))

    f <- moultFreq(a, target = "retained")
    s <- summary(a, target = "retained")
    stopifnot(identical(as.integer(f$freq), c(1L, 0L, 1L, 0L)),
              s$meanN == 1, s$pNone == .5, s$pAll == 0)

    ## Concordance with the already tested exact-coverage tract means.
    v <- suppressWarnings(moultTract(x, id = "ring", recap = "last",
                         time = "date", method = "feathers",
                         layout = layout, period = "summer",
                         side = "R", active = FALSE))
    stopifnot(v$nKnown == sum(!is.na(a$nExact)),
              isTRUE(all.equal(v$meanProp,
                  mean(a$nExact / a$nPresent, na.rm = TRUE))))

    ## Two sides stay separate, including unexamined side/tracts.
    b <- suppressWarnings(moultN(x, id = "ring", recap = "last",
                                 time = "date", layout = layout,
                                 period = "summer"))
    l <- b[b$side == "L" & !is.na(b$nExact), , drop = FALSE]
    stopifnot(nrow(b) == 12L, nrow(l) == 2L, setequal(l$nExact, c(0L, 3L)),
              all(summary(b)$nUnit == 6L))

    ## Active observations are excluded by default. When explicitly
    ## requested, completed and started counts differ, and a growing
    ## feather must never be treated as retained.
    c1 <- moultN(x, layout = layout, side = "R", active = TRUE)
    c2 <- moultN(x, layout = layout, side = "R", active = TRUE,
                 type = "started")
    stopifnot(nrow(c1) == 1L, nrow(c2) == 1L, c1$nExact == 1L,
              c2$nExact == 2L, c1$nGrowing == 1L, c1$nGrowingRef == 1L,
              c2$nGrowingRef == 1L, c1$nNotMoult == 2L,
              c1$nRetExact == 1L, c2$nRetExact == 1L,
              identical(moultFreq(c1, target = "retained")$freq,
                        moultFreq(c2, target = "retained")$freq))

    ## Winter classification comes from the decoded reference.
    w <- moultN(x, layout = layout, side = "R", period = "winter")
    stopifnot(nrow(w) == 1L, w$nExact == 1L, w$nRetExact == 2L,
              w$unit == "capture", is.na(w$indID))

    ## Arbitrary feather numbers and species-specific geometry are
    ## permitted, independently of wingKeys().
    rec2 <- data.frame(recID = c("1", "2"), period = "summer", active = FALSE)
    sc2 <- rbind(obs(1, 1:14, rep(5, 14), tract = "s"),
                 obs(2, 1:13, rep(0, 13), tract = "s"),
                 obs(2, 14, NA, tract = "s", status = "absent"))
    x2 <- moultDecode(formatMoult(rec2, scores = sc2))
    ly <- data.frame(side = "R", tract = "s", n = 1:14)
    n2 <- moultN(x2, layout = ly, tract = "s")
    stopifnot(identical(n2$nExact, c(14L, 0L)),
              identical(n2$nPresent, c(14L, 13L)),
              summary(n2)$pNone == .5, summary(n2)$pAll == .5,
              nrow(moultFreq(n2)) == 15L)

    ## Map-based layout and an all-missing group.
    dat <- data.frame(period = c("summer", "winter"), active = FALSE,
                      P1 = c(5, NA), P2 = c(0, NA))
    mp <- data.frame(col = c("P1", "P2"), side = "R", tract = "p",
                     n = 1:2, measure = "state", scale = "ibermuda")
    z <- moultDecode(formatMoult(dat, map = mp))
    b <- moultN(z)
    stopifnot(nrow(b) == 2L, b$nExact[b$period == "summer"] == 1L,
              is.na(b$nExact[b$period == "winter"]))
    f <- moultFreq(b)
    stopifnot(all(is.na(f$prop[f$period == "winter"])),
              all(f$freq[f$period == "winter"] == 0L),
              is.na(summary(b)$meanN[summary(b)$period == "winter"]))

    ## Empty selections and an entirely absent group must remain
    ## distinct from an observed zero-count group.
    empty <- moultN(x, layout = layout, period = "earlyWinter")
    stopifnot(nrow(empty) == 0L, is.integer(empty$nExact),
              nrow(summary(empty)) == 0L, nrow(moultFreq(empty)) == 0L)
    absent <- a[a$recID == "5", , drop = FALSE]
    stopifnot(summary(absent)$nAbsent == 1L,
              summary(absent)$nExact == 0L,
              is.na(summary(absent)$pNone),
              all(is.na(moultFreq(absent)$prop)))

    ## Invalid or underspecified layouts, no decode, repeat IDs.
    err <- function(expr) inherits(try(expr, silent = TRUE), "try-error")
    stopifnot(err(moultN(x0, layout = layout)), err(moultN(x)),
              err(moultN(x, layout = rbind(layout, layout))),
              err(moultN(x, layout = layout[layout$n != 3L, ])),
              err(moultN(x, layout = layout, id = "ring")),
              err(moultN(x, layout = layout, tract = NA_character_)),
              err(moultN(x, layout = layout, recap = "last")))

    ## Plots return their precise frequency table invisibly. Use a
    ## temporary PDF device so the tests also run non-interactively.
    tf <- tempfile(fileext = ".pdf")
    grDevices::pdf(tf, width = 8, height = 6)
    tryCatch({
        g <- plot(a)
        stopifnot(identical(g, moultFreq(a)))
        g <- plot(b, scale = "count", target = "retained")
        stopifnot(identical(g, moultFreq(b, target = "retained")))
        plot(absent)
        plot(empty)
    }, finally = grDevices::dev.off())
    stopifnot(file.exists(tf), file.info(tf)$size > 0)
    unlink(tf)

    message("All moult count and frequency tests passed.")
})
