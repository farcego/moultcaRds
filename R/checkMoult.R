##' Check the integrity of a moult object
##'
##' Inspect the capture table, feather observations and source
##' column map of a moult object without modifying its contents.
##' Structural errors are distinguished from data limitations.
##'
##' @param x Object of class moult, as created by \code{formatMoult()}.
##' @param fail Logical. Stop with an error when the object is invalid.
##' If FALSE, return the full diagnostic report.
##'
##' @return An object of class moultCheck containing ok (logical),
##' errors and warnings (data frames of diagnostic issues), and
##' counts (a named numeric vector). The rows column of each issue
##' is a list of the affected row indices in the indicated table.
##'
##' @details
##' The checks concern table structure, record keys, feather
##' identities, score values and statuses, and source provenance.
##' Missing data, unspecified lateralities, unrecognised raw
##' scores and unknown measures are counted, but are not errors
##' by themselves. Capture counts are not counts of individuals.
##' No species-specific feather counts or biological score
##' interpretations are assumed.
##'
##' @export
checkMoult <- function(x, fail = FALSE) {

    if (!is.logical(fail) || length(fail) != 1L || is.na(fail)) {
        stop("fail must be TRUE or FALSE.", call. = FALSE)
    }

    issues <- list()

    ## Record an issue, including all affected row indices.
    ## A NULL row index denotes a table- or object-level issue.
    add <- function(part, code, message, rows = NULL, level = "error") {

        if (!is.null(rows) && length(rows) == 0L) {
            return(invisible(NULL))
        }

        issues[[length(issues) + 1L]] <<- data.frame(
            level = level,
            part = part,
            code = code,
            n = if (is.null(rows)) NA_integer_ else length(rows),
            rows = I(list(as.integer(rows))),
            message = message,
            stringsAsFactors = FALSE
        )

        invisible(NULL)
    }

    counts <- structure(rep(NA_integer_, 12L),
                        names = c("records", "scores", "observed", "missing",
                                  "notExamined", "absent", "recNoScores",
                                  "sideU", "rawScale", "unknownMeasure",
                                  "nonNumeric", "aggregate"))

    ## Check required columns and return those safe to inspect.
    fields <- function(tab, part, spec) {

        if (!is.data.frame(tab)) {
            add(part, "bad_table", "Must be a data frame.")
            return(character())
        }

        if (anyDuplicated(names(tab))) {
            add(part, "duplicate_columns", "Column names must be unique.")
            return(character())
        }

        absent <- setdiff(names(spec), names(tab))

        if (length(absent)) {
            add(part, "missing_columns",
                paste("Required columns missing:",
                      paste(absent, collapse = ", ")))
        }

        out <- character()

        for (nm in intersect(names(spec), names(tab))) {

            z <- tab[[nm]]

            ## Nullable columns may be supplied as logical NA vectors.
            nullable <- nm %in% c("n", "score", "raw", "srcCol", "srcName",
                                 "protocol")
            naOnly <- nullable && is.logical(z) && all(is.na(z))

            typeOK <- if (spec[[nm]] == "char") {
                is.character(z) || naOnly
            } else {
                (is.numeric(z) && !is.complex(z)) || naOnly
            }

            if (!typeOK || !is.null(dim(z)) || length(z) != nrow(tab)) {
                add(part, "bad_column_type",
                    paste0(nm, " must be a ",
                           if (spec[[nm]] == "char") "character" else "numeric",
                           " vector with one element per row."))
            } else {
                out <- c(out, nm)
            }
        }

        out
    }

    ## Row indices of invalid positive integer values (NA allowed).
    badIndex <- function(z, naOK = TRUE) {
        which(is.nan(z) |
              (!is.na(z) & (!is.finite(z) | z < 1 |
                             z != floor(z) | z > .Machine$integer.max)) |
              (!naOK & is.na(z)))
    }

    ## Row indices of duplicate keys, including both occurrences.
    duplicates <- function(tab, key) {
        which(duplicated(tab[key]) | duplicated(tab[key], fromLast = TRUE))
    }

    ## Compare fields including NA without propagating NA comparisons.
    same <- function(a, b) {
        out <- is.na(a) & is.na(b)
        ii <- which(!is.na(a) & !is.na(b))
        out[ii] <- a[ii] == b[ii]
        out
    }

    ## Inspect shared biological descriptors in scores and map.
    descriptors <- function(tab, part, good) {

        if ("side" %in% good) {
            add(part, "bad_side", "side must be L, R, U, B or N.",
                which(!(tab$side %in% c("L", "R", "U", "B", "N"))))
        }

        for (nm in intersect(c("tract", "measure", "scale"), good)) {

            z <- tab[[nm]]
            bad <- is.na(z) | !nzchar(trimws(z)) |
                z != tolower(trimws(z))

            add(part, paste0("bad_", nm),
                paste(nm, "must be a non-empty, lower-case identifier."),
                which(bad))
        }

        if ("protocol" %in% good) {

            z <- tab$protocol
            add(part, "bad_protocol",
                "protocol must be a non-empty lower-case identifier or NA.",
                which(!is.na(z) & (!nzchar(trimws(z)) |
                      z != tolower(trimws(z)))))

            if ("scale" %in% good) {
                add(part, "protocol_scale_mismatch",
                    "The score scale and recording protocol disagree.",
                    which(tab$scale %in% c("ibermuda", "muda2009") &
                          !is.na(z) & tab$scale != z))
            }
        }

        if ("n" %in% good) {
            add(part, "bad_feather_number",
                "n must be a positive integer or NA for a whole tract.",
                badIndex(tab$n))
        }

        invisible(NULL)
    }

    if (!inherits(x, "moult")) {
        add("object", "bad_class", "Object must inherit from class moult.")
    }

    if (!is.list(x)) {

        add("object", "bad_structure", "Object must be a list.")

    } else {

        if (anyDuplicated(names(x))) {
            add("object", "duplicate_fields", "Object names must be unique.")
        }

        absent <- setdiff(c("rec", "scores", "map"), names(x))

        if (length(absent)) {
            add("object", "missing_fields",
                paste("Required fields missing:", paste(absent, collapse = ", ")))
        }

        rec <- x[["rec"]]
        sc <- x[["scores"]]
        mp <- x[["map"]]

        ## Capture-level table.
        rg <- fields(rec, "rec", c(recID = "char"))

        if (is.data.frame(rec)) counts["records"] <- nrow(rec)

        if ("recID" %in% rg) {

            bad <- which(is.na(rec$recID) | !nzchar(trimws(rec$recID)))

            add("rec", "bad_recID",
                "Capture identifiers must be non-missing and non-empty.", bad)

            add("rec", "duplicate_recID",
                "Each capture recID must occur only once.",
                duplicates(rec, "recID"))
        }

        ## Observation-level table.
        spec <- c(
            recID = "char", side = "char", tract = "char",
            n = "num", measure = "char", scale = "char",
            raw = "char", score = "num", status = "char",
            srcCol = "num", srcName = "char"
        )
        if (is.data.frame(sc) && "protocol" %in% names(sc)) {
            spec <- c(spec, protocol = "char")
        }
        sg <- fields(sc, "scores", spec)

        if (is.data.frame(sc)) counts["scores"] <- nrow(sc)

        descriptors(sc, "scores", sg)

        if ("recID" %in% sg) {

            add("scores", "bad_recID",
                "Score record identifiers must be non-missing and non-empty.",
                which(is.na(sc$recID) | !nzchar(trimws(sc$recID))))

            if ("recID" %in% rg) {

                add("scores", "orphan_recID",
                    "Every score must refer to an existing capture.",
                    which(!(sc$recID %in% rec$recID)))

                noSc <- which(!(rec$recID %in% sc$recID))
                counts["recNoScores"] <- length(noSc)

                add("rec", "no_scores",
                    "These captures have no score rows.", noSc,
                    level = "warning")
            }
        }

        key <- c("recID", "side", "tract", "n", "measure")

        if (all(key %in% sg)) {
            add("scores", "duplicate_score",
                "A record, side, tract, feather and measure must be unique.",
                duplicates(sc, key))
        }

        statuses <- c("observed", "missing", "notExamined", "absent")

        if ("status" %in% sg) {

            add("scores", "bad_status", "Unrecognised observation status.",
                which(!(sc$status %in% statuses)))

            for (nm in statuses) {
                counts[nm] <- sum(sc$status %in% nm)
            }

            if ("raw" %in% sg) {

                blank <- is.na(sc$raw) | !nzchar(trimws(sc$raw))

                add("scores", "empty_observed",
                    "Observed scores require a non-empty original value.",
                    which(sc$status %in% "observed" & blank))
            }

            if ("score" %in% sg) {

                add("scores", "nonObserved_score",
                    "Non-observed statuses must have a missing numeric score.",
                    which(sc$status %in% statuses[-1L] & !is.na(sc$score)))

                counts["nonNumeric"] <-
                    sum(sc$status %in% "observed" & is.na(sc$score))
            }
        }

        if ("score" %in% sg) {

            add("scores", "invalid_numeric_score",
                "Numeric scores must be finite or NA.",
                which(is.nan(sc$score) |
                      (!is.na(sc$score) & !is.finite(sc$score))))
        }

        if (all(c("status", "scale", "score") %in% sg)) {

            obs <- sc$status %in% "observed"
            z <- sc$score

            add("scores", "out_of_range_prop",
                "Observed proportion scores must be numeric and within 0-1.",
                which(obs & sc$scale %in% "prop" &
                      (is.na(z) | z < 0 | z > 1)))

            add("scores", "out_of_range_pct",
                "Observed percentage scores must be numeric and within 0-100.",
                which(obs & sc$scale %in% "pct" &
                      (is.na(z) | z < 0 | z > 100)))
        }

        ## Check raw-to-numeric correspondence using the same rules
        ## as formatMoult(). This does not interpret biological codes.
        if (all(c("raw", "scale", "status", "score") %in% sg)) {

            raw <- trimws(sc$raw)
            pct <- sc$scale %in% "pct"

            raw[pct] <- trimws(sub("%$", "", raw[pct]))

            expected <- suppressWarnings(as.numeric(raw))
            expected[!is.finite(expected) |
                     !(sc$status %in% "observed")] <- NA_real_

            add("scores", "raw_score_mismatch",
                "Numeric score does not correspond to the original raw value.",
                which(sc$status %in% statuses & !same(sc$score, expected)))
        }

        if ("side" %in% sg) counts["sideU"] <- sum(sc$side %in% "U")
        if ("scale" %in% sg) counts["rawScale"] <- sum(sc$scale %in% "raw")
        if ("measure" %in% sg) {
            counts["unknownMeasure"] <- sum(sc$measure %in% "unknown")
        }
        if ("n" %in% sg) counts["aggregate"] <- sum(is.na(sc$n))

        ## Source provenance can be absent, for example for long input.
        if ("srcCol" %in% sg) {
            add("scores", "bad_srcCol",
                "Source column positions must be positive integers or NA.",
                badIndex(sc$srcCol))
        }

        if (all(c("srcCol", "srcName") %in% sg)) {

            add("scores", "missing_srcName",
                "A source position is present without its original heading.",
                which(!is.na(sc$srcCol) &
                      (is.na(sc$srcName) | !nzchar(trimws(sc$srcName)))),
                level = "warning")
        }

        ## Source map (NULL is legitimate for long-format input).
        if (!is.null(mp)) {

            spec <- c(
                col = "num", side = "char", tract = "char",
                n = "num", measure = "char", scale = "char"
            )
            if (is.data.frame(mp) && "protocol" %in% names(mp)) {
                spec <- c(spec, protocol = "char")
            }
            mg <- fields(mp, "map", spec)

            if (is.data.frame(mp) && nrow(mp) == 0L) {
                add("map", "empty_map", "A supplied column map cannot be empty.")
            }

            descriptors(mp, "map", mg)

            if ("col" %in% mg) {

                add("map", "bad_map_col",
                    "Map column positions must be positive integers.",
                    badIndex(mp$col, naOK = FALSE))

                add("map", "duplicate_map_col",
                    "Source map column positions must be unique.",
                    duplicates(mp, "col"))
            }

            mk <- c("side", "tract", "n", "measure")

            if (all(mk %in% mg)) {
                add("map", "duplicate_map_key",
                    "Each mapped side, tract, feather and measure must be unique.",
                    duplicates(mp, mk))
            }

            labelOK <- FALSE

            if (is.data.frame(mp) && "label" %in% names(mp)) {

                labelOK <- is.atomic(mp$label) && is.null(dim(mp$label)) &&
                    length(mp$label) == nrow(mp)

                if (!labelOK) {
                    add("map", "bad_label_type",
                        "Map labels must be an atomic vector.")
                } else {
                    add("map", "bad_label",
                        "Expected source headings must be non-empty.",
                        which(is.na(mp$label) |
                              !nzchar(trimws(as.character(mp$label)))))
                }
            }

            ## Check non-missing source positions against the map.
            ## Maps need not contain an observation for every capture.
            if ("col" %in% mg && "srcCol" %in% sg) {

                j <- match(sc$srcCol, mp$col)
                hit <- which(!is.na(sc$srcCol) & !is.na(j))

                add("scores", "unmapped_srcCol",
                    "The source column is not present in the map.",
                    which(!is.na(sc$srcCol) & is.na(j)))

                cols <- intersect(
                    c("side", "tract", "n", "measure", "scale", "protocol"),
                    intersect(sg, mg)
                )

                for (nm in cols) {

                    equal <- same(sc[[nm]][hit], mp[[nm]][j[hit]])

                    add("scores", paste0("map_mismatch_", nm),
                        paste(nm, "does not match its source map."),
                        hit[!equal])
                }

                if (labelOK && "srcName" %in% sg) {

                    nm <- toupper(trimws(sc$srcName[hit]))
                    lab <- toupper(trimws(as.character(mp$label[j[hit]])))

                    add("scores", "map_mismatch_heading",
                        "The original heading differs from the map label.",
                        hit[which(!is.na(nm) & !is.na(lab) & nm != lab)])
                }
            }
        }
    }

    d <- if (length(issues)) {
        do.call(rbind, issues)
    } else {
        data.frame(level = character(), part = character(),
                   code = character(), n = integer(),
                   rows = I(list()), message = character())
    }

    row.names(d) <- NULL

    report <- structure(
        list(ok = !any(d$level == "error"),
             errors = d[d$level == "error", , drop = FALSE],
             warnings = d[d$level == "warning", , drop = FALSE],
             counts = counts),
        class = "moultCheck"
    )

    if (fail && !report$ok) {
        stop("Invalid moult object: ",
             paste(unique(report$errors$code), collapse = ", "),
             ".", call. = FALSE)
    }

    report
}


##' Print a moult validation report
##'
##' @param x Object of class moultCheck.
##' @param ... Additional arguments (currently unused).
##'
##' @return Invisibly returns x.
##' @export
print.moultCheck <- function(x, ...) {

    cat("Moult object validation:",
        if (x$ok) "OK" else "FAILED", "\n")

    print(x$counts)

    cat("\nErrors:", nrow(x$errors),
        "| Warnings:", nrow(x$warnings), "\n")

    for (d in list(x$errors, x$warnings)) {
        for (i in seq_len(nrow(d))) {

            rr <- d$rows[[i]]

            cat(" - [", d$level[i], "] ", d$part[i], ": ",
                d$message[i], sep = "")

            if (length(rr)) {
                shown <- rr[seq_len(min(length(rr), 8L))]
                cat(" (rows ", paste(shown, collapse = ", "),
                    if (length(rr) > length(shown)) ", ..." else "",
                    ")", sep = "")
            }

            cat("\n")
        }
    }

    invisible(x)
}
