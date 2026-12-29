##' Print the main counts of a moult object
##'
##' @param counts Named numeric vector from \code{checkMoult()}.
##'
##' @return Invisibly returns NULL.
##' @keywords internal
moultBrief <- function(counts) {

    cat("Capture records:        ", counts[["records"]], "\n", sep = "")
    cat("Score rows:             ", counts[["scores"]], "\n", sep = "")
    cat("  Observed:             ", counts[["observed"]], "\n", sep = "")
    cat("  Missing:              ", counts[["missing"]], "\n", sep = "")
    cat("  Not examined:         ", counts[["notExamined"]], "\n", sep = "")
    cat("  Anatomically absent:  ", counts[["absent"]], "\n", sep = "")

    invisible(NULL)
}


##' Print a moult object
##'
##' Show the number of capture records, feather or tract observations
##' and their recording statuses. Capture records are not assumed
##' to correspond to distinct individuals.
##'
##' @param x Object of class moult.
##' @param ... Additional arguments (currently unused).
##'
##' @return Invisibly returns x.
##' @export
print.moult <- function(x, ...) {

    chk <- checkMoult(x)

    cat("Moult card data\n")

    if (!chk$ok) {
        cat("Invalid object (", nrow(chk$errors), " errors). ",
            "Use checkMoult() for details.\n", sep = "")
        return(invisible(x))
    }

    moultBrief(chk$counts)

    sc <- x$scores

    sides <- unique(sc$side)
    scales <- unique(sc$scale)

    cat("Tracts:                 ", length(unique(sc$tract)), "\n", sep = "")
    cat("Sides:                  ",
        if (length(sides)) paste(sides, collapse = ", ") else "none",
        "\n", sep = "")
    cat("Score scales:           ",
        if (length(scales)) paste(scales, collapse = ", ") else "none",
        "\n", sep = "")

    if (nrow(chk$warnings)) {
        cat("Validation warnings:    ", nrow(chk$warnings), "\n", sep = "")
    }

    invisible(x)
}


##' Build grouping indices for moult observations
##'
##' Match capture metadata to the observation table and form
##' groups using record and feather descriptors. Missing grouping
##' values, including NA feather numbers for aggregate tracts,
##' are retained as groups rather than dropped.
##'
##' @param x Valid moult object.
##' @param by Character vector of grouping column names.
##'
##' @return A list containing tab (one row per group with its
##' descriptor values) and rows (a list of observation row indices).
##' @keywords internal
moultGroups <- function(x, by) {

    if (!is.character(by) || anyNA(by) || any(!nzchar(by)) ||
        anyDuplicated(by)) {
        stop("by must contain unique non-empty column names.", call. = FALSE)
    }

    sc <- x$scores
    rec <- x$rec

    keys <- c("recID", "side", "tract", "n", "measure", "scale")
    allowed <- union(keys, names(rec))

    if (any(!(by %in% allowed))) {
        stop("Unknown grouping column(s): ",
             paste(setdiff(by, allowed), collapse = ", "),
             ".", call. = FALSE)
    }

    nr <- nrow(sc)

    ## An empty grouping vector requests a single overall group.
    if (!length(by)) {
        return(list(tab = data.frame(row.names = 1L),
                    rows = list(seq_len(nr))))
    }

    tab <- data.frame(row.names = seq_len(nr))
    j <- match(sc$recID, rec$recID)

    for (nm in by) {

        ## Observation descriptors take precedence over capture
        ## metadata with the same column name.
        z <- if (nm %in% keys) sc[[nm]] else rec[[nm]][j]

        if ((!is.atomic(z) && !inherits(z, "POSIXlt")) ||
            !is.null(dim(z)) || length(z) != nr) {
            stop(nm, " must be a scalar-valued grouping column.",
                 call. = FALSE)
        }

        tab[[nm]] <- z
    }

    if (nr == 0L) {
        return(list(tab = tab, rows = list()))
    }

    ## Encode each grouping variable with integer level indices.
    ## NA values have their own index; user-supplied strings never
    ## become delimiters or collide with missing-value markers.
    code <- lapply(tab, function(z) {

        if (inherits(z, "POSIXlt")) z <- as.POSIXct(z)

        match(z, unique(z))
    })

    key <- do.call(paste, c(unname(code), list(sep = "|")))
    lev <- unique(key)
    idx <- match(key, lev)

    rows <- unname(split(seq_len(nr),
                         factor(idx, levels = seq_along(lev))))

    tab <- tab[match(lev, key), , drop = FALSE]
    row.names(tab) <- NULL

    list(tab = tab, rows = rows)
}


##' Extract individual identifiers from capture records
##'
##' @param rec Capture-level data frame.
##' @param id Character column name or numeric column position
##' containing individual, rather than capture, identifiers.
##'
##' @return A list containing name (source column name) and
##' values (character identifiers, with missing or blank
##' identifiers represented as NA).
##' @keywords internal
moultID <- function(rec, id) {

    j <- moultCol(rec, id)

    if (length(j) != 1L || names(rec)[j] == "recID") {
        stop("id must select one individual identifier column, not recID.",
             call. = FALSE)
    }

    z <- rec[[j]]

    if (!is.atomic(z) || !is.null(dim(z)) || length(z) != nrow(rec)) {
        stop("Individual identifiers must be a scalar-valued column.",
             call. = FALSE)
    }

    values <- as.character(z)
    values[is.na(values) | !nzchar(trimws(values))] <- NA_character_

    list(name = names(rec)[j], values = values)
}


##' Summarise moult card data
##'
##' Summarise the recording status and coverage of feather
##' observations by feather descriptors or capture metadata.
##' No biological interpretation of raw scores is required.
##'
##' @param object Object of class moult.
##' @param by Character vector of grouping columns. The default is
##' side, tract, measure and scale. The standard observation
##' descriptors recID, side, tract, n, measure and scale, or
##' any scalar-valued capture metadata column, may be used.
##' Use character(0) for one overall group.
##' @param id Optional name or position of an individual identifier
##' column in the capture table. If omitted, individual counts
##' are not calculated. recID is not an individual identifier.
##' @param ... Additional arguments (currently unused).
##'
##' @return Object of class summary.moult containing counts (global
##' recording counts), groups (a data frame of grouped counts),
##' by (grouping fields), id (individual identifier field, or NULL)
##' and warnings (validation warnings).
##'
##' @details
##' nRec and nObsRec are counts of distinct capture records in a
##' group, with nObsRec counting records with at least one observed
##' score. nScore, nObs, nMiss, nNotExam, nAbsent and nNonNum
##' count rows, not individuals. nNonNum counts observed codes
##' without a numeric interpretation and is a subset of nObs.
##'
##' If id is supplied, nIndKnown and nObsIndKnown count distinct
##' non-missing individual identifiers represented in the group
##' and those with at least one observed score, respectively.
##' nRecNoID counts capture records without an individual identifier
##' in that group. The global counts include all capture records,
##' even those without score rows.
##'
##' Individuals or captures can occur in multiple groups.
##' Grouped counts must not be summed to estimate the total number
##' of individuals or captures. An observed score does not imply
##' that a feather was moulted. No mean raw scores or population
##' moult proportions are calculated here.
##'
##' @export
summary.moult <- function(object,
                          by = c("side", "tract", "measure", "scale"),
                          id = NULL, ...) {

    chk <- checkMoult(object, fail = TRUE)
    rec <- object$rec
    sc <- object$scores

    grp <- moultGroups(object, by)
    counts <- chk$counts

    nms <- c("nRec", "nObsRec", "nScore", "nObs",
             "nMiss", "nNotExam", "nAbsent", "nNonNum")

    ids <- NULL
    idName <- NULL

    if (!is.null(id)) {

        ind <- moultID(rec, id)
        idName <- ind$name

        counts <- c(counts,
                    indKnown = length(unique(ind$values[!is.na(ind$values)])),
                    recNoID = sum(is.na(ind$values)))

        ids <- ind$values[match(sc$recID, rec$recID)]

        nms <- c(nms, "nIndKnown", "nObsIndKnown", "nRecNoID")
    }

    if (any(by %in% nms)) {
        stop("Grouping fields cannot share names with summary count columns.",
             call. = FALSE)
    }

    ## Summarise a set of observation rows.
    count <- function(ii) {

        status <- sc$status[ii]
        obs <- status == "observed"
        recID <- sc$recID[ii]

        z <- c(nRec = length(unique(recID)),
               nObsRec = length(unique(recID[obs])),
               nScore = length(ii),
               nObs = sum(obs),
               nMiss = sum(status == "missing"),
               nNotExam = sum(status == "notExamined"),
               nAbsent = sum(status == "absent"),
               nNonNum = sum(obs & is.na(sc$score[ii])))

        if (!is.null(idName)) {

            id0 <- ids[ii]
            known <- !is.na(id0)

            z <- c(z,
                   nIndKnown = length(unique(id0[known])),
                   nObsIndKnown = length(unique(id0[known & obs])),
                   nRecNoID = length(unique(recID[!known])))
        }

        z
    }

    vals <- if (length(grp$rows)) {
        do.call(rbind, lapply(grp$rows, count))
    } else {
        matrix(integer(), nrow = 0L, ncol = length(nms),
               dimnames = list(NULL, nms))
    }

    tab <- cbind(grp$tab, as.data.frame(vals, stringsAsFactors = FALSE))

    row.names(tab) <- NULL

    structure(list(counts = counts,
                   groups = tab,
                   by = by,
                   id = idName,
                   warnings = chk$warnings),
              class = "summary.moult")
}


##' Print a moult data summary
##'
##' @param x Object of class summary.moult.
##' @param ... Additional arguments (currently unused).
##' @param n Maximum number of group rows to display. Use Inf
##' to display every group.
##'
##' @return Invisibly returns x.
##' @export
print.summary.moult <- function(x, ..., n = 20L) {

    if (!is.numeric(n) || is.complex(n) || length(n) != 1L ||
        is.na(n) || n < 0 || (!is.infinite(n) && n != floor(n))) {
        stop("n must be a non-negative integer or Inf.", call. = FALSE)
    }

    cat("Moult data summary\n")

    moultBrief(x$counts)

    if (!is.null(x$id)) {
        cat("Individual ID field:    ", x$id, "\n", sep = "")
        cat("Known individuals:      ", x$counts[["indKnown"]], "\n", sep = "")
        cat("Captures without ID:    ", x$counts[["recNoID"]], "\n", sep = "")
    }

    cat("\nCapture records without score rows: ",
        x$counts[["recNoScores"]], "\n", sep = "")
    cat("Observed non-numeric score codes:  ",
        x$counts[["nonNumeric"]], "\n", sep = "")

    cat("\nGrouped by: ",
        if (length(x$by)) paste(x$by, collapse = ", ") else "none",
        "\n", sep = "")

    ng <- nrow(x$groups)
    shown <- min(n, ng)

    if (shown > 0) {
        print(x$groups[seq_len(shown), , drop = FALSE], row.names = FALSE)
    }

    if (ng == 0L) cat("No groups.\n")

    if (shown < ng) {
        cat("... ", ng - shown, " additional group(s).\n", sep = "")
    }

    if (nrow(x$warnings)) {
        cat("\nValidation warnings: ", nrow(x$warnings),
            ". See summary object $warnings.\n", sep = "")
    }

    invisible(x)
}
