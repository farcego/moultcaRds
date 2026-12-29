##' Normalise text used in moult metadata
##'
##' @param x Vector of original metadata values or source headings.
##'
##' @return A lower-case character vector with accents and redundant
##' white space removed.
##' @keywords internal
metaText <- function(x) {

    z <- tolower(trimws(as.character(x)))
    z <- chartr("áéíóúüñ", "aeiouun", z)

    gsub("[[:space:]]+", " ", z)
}


##' Locate metadata columns in a source template
##'
##' @param rec Capture-level data frame.
##' @param pos Integer positions in the original source template.
##' @param label Character vector of expected original headings.
##'
##' @return Character field names in the capture table.
##' @keywords internal
metaSource <- function(rec, pos, label) {

    src <- attr(rec, "sourceCols", exact = TRUE)

    if (!is.data.frame(src) ||
        !all(c("col", "name", "field") %in% names(src))) {
        stop("Original column provenance is unavailable. ",
             "Supply cols explicitly.", call. = FALSE)
    }

    if (anyDuplicated(src$col)) {
        stop("Original column provenance contains duplicate positions.",
             call. = FALSE)
    }

    j <- match(pos, src$col)

    if (anyNA(j) ||
        anyNA(src$name[j]) ||
        any(metaText(src$name[j]) != metaText(label)) ||
        any(!(src$field[j] %in% names(rec)))) {
        stop("Source metadata headings or positions do not match the template. ",
             "Supply the appropriate cols mapping.", call. = FALSE)
    }

    as.character(src$field[j])
}


##' Locate the moult metadata fields of a standard protocol
##'
##' @param rec Capture-level data frame from formatMoult().
##' @param protocol Character protocol name.
##'
##' @return Named list mapping standard metadata fields to original
##' field names in rec.
##' @keywords internal
metaCols <- function(rec, protocol) {

    if (protocol == "ibermuda") {

        z <- metaSource(rec, 12:13, c("Muda activa", "Tipo muda"))

        return(list(active = z[1L], period = z[2L]))
    }

    ## Source headings are duplicated in the 2009 template.
    ## Use the original positions rather than the modified R names.
    z <- metaSource(
        rec,
        19:28,
        c(rep(c("SÍ", "NO"), 3L),
          "VERANO", "INVIERNO",
          "PRINCIPIOS DE INVIERNO", "FINALES DE INVIERNO")
    )

    list(
        active = structure(z[1:2], names = c("yes", "no")),
        special = structure(z[3:4], names = c("yes", "no")),
        asym = structure(z[5:6], names = c("yes", "no")),
        period = structure(z[7:10],
                           names = c("summer", "winter",
                                     "earlyWinter", "lateWinter"))
    )
}


##' Decode a moult metadata field
##'
##' @param rec Capture-level data frame.
##' @param field Metadata field: period, active, special or asym.
##' @param spec NULL, one source column, or a named vector of
##' checkbox columns.
##'
##' @return A list with value (normalised values) and issues
##' (a diagnostic data frame).
##' @keywords internal
metaDecode <- function(rec, field, spec) {

    nr <- nrow(rec)
    isPeriod <- field == "period"

    value <- if (isPeriod) rep(NA_character_, nr) else rep(NA, nr)

    issues <- data.frame(
        recID = character(),
        row = integer(),
        field = character(),
        code = character(),
        raw = character(),
        stringsAsFactors = FALSE
    )

    if (is.null(spec)) return(list(value = value, issues = issues))

    if (!is.atomic(spec) || !is.null(dim(spec)) || !length(spec)) {
        stop("Invalid column mapping for ", field, ".", call. = FALSE)
    }

    j <- moultCol(rec, unname(spec))

    if (anyDuplicated(j)) {
        stop("Source columns for ", field, " must be unique.", call. = FALSE)
    }

    for (k in j) {
        z <- rec[[k]]
        if (!is.atomic(z) || !is.null(dim(z)) || length(z) != nr) {
            stop("Source metadata columns must be scalar-valued.",
                 call. = FALSE)
        }
    }

    ## Retain references to the original values in all diagnostics.
    add <- function(rows, code) {

        if (!length(rows)) return(invisible(NULL))

        raw <- vapply(rows, function(i) {
            z <- vapply(j, function(k) {
                as.character(rec[[k]][i])
            }, character(1))

            z[is.na(z)] <- "<NA>"
            paste(paste0(names(rec)[j], "=", z), collapse = "; ")
        }, character(1))

        issues <<- rbind(issues, data.frame(
            recID = rec$recID[rows],
            row = rows,
            field = rep(field, length(rows)),
            code = rep(code, length(rows)),
            raw = raw,
            stringsAsFactors = FALSE
        ))

        invisible(NULL)
    }

    ## Case-insensitive Yes/No and period values.
    if (length(j) == 1L && is.null(names(spec))) {

        z <- metaText(rec[[j]])
        blank <- is.na(z) | z %in% c("", "-", "na", "n/a")

        if (isPeriod) {

            dic <- c(
                verano = "summer",
                summer = "summer",
                invierno = "winter",
                winter = "winter",
                "principios de invierno" = "earlyWinter",
                "principio de invierno" = "earlyWinter",
                "early winter" = "earlyWinter",
                earlywinter = "earlyWinter",
                "finales de invierno" = "lateWinter",
                "final de invierno" = "lateWinter",
                "late winter" = "lateWinter",
                latewinter = "lateWinter"
            )

            value <- unname(dic[z])

            ## Unknown and missing values remain NA.
            value[blank] <- NA_character_

        } else {

            yes <- z %in% c("si", "yes", "true", "1")
            no <- z %in% c("no", "false", "0")

            value[yes] <- TRUE
            value[no] <- FALSE
        }

        add(which(!blank & is.na(value)), "unknown_value")

        return(list(value = value, issues = issues))
    }

    ## Named checkbox group. A blank group is not an explicit No.
    cats <- names(spec)

    if (is.null(cats) || anyNA(cats) || any(!nzchar(cats)) ||
        anyDuplicated(cats) || length(cats) < 2L) {
        stop("Checkbox mappings for ", field,
             " require named, unique categories.", call. = FALSE)
    }

    if (isPeriod) {

        allowed <- c("summer", "winter", "earlyWinter", "lateWinter")

        if (any(!(cats %in% allowed))) {
            stop("Unrecognised period checkbox category.", call. = FALSE)
        }

    } else if (!setequal(cats, c("yes", "no"))) {

        stop("Logical checkbox mappings must contain yes and no.",
             call. = FALSE)
    }

    mark <- matrix(FALSE, nrow = nr, ncol = length(j))

    for (k in seq_along(j)) {

        z <- metaText(rec[[j[k]]])

        checked <- z %in% c("x", "true", "1")
        unchecked <- is.na(z) | z %in% c("", "-", "na", "n/a", "false", "0")

        mark[, k] <- checked
        mark[!(checked | unchecked), k] <- NA
    }

    bad <- rowSums(is.na(mark)) > 0L
    nMark <- rowSums(mark, na.rm = TRUE)
    conflict <- nMark > 1L

    add(which(bad), "unknown_mark")
    add(which(conflict), "conflicting_marks")

    ok <- !bad & nMark == 1L

    for (k in seq_along(j)) {

        take <- ok & (mark[, k] %in% TRUE)

        if (isPeriod) {
            value[take] <- cats[k]
        } else {
            value[take] <- cats[k] == "yes"
        }
    }

    list(value = value, issues = issues)
}


##' Standardise capture-level moult metadata
##'
##' Add standard period, activity and sampling-selection fields to
##' the capture table of a moult object. Original metadata columns
##' and feather scores remain unchanged.
##'
##' @param x Object of class moult.
##' @param protocol Character protocol name ("ibermuda" or "muda2009").
##' If NULL and cols is omitted, infer it from existing protocol
##' provenance. When cols is provided, the custom mapping is used.
##' @param cols Optional named list mapping period, active, special
##' and asym to source columns in x$rec. A scalar column name or
##' position denotes a single categorical field. A named vector of
##' columns denotes a checkbox group, with names summer, winter,
##' earlyWinter, lateWinter (period), or yes and no (logical fields).
##' Unspecified fields remain NA.
##' @param strict Logical. Stop on unrecognised values or conflicting
##' checkbox marks instead of returning NA and a diagnostic warning.
##' @param replace Logical. Allow replacement of previously generated
##' standard metadata fields. Original user-supplied columns cannot
##' be overwritten.
##'
##' @return A moult object with four additional capture fields
##' (period, active, special and asym) and a meta element containing
##' protocol, source mapping, generated fields and diagnostic issues.
##'
##' @details
##' Period refers to the moult episode specified on the card, not
##' the season of capture. Its standard values are summer, winter,
##' earlyWinter and lateWinter. Activity and selection fields are
##' logical TRUE, FALSE or NA. The special and asym fields refer to
##' the reason for selecting a capture, not to the presence of
##' irregular or asymmetric moult.
##'
##' A Yes/No field accepts the explicit labels si, yes and no
##' (case and accents ignored), logical values and 1/0. Checkbox
##' groups accept X, TRUE or 1 as marked, and blank, NA, FALSE
##' or 0 as unmarked. A group with no marks denotes missing
##' information, never an explicit No.
##'
##' The 2009 source template records these fields as grouped
##' checkboxes, with duplicated Yes/No headings. Original source
##' column provenance is required for the automatic mapping.
##' IBERMUDA does not record special or asym in its supplied
##' template; both remain NA unless explicitly provided.
##'
##' @examples
##' d <- data.frame(
##'     season = c("Verano", "Invierno"),
##'     activeMoult = c("Si", "No"),
##'     P1 = c(5, 6)
##' )
##'
##' m <- data.frame(
##'     col = "P1", tract = "p", n = 1L, side = "R",
##'     measure = "state", scale = "ibermuda"
##' )
##'
##' x <- formatMoult(d, map = m)
##' x <- moultMeta(x, cols = list(period = "season",
##'                              active = "activeMoult"))
##' x$rec
##'
##' @export
moultMeta <- function(x, protocol = NULL, cols = NULL,
                      strict = FALSE, replace = FALSE) {

    checkMoult(x, fail = TRUE)

    for (z in list(strict, replace)) {
        if (!is.logical(z) || length(z) != 1L || is.na(z)) {
            stop("strict and replace must be TRUE or FALSE.", call. = FALSE)
        }
    }

    fields <- c("period", "active", "special", "asym")

    ## Protocol provenance is explicit; never infer it from a date
    ## or from a particular score value.
    known <- unique(c(
        if (!is.null(x$map) && "protocol" %in% names(x$map))
            x$map$protocol else character(),
        if ("protocol" %in% names(x$scores))
            x$scores$protocol else character(),
        x$scores$scale[x$scores$scale %in% c("ibermuda", "muda2009")]
    ))
    known <- known[!is.na(known) & nzchar(known)]

    if (!is.null(protocol)) {
        protocol <- match.arg(protocol, c("ibermuda", "muda2009"))

        if (length(known) && any(known != protocol)) {
            stop("The selected protocol conflicts with existing provenance.",
                 call. = FALSE)
        }
    }

    if (is.null(cols)) {

        if (is.null(protocol)) {
            if (length(known) != 1L ||
                !(known %in% c("ibermuda", "muda2009"))) {
                stop("Specify the protocol or a custom cols mapping.",
                     call. = FALSE)
            }
            protocol <- known
        }

        cols <- metaCols(x$rec, protocol)

    } else {

        if (!is.list(cols) ||
            (length(cols) && (is.null(names(cols)) || anyNA(names(cols)) ||
                              anyDuplicated(names(cols)) ||
                              any(!(names(cols) %in% fields))))) {
            stop("cols must be a named list of period, active, special and asym.",
                 call. = FALSE)
        }

        if (is.null(protocol) && length(known) == 1L) protocol <- known
    }

    dec <- lapply(fields, function(nm) metaDecode(x$rec, nm, cols[[nm]]))
    names(dec) <- fields

    issues <- do.call(rbind, lapply(dec, function(d) d$issues))
    row.names(issues) <- NULL

    if (strict && nrow(issues)) {
        stop("Moult metadata contains ", nrow(issues),
             " issue(s). Use strict = FALSE to inspect the diagnostics.",
             call. = FALSE)
    }

    ## Work on a copy. Existing source metadata is never overwritten.
    generated <- if (is.list(x$meta)) x$meta$generated else character()
    src <- attr(x$rec, "sourceCols", exact = TRUE)

    for (nm in fields) {

        value <- dec[[nm]]$value

        if (nm %in% names(x$rec)) {

            if (identical(x$rec[[nm]], value)) next

            if (!replace || !(nm %in% generated)) {
                stop("Field '", nm, "' already exists. ",
                     "Rename an original source field, or use replace = TRUE ",
                     "for fields previously generated by moultMeta().",
                     call. = FALSE)
            }
        }

        x$rec[[nm]] <- value

        generated <- union(generated, nm)
    }

    if (!is.null(src)) attr(x$rec, "sourceCols") <- src

    x$meta <- list(protocol = protocol,
                   cols = cols,
                   generated = generated,
                   issues = issues)

    if (nrow(issues)) {
        warning(nrow(issues), " moult metadata issue(s); ",
                "affected values were set to NA. See x$meta$issues.",
                call. = FALSE)
    }

    x
}
