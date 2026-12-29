##' Build a column map for a moult data format
##'
##' Describe the feather-score columns in a supported wide-format
##' moult card. The column positions refer to the original template,
##' with the actual column headings used as data frame names.
##'
##' @param format Character. "ibermuda" for DATA-IBERMUDA-v3,
##' or "muda2009" for the EXTENSION DE LA MUDA sheet of the
##' 2009 Programa Muda template.
##' @param side Optional side override for the unilateral IBERMUDA
##' template: R (default), L or U (unspecified). The bilateral
##' 2009 template always retains its recorded sides.
##'
##' @return A data frame with one row per score column. Columns are
##' col (source column position), label (expected source heading),
##' tract, n (feather number), side, measure, scale and protocol.
##'
##' @details
##' The individual feather columns use measure "state" and
##' retain the original protocol-specific coding scale, either
##' "ibermuda" or "muda2009". This is not a continuous moult
##' extent score. Explicit tract percentages retain scale "pct"
##' and measure "extent".
##' The 2009 format marks left and right sides separately.
##' The IBERMUDA card specifies the right half (Arizaga, 2019,
##' p. 8); an explicit side override is available.
##' Tertials retain their original numbering (T7-T9). The 2009
##' alula indices follow the source order: large, medium, small.
##' The IBERMUDA CPE and CME percentages correspond to small
##' (mac) and median (mec) coverts, respectively, in the schematic.
##' The 2009 sheet for complete-moult timing is not mapped here.
##'
##' @seealso \code{moultCode()}
##'
##' @export
moultMap <- function(format = c("ibermuda", "muda2009"), side = NULL) {

    format <- match.arg(format)

    if (format == "ibermuda") {

        if (is.null(side)) side <- "R"

        if (!is.character(side) || length(side) != 1L ||
            is.na(side) || !(side %in% c("R", "L", "U"))) {
            stop("side must be R, L or U for IBERMUDA.", call. = FALSE)
        }

        return(data.frame(
            col = 14:63,
            label = c(paste0("AL", 1:3), "CC",
                      paste0("CMA", 10:1), paste0("CP", 1:9),
                      paste0("T", 9:7), paste0("S", 6:1),
                      paste0("P", 1:10), paste0("R", 1:6),
                      "CPE(% mudado)", "CME (% mudado)"),
            tract = c(rep("al", 3), "cc", rep("gc", 10),
                      rep("pc", 9), rep("t", 3), rep("s", 6),
                      rep("p", 10), rep("r", 6), "mac", "mec"),
            n = c(1:3, 1L, 10:1, 1:9, 9:7, 6:1,
                  1:10, 1:6, NA_integer_, NA_integer_),
            side = side,
            measure = c(rep("state", 48), "extent", "extent"),
            scale = c(rep("ibermuda", 48), "pct", "pct"),
            protocol = "ibermuda",
            stringsAsFactors = FALSE
        ))
    }

    if (!is.null(side)) {
        stop("The bilateral muda2009 map does not accept a side override.",
             call. = FALSE)
    }

    ## One wing block in the source template (42 columns).
    wingLab <- c(paste0("T", 9:7), paste0("S", 6:1),
                 paste0("P", 1:10), "GRANDE", "MEDIANA", "PEQUEÑA",
                 paste0("CM", 10:1), "CC", paste0("CP", 1:9))

    wingTr <- c(rep("t", 3), rep("s", 6), rep("p", 10),
                rep("al", 3), rep("gc", 10), "cc", rep("pc", 9))

    wingN <- c(9:7, 6:1, 1:10, 1:3, 10:1, 1L, 1:9)

    leftLab <- wingLab
    rightLab <- wingLab

    leftLab[wingLab == "CC"] <- "COBERTORA CARPAL ALA IZQUIERDA"
    rightLab[wingLab == "CC"] <- "COBERTORA CARPAL ALA DERECHA"

    data.frame(
        col = 29:124,
        label = c(leftLab, rightLab, paste0("R", 6:1), paste0("R", 1:6)),
        tract = c(wingTr, wingTr, rep("r", 12)),
        n = c(wingN, wingN, 6:1, 1:6),
        side = rep(c("L", "R", "L", "R"), c(42, 42, 6, 6)),
        measure = "state",
        scale = "muda2009",
        protocol = "muda2009",
        stringsAsFactors = FALSE
    )
}
