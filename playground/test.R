## moultcaRds -- master test runner
##
## Run from the package root (the directory containing DESCRIPTION):
##     Rscript --vanilla test.R
## or in R/ESS:
##     source("test.R")

local({

    if (!file.exists("DESCRIPTION") ||
        !dir.exists("R") || !dir.exists("tests")) {
        stop("Run test.R from the package root (DESCRIPTION, R/, tests/).",
             call. = FALSE)
    }

    ## Downloads may use .r rather than .R. Resolve names case-insensitively
    ## but refuse ambiguous duplicate files (e.g. moultN.R and moultN.r).
    findR <- function(dir, pattern) {
        f <- list.files(dir, pattern = pattern, ignore.case = TRUE)
        f <- f[!dir.exists(file.path(dir, f))]
        key <- tolower(f)
        dup <- duplicated(key) | duplicated(key, fromLast = TRUE)
        if (any(dup)) {
            stop("Ambiguous files in ", dir, "/: ",
                 paste(f[dup], collapse = ", "), call. = FALSE)
        }
        f
    }

    ## Source the development version, not an installed package.
    ## All known source files are required; include additional R scripts.
    expectedR <- c(
        "checkMoult.R", "colSc.R", "drawFea.R", "drawTxt.R",
        "endPlot.R", "formatMoult.R", "initPlot.R", "moultCode.R",
        "moultDecode.R", "moultExt.R", "moultMap.R", "moultMeta.R",
        "moultMethods.R", "moultTract.R", "plot.R",
        "wingCard.R", "wingData.R", "moultN.R", "moultRel.R",
        "moultSeason.R", "moultProfile.R", "moultGen.R",
        "moultHist.R", "moultPat.R", "moultAsym.R", "moultLim.R"
    )

    actualR <- findR("R", "\\.R$")
    missingR <- expectedR[!tolower(expectedR) %in% tolower(actualR)]
    if (length(missingR)) {
        stop("Missing R source files: ", paste(missingR, collapse = ", "),
             call. = FALSE)
    }
    scripts <- file.path("R", actualR)

    cat("Loading", length(scripts), "R source files...\n")

    for (f in scripts) {
        source(f, local = .GlobalEnv)
    }

    ## Run every known suite, even when missing, followed by extra suites.
    expected <- c(
        "testCheckMoult.R",
        "testMoultMethods.R",
        "testMoultCode.R",
        "testMoultMeta.R",
        "testMoultDecode.R",
        "testMoultExt.R",
        "testMoultTract.R",
        "testWingData.R",
        "testColSc.R",
        "testMoultN.R",
        "testMoultRel.R",
        "testMoultSeason.R",
        "testMoultProfile.R",
        "testMoultGen.R",
        "testMoultHist.R",
        "testMoultPat.R",
        "testMoultAsym.R",
        "testMoultLim.R",
        "testMoultInt.R",
        "testMoultStrata.R"
    )

    actual <- findR("tests", "^test.*\\.R$")
    idx <- match(tolower(expected), tolower(actual))
    extra <- actual[!tolower(actual) %in% tolower(expected)]
    suites <- c(expected, extra)
    paths <- c(actual[idx], extra)
    files <- file.path("tests", paths)
    files[is.na(paths)] <- NA_character_

    res <- data.frame(
        test = suites,
        status = rep("PENDING", length(files)),
        error = rep("", length(files)),
        stringsAsFactors = FALSE
    )

    for (i in seq_along(files)) {

        f <- files[i]
        cat("\n---", res$test[i], "---\n")

        if (is.na(f) || !file.exists(f)) {
            res$status[i] <- "MISSING"
            res$error[i] <- "Test file not found."
            cat("MISSING:", res$test[i], "\n")
            next
        }

        ## Isolate test variables while keeping the package functions
        ## and S3 methods loaded in the global environment.
        err <- tryCatch({
            source(f, local = new.env(parent = .GlobalEnv))
            NULL
        }, error = function(e) conditionMessage(e))

        if (is.null(err)) {
            res$status[i] <- "PASS"
            cat("PASS\n")
        } else {
            res$status[i] <- "FAIL"
            res$error[i] <- err
            cat("FAIL:", err, "\n")
        }
    }

    cat("\n--- TEST SUMMARY ---\n")
    print(res, row.names = FALSE, right = FALSE)

    passed <- sum(res$status == "PASS")
    failed <- sum(res$status == "FAIL")
    missing <- sum(res$status == "MISSING")

    cat("\nPassed:", passed,
        "| Failed:", failed,
        "| Missing:", missing, "\n")

    if (failed + missing > 0L) {
        stop("One or more test suites did not pass.", call. = FALSE)
    }

    cat("All test suites passed.\n")

    invisible(res)
})
