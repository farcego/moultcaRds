## moultcaRds -- simulation validation
##
## Source the package's R scripts (or load the installed package)
## before sourcing this file. No external packages are required.

##' Simulate synthetic replacement probabilities for moult cards
##'
##' @param mp Feather and tract map from moultMap().
##' @param age Integer simulated age class per individual.
##' @param asym Difference added to left-side interior probabilities.
##' @return Matrix of known population probabilities by individual
##' and source score column.
##' @keywords internal
simProb <- function(mp, age, asym) {

    p <- numeric(nrow(mp))

    for (i in seq_len(nrow(mp))) {

        j <- mp$n[i]

        p[i] <- switch(mp$tract[i],
                       gc = .20 + .065 * j,
                       t = .72 + .08 * (j - 7),
                       s = .08 + .055 * j,
                       p = .50 * (10 - j) / 9,
                       pc = .12 + .035 * j,
                       r = .15 + .07 * j,
                       al = .45 + .12 * j,
                       cc = 1,
                       mac = .90,
                       mec = .75)
    }

    n <- length(age)
    prob <- matrix(rep(p, each = n), n, nrow(mp))

    ## Different age classes and directional asymmetry; retain
    ## exact zero/one controls in both strata and on both sides.
    prob <- prob + .15 * (age == 4L)
    prob <- prob + matrix(rep(asym * (mp$side == "L"), each = n),
                          n, nrow(mp))
    prob <- pmin(pmax(prob, 0), 1)

    fixed <- p %in% c(0, 1)
    prob[, fixed] <- rep(p[fixed], each = n)

    prob
}


##' Simulate moult cards and their known underlying truth
##'
##' @param n Number of distinct individuals, split between two
##' synthetic age classes (3 and 4).
##' @param protocol Original wide-card format.
##' @param period Reference moult period (summer or winter).
##' @param miss Baseline probability that a feather score is unknown.
##' @param mnar Additional probability of missing a fully renewed
##' feather. For recorded tract scores the increment is proportional
##' to the true tract extent. Requires miss + mnar <= 1.
##' @param recap Fraction of individuals captured a second time.
##' @param recapBias Logical. If TRUE, preferentially recapture birds
##' with greater total simulated feather extent.
##' @param asym Signed difference added to left-side interior
##' probabilities, clipped to 0-1. Only for the bilateral 2009 format.
##' @param rho Correlation of latent Gaussian scores within a bird.
##' @param seed Optional random seed.
##' @return List with original wide Data, map, latent truth matrix,
##' population probabilities, observed matrix after masking, individual
##' indices, selected last-capture row per bird, age and settings.
##' @details
##' These are artificial post-moult snapshots, not a biologically
##' calibrated moult progression model. True feather status is fixed
##' across recaptures; the observation process is simulated afresh.
##' Population probabilities differ by age, feather and side.
##' Correlated uniform draws produce dependent binary feather scores;
##' rho is a latent normal correlation, not the binary correlation.
##' Recorded MaC/MeC percentages represent ten artificial feathers each.
##' Missing categorical scores are coded as NA or code 9, whereas
##' missing recorded percentages are always NA. All cards are non-active.
simMoult <- function(n = 100L, protocol = c("ibermuda", "muda2009"),
                     period = c("summer", "winter"), miss = 0,
                     mnar = 0, recap = 0, recapBias = FALSE,
                     asym = 0, rho = .55, seed = NULL) {

    protocol <- match.arg(protocol)
    period <- match.arg(period)

    for (z in list(n, miss, mnar, recap, asym, rho)) {
        if (!is.numeric(z) || is.complex(z) || length(z) != 1L ||
            !is.finite(z)) {
            stop("Simulation parameters must be finite numeric scalars.",
                 call. = FALSE)
        }
    }

    if (n < 2 || floor(n) != n ||
        miss < 0 || mnar < 0 || miss + mnar > 1 ||
        recap < 0 || recap > 1 || abs(asym) > 1 ||
        rho < 0 || rho > 1 ||
        (protocol == "ibermuda" && asym != 0)) {
        stop("Invalid simulation parameters.", call. = FALSE)
    }

    if (!is.logical(recapBias) || length(recapBias) != 1L ||
        is.na(recapBias)) {
        stop("recapBias must be TRUE or FALSE.", call. = FALSE)
    }

    if (!is.null(seed)) set.seed(seed)

    n <- as.integer(n)
    mp <- moultMap(protocol)
    k <- nrow(mp)
    age <- rep(c(3L, 4L), length.out = n)
    prob <- simProb(mp, age, asym)

    ## Correlated binary outcomes with known marginal probabilities.
    z <- sqrt(rho) * stats::rnorm(n) +
        sqrt(1 - rho) * matrix(stats::rnorm(n * k), n, k)
    u <- matrix(stats::pnorm(as.vector(z)), n, k)
    truth <- 1 * (u <= prob & prob > 0)

    whole <- mp$measure == "extent"
    feather <- !whole

    for (j in which(whole)) {
        truth[, j] <- stats::rbinom(n, 10L, prob[, j]) / 10
    }

    ## Second captures sample existing birds, not new individuals.
    nr <- floor(n * recap)
    weight <- if (recapBias) {
        1 + 9 * rowMeans(truth[, feather, drop = FALSE])
    } else NULL

    again <- if (nr) {
        sample.int(n, nr, replace = FALSE, prob = weight)
    } else integer()

    ind <- c(seq_len(n), again)
    selected <- seq_len(n)
    selected[again] <- n + seq_along(again)
    nc <- length(ind)

    ## Missingness is new at every capture. The actual analysed
    ## states are saved independently of the encoded source table.
    observed <- truth[ind, , drop = FALSE]
    hide <- matrix(stats::runif(nc * k), nc, k) < miss + mnar * observed
    observed[hide] <- NA_real_

    ## Encode exactly as the original non-active protocols specify.
    old <- if (period == "summer") {
        if (protocol == "ibermuda") "0" else "1"
    } else "5"

    renewed <- if (period == "summer") "5" else "6"

    raw <- matrix(NA_character_, nc, k)

    for (j in which(feather)) {
        v <- observed[, j]
        known <- !is.na(v)
        raw[known, j] <- ifelse(v[known] == 1, renewed, old)

        ## Unknown code 9 must remain unclassifiable, not retained.
        unknown <- which(!known)
        nine <- unknown[stats::runif(length(unknown)) < .5]
        raw[nine, j] <- "9"
    }

    for (j in which(whole)) {
        raw[, j] <- as.character(100 * observed[, j])
    }

    ## Use the real template positions, including repeated headings
    ## in the 2009 card, plus synthetic capture metadata.
    nc0 <- if (protocol == "ibermuda") 64L else 125L

    Data <- as.data.frame(matrix(NA_character_, nc, nc0),
                          stringsAsFactors = FALSE)
    names(Data) <- paste0("V", seq_len(nc0))
    names(Data)[mp$col] <- mp$label
    names(Data)[1:4] <- c("ring", "age", "date", "recID")

    Data[[1L]] <- sprintf("B%06d", ind)
    Data[[2L]] <- age[ind]
    d0 <- if (period == "summer") "2026-09-01" else "2026-02-01"
    Data[[3L]] <- as.Date(d0) + c(rep(0L, n), rep(1L, nr))
    Data[[4L]] <- sprintf("C%06d", seq_len(nc))

    if (protocol == "ibermuda") {

        names(Data)[12:13] <- c("Muda activa", "Tipo muda")
        Data[[12L]] <- rep("No", nc)
        Data[[13L]] <- rep(if (period == "summer") "Verano" else "Invierno", nc)

    } else {

        names(Data)[19:28] <- c(rep(c("SÍ", "NO"), 3L),
                               "VERANO", "INVIERNO",
                               "PRINCIPIOS DE INVIERNO", "FINALES DE INVIERNO")

        for (j in 19:28) Data[[j]] <- rep("", nc)

        ## Non-active, no special/asymmetry selection, reference
        ## period marked. Observed bilateral differences are not
        ## equivalent to an asymmetry-motivated sampling flag.
        for (j in c(20L, 22L, 24L,
                    if (period == "summer") 25L else 26L)) {
            Data[[j]] <- rep("X", nc)
        }
    }

    for (j in seq_len(k)) Data[[mp$col[j]]] <- raw[, j]

    list(Data = Data, map = mp, truth = truth, prob = prob,
         observed = observed, ind = ind, selected = selected, age = age,
         settings = list(n = n, protocol = protocol, period = period,
                         miss = miss, mnar = mnar, recap = recap,
                         recapBias = recapBias, asym = asym, rho = rho))
}


##' Calculate independent references from simulated data
##'
##' @param s Simulation from simMoult().
##' @param minCoverage Minimum fraction of known feathers for
##' feather-derived whole-tract means.
##' @return Data frame with generating population probability,
##' conditional observed population truth (when available),
##' complete simulated sample truth and exact observed reference,
##' along with independent expected sample counts.
##' @keywords internal
simRef <- function(s, minCoverage = 1) {

    mp <- s$map
    individual <- which(mp$measure == "state")
    aggregate <- which(mp$measure == "extent")
    tracts <- unique(mp[individual, c("side", "tract")])

    ans <- list()

    for (a in unique(s$age)) {

        ii <- which(s$age == a)
        obs <- s$observed[s$selected[ii], , drop = FALSE]
        truth <- s$truth[ii, , drop = FALSE]
        prob <- s$prob[ii, , drop = FALSE]

        n <- length(ii)
        nRec <- sum(s$age[s$ind] == a)

        ## Store unit-level reference quantities, not any output
        ## from the package's decoding or grouping functions.
        push <- function(j, kind, val, target, sample, nm = NA_real_,
                         np = NA_integer_) {

            nk <- sum(!is.na(val))

            ## Conditional population truth among observed units.
            ## For feather/recorded scores this is analytical, not
            ## estimated from the same simulated observed records.
            p <- mean(target)
            m <- s$settings$miss
            d <- s$settings$mnar
            den <- 1 - m - d * p
            obsTruth <- NA_real_

            if (den > 0) {

                if (kind == "feather") {

                    obsTruth <- p * (1 - m - d) / den

                } else if (kind == "recorded") {

                    ## A recorded extent is Binomial(10, p) / 10.
                    second <- p^2 + p * (1 - p) / 10
                    obsTruth <- ((1 - m) * p - d * second) / den

                } else if (d == 0) {

                    ## Under MCAR, conditioning on coverage does
                    ## not change the expected within-tract mean.
                    obsTruth <- p
                }
            }

            data.frame(age = a, side = mp$side[j[1L]],
                       tract = mp$tract[j[1L]],
                       n = if (kind == "feather") mp$n[j[1L]] else NA_integer_,
                       kind = kind, nRec = nRec, nUnit = n, nKnown = nk,
                       nMoult = nm, nPartial = np,
                       truth = p, obsTruth = obsTruth, sample = mean(sample),
                       ref = if (nk) mean(val, na.rm = TRUE) else NA_real_,
                       stringsAsFactors = FALSE)
        }

        for (j in individual) {

            val <- obs[, j]
            ans[[length(ans) + 1L]] <- push(
                j, "feather", val, prob[, j], truth[, j],
                nm = sum(val, na.rm = TRUE))
        }

        for (j in aggregate) {
            ans[[length(ans) + 1L]] <- push(
                j, "recorded", obs[, j], prob[, j], truth[, j])
        }

        for (i in seq_len(nrow(tracts))) {

            j <- individual[mp$side[individual] == tracts$side[i] &
                            mp$tract[individual] == tracts$tract[i]]
            v <- obs[, j, drop = FALSE]
            nk <- rowSums(!is.na(v))
            coverage <- nk / length(j)
            use <- nk > 0L & coverage >= minCoverage
            val <- rep(NA_real_, n)
            val[use] <- rowSums(v, na.rm = TRUE)[use] / nk[use]

            ans[[length(ans) + 1L]] <- push(
                j, "feathers", val, rowMeans(prob[, j, drop = FALSE]),
                rowMeans(truth[, j, drop = FALSE]),
                np = sum(use & coverage < 1))
        }
    }

    do.call(rbind, ans)
}


##' Validate the full analysis for one simulated set of cards
##'
##' @param s List from simMoult().
##' @param minCoverage Minimum coverage for derived tract extent.
##' @param tol Absolute tolerance for exact numerical matches.
##' @return List containing the formatted moult object, feather and
##' tract summaries, plot-ready cards and comparison table.
##' @details
##' Mismatches with the independent observed reference are errors.
##' Differences from the generating probability are statistical
##' errors, not test failures. Exact checks include NA outcomes,
##' available sample sizes, moult counts, strata and recapture counts.
valSim <- function(s, minCoverage = 1, tol = 1e-10) {

    x <- formatMoult(s$Data, map = s$map)
    x <- moultMeta(x, strict = TRUE)
    x <- moultDecode(x)

    stopifnot(checkMoult(x)$ok,
              nrow(x$rec) == length(s$ind),
              all(x$rec$period == s$settings$period),
              all(x$rec$active %in% FALSE))

    ext <- moultExt(x, by = "age", id = "ring",
                    recap = "last", time = "date")

    tr <- moultTract(x, by = "age", id = "ring",
                    method = "both", recap = "last", time = "date",
                    minCoverage = minCoverage)

    ref <- simRef(s, minCoverage)

    ## Align by known biological and statistical keys, not row order.
    base <- c("age", "side", "tract", "n", "nRec", "nUnit", "nKnown",
              "nAbsent", "nUnknown", "nNoScore")

    f <- as.data.frame(ext)[base]
    f$kind <- "feather"
    f$nMoult <- ext$nMoult
    f$nPartial <- NA_integer_
    f$estimate <- ext$prop

    t <- as.data.frame(tr)
    t$n <- NA_integer_
    t <- t[base]
    t$kind <- tr$method
    t$nMoult <- NA_real_
    t$nPartial <- tr$nPartial
    t$estimate <- tr$meanProp

    got <- rbind(f, t)

    key <- function(d) paste(d$age, d$side, d$tract, d$n, d$kind, sep = "|")

    j <- match(key(ref), key(got))

    if (anyDuplicated(key(got)) || anyDuplicated(key(ref)) ||
        nrow(ref) != nrow(got) || anyNA(j)) {
        stop("Simulated reference and package estimates have different keys.",
             call. = FALSE)
    }

    got <- got[j, , drop = FALSE]

    for (nm in c("nRec", "nUnit", "nKnown", "nMoult", "nPartial")) {

        z <- ref[[nm]]
        v <- got[[nm]]

        bad <- is.na(z) != is.na(v) |
            (!is.na(z) & !is.na(v) & z != v)

        if (any(bad)) {
            stop("Incorrect ", nm, " for ", key(ref)[which(bad)[1L]],
                 ".", call. = FALSE)
        }
    }

    stopifnot(all(got$nAbsent == 0L), all(got$nNoScore == 0L),
              all(got$nUnknown == ref$nUnit - ref$nKnown),
              all(ext$nRecNoID == 0L), all(tr$nRecNoID == 0L),
              attr(ext, "counts")[["nRecSelected"]] == s$settings$n,
              attr(tr, "counts")[["nRecSelected"]] == s$settings$n)

    q <- got$estimate
    target <- ref$ref

    bad <- is.na(q) != is.na(target) |
        (!is.na(q) & !is.na(target) & abs(q - target) > tol)

    if (any(bad)) {
        stop("Exact reference mismatch for ", key(ref)[which(bad)[1L]],
             ".", call. = FALSE)
    }

    ref$estimate <- q
    ref$popError <- q - ref$truth
    ref$obsError <- q - ref$obsTruth
    ref$sampleError <- q - ref$sample
    ref$exactError <- q - target

    wing <- if (s$settings$protocol == "ibermuda") {
        wingData(ext, tr = tr)
    } else wingData(ext)

    stopifnot(nrow(wing$groups) ==
                  length(unique(s$age)) * length(unique(s$map$side)))

    list(x = x, ext = ext, tr = tr, wing = wing, comparison = ref)
}


##' Define default simulation-validation scenarios
##'
##' @return Data frame of scenario-specific arguments for simMoult()
##' and minimum coverage for valSim().
moultScen <- function() {

    data.frame(
        scenario = c("small", "large", "mcar", "recap", "bilateral",
                     "mnar", "partial", "allMissing"),
        n = c(30L, 300L, 100L, 100L, 100L, 100L, 100L, 20L),
        protocol = c(rep("ibermuda", 4L), rep("muda2009", 2L),
                     rep("ibermuda", 2L)),
        period = c(rep("summer", 4L), rep("winter", 3L), "summer"),
        miss = c(0, 0, .25, .15, .10, .05, .25, 1),
        mnar = c(0, 0, 0, 0, 0, .45, 0, 0),
        recap = c(0, 0, 0, .5, 0, 0, 0, 0),
        recapBias = c(FALSE, FALSE, FALSE, TRUE, FALSE, FALSE, FALSE, FALSE),
        asym = c(0, 0, 0, 0, .15, .15, 0, 0),
        rho = .55,
        minCoverage = c(rep(1, 6L), .6, 1),
        stringsAsFactors = FALSE
    )
}


##' Summarise simulation errors and availability
##'
##' @param d Comparison rows from repeated simulations.
##' @param by Column names defining diagnostic groups.
##' @return Data frame of availability, population bias, RMSE, MAE,
##' conditional observed-population error, finite-sample error,
##' maximum exact discrepancy and mean denominator.
##' @keywords internal
valStats <- function(d, by) {

    ## Explicit group keys preserve NA feather numbers for tracts.
    key <- do.call(paste, c(lapply(d[by], function(z) match(z, unique(z))),
                            list(sep = "|")))
    ii <- split(seq_len(nrow(d)), match(key, unique(key)))

    ans <- lapply(ii, function(j) {

        v <- d[j, , drop = FALSE]
        ok <- !is.na(v$estimate)
        nk <- sum(ok)
        e <- v$popError[ok]
        s <- v$sampleError[ok]
        o <- v$obsError[ok & !is.na(v$obsError)]

        ## Error summaries condition on an available estimate.
        cbind(v[1L, by, drop = FALSE],
              nAttempt = nrow(v), nEst = nk,
              availability = nk / nrow(v),
              bias = if (nk) mean(e) else NA_real_,
              rmse = if (nk) sqrt(mean(e^2)) else NA_real_,
              mae = if (nk) mean(abs(e)) else NA_real_,
              obsBias = if (length(o)) mean(o) else NA_real_,
              obsRMSE = if (length(o)) sqrt(mean(o^2)) else NA_real_,
              sampleBias = if (nk) mean(s) else NA_real_,
              sampleRMSE = if (nk) sqrt(mean(s^2)) else NA_real_,
              maxExact = if (nk) max(abs(v$exactError[ok])) else NA_real_,
              meanN = mean(v$nKnown))
    })

    out <- do.call(rbind, ans)
    row.names(out) <- NULL
    out
}


##' Validate moult estimates by repeated simulation
##'
##' @param nSim Number of replicates per scenario.
##' @param scenarios Data frame in the format of moultScen().
##' @param seed Random seed for the complete validation.
##' @param verbose Logical. Report scenario-level progress.
##' @return List with scenario definitions, comparison rows for all
##' replicates, overall summary and detailed feather/tract diagnostics.
##' @details
##' Exact mismatches stop execution with the scenario and replicate
##' number. Monte Carlo bias, RMSE and availability are descriptive
##' diagnostics rather than automatic acceptance thresholds. MNAR
##' intentionally makes the observed estimands differ from population
##' truth; a biased result in that scenario is not a software error.
valMoult <- function(nSim = 20L, scenarios = moultScen(), seed = 123,
                     verbose = TRUE) {

    req <- names(moultScen())

    if (!is.data.frame(scenarios) || !nrow(scenarios) ||
        anyDuplicated(names(scenarios)) ||
        !all(req %in% names(scenarios)) ||
        anyNA(scenarios$scenario) || anyDuplicated(scenarios$scenario)) {
        stop("scenarios must have the fields of moultScen().", call. = FALSE)
    }

    if (!is.numeric(nSim) || is.complex(nSim) || length(nSim) != 1L ||
        !is.finite(nSim) || nSim < 1 || nSim != floor(nSim)) {
        stop("nSim must be a positive integer.", call. = FALSE)
    }

    if (!is.logical(verbose) || length(verbose) != 1L || is.na(verbose)) {
        stop("verbose must be TRUE or FALSE.", call. = FALSE)
    }

    if (!is.null(seed)) set.seed(seed)

    runs <- vector("list", nrow(scenarios) * nSim)
    k <- 0L

    for (i in seq_len(nrow(scenarios))) {

        sc <- scenarios[i, , drop = FALSE]
        label <- as.character(sc$scenario)

        if (verbose) message("Scenario: ", label, " (", nSim, " replicates)")

        args <- as.list(sc[setdiff(req, c("scenario", "minCoverage"))])

        for (b in seq_len(nSim)) {

            val <- tryCatch({

                s <- do.call(simMoult, args)
                valSim(s, minCoverage = sc$minCoverage)$comparison

            }, error = function(e) {
                stop("Scenario ", label, ", replicate ", b, ": ",
                     conditionMessage(e), call. = FALSE)
            })

            k <- k + 1L
            val$scenario <- label
            val$rep <- b
            runs[[k]] <- val
        }
    }

    runs <- do.call(rbind, runs)
    row.names(runs) <- NULL

    list(scenarios = scenarios, nSim = nSim, seed = seed,
         runs = runs,
         summary = valStats(runs, c("scenario", "kind")),
         detail = valStats(runs, c("scenario", "kind", "age",
                                    "side", "tract", "n")))
}
