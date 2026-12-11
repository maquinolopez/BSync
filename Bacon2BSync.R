# Convert a continuous Bacon age-depth model and a depth-proxy record
# into the age-by-proxy-ensemble format used by BSync(uq = TRUE).
#
# depth and proxy: numeric vectors of the measured depths and proxy values.
# set: the rbacon run object (normally info), after agedepth().
# age_step: spacing of the output age grid in cal yr BP.
# n_draws: maximum number of retained Bacon iterations to use.
# age_lim: optional two-element interval in cal yr BP. Must be covered
#          by every selected chronology.
# file: output filename, including .txt. NULL returns the matrix only.
# This function assumes a continuous record without hiatuses or slumps,
# and piecewise linear interpolation of the proxy against depth.

Bacon2BSync <- function(depth, proxy, set = get("info", envir = .GlobalEnv),
                        age_step = 10, n_draws = 1000,
                        age_lim = NULL, file = NULL, overwrite = FALSE) {
    if (!requireNamespace("rbacon", quietly = TRUE))
        stop("Install rbacon before using Bacon2BSync().")

    if (!is.numeric(depth) || !is.numeric(proxy) ||
        length(depth) != length(proxy) || length(depth) < 2L ||
        any(!is.finite(depth)) || any(!is.finite(proxy)))
        stop("Provide at least two finite numeric depth-proxy pairs.")

    depth_order <- order(depth)
    depth <- depth[depth_order]
    proxy <- proxy[depth_order]
    if (any(diff(depth) <= 0))
        stop("Depths must be unique. Resolve duplicate depths first.")

    if (any(is.finite(set$hiatus.depths)) ||
        any(is.finite(unlist(set$slump))))
        stop("This version does not handle hiatuses or slumps.")

    if (is.null(set$output) || nrow(set$output) < 2L)
        stop("Load a completed Bacon run and call agedepth() first.")

    elbows <- set$elbows
    if (!is.numeric(elbows) || length(elbows) < 2L ||
        any(!is.finite(elbows)) || any(diff(elbows) <= 0))
        stop("The Bacon run does not contain valid model section boundaries.")
    if (min(depth) < min(elbows) || max(depth) > max(elbows))
        stop("Proxy depths must lie within the modelled Bacon depth range.")

    if (!is.numeric(n_draws) || length(n_draws) != 1L ||
        !is.finite(n_draws) || n_draws < 2 || n_draws != floor(n_draws))
        stop("n_draws must be an integer of at least two.")
    if (!is.numeric(age_step) || length(age_step) != 1L ||
        !is.finite(age_step) || age_step <= 0)
        stop("age_step must be positive.")

    if (!is.null(file)) {
        if (!is.character(file) || length(file) != 1L ||
            is.na(file) || !nzchar(file))
            stop("Provide a single output filename.")
        if (!dir.exists(dirname(file)))
            stop("Create the output directory first.")
        if (file.exists(file) && !overwrite)
            stop("Output file exists; choose another name or set overwrite = TRUE.")
    }

    # Keep complete MCMC iterations, selecting evenly along the saved chain.
    n <- nrow(set$output)
    m <- min(n_draws, n)
    keep <- as.integer(round(seq(1, n, length.out = m)))

    # Include model section boundaries as well as measured proxy depths.
    # This preserves the piecewise-linear age-depth model during inversion.
    nodes <- sort(unique(c(depth,
                           elbows[elbows > min(depth) & elbows < max(depth)])))
    node_proxy <- approx(depth, proxy, xout = nodes,
                         method = "linear", rule = 1)$y

    # Evaluate all Bacon ages at each depth, then select the SAME set of
    # MCMC rows at each depth. Do not remove NA or resample each depth
    # separately; that could break correspondence between chronologies.
    # Using the full output also avoids version-dependent subset indexing
    # behaviour when Bacon reconstructs ages from its MCMC state.
    ages <- t(vapply(nodes, function(d) {
        a <- rbacon::Bacon.Age.d(d, set = set, BCAD = FALSE, na.rm = FALSE)
        if (length(a) != n)
            stop("Bacon returned an unexpected number of ages at depth ", d)
        a[keep]
    }, numeric(m)))

    if (any(!is.finite(ages)) ||
        any(vapply(seq_len(m), function(j) any(diff(ages[, j]) <= 0),
                   logical(1))))
        stop("Selected chronologies must be finite and strictly increasing.")

    # Use only ages covered by ALL selected chronologies, preventing
    # extrapolation and NA values in the BSync matrix.
    lower <- max(ages[1L, ])
    upper <- min(ages[nrow(ages), ])
    if (!is.null(age_lim)) {
        if (!is.numeric(age_lim) || length(age_lim) != 2L ||
            any(!is.finite(age_lim)) || age_lim[1L] >= age_lim[2L])
            stop("age_lim must contain two increasing, finite ages.")
        if (age_lim[1L] < lower || age_lim[2L] > upper)
            stop("age_lim extends outside the common coverage of the draws.")
        lower <- age_lim[1L]
        upper <- age_lim[2L]
    }

    first <- ceiling(lower / age_step) * age_step
    last <- floor(upper / age_step) * age_step
    if (last - first < age_step)
        stop("Insufficient common age coverage for the requested grid.")

    age_grid <- seq(first, last, by = age_step)

    # For each chronology, evaluate the proxy on the same age grid.
    # Rows are ages; columns are complete sampled proxy trajectories.
    ensemble <- vapply(seq_len(m), function(j) {
        approx(ages[, j], node_proxy, xout = age_grid,
               method = "linear", rule = 1)$y
    }, numeric(length(age_grid)))

    target <- cbind(Age = age_grid, ensemble)
    colnames(target) <- c("Age", paste0("draw_", keep))
    if (any(!is.finite(target)))
        stop("The target contains non-finite values; check age coverage.")

    if (!is.null(file)) {
        write.table(target, file = file, sep = "\t", quote = FALSE,
                    row.names = FALSE, col.names = TRUE)
    }

    message("BSync target: ", nrow(target), " ages, ", m,
            " chronology draws; ", first, " to ", last, " cal yr BP.")
    target
}

# Example, after loading your Bacon run and calling agedepth():
# proxies <- read.csv("Target_proxies.csv")
# target <- Bacon2BSync(
#     depth = proxies[[1]], proxy = proxies[[2]], set = info,
#     age_step = 10, n_draws = 1000, file = "Target.txt"
# )
#
# BSync(Input = "input", Target = "Target", folder = ".../",
#       uq = TRUE, T_age_kyr = FALSE, ...)
