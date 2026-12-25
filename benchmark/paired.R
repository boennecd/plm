# Rscript benchmark/paired.R before-library after-library output.csv [vectorized|fits]
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(x = args) %in% 3:4)
suite <- if (length(x = args) == 3L) "all" else args[4L]
stopifnot(suite %in% c("all", "vectorized", "fits"))
Sys.setenv(OPENBLAS_NUM_THREADS = 1, OMP_NUM_THREADS = 1, MKL_NUM_THREADS = 1)

init <- function(lib) {
    library(package = "plm", lib.loc = lib)
    source(file = "benchmark/workloads.R")
    invisible(NULL)
}

prepare_case <- function(sample, rule, adaptive, full) {
    level <- if (rule == "GK16") 16L else NULL
    order <- if (is.null(x = level)) as.integer(x = substring(text = rule, first = 3L)) else 20L
    w <- workload(sample = sample, order = order, level = level, adaptive = adaptive)
    run <- if (full) w$fit else function() w$fn(start = w$theta)
    assign(x = "timed_call", value = run, envir = .GlobalEnv)
    result <- run()
    if (full) {
        stopifnot(result$code == 0L)
        c(result$maximum, coef(object = result), sqrt(x = diag(x = vcov(object = result))))
    } else {
        c(result, attr(x = result, which = "gradient"))
    }
}

measure <- function(n, full) {
    start <- proc.time()
    for (j in seq_len(length.out = n)) result <- timed_call()
    time <- proc.time() - start
    if (full) stopifnot(result$code == 0L)
    c(wall = unname(obj = time[3L]), cpu = sum(time[1:2])) * 1000 / n
}

compare <- function(paths, out, suite) {
    workers <- parallel::makePSOCKcluster(names = 2L)
    on.exit(expr = parallel::stopCluster(cl = workers))
    invoke <- function(i, f, ...) parallel::clusterCall(cl = workers[i], fun = f, ...)[[1L]]
    for (i in 1:2) invoke(i = i, f = init, lib = paths[i])
    set.seed(seed = 4321)
    cases <- rbind(
        expand.grid(sample = c("donors", "continuous"), rule = c("GH20", "GK16"),
                    adaptive = c(FALSE, TRUE), full = c(FALSE, TRUE),
                    stringsAsFactors = FALSE),
        expand.grid(sample = c("same", "eight", "unique", "large"), rule = "GH20",
                    adaptive = c(FALSE, TRUE), full = FALSE, stringsAsFactors = FALSE),
        expand.grid(sample = "donors", rule = c("GH9", "GH65"),
                    adaptive = c(FALSE, TRUE), full = FALSE, stringsAsFactors = FALSE))
    if (suite == "vectorized") {
        cases <- cases[!cases$adaptive & cases$rule == "GH20" &
                       cases$sample %in% c("donors", "continuous"), ]
    } else if (suite == "fits") cases <- cases[cases$full, ]
    first <- TRUE
    for (k in sample.int(n = nrow(x = cases))) {
        spec <- cases[k, ]
        n <- if (spec$full) 1L else if (spec$sample == "large") 6L else 60L
        values <- lapply(X = 1:2, FUN = function(i)
            invoke(i = i, f = prepare_case, sample = spec$sample, rule = spec$rule,
                   adaptive = spec$adaptive, full = spec$full))
        error <- max(abs(x = values[[1]] - values[[2]]))
        stopifnot(is.finite(x = error), error < if (spec$full) 1e-5 else 1e-8)
        # One untimed warm-up above. Balance worker order within each case.
        sequence <- sample(x = rep(x = 1:2, times = 5L))
        for (round in seq_along(along.with = sequence)) {
            a <- sequence[round]
            elapsed <- list()
            for (i in c(a, 3L - a))
                elapsed[[i]] <- invoke(i = i, f = measure, n = n, full = spec$full)
            row <- data.frame(spec, round, first_worker = a, repetitions = n,
                              before = elapsed[[1]][1], after = elapsed[[2]][1],
                              cpu_before = elapsed[[1]][2], cpu_after = elapsed[[2]][2],
                              max_error = error, row.names = NULL)
            write.table(x = row, file = out, append = !first, sep = ",",
                        row.names = FALSE, col.names = first)
            first <- FALSE
        }
    }
}
compare(paths = args[1:2], out = args[3], suite = suite)
