# Run from the repository root with one or more installed plm libraries.
# For example, Rscript benchmark/pldv.R /path/to/main /path/to/branch
# Install pder and the dependencies for each version first. The script runs
# one R process per library, with only one process timing a fit at a time.
libraries <- commandArgs(trailingOnly = TRUE)
stopifnot(length(x = libraries) > 0L)
Sys.setenv(OPENBLAS_NUM_THREADS = 1, OMP_NUM_THREADS = 1, MKL_NUM_THREADS = 1)

prepare <- function(lib) {
    library(package = "plm", lib.loc = lib)
    data("Donors", package = "pder")
    donors <- pdata.frame(x = Donors, index = "id")
    set.seed(seed = 871)
    sim <- expand.grid(time = 1:4, id = 1:260)
    sim$x <- rnorm(n = nrow(x = sim))
    z <- 0.35 + sim$x * 0.5 + rnorm(n = nrow(x = sim)) + rep(x = rnorm(n = 260), each = 4)
    sim$y <- pmin(2, pmax(0, z))
    simulated <- pdata.frame(x = sim, index = c("id", "time"))
    # Return a worker-local function so the timed intervals exclude startup,
    # data generation, and communication between processes.
    run <- function(case, rule, adaptive, repeats) {
        native <- "adaptive" %in% names(x = formals(fun = pldv))
        if (!native && (adaptive || rule == "GK16")) return(NULL)
        if (!native && case == "continuous") return(NULL) # upper censoring fails on main
        panel <- if (case == "continuous") simulated else donors
        form <- switch(EXPR = case, A = donation ~ treatment + prcontr,
                       B = donation ~ treatment * prcontr - prcontr,
                       continuous = y ~ x)
        theta <- switch(EXPR = case, A = c(-15, 2, 6, 6, 16, 4),
                        B = c(-16, 3, 8, 11, 5, 3, 16, 4),
                        continuous = c(0.35, 0.5, 1.1, 0.7))
        fit <- function() {
            if (!native) {
                return(pldv(formula = form, data = panel, model = "random",
                            method = "bfgs", R = 20L))
            }
            pldv(formula = form, data = panel, model = "random", method = "bfgs",
                 upper = if (case == "continuous") 2 else Inf,
                 R = 20L, genz.level = if (rule == "GK16") 16L else NULL,
                 adaptive = adaptive)
        }
        fit_time <- system.time(expr = model <- fit())[["elapsed"]]
        stopifnot(model$code == 0L)
        fn <- model$objectiveFn
        value <- fn(start = theta)
        stopifnot(is.finite(x = value), all(is.finite(x = attr(x = value, which = "gradient"))))
        eval_time <- system.time(expr = {
            for (i in seq_len(length.out = repeats)) fn(start = theta)
        })[["elapsed"]]
        data.frame(library = lib, case = case, rule = rule, adaptive = adaptive,
                   evaluation_ms = 1000 * eval_time / repeats, fit_ms = 1000 * fit_time,
                   evaluations = model$iterations, logLik = as.numeric(x = value),
                   fitted = model$maximum, row.names = NULL)
    }
    assign(x = "run_pldv", value = run, envir = .GlobalEnv)
    invisible(NULL)
}

compare <- function(paths, rounds) {
    workers <- parallel::makePSOCKcluster(names = length(x = paths))
    on.exit(expr = parallel::stopCluster(cl = workers))
    for (i in seq_along(along.with = paths))
        parallel::clusterCall(cl = workers[i], fun = prepare, lib = paths[i])
    results <- list()
    for (case in c("A", "B", "continuous")) {
        for (rule in c("GH20", "GK16")) {
            for (adaptive in c(FALSE, TRUE)) {
                for (round in 0:rounds) {
                    ids <- seq_along(along.with = paths)
                    if (round %% 2L) ids <- rev(x = ids)
                    for (i in ids) {
                        row <- parallel::clusterCall(cl = workers[i], fun = "run_pldv",
                            case = case, rule = rule, adaptive = adaptive,
                            repeats = if (round == 0L) 1L else 100L)[[1L]]
                        if (round && !is.null(x = row)) {
                            results[[length(x = results) + 1L]] <- row
                        }
                    }
                }
            }
        }
    }
    do.call(what = rbind, args = results)
}
times <- compare(paths = libraries, rounds = 5L)
print(x = aggregate(x = times[5:9], by = times[1:4], FUN = median), digits = 8)
