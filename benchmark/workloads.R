# Use the same response, censoring and linear predictor in the three
# split cases. The last slope is zero. Only the grouping opportunities change.
workload <- function(sample, order, level, adaptive) {
    if (sample %in% c("continuous", "large")) {
        set.seed(seed = 871)
        n <- if (sample == "continuous") 260L else 2600L
        d <- expand.grid(time = 1:4, id = seq_len(length.out = n))
        d$x <- rnorm(n = 4L * n)
        y <- 0.35 + d$x * 0.5 + rnorm(n = 4L * n) + rep(x = rnorm(n = n), each = 4)
        d$y <- pmin(2, pmax(0, y))
        panel <- pdata.frame(x = d, index = c("id", "time"))
        form <- y ~ x
        theta <- c(0.35, 0.5, 1.1, 0.7)
        upper <- 2
    } else {
        data("Donors", package = "pder")
        panel <- pdata.frame(x = Donors, index = "id")
        form <- donation ~ treatment + prcontr
        theta <- c(-15, 2, 6, 6, 16, 4)
        upper <- Inf
        if (sample != "donors") {
            i <- seq_len(length.out = nrow(x = panel))
            panel$tag <- switch(EXPR = sample, same = 0, eight = (i %% 8) / 8,
                                unique = i / length(x = i))
            form <- donation ~ treatment + prcontr + tag
            theta <- c(theta[1:4], 0, theta[5:6])
        }
    }
    # The vectorized R revision predates the two quadrature controls.
    if (!"adaptive" %in% names(x = formals(fun = pldv))) {
        stopifnot(!adaptive, is.null(x = level))
        fit <- function() {
            pldv(formula = form, data = panel, model = "random", upper = upper,
                 R = order, method = "bfgs")
        }
        fixed <- pldv(formula = form, data = panel, model = "random", upper = upper,
                      R = order, start = theta, method = "bfgs", iterlim = 0L)
        return(list(fit = fit, fn = fixed$objectiveFn, theta = theta))
    }
    fit <- function() {
        pldv(formula = form, data = panel, model = "random", upper = upper,
             R = order, genz.level = level, adaptive = adaptive, method = "bfgs")
    }
    fixed <- pldv(formula = form, data = panel, model = "random", upper = upper,
                  R = order, genz.level = level, adaptive = adaptive,
                  start = theta, method = "bfgs", iterlim = 0L)
    list(fit = fit, fn = fixed$objectiveFn, theta = theta)
}
