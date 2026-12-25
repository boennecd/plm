# Rscript benchmark/accuracy.R /path/to/installed/library
args <- commandArgs(trailingOnly = TRUE)
library(package = "plm", lib.loc = args[1L])
data("Donors", package = "pder")
panel <- pdata.frame(x = Donors, index = "id")
y <- as.numeric(x = panel$donation)
groups <- split(x = seq_along(along.with = y), f = index(x = panel)[[1L]])

# Hold the parameter vectors fixed at adaptive 20-node estimates for the two
# example models. Independently integrate in the standard normal variable.
compare <- function(formula, theta) {
    X <- model.matrix(object = formula, data = as.data.frame(x = panel))
    k <- ncol(x = X)
    mu <- as.numeric(x = X %*% theta[seq_len(length.out = k)])
    sigma <- theta[k + 1L]
    eta <- theta[k + 2L]
    reference <- function(i) {
        log_density <- function(z) {
            mean <- mu[i] + eta * z
            dnorm(x = z, log = TRUE) + sum(ifelse(test = y[i] == 0,
                yes = pnorm(q = 0, mean = mean, sd = sigma, log.p = TRUE),
                no = dnorm(x = y[i], mean = mean, sd = sigma, log = TRUE)))
        }
        peak <- optimize(f = log_density, interval = c(-25, 25), maximum = TRUE)$objective
        density <- function(z) exp(x = vapply(X = z, FUN = log_density, FUN.VALUE = 0) - peak)
        integral <- integrate(f = density, lower = -Inf, upper = Inf, rel.tol = 1e-11)
        peak + log(x = integral$value)
    }
    truth <- sum(vapply(X = groups, FUN = reference, FUN.VALUE = 0))
    for (rule in c("GH9", "GH20", "GK16", "GH65")) {
        level <- if (rule == "GK16") 16L else NULL
        order <- as.integer(x = substring(text = rule, first = 3L))
        for (adaptive in c(FALSE, TRUE)) {
            fit <- pldv(formula = formula, data = panel, model = "random",
                        R = order, genz.level = level, adaptive = adaptive,
                        start = theta, method = "bfgs", iterlim = 0L)
            cat(rule, adaptive, format(x = truth, digits = 14), fit$maximum - truth, "\n")
        }
    }
}

compare(formula = donation ~ treatment + prcontr,
        theta = c(-15.158214778416847, 2.3633131998798786, 6.3607717790173668,
                  5.7335115872583158, 16.401309463615092, 4.0510735674127618))
compare(formula = donation ~ treatment * prcontr - prcontr,
        theta = c(-16.039775437702836, 3.5186735133528106, 7.6498421886033494,
                  10.77002023526034, 4.4657176194736676, 3.2188117743526741,
                  16.352476416021041, 3.918459939217136))
